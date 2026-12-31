"""Static parity contract (#9854): scripts/analyze_results.py identifier-tetraquadragesary-escape
item-sequence codelength profile vs documented
anchors (none invented); assumptions in PR body.
EXPECTED tables and comparator core segment live in
analyze_results_ident_tetraquadragesary_expected.py (split to stay under the 1048576-byte
inventory threshold)."""
import ast
import hashlib
import heapq
import math
import re
from collections import Counter
from pathlib import Path
from analyze_results_ident_tetraquadragesary_expected import (
    EXPECTED_TOTAL,
    EXPECTED_DISTINCT,
    EXPECTED_MAX_FREQUENCY,
    EXPECTED_MAX_SORTED,
    EXPECTED_MIN_FREQUENCY,
    EXPECTED_MIN_SORTED,
    EXPECTED_PLUGIN,
    EXPECTED_TETRAQUADRAGESARY,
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
    bQ,
    by,
    aH,
    aZ,
    aG,
    a2,
    aw,
    aA,
    ay,
    ar,
    ao,
    ag,
    aK,
    af,
    aq,
    ah,
    ap,
    ai,
    aj,
    aW,
    aJ,
    ax,
    aI,
    aX,
    aY,
    bq,
    aU,
    a7,
    aV,
    a6,
    a0,
    a1,
    bg,
    be,
    bl,
    bw,
    bk,
    bf,
    bx,
    br,
    a8,
    bs,
    bp,
    bv,
    bz,
    bL,
    bG,
    an,
    ak,
    ab,
    aF,
    aa,
    am,
    ac,
    al,
    ad,
    aC,
    aQ,
    aB,
    aT,
    at,
    az,
    av,
    ae,
    aN,
    aE,
    au,
    aD,
    aO,
    aP,
    bm,
    aL,
    a4,
    aM,
    a3,
    aR,
    aS,
    bc,
    a9,
    bj,
    bt,
    bh,
    bb,
    bu,
    bn,
    a5,
    bo,
    bN,
    bD,
    bH,
    bC,
    bV,
    bB,
    bM,
    bA,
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
def d5():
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
def kF(ids):
 return Counter(ids)
def im(ids,target):
 return sorted(x for x,f in kF(ids).items()if f==target)
def pp(vals):
 if not vals:
  return 0.0
 vals=sorted(vals);h=(len(vals)-1)*0.5;lo,hi=math.floor(h),math.ceil(h)
 return vals[lo]+(h-lo)*(vals[hi]-vals[lo])
def tI(vals):
 return sum(vals)/len(vals)if vals else 0.0
def tU(vals):
 if not vals:
  return 0.0
 mu=tI(vals)
 return math.sqrt(sum((v-mu)**2 for v in vals)/len(vals))
def stats4(vals):
 if not vals:
  return(0.0,0.0,0.0,0.0)
 return(r12(tI(vals)),r12(pp(vals)),r12(min(vals)),r12(max(
  vals)))
def vk_of(freq):
 return Counter(f for f in freq.values()if f>0)
def eK(freq):
 freq={x:f for x,f in freq.items()if f>0};n=sum(freq.values())
 if not n:
  return 0.0
 return-sum((f/n)*math.log(f/n)for f in freq.values())
def tc(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result-=1.0/x;x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(math.log(x)-0.5*inv-inv2/12.0+inv2**2/120.0-inv2**3/252.0)
 return result
def sD(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result+=1.0/(x*x);x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(inv+0.5*inv2+inv*inv2/6.0-inv2**2*inv/30.0+inv2**3*inv/42.0)
 return result
ALPHAS=[10**(-3+0.25*j)for j in range(17)]
def tN(freqs,n=None,v=None,js=None,o8=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 if js is None:
  js=list(range(17))
 if o8 is None:
  o8=[0.0]*len(js)
 rows=[]
 for j,lp in zip(js,o8):
  a=ALPHAS[j];big_a=n+v*a
  if big_a>0 and v>0:
   e_val=tc(big_a+1)-sum(((f+a)/big_a)*tc(f+a+1)for f in freqs)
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
 primary=sum(r["w"]*r["e"]for r in rows);tE=rows[0]if rows else None
 for r in rows:
  if tE is None or r["w"]>tE["w"]:
   tE=r
 return{"rows":rows,"primary":primary,"map":tE,"n":n,"v":v}
jz=0.5772156649015328606
def ez(k):
 rm=sum(1/j for j in range(1,k));psi_k= -jz+rm
 alt=sum(((-1)**(j-1))/j for j in range(1,k))
 rr=(math.log(2)-((-1)**(k-1))*(math.log(2)-alt))
 return-psi_k+((-1)**k)*rr
def eD(freq):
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
def fh(ids):
 freq=kF(ids);n,v=len(ids),len(freq)
 ms=("miller_madow","panzeri_treves","grassberger",
  "hausser_strimmer","chao_shen","basharin_sd","jackknife_entropy",
  "simpson","gini_simpson","renyi_2","berger_parker")
 k4=("chao1","chao1_bc","zelterman","chao_bunge10","chao_lee",
  "efron_thisted10","good_toulmin10","jackknife1","jackknife2",
  "bootstrap","good_turing_v_over_c","margalef","menhinick","ttr")
 if not n or not v:
  return([(label,0.0)for label in ms],[(label,0.0)for label in
   k4],0.0)
 vk=vk_of(freq);v1,v2=vk.get(1,0),vk.get(2,0);h=eK(freq)
 corr=(v-1)/(2*n);s_val=sum(n/f for f in freq.values())
 tR=h+corr+(s_val-1)/(12*n*n)
 grassberger=sum((f/n)*(math.log(n)+ez(f))for f in freq.
  values())
 qY=1-v1/n;h_cs=0.0
 for f in freq.values():
  ph=qY*f/n;denom=1-(1-ph)**n
  if ph>0 and denom>0:
   h_cs-=ph*math.log(ph)/denom
 m2=sum((f/n)*math.log(f/n)**2 for f in freq.values());q_var=max(m2-h*h,0.0)
 sd_b=math.sqrt(q_var/n+(v-1)/(2*n*n))
 if n>=2:
  rE=0.0
  for ident,f in freq.items():
   t2=dict(freq);t2[ident]-=1;rE+=(f/n)*eK(t2)
  oZ=n*h-(n-1)*rE
 else:
  oZ=h
 ps=[f/n for f in freq.values()];simpson=sum(p*p for p in ps)
 tk=[("miller_madow",h+corr),("panzeri_treves",tR),(
  "grassberger",grassberger),("hausser_strimmer",eD(freq)),
  ("chao_shen",h_cs),("basharin_sd",sd_b),("jackknife_entropy",oZ)
  ,("simpson",simpson),("gini_simpson",1-simpson),("renyi_2",-math.log(
  simpson)if simpson>0 else 0.0),("berger_parker",max(ps)),]
 chao1=(v+v1**2/(2*v2)if v2>0 else v+v1*(v1-1)/2);chao1_bc=v+v1*(v1-1)/(2*(v2+1))
 lam_z=2*v2/v1 if v1 else 0.0;q_z=1-math.exp(-lam_z)
 zelterman=v/q_z if q_z>0 else float(v);n_rare=sum(k*vk.get(k,0)for k in range(1,11))
 q_rare=sum(k*k*vk.get(k,0)for k in range(1,11))
 theta=(1-v1*q_rare/n_rare**2 if n_rare else 0.0)
 t9=sum(1 for f in freq.values()if f>10)
 s9=sum(1 for f in freq.values()if 2<=f<=10)
 l8=(t9+s9/theta if theta>0 else float(v))
 if qY>0 and n>1:
  kk=sum(f*(f-1)for f in freq.values());gamma2=max(v/qY*kk/(n*(n-1))-1.0,0.0)
  chao_lee=v/qY+v1/qY*gamma2
 else:
  chao_lee=float(v)
 s10=v+sum(((-1)**(k+1))*vk.get(k,0)for k in range(1,11));jack1=v+v1*(n-1)/n
 jack2=(v+v1*(2*n-3)/n-v2*(n-2)**2/(n*(n-1))if n>=2 else 0.0)
 bootstrap=v+sum((1-f/n)**n for f in freq.values())
 kI=(v/qY if qY>0 else float(v))
 sl=[("chao1",chao1),("chao1_bc",chao1_bc),("zelterman",zelterman),
  ("chao_bunge10",l8),("chao_lee",chao_lee),("efron_thisted10",
  float(s10)),("good_toulmin10",float(s10)),("jackknife1",jack1),(
  "jackknife2",jack2),("bootstrap",bootstrap),("good_turing_v_over_c",
  kI),("margalef",(v-1)/math.log(n)if n>1 else 0.0),("menhinick"
  ,v/math.sqrt(n)),("ttr",v/n),]
 return tk,sl,sd_b
def iN(freqs,beta,n=None,v=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 big_a=n+v*beta
 if big_a<=0 or not freqs:
  return 0.0,0.0,big_a
 h_val=tc(big_a+1)-sum(((f+beta)/big_a)*tc(f+beta+1)for f in
  freqs)
 hq= -sum(((f+beta)/big_a)*math.log((f+beta)/big_a)for f in freqs if f+
  beta>0)
 return h_val,hq,big_a
def hJ(freqs,t3):
 freqs=[f for f in freqs if f>0];n=sum(freqs)
 if not n or t3>=1:
  return 0.0
 return-sum((1-t3)*(f/n)*math.log((1-t3)*(f/n))for f in freqs)
def us(freqs,t3,split):
 base=hJ(freqs,t3)
 if t3>0 and split>0:
  return base+t3*math.log(split/t3)
 return base
def nT(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values());n=sum(freqs)
 if not n:
  return 0.0,0.0,0.0
 v1=sum(1 for f in freqs if f==1);t3=v1/(n+v1)if n+v1>0 else 0.0
 return(hJ(freqs,t3),us(freqs,t3,v1),t3)
def mt(qs):
 return-sum(q*math.log(q)for q in qs if q>0)
def km(ps,qs):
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
def kn_qs(freqs,q5=0.75,lam=None,lower=None):
 freqs=[f for f in freqs if f>0];n,v=sum(freqs),len(freqs)
 if not n or not v:
  return[],0.0
 if lam is None:
  lam=q5*v/n
 if lower is None:
  lower=[1/v]*v
 qs=[max(f-q5,0.0)/n+lam*u for f,u in zip(freqs,lower)]
 return qs,lam
def hr(freq):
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
 _,_,_,_,c1,c2,c3=hr(freq)
 def disc(f):
  return c1 if f==1 else c2 if f==2 else c3
 lam=sum(disc(f)for f in freqs)/n;qs=[max(f-disc(f),0.0)/n+lam/v for f in freqs]
 return qs,lam
def m0(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0,0.0
 qs,lam=kn_qs(freqs);qms,_=mkn_qs(freq)
 return mt(qs),mt(qms),lam
def i0(freq):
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
def mZ(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0
 return(mt(jm_qs(freqs)),i0(freq))
def ru(freq,pY=5,q5=0.75,lower=None,n_q=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"alpha":0.0,"r":0.0,"qs":[],"seen":[],"sum_seen":0.0}
 seen=[f>pY for f in freqs];ta=n if n_q is None else n_q
 qs=[(f-q5)/ta if s else 0.0 for f,s in zip(freqs,seen)]
 sum_seen=sum(q for q,s in zip(qs,seen)if s);t3=1.0-sum_seen
 if not any(not s for s in seen):
  alpha=0.0
  if sum_seen>0:
   qs=[q/sum_seen if s else 0.0 for q,s in zip(qs,seen)];sum_seen=sum(qs)
 else:
  if lower is None:
   u_val=1.0/(v if v_u is None else v_u)if(v if v_u is None else v_u)else 0.0
   lower=[u_val]*v
  ue=sum(u for u,s in zip(lower,seen)if not s)
  alpha=t3/ue if ue else 0.0
  qs=[q if s else alpha*u for q,s,u in zip(qs,seen,lower)]
 return{"h":mt(qs),"alpha":alpha,"r":t3,"qs":qs,"seen":seen,
  "sum_seen":sum_seen}
def iZ(freq):
 raw=ru(freq)
 return raw["h"],raw["alpha"],raw["r"]
def sb_raw(freq,pY=5,alpha=0.4,lower=None,n_s=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"z":0.0,"qs":[],"rs":[],"seen":[]}
 seen=[f>pY for f in freqs];ta=n if n_s is None else n_s
 if lower is None:
  vv=v if v_u is None else v_u;u_val=1.0/vv if vv else 0.0;lower=[u_val]*v
 rs=[f/ta if s and ta else alpha*u if not s else 0.0 for f,s,u
  in zip(freqs,seen,lower)]
 z=sum(rs);qs=[r/z if z else 0.0 for r in rs]
 return{"h":mt(qs),"z":z,"qs":qs,"rs":rs,"seen":seen}
def nC(freq):
 raw=sb_raw(freq)
 return raw["h"],raw["z"]
def gw(freq,kmax=10,sJ=False,use_z=True,li=
 None):
 freq={x:f for x,f in freq.items()if f>0};vk=vk_of(freq)
 rX=sorted(k for k,c in vk.items()if c>0);z_of_k={}
 for idx,k in enumerate(rX):
  q=rX[idx-1]if idx else 0;t=(rX[idx+1]if idx+1<len(rX)else 2*k-q)
  z_of_k[k]=ratio(2*vk[k],t-q)
 ks=[k for k in rX if kmax is None or k<=kmax]
 if not ks:
  return ks,z_of_k,0.0,0.0,0.0,[]
 ys=[math.log(z_of_k[k])if use_z and z_of_k[k]>0 else math.log(vk[k])if
  not use_z else 0.0 for k in ks]
 xs=[math.log(k)for k in ks]
 if li is not None:
  b=li;a=tI([y-b*x for x,y in zip(xs,ys)])
 elif len(ks)<2:
  b,a=0.0,ys[0]
 else:
  ws=[vk[k]if sJ else 1.0 for k in ks];sw=sum(ws)
  mx=sum(w*x for w,x in zip(ws,xs))/sw;my=sum(w*y for w,y in zip(ws,ys))/sw
  denom=sum(w*(x-mx)**2 for w,x in zip(ws,xs))
  b=(sum(w*(x-mx)*(y-my)for w,x,y in zip(ws,xs,ys))/denom if denom else
   0.0)
  a=my-b*mx
 residuals=[y-(a+b*x)for x,y in zip(xs,ys)];my=tI(ys)
 ss_tot=sum((y-my)**2 for y in ys);ss_res=sum(r*r for r in residuals)
 r2=1-ss_res/ss_tot if ss_tot>0 else 0.0
 return ks,z_of_k,a,b,r2,residuals
def pN(k,b):
 if k<1:
  return 0.0
 return(k+1)*(1+1/k)**b
def uc(freq,kmax=10,sJ=False,use_z=True,li=None,
 t3=None,q5="smoothed"):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 ks,z_of_k,a,b,r2,residuals=gw(freq,kmax=kmax,sJ=
  sJ,use_z=use_z,li=li)
 if not n or not v:
  return{"h":0.0,"p0":0.0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":z_of_k,
   "residuals":residuals,"qs":[],"fstars":[],"sum_fstar":0.0}
 vk=vk_of(freq);v1=vk.get(1,0);p0=ratio(v1,n)if t3 is None else t3
 def rj(k):
  if q5=="none":
   return float(k)
  if q5=="raw_turing"and vk.get(k+1,0)>0 and vk.get(k,0):
   return(k+1)*vk[k+1]/vk[k]
  return pN(k,b)
 fstars=[rj(f)for f in freqs];sum_fstar=sum(fstars)
 qs=[(1-p0)*fs/sum_fstar if sum_fstar else 0.0 for fs in fstars]
 return{"h":mt(qs),"p0":p0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":
  z_of_k,"residuals":residuals,"qs":qs,"fstars":fstars,"sum_fstar":
  sum_fstar}
def ld(freq):
 raw=uc(freq)
 return raw["h"],raw["p0"],raw["a"],raw["b"]
def eG(ids):
 left={x:set()for x in set(ids)};right={x:set()for x in set(ids)}
 for prev,cur in zip(ids,ids[1:]):
  left[cur].add(prev);right[prev].add(cur)
 return({x:len(s)for x,s in left.items()},{x:len(s)for x,s in right.items
  ()})
def iX(ut):
 items=sorted(ut.items())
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
def c4(lengths):
 out={};code,prev=0,0
 for ident,length in sorted(lengths.items(),key=lambda kv:(kv[1],kv[0])):
  code<<=(length-prev);out[ident]=format(code,"b").zfill(length);code+=1;prev=length
 return out
def jo(freq):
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
def fv(freq):
 freq={x:f for x,f in freq.items()if f>0};n,v=sum(freq.values()),len(freq)
 if not n or not v:
  return(0.0,0.0,0.0,0)
 lengths,_,_=iX(freq);h_bits=eK(freq)/math.log(2)
 length=sum(f*lengths[x]for x,f in freq.items())/n
 return(length,h_bits,length-h_bits,max(lengths.values()))
def gY(ids,alpha,ks=()):
 v=len(set(ids));counts={};total=0.0;prefix={};wanted=set(ks)
 for t,ident in enumerate(ids,start=1):
  before=counts.get(ident,0.0)+alpha;denom=(t-1)+alpha*v
  if denom>0 and before>0:
   total-=math.log2(before/denom)
  counts[ident]=counts.get(ident,0.0)+1
  if t in wanted:
   prefix[t]=total
 return total,prefix
def oi(x):
 return math.ceil(math.log2(x))if x>1 else 0
def m8(seq):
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
def tA(seq,nS=None):
 parse=m8(seq);v=(len(set(seq))if nS is None else nS)
 literal=oi(max(v,1))
 bits=sum(oi(max(b,1))+literal for b in parse["bounds"])
 if parse["incomplete"]is not None:
  bits+=oi(max(parse["dict_size"],1))
 return parse,float(bits)
def tB(seq):
 n=len(seq);freq=kF(seq)
 h_bits=(eK(freq)/math.log(2)if n else 0.0);parse,bits=tA(seq)
 c=len(parse["phrases"]);norm=(c*math.log2(n)/n if n>1 else 0.0)
 return(h_bits,c,bits,ratio(bits,n),norm)
def nI(x):
 return(1,x)if isinstance(x,str)else(0,x)
def la(seq):
 sent="__sentinel__";tW=set(seq)
 while sent in tW:
  sent+="_"
 return sent
def ju(ranks):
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
def dn(ranks):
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
def np(seq,alphabet):
 lst=list(alphabet);out=[]
 for x in seq:
  idx=lst.index(x);out.append(idx)
  if idx:
   lst.pop(idx);lst.insert(0,x)
 return out
def t8(seq):
 runs=[]
 for x in seq:
  if runs and runs[-1][0]==x:
   runs[-1]=(x,runs[-1][1]+1)
  else:
   runs.append((x,1))
 return runs
def c6(counts,total):
 if not total:
  return 0.0
 return-sum((c/total)*math.log2(c/total)for c in counts if c)
def qR(seq,hz="first",rR=None):
 seq=list(seq);n=len(seq);alphabet=sorted(set(seq),key=nI)
 if hz=="none":
  sent=None;ext=seq;rank={x:i for i,x in enumerate(alphabet)}
  order=dn([rank[x]for x in ext])
  last=[ext[i-1]for i in order]if n else[];primary_index=order.index(0)if n else 0
 else:
  sent=la(seq);ext=seq+[sent]
  if hz=="last":
   rank={x:i for i,x in enumerate(alphabet)};rank[sent]=len(alphabet)
  else:
   rank={sent:0};rank.update({x:i+1 for i,x in enumerate(alphabet)})
  order=ju([rank[x]for x in ext]);last=[ext[i-1]for i in order]
  primary_index=order.index(0)
 m=len(ext);runs=t8(last)
 if rR is not None:
  ja=list(rR)
 elif sent is not None:
  ja=[sent]+alphabet
 else:
  ja=alphabet
 mtf=np(last,ja)
 h_mtf_bits=c6(Counter(mtf).values(),m);b_mtf=m*h_mtf_bits
 h_l_bits=c6(Counter(last).values(),m);starts={}
 for pos,x in enumerate(sorted(last,key=lambda y:rank[y])):
  starts.setdefault(x,pos)
 seen=Counter();lf=[]
 for x in last:
  lf.append(starts[x]+seen[x]);seen[x]+=1
 op=[];idx=primary_index
 for _ in range(m):
  op.append(last[idx]);idx=lf[idx]
 t1=op[::-1]
 return{"n":n,"m":m,"sentinel":sent,"primary_index":primary_index,"last":
  last,"runs":runs,"run_count":len(runs),"mtf":mtf,"zero_share":ratio(mtf
  .count(0),m),"h_mtf_bits":h_mtf_bits,"b_mtf":b_mtf,"per_token":ratio(
  b_mtf,n),"h_l_bits":h_l_bits,"b_bwt0":m*h_l_bits,"lf":lf,"inverse_ok":
  t1==ext,}
def r8(seq,po=2,method="C",nP=True,rP=None):
 seq=list(seq);n=len(seq);uo=len(set(seq))
 up=(uo if rP is None else rP)
 contexts={o:{}for o in range(po+1)};bits=[];probs=[];coded=[]
 escape_counts=Counter()
 for t,x in enumerate(seq):
  prob=1.0;kY=None
  for order in range(po,-1,-1):
   if order>t:
    escape_counts[order]+=1
    continue
   ctx=tuple(seq[t-order:t])if order else();s6=contexts[order].get(ctx)
   if not s6:
    escape_counts[order]+=1
    continue
   total=sum(s6.values());distinct=len(s6);c=s6.get(x,0)
   if c>0:
    if method=="A":
     factor=c/(total+1)
    elif method=="B":
     factor=(c-0.5)/total
    elif method=="D":
     factor=(2*c-1)/(2*total)
    else:
     factor=c/(total+distinct)
    prob*=factor;kY=order
    break
   if method=="A":
    factor=1/(total+1)
   elif method in("B","D"):
    factor=distinct/(2*total)
   else:
    factor=distinct/(total+distinct)
   prob*=factor;escape_counts[order]+=1
  if kY is None:
   kY= -1;prob*=(1/up if up>0 else 1.0)
  probs.append(prob);bits.append(-math.log2(prob)if prob>0 else 0.0)
  coded.append(kY)
  if nP or kY<0:
   top=po
  else:
   top=kY
  for order in range(min(top,t)+1):
   ctx=tuple(seq[t-order:t])if order else()
   s6=contexts[order].setdefault(ctx,Counter());s6[x]+=1
 return{"bits":bits,"probs":probs,"coded":coded,"escape_counts":
  escape_counts,"contexts":contexts,"total_bits":sum(bits)}
def o9(a,b):
 m=max(a,b)
 return m+math.log(math.exp(a-m)+math.exp(b-m))
def q1(seq,pn=2,alpha=0.5,prior=0.5,l0=None):
 seq=list(seq);n=len(seq);uo=len(set(seq))
 un=(uo if l0 is None else l0);nodes={};bits=[];probs=[]
 kt_bits=[[],[],[]]
 def tM(ctx):
  node=nodes.get(ctx)
  if node is None:
   node={"counts":Counter(),"total":0,"log_pe":0.0,"log_pw":0.0,
    "sum_child":0.0}
   nodes[ctx]=node
  return node
 for t,x in enumerate(seq):
  path=[tuple(seq[t-d:t])if d else()for d in range(min(pn,t)+1)]
  for ctx in path:
   tM(ctx)
  for d in range(3):
   ctx=(tuple(seq[t-d:t])if d and t>=d else());node=nodes.get(ctx)
   c=node["counts"].get(x,0)if node else 0;total=node["total"]if node else 0
   q=((c+alpha)/(total+alpha*un)if un>0 else 1.0)
   kt_bits[d].append(-math.log2(q)if q>0 else 0.0)
  k5=nodes[()]["log_pw"]
  for ctx in path:
   node=nodes[ctx]
   if un>0:
    node["log_pe"]+=math.log((node["counts"].get(x,0)+alpha)/(node[
     "total"]+alpha*un))
  om=None;ol=None
  for depth in range(len(path)-1,-1,-1):
   node=nodes[path[depth]];old_pw=node["log_pw"]
   if depth==pn:
    new_pw=node["log_pe"]
   else:
    if om is not None:
     node["sum_child"]+=(ol-om)
    new_pw=o9(math.log(prior)+node["log_pe"],math.log(1-prior)+
     node["sum_child"])
   node["log_pw"]=new_pw;om,ol=old_pw,new_pw
  delta=nodes[()]["log_pw"]-k5;probs.append(math.exp(delta))
  bits.append(-delta/math.log(2))
  for ctx in path:
   node=nodes[ctx];node["counts"][x]+=1;node["total"]+=1
 return{"bits":bits,"probs":probs,"total_bits":sum(bits),"nodes":nodes,
  "kt_bits":kt_bits}
def rU(node,depth,pn=2,prior=0.5):
 if depth==pn:
  return 1.0
 return math.exp(math.log(prior)+node["log_pe"]-node["log_pw"])
def k2(seq,tie="min_repr",mj="overlap",pY=2,cap=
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
  if mj=="nonoverlap":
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
  if best<pY:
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
def g6(sym,rules):
 if sym[0]=="T":
  return[sym[1]]
 a,b=rules[sym[1]]
 return g6(a,rules)+g6(b,rules)
def gs(seq,**kw):
 seq=list(seq);n=len(seq);v=len(set(seq));core=k2(seq,**kw)
 r_count=len(core["rules"]);m=len(core["final"]);g=m+2*r_count;alphabet=v+r_count
 b_fixed=float(g*oi(alphabet))if alphabet>1 else 0.0
 return{"core":core,"n":n,"v":v,"r_count":r_count,"m":m,"g":g,"alphabet":
  alphabet,"b_fixed":b_fixed,"per_token":ratio(b_fixed,n),"g_over_n":
  ratio(g,n)}
def q7(seq,alpha0=0.5,pY=4,beta=0.5,guard=True,reset=True):
 seq=list(seq);v=len(set(seq))
 def pt(b,total):
  return{"b":b,"e":{},"C":total,"next":{},"default":0,"tc":{},"visits":0}
 states=[pt(alpha0,v*alpha0)];current=0;clones=0;bits=[];probs=[];coded_at=[]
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
  do=states[dest]["visits"]-(1 if dest==current else 0);cloned=False
  if st["tc"][x]>=pY and(not guard or do>st["tc"][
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
def pD(vals,q):
 if not vals:
  return 0.0
 s=sorted(vals)
 if len(s)==1:
  return float(s[0])
 pos=q*(len(s)-1);lo=math.floor(pos);hi=math.ceil(pos)
 if lo==hi:
  return float(s[int(pos)])
 return s[lo]+(s[hi]-s[lo])*(pos-lo)
def h7(syms):
 try:
  return sorted(syms)
 except TypeError:
  return sorted(syms,key=repr)
def qt(freq,m,alloc="primary"):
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
def pF(seq,m=None,alloc="primary",gc="asc",to=
 False,lower=1<<23,flush=4):
 seq=list(seq);freq=kF(seq);n,v=len(seq),len(freq)
 if m is None:
  m=4096 if v<=4096 else 1
  while m<2*v:
   m<<=1
 elif m<v:
  m=1
  while m<2*v:
   m<<=1
 mbits=int(math.log2(m))if m>0 else 0
 if gc=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=h7(freq)
 q=qt(freq,m,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/m)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/m)*math.log2(q[x]/m)for x in alphabet)if v else 0.0)
 pv=(list(range(n))if to else list(range(n-1,-1,-1)));state=lower
 emitted=[];rows=[]
 for pos in pv:
  x=seq[pos];before=state;qq,cc=q[x],cum[x];x_max=((lower>>mbits)<<8)*qq;cnt=0
  while state>=x_max:
   emitted.append(state&255);state>>=8;cnt+=1
  state=((state//qq)<<mbits)+(state%qq)+cc
  rows.append((pos+1,x,qq,cc,before,cnt,state))
 x_final=state;te=len(emitted)
 if not n:
  total_bits=0.0
 elif flush is None:
  total_bits=8*te+math.log2(x_final)
 else:
  total_bits=float(8*(te+flush))
 stack=list(emitted);dstate=x_final;decoded=[];sv=[None]*m if v else[]
 for x in alphabet:
  for slot in range(cum[x],cum[x]+q[x]):
   sv[slot]=x
 ok=True
 for _ in range(n):
  slot=dstate&(m-1);x=sv[slot]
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
 rf=list(reversed(seq))if to else list(seq)
 decode_ok=bool(ok and decoded==rf)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"m":m,"mbits":
  mbits,"lower":lower,"ideal":ideal,"cross":cross,"h_q":h_q,"x_final":
  x_final,"emitted":emitted,"e":te,"total_bits":total_bits,"rows":
  rows,"decode_ok":decode_ok,"decode_final":dstate,"consumed":te-len
  (stack),"decoded":decoded}
def h8(slot,table_l,r_bits,spread):
 if spread=="bitrev":
  rank=0;x=slot
  for _ in range(r_bits):
   rank=(rank<<1)|(x&1);x>>=1
  return rank
 return(slot*spread)%table_l
def pW(seq,table_l=None,alloc="primary",gc="asc",
 to=False,end_state=None,jr=None,spread=2654435761):
 seq=list(seq);freq=kF(seq);n,v=len(seq),len(freq)
 if table_l is None:
  table_l=4096 if v<=4096 else 1
  while table_l<2*v:
   table_l<<=1
 elif table_l<v:
  table_l=1
  while table_l<2*v:
   table_l<<=1
 r_bits=int(math.log2(table_l))if table_l>0 else 0
 if gc=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=h7(freq)
 q=qt(freq,table_l,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/table_l)*math.log2(q[x]/table_l)for x in alphabet)if v
  else 0.0)
 ends=[cum[x]+q[x]for x in alphabet];slot_symbol=[];slot_rank=[]
 for slot in range(table_l):
  rank=h8(slot,table_l,r_bits,spread);slot_rank.append(rank)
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
 pv=(list(range(n))if to else list(range(n-1,-1,-1)));cur=end_state
 emitted=[];rows=[];nb_by_pos=[0]*n
 for pos in pv:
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
 initial=cur;te=sum(nb_by_pos)
 if jr is None:
  jr=r_bits
 total_bits=float(jr+te)if n else 0.0;stack=list(emitted)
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
 rf=list(reversed(seq))if to else list(seq)
 decode_ok=bool(ok and decoded==rf and dstate==end_state and not
  stack)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"l":table_l,"r":
  r_bits,"ideal":ideal,"cross":cross,"h_q":h_q,"slot_symbol":slot_symbol,
  "slot_rank":slot_rank,"slots_of":slots_of,"slot_j":slot_j,"slot_t":
  slot_t,"slot_nb":slot_nb,"initial":initial,"end_state":end_state,
  "emitted":emitted,"e":te,"total_bits":total_bits,"rows":rows,
  "nb_by_pos":nb_by_pos,"decode_ok":decode_ok,"decode_final":dstate,
  "consumed":te if decode_ok else 0,"decoded":decoded,"visits":
  visits,"spread":spread}
def hg(m):
 b=0 if m==1 else(m-1).bit_length()
 return b,(1<<b)-m
def hf(n,m):
 q,rem=divmod(n,m)
 if m==1:
  return q+1
 b,cutoff=hg(m)
 return q+1+(b-1 if rem<cutoff else b)
def ft(n,m,unary="zeros_one"):
 q,rem=divmod(n,m)
 if unary=="ones_zero":
  prefix="1"*q+"0"
 else:
  prefix="0"*q+"1"
 if m==1:
  return prefix
 b,cutoff=hg(m)
 if rem<cutoff:
  return prefix+(format(rem,f"0{b-1}b")if b>1 else"")
 return prefix+format(rem+cutoff,f"0{b}b")
def hw(ids,freq,mode="freq_desc"):
 if mode=="id_asc":
  return h7(freq)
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
def kH(ids,pE="freq_desc",tn=None,unary="zeros_one"):
 ids=list(ids);freq=kF(ids);order=hw(ids,freq,pE)
 ranks={x:i for i,x in enumerate(order)};occ_ranks=[ranks[x]for x in ids]
 if tn is not None:
  m_star=tn
 elif ids:
  m_star=min(range(1,65),key=lambda m:(sum(hf(r,m)for r in
   occ_ranks),m))
 else:
  m_star=1
 lengths=[hf(r,m_star)for r in occ_ranks]
 codewords={x:ft(ranks[x],m_star,unary)for x in order}
 bits="".join(codewords[x]for x in ids);decoded=[];pos=0
 b,cutoff=hg(m_star);ok=True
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
def fp(v):
 return 2*(v.bit_length()-1)+1
def fo(v):
 fl=v.bit_length()-1
 return fp(fl+1)+fl
def fq(v):
 total=1;k=v
 while k>1:
  bits=k.bit_length();total+=bits;k=bits-1
 return total
def ha(v):
 a,b=1,2;k=2
 while b<=v:
  a,b=b,a+b;k+=1
 return k
def gl(v):
 fl=v.bit_length()-1
 return"0"*fl+format(v,"b")
def gh(v):
 fl=v.bit_length()-1;suffix=(format(v-(1<<fl),f"0{fl}b")if fl else"")
 return gl(fl+1)+suffix
def gp(v):
 groups=[];k=v
 while k>1:
  groups.append(format(k,"b"));k=len(groups[-1])-1
 return"".join(reversed(groups))+"0"
def dr(v):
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
def gz(v):
 return"0"*(v-1)+"1"
jy=(("delta",gh,fo),("gamma",
 gl,fp),("omega",gp,fq)
 ,("fibonacci",dr,ha),("unary",gz,
 lambda v:v))
def gK(bits,pos):
 z=0
 while pos<len(bits)and bits[pos]=="0":
  z+=1;pos+=1
 if pos+z+1>len(bits):
  return None,pos
 return int(bits[pos:pos+z+1],2),pos+z+1
def gJ(bits,pos):
 head,pos=gK(bits,pos)
 if head is None:
  return None,pos
 fl=head-1
 if pos+fl>len(bits):
  return None,pos
 suffix=int(bits[pos:pos+fl],2)if fl else 0
 return(1<<fl)+suffix,pos+fl
def gL(bits,pos):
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
fD={"delta":gJ,"gamma":gK,"omega":
 gL}
def mq(ids,pE="freq_desc",offset=0):
 ids=list(ids);freq=kF(ids);order=hw(ids,freq,pE)
 ranks={x:i+1 for i,x in enumerate(order)};coded={x:ranks[x]+offset for x in order}
 totals,codewords,lengths={},{},{}
 for label,cw_fn,len_fn in jy:
  codewords[label]={x:cw_fn(coded[x])for x in order}
  lengths[label]={x:len_fn(coded[x])for x in order}
  totals[label]=sum(lengths[label][x]for x in ids)
 occ_lengths=[lengths["delta"][x]for x in ids];decode={}
 for label in("delta","gamma","omega"):
  bits="".join(codewords[label][x]for x in ids);inv={coded[x]:x for x in order}
  decoded,pos,ok=[],0,True
  for _ in ids:
   value,pos=fD[label](bits,pos)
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
def nx(freq,limit=10,o0=False,sz=False,
 gm=False):
 freq={x:f for x,f in freq.items()if f>0};v=len(freq)
 if not v:
  return{},True,limit
 feasible=v<=(1<<limit);used=limit if feasible else oi(v)
 if v==1:
  return{next(iter(freq)):1},feasible,used
 asc=h7(freq);rank={x:i for i,x in enumerate(asc)}
 def uf(x):
  return-rank[x]if sz else rank[x]
 ug=[(freq[x],0,uf(x),x)for x in asc]
 ug.sort(key=lambda t:(t[0],t[1],t[2]))
 if gm:
  queue=sorted(ug,key=lambda t:(-t[0],repr(t[3])))
 else:
  queue=list(ug)
 for _level in range(used,1,-1):
  r3=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];r3.append((a[0]+b[0],1,len(r3),(a,b)))
  merged=ug+r3
  merged.sort(key=lambda t:(t[0],-t[1]if o0 else t[1],t[2]));queue=merged
 lengths={x:0 for x in freq}
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*v-2]:
  count(item)
 return lengths,feasible,used
def tT(ids,limit=10,**kw):
 ids=list(ids);freq=kF(ids)
 lengths,feasible,used=nx(freq,limit,**kw);codewords={}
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
qh="\uffffNYT"
def qr(counts,distinct,nr,kM,hl):
 rank={x:i for i,x in enumerate(distinct)};heap=[]
 for x in distinct:
  if x in counts or hl is not None:
   weight=counts.get(x,0)+(hl or 0.0)
   heap.append((weight,0,x,rank[x],("leaf",x)))
 if kM:
  heap.append((nr,0,qh,len(distinct),("leaf",qh)))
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
def lE(seq,bitstring,distinct,width,mX,nr,
 nB,hl):
 counts={};pos=0;decoded=[];v=len(distinct)
 for _ in range(len(seq)):
  tt=(nB or hl is not None or len(counts)<v)
  root,_paths,sT=qr(counts,distinct,nr,tt,
   hl)
  if root is None:
   return False,pos,len(bitstring)-pos
  node=root
  while node[0]!="leaf":
   if pos>=len(bitstring):
    return False,pos,0
   bit=bitstring[pos];pos+=1;node=node[1]if bit=="0"else node[2]
  if node[1]==qh:
   if width:
    chunk=bitstring[pos:pos+width]
    if len(chunk)<width:
     return False,pos,0
    pos+=width;idx=int(chunk,2)
   else:
    idx=0
   if idx>=len(mX):
    return False,pos,len(bitstring)-pos
   symbol=mX[idx]
  else:
   symbol=node[1]
  decoded.append(symbol);counts[symbol]=counts.get(symbol,0)+1
 ok=decoded==list(seq)and pos==len(bitstring)
 return ok,pos,len(bitstring)-pos
def sV(seq,nr=1.0,nB=False,kN="id_asc",
 lt=False,hI=False,hl=None):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct)
 if lt:
  width=oi(v+1)
 else:
  width=oi(v)
 if kN=="first":
  mX=[]
  for x in seq:
   if x not in mX:
    mX.append(x)
 else:
  mX=list(distinct)
 rq={x:i for i,x in enumerate(mX)};counts={};rows=[];od=[]
 attributed={};first_pos={};first_bits={};split=[0,0,0];new_count=0;repeat_count=0
 cum=0
 for pos,x in enumerate(seq,1):
  k6=x in counts;iI=counts.get(x,0)
  if hI:
   counts[x]=iI+1
  tt=(nB or hl is not None or len(counts)<v)
  _root,paths,sT=qr(counts,distinct,nr,tt,
   hl)
  if k6:
   repeat_count+=1
  else:
   new_count+=1;first_pos[x]=pos
  if hl is not None or k6 or hI:
   code=paths[x]
   if k6:
    split[2]+=len(code)
   else:
    split[0]+=len(code)
  else:
   rW=paths[qh];fixed=format(rq[x],"b").zfill(width)if width else""
   code=rW+fixed;split[0]+=len(rW);split[1]+=width
  if not k6:
   first_bits[x]=len(code)
  cum+=len(code);od.append(code);attributed[x]=attributed.get(x,0)+len(code)
  rows.append((pos,x,k6,iI,code,len(code),cum))
  if not hI:
   counts[x]=iI+1
 bitstring="".join(od)
 hk=(nB or hl is not None or len(counts)<v)
 _root,final_paths,final_depths=qr(counts,distinct,nr,
  hk,hl)
 if hI:
  decode_ok=False;consumed=0;trailing=len(bitstring)
 elif seq:
  decode_ok,consumed,trailing=lE(seq,bitstring,distinct,width,
   mX,nr,nB,hl)
 else:
  decode_ok,consumed,trailing=True,0,0
 return{"total":cum,"rows":rows,"bitstring":bitstring,"occ_lengths":[r[5]
  for r in rows],"attributed":attributed,"first_pos":first_pos,
  "first_bits":first_bits,"split":tuple(split),"new_count":new_count,
  "repeat_count":repeat_count,"final_paths":final_paths,"final_depths":
  final_depths,"decode_ok":decode_ok,"consumed":consumed,"trailing":
  trailing,"width":width,"distinct":distinct}
def gZ(seq):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct);width=oi(v)
 rank={x:i for i,x in enumerate(distinct)};counts={};total=0;pop=heapq.heappop
 push=heapq.heappush;tr=heapq.heapify
 for x in seq:
  nyt=x not in counts;leaves=[(c,0,s,rank[s],s==x)for s,c in counts.items()]
  if len(counts)<v:
   leaves.append((1.0,0,qh,v,nyt))
  tr(leaves);seqn=v+1;depth=0
  while len(leaves)>1:
   w1,h1,m1,_a,c1=pop(leaves);w2,h2,m2,_b,c2=pop(leaves);qV=c1 or c2
   if qV:
    depth+=1
   push(leaves,(w1+w2,1+(h1 if h1>h2 else h2),m1 if m1<m2 else m2,seqn,
    qV))
   seqn+=1
  total+=depth+(width if nyt else 0);counts[x]=counts.get(x,0)+1
 return total
def lQ(seq,i,window,max_len,overlap,lm):
 n=len(seq);qP,best_d=0,0;tG=min(max_len,n-i)
 for d in range(1,min(window,i)+1):
  ell=0;limit=tG if overlap else min(tG,d)
  while ell<limit and seq[i+ell]==seq[i-d+ell]:
   ell+=1
  if ell>qP or(lm and ell==qP and ell>0):
   qP,best_d=ell,d
   if qP==tG and not lm:
    break
 return qP,best_d
def pj(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,lm=False,i1=True,nm=True,ho=
 "sorted",width_v=None):
 seq=list(seq);n=len(seq);v=len(set(seq))if width_v is None else width_v
 width=oi(v)if v>1 else 0;m6=(1 if i1 else 0)+width
 ow=oi(window)if window>1 else 0
 rw=oi(max_len-min_match+1)if max_len>=min_match else 0;tokens=[]
 allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter();cum=0;i=0
 while i<n:
  ell,d=lQ(seq,i,window,max_len,overlap,lm)
  iP=ell<min_match
  if lazy and not iP and i+1<n:
   ra,sS=lQ(seq,i+1,window,max_len,overlap,lm
    )
   if ra>=ell+1:
    iP=True
  if iP:
   charge=m6;cum+=charge
   tokens.append((i+1,"literal",seq[i],1,charge,cum,(seq[i],)));allocated[i]+=charge
   lit_counts[seq[i]]+=1;i+=1
  else:
   charge=((1 if nm else 0)+ow+rw);cum+=charge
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
def hZ(seq,order):
 freq=kF(seq)
 if order=="freq_desc":
  return[x for x,_f in sorted(freq.items(),key=lambda kv:(-kv[1],repr(kv[
   0])))]
 if order=="first":
  seen=[]
  for x in seq:
   if x not in seen:
    seen.append(x)
  return seen
 return h7(freq)
def nf(codes,initial,offset=0,cap=None,qT=None,nn=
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
  out.extend(cur);skip=(nn is not None and len(prev)>=nn)
  if not skip:
   if cap is not None and qT=="freeze"and next_code>=cap:
    pass
   else:
    dictionary[next_code]=prev+(cur[0],);next_code+=1
    if cap is not None and qT=="reset"and next_code>=cap and cap>len(
     initial):
     dictionary={offset+i:(x,)for i,x in enumerate(initial)}
     next_code=offset+len(initial)
  prev=cur
 return{"ok":ok,"out":out,"kwkwk":kwkwk,"final_size":len(dictionary),
  "next_code":next_code}
def rL(seq,order="sorted",offset=0,cap=None,qT=None,
 nn=None,nU="primary",width_v=None):
 seq=list(seq);n=len(seq);initial=hZ(seq,order);v=len(initial)
 dictionary={(x,):offset+i for i,x in enumerate(initial)};next_code=offset+v;raw=[]
 additions=[]
 if n:
  w=(seq[0],);start=1
  for i in range(1,n):
   c=seq[i]
   if nn is not None and len(w)>=nn:
    raw.append((start,dictionary[w],w,next_code));w=(c,);start=i+1
   elif w+(c,)in dictionary:
    w=w+(c,)
   else:
    raw.append((start,dictionary[w],w,next_code))
    if cap is not None and qT=="freeze"and next_code>=cap:
     pass
    else:
     phrase=w+(c,);dictionary[phrase]=next_code
     additions.append((next_code,phrase,len(phrase),len(raw)));next_code+=1
     if cap is not None and qT=="reset"and next_code>=cap and cap>v:
      dictionary={(x,):offset+j for j,x in enumerate(initial)};next_code=offset+v
    w=(c,);start=i+1
  raw.append((start,dictionary[w],w,next_code))
 final_size=len(dictionary);widths=[]
 for _start,code,sU,tL in raw:
  if nU=="fixed_final":
   width=oi(max(2,final_size))
  elif nU=="fixed_initial":
   vv=v if width_v is None else width_v;width=max(1,oi(vv))
  elif nU=="code_value":
   width=max(1,code.bit_length())
  elif v<=1:
   width=1
  elif offset:
   width=max(1,oi(tL+1))
  else:
   width=max(1,oi(tL))
  widths.append(width)
 emissions=[];allocated=[0.0]*n;contain_counts=Counter();multi_counts=Counter();cum=0
 for idx,((start,code,phrase,tL),width)in enumerate(zip(raw,widths),
  1):
  cum+=width;emissions.append((idx,start,code,phrase,len(phrase),width,cum,tL))
  for j,x in enumerate(phrase):
   allocated[start-1+j]+=width/len(phrase)
   if len(phrase)>1:
    multi_counts[x]+=1
  for x in set(phrase):
   contain_counts[x]+=1
 dec=nf([e[2]for e in emissions],initial,offset=offset,cap=cap,
  qT=qT,nn=nn)
 return{"total":cum,"emissions":emissions,"additions":additions,
  "allocated":allocated,"contain_counts":contain_counts,"multi_counts":
  multi_counts,"final_size":final_size,"final_next_code":next_code,
  "decode_ok":dec["ok"]and dec["out"]==seq,"covered":len(dec["out"]),
  "trailing":0,"kwkwk":dec["kwkwk"],"decoder_final_size":dec["final_size"
  ]}
def cT(freq,alphabet,limit=15):
 used=[x for x in alphabet if freq.get(x,0)>0];lengths={x:0 for x in alphabet}
 m=len(used)
 if not m:
  return lengths
 if m==1:
  lengths[used[0]]=1
  return lengths
 feasible=m<=(1<<limit);nQ=limit if feasible else oi(m)
 order={x:i for i,x in enumerate(alphabet)}
 ug=sorted([(freq[x],0,order[x],x)for x in used],key=lambda t:(t[0],
  t[1],t[2]))
 queue=list(ug)
 for _level in range(nQ,1,-1):
  r3=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];r3.append((a[0]+b[0],1,len(r3),(a,b)))
  queue=sorted(ug+r3,key=lambda t:(t[0],t[1],t[2]))
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*m-2]:
  count(item)
 return lengths
def lH(lengths,alphabet):
 codes={};code,prev=0,0
 for x in sorted((x for x in alphabet if lengths.get(x,0)>0),key=lambda x
  :(lengths[x],alphabet.index(x))):
  ln=lengths[x];code<<=(ln-prev);codes[x]=format(code,"b").zfill(ln);code+=1;prev=ln
 return codes
def iM(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,lm=False,header_mode="primary",kp=4,rN=15,
 ri=False,mK=False,qU=False,i3=False,
 dU=None):
 seq=list(seq);n=len(seq);distinct=h7(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if i3:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lQ(seq,i,window,max_len,overlap,lm)
  iP=ell<min_match
  if lazy and not iP and i+1<n:
   ra,_dn=lQ(seq,i+1,window,max_len,overlap,lm)
   if ra>=ell+1:
    iP=True
  if iP:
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
 if qU:
  alphabet=(distinct+len_syms+[("dist",d)for d in dist_alphabet]+[("eob",
   )])
  freq=Counter(ll_freq)
  for d,c in dist_freq.items():
   freq[("dist",d)]+=c
  lengths=cT(freq,alphabet,rN)
  ll_lengths={x:lengths[x]for x in ll_alphabet}
  dist_lengths={d:lengths[("dist",d)]for d in dist_alphabet}
  codes=lH(lengths,alphabet)
  rC={x:codes[x]for x in ll_alphabet if x in codes}
  mp={d:codes[("dist",d)]for d in dist_alphabet if("dist",d)in
   codes}
 else:
  if ri:
   w_ll=oi(v+16)if v+16>1 else 1;ll_lengths={x:w_ll for x in ll_alphabet}
  else:
   ll_lengths=cT(ll_freq,ll_alphabet,rN)
  if mK:
   dist_lengths={d:6 for d in dist_alphabet}
  else:
   dist_lengths=cT(dist_freq,dist_alphabet,rN)
  rC=lH(ll_lengths,ll_alphabet)
  mp=lH(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 elif header_mode=="three_only":
  header=3
 elif qU:
  header=3+kp*len(alphabet)
 else:
  m7=(len(ll_alphabet)if dU is None else
   dU)
  header=(3+kp*m7+kp*window)
 tokens=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;l3=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   ll_len=ll_lengths[arg];d_len=0;charge=ll_len;shown=arg
   l3.append(rC[arg]);lit_counts[arg]+=1;covering_counts[arg]+=1
  else:
   ll_len=ll_lengths[("len",ell)];d_len=dist_lengths[arg];charge=ll_len+d_len
   shown=(ell,arg);l3.append(rC[("len",ell)])
   l3.append(mp[arg])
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
 l3.append(rC[("eob",)]);bits="".join(l3)
 rev_ll={c:x for x,c in rC.items()}
 sj={c:x for x,c in mp.items()}
 max_ll=max((len(c)for c in rev_ll),default=0)
 max_d=max((len(c)for c in sj),default=0);decoded=[];pos=0;ok=True;trailing=0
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
    if bits[pos:end]in sj:
     hit_d=bits[pos:end]
     break
   if hit_d is None:
    ok=False
    break
   pos+=len(hit_d);d=sj[hit_d]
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
def eT(seq,pos,hc,mode):
 if mode=="single":
  return 0
 if hc:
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
  if hc:
   return 0
  return 1 if base in(1,2)else 2
 if mode=="eight":
  return 2*base+(pos%2)
 raise ValueError(mode)
def dd(mode):
 return{"primary":4,"single":1,"two":3,"eight":8}[mode]
def ke(seq,window=128,max_len=24,min_match=2,overlap=True,lazy=
 False,lm=False,iH="primary",pJ=4,kp=4
 ,header_mode="primary",rN=15,i3=False):
 seq=list(seq);n=len(seq);distinct=h7(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if i3:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lQ(seq,i,window,max_len,overlap,lm)
  iP=ell<min_match
  if lazy and not iP and i+1<n:
   ra,_dn=lQ(seq,i+1,window,max_len,overlap,lm)
   if ra>=ell+1:
    iP=True
  if iP:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 iG=[];tS=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   tS.append((start,arg))
  else:
   pQ=tS[0][0]if tS else start
   iG.append((pQ,list(tS),ell,arg));tS=[]
 if tS:
  iG.append((tS[0][0],list(tS),0,0))
 n_ctx=dd(iH);lit_freq=[Counter()for _ in range(n_ctx)]
 lit_contexts={};hc=True
 for _start,lits,_ell,_d in iG:
  for pos1,sym in lits:
   ctx=eT(seq,pos1-1,hc,iH);hc=False
   lit_contexts[pos1]=ctx;lit_freq[ctx][sym]+=1
 lit_lengths=[cT(lit_freq[c],distinct,64 if rN is
  None else rN)for c in range(n_ctx)]
 o4=[lH(lit_lengths[c],distinct)for c in range(n_ctx)]
 oo=sorted({(len(lits),ell)for _s,lits,ell,_d in iG})
 cmd_alphabet=oo+[("eob",)];cmd_freq=Counter()
 for _s,lits,ell,_d in iG:
  cmd_freq[(len(lits),ell)]+=1
 cmd_freq[("eob",)]+=1
 cmd_lengths=cT(cmd_freq,cmd_alphabet,64 if rN is
  None else rN)
 on=lH(cmd_lengths,cmd_alphabet)
 dist_alphabet=([("short",k)for k in range(pJ)]+[("dist",d)for d
  in range(1,window+1)])
 dist_freq=Counter();ring=[];ring_hits=[0]*pJ;explicit=0;iE=[]
 for _s,_lits,ell,d in iG:
  if not ell:
   iE.append(None)
   continue
  if pJ and d in ring:
   slot=ring.index(d);sym=("short",slot);ring_hits[slot]+=1
  else:
   sym=("dist",d);explicit+=1
  dist_freq[sym]+=1;iE.append(sym)
  if pJ:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:pJ]
 dist_lengths=cT(dist_freq,dist_alphabet,64 if rN
  is None else rN)
 mp=lH(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 else:
  header=(6+2+kp*(n_ctx*v+len(cmd_alphabet)+len(dist_alphabet))+
   10*(len(cmd_alphabet)-1))
 commands=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;l3=[]
 for idx,(start,lits,ell,d)in enumerate(iG,1):
  pair=(len(lits),ell);s4=cmd_lengths[pair];l3.append(on[pair])
  rA=[];contexts=[]
  for pos1,sym in lits:
   ctx=lit_contexts[pos1];contexts.append(ctx);ln=lit_lengths[ctx][sym]
   rA.append(ln);l3.append(o4[ctx][sym]);allocated[pos1-1]+=ln
   lit_counts[sym]+=1
  q6=0
  if ell:
   sym_d=iE[idx-1];q6=dist_lengths[sym_d]
   l3.append(mp[sym_d]);mh=start+len(lits)
   for j in range(ell):
    allocated[mh-1+j]+=(s4+q6)/ell
    covered_counts[seq[mh-1+j]]+=1
  charge=s4+sum(rA)+q6;payload+=charge
  commands.append((idx,start,len(lits),ell,d,tuple(contexts),s4,
   q6,tuple(rA),sum(rA),charge,payload))
  iJ=[sym for _p,sym in lits]
  if ell:
   cs=start+len(lits);iJ+=seq[cs-1:cs-1+ell]
  for x in set(iJ):
   covering_counts[x]+=1
 eob_len=cmd_lengths[("eob",)];payload+=eob_len
 l3.append(on[("eob",)]);bits="".join(l3)
 t4={c:x for x,c in on.items()}
 t5=[{c:x for x,c in codes.items()}for codes in o4]
 sj={c:x for x,c in mp.items()}
 tF=max((len(c)for c in t4),default=0)
 tH=[max((len(c)for c in rev),default=0)for rev in t5]
 rO=max((len(c)for c in sj),default=0)
 def se(rev,pos,maxlen):
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];pos=0;ok=True;trailing=0;q4=[];dN=True
 while True:
  sym,pos2=se(t4,pos,tF)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   trailing=len(bits)-pos
   break
  ins,ell=sym
  for _ in range(ins):
   if iH=="single":
    ctx=0
   elif dN:
    base=0;ctx=(2*base+(len(decoded)%2)if iH=="eight"else base)
   else:
    prev=decoded[-1]
    if isinstance(prev,str)and prev.startswith("_"):
     base=1
    elif isinstance(prev,str)and prev[:1].isupper():
     base=2
    else:
     base=3
    if iH=="primary":
     ctx=base
    elif iH=="two":
     ctx=1 if base in(1,2)else 2
    else:
     ctx=2*base+(len(decoded)%2)
   dN=False;lit,pos2=se(t5[ctx],pos,tH[ctx])
   if lit is None:
    ok=False
    break
   pos=pos2;decoded.append(lit)
  if not ok:
   break
  if ell:
   dsym,pos2=se(sj,pos,rO)
   if dsym is None:
    ok=False
    break
   pos=pos2
   if dsym[0]=="short":
    if dsym[1]>=len(q4):
     ok=False
     break
    d=q4[dsym[1]]
   else:
    d=dsym[1]
   if d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
   if pJ:
    q4=[d]+[x for x in q4 if x!=d];q4=q4[:pJ]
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
def lJ(ut,alphabet,table_l):
 v=len(alphabet)
 if not v:
  return{}
 q={x:1 for x in alphabet};rest=table_l-v
 uj=sum(ut.get(x,0)for x in alphabet)
 if rest<=0 or uj<=0:
  return q
 raw={x:rest*ut.get(x,0)/uj for x in alphabet}
 base={x:math.floor(raw[x])for x in alphabet}
 for x in alphabet:
  q[x]+=base[x]
 rem=rest-sum(base.values())
 order=sorted(alphabet,key=lambda x:(-(raw[x]-base[x]),-ut.get(x,0),
  repr(x)))
 for x in order[:rem]:
  q[x]+=1
 return q
def qg(seq,window=128,max_len=24,min_match=3,overlap=True,lazy=
 False,lm=False,pJ=3,fse_l=4096,i2="fse",
 kp=4,header_mode="primary",rN=15,i3=False):
 seq=list(seq);n=len(seq);distinct=h7(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if i3:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lQ(seq,i,window,max_len,overlap,lm)
  iP=ell<min_match
  if lazy and not iP and i+1<n:
   ra,_dn=lQ(seq,i+1,window,max_len,overlap,lm)
   if ra>=ell+1:
    iP=True
  if iP:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 sr=[];tS=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   tS.append((start,arg))
  else:
   pS=tS[0][0]if tS else start
   sr.append((pS,list(tS),ell,arg));tS=[]
 if tS:
  sr.append((tS[0][0],list(tS),0,0))
 hm=[];kQ=[]
 for _s,lits,_ell,_d in sr:
  for pos1,sym in lits:
   hm.append(pos1);kQ.append(sym)
 lit_n=len(kQ);lit_freq=Counter(kQ);table_l=fse_l
 while table_l<max(2,v):
  table_l<<=1
 r_bits=int(math.log2(table_l));q=lJ(lit_freq,distinct,table_l);cum={};run=0
 for x in distinct:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in distinct};nb_by_pos={}
 if i2=="huffman":
  lit_lengths=cT(lit_freq,distinct,64 if rN is
   None else rN)
  for pos1,sym in zip(hm,kQ):
   nb_by_pos[pos1]=lit_lengths[sym]
  renorm_bits=sum(nb_by_pos.values());final_bits=0;lit_bits=renorm_bits
  kG=list(kQ);fse_ok=True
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
   x=kQ[idx];found=None
   for nb in range(r_bits+1):
    t=cur>>nb
    if q[x]<=t<2*q[x]and nb==r_bits-(t.bit_length()-1):
     found=(t-q[x],nb,t)
     break
   if found is None:
    raise ValueError("FSE encode state")
   j,nb,t=found;emitted.append(cur-(t<<nb));nb_by_pos[hm[idx]]=nb
   cur=table_l+slots_of[x][j]
  initial=cur;renorm_bits=sum(nb_by_pos.values());final_bits=r_bits if lit_n else 0
  lit_bits=renorm_bits+final_bits;stack=list(emitted);dstate=initial;kG=[]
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
   kG.append(x);t=slot_t[slot];nb=slot_nb[slot]
   value=stack.pop()if stack else 0;dstate=(t<<nb)+value
  fse_ok=bool(fse_ok and kG==kQ and dstate==table_l and
   not stack)
 ll_values=sorted({len(lits)for _s,lits,_e,_d in sr})
 ll_alphabet=ll_values+[("eob",)]
 ll_freq=Counter(len(lits)for _s,lits,_e,_d in sr);ll_freq[("eob",)]+=1
 ml_alphabet=sorted({ell for _s,_l,ell,_d in sr if ell})
 ml_freq=Counter(ell for _s,_l,ell,_d in sr if ell);ring=[]
 ring_hits=[0]*pJ;explicit=0;repeat_n=0;nE=[]
 for _s,_lits,ell,d in sr:
  if not ell:
   nE.append(None)
   continue
  if pJ and d in ring:
   slot=ring.index(d);sym=("R",slot+1);ring_hits[slot]+=1;repeat_n+=1
  else:
   sym=("OF",d);explicit+=1
  nE.append(sym)
  if pJ:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:pJ]
 nu={s for s in nE if s}
 of_alphabet=([("R",k+1)for k in range(pJ)if("R",k+1)in nu
  ]+sorted((s for s in nu if s[0]=="OF"),key=lambda s:s[1]))
 of_freq=Counter(s for s in nE if s)
 limit=64 if rN is None else rN
 ll_lengths=cT(ll_freq,ll_alphabet,limit)
 ml_lengths=cT(ml_freq,ml_alphabet,limit)
 of_lengths=cT(of_freq,of_alphabet,limit)
 rC=lH(ll_lengths,ll_alphabet)
 rQ=lH(ml_lengths,ml_alphabet)
 rZ=lH(of_lengths,of_alphabet)
 dR=sum(1 for s in of_alphabet if s[0]=="OF")
 if header_mode=="excluded":
  header=0
 else:
  header=(8+kp*(v+len(ll_alphabet)+len(ml_alphabet)+len(
   of_alphabet))+6*(len(ll_values)+len(ml_alphabet))+8*dR)
 sequences=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 sp=0;mm=0;l3=[];ky=ratio(final_bits,lit_n)
 for idx,(start,lits,ell,d)in enumerate(sr,1):
  ll=len(lits);ll_len=ll_lengths[ll];ml_len=ml_lengths[ell]if ell else 0
  of_sym=nE[idx-1];of_len=of_lengths[of_sym]if ell else 0
  lit_nb=sum(nb_by_pos[pos1]for pos1,_sym in lits)
  for pos1,_sym in lits:
   allocated[pos1-1]+=nb_by_pos[pos1]+ky
  if ell:
   mh=start+ll
   for j in range(ell):
    allocated[mh-1+j]+=(ll_len+ml_len+of_len)/ell
    covered_counts[seq[mh-1+j]]+=1
  charge=lit_nb+ll_len+ml_len+of_len;mm+=charge
  sp+=ll_len+ml_len+of_len;l3.append(rC[ll])
  if ell:
   l3.append(rQ[ell]);l3.append(rZ[of_sym])
  mf=(of_sym[0]+str(of_sym[1])if of_sym and of_sym[0]=="R"else d)
  sequences.append((idx,start,ll,ell,d,mf,lit_nb,ll_len,ml_len,
   of_len,charge,mm))
  iJ=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;iJ+=seq[cs-1:cs-1+ell]
  for x in set(iJ):
   covering_counts[x]+=1
 eob_len=ll_lengths[("eob",)];sp+=eob_len;l3.append(rC[("eob",)])
 bits="".join(l3);payload=lit_bits+sp
 rev_ll={c:x for x,c in rC.items()};rev_ml={c:x for x,c in rQ.items()}
 rev_of={c:x for x,c in rZ.items()}
 def se(rev,pos):
  maxlen=max((len(c)for c in rev),default=0)
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];o6=list(kG);pos=0;ok=fse_ok;q4=[]
 while ok:
  sym,pos2=se(rev_ll,pos)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   break
  ll=sym
  if ll>len(o6):
   ok=False
   break
  decoded.extend(o6[:ll]);o6=o6[ll:]
  if len(decoded)==n:
   continue
  if len(decoded)>n:
   ok=False
   break
  ml,pos2=se(rev_ml,pos)
  if ml is None:
   ok=False
   break
  pos=pos2;of_sym,pos2=se(rev_of,pos)
  if of_sym is None:
   ok=False
   break
  pos=pos2
  if of_sym[0]=="R":
   if of_sym[1]-1>=len(q4):
    ok=False
    break
   d=q4[of_sym[1]-1]
  else:
   d=of_sym[1]
  if d>len(decoded)or not d:
   ok=False
   break
  for _ in range(ml):
   decoded.append(decoded[-d])
  if pJ:
   q4=[d]+[x for x in q4 if x!=d];q4=q4[:pJ]
 trailing=len(bits)-pos;consumed=lit_bits+pos
 ok=bool(ok and decoded==seq and not o6 and pos==sp==len(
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
def rF(seq,window=256,max_len=64,min_match=4,overlap=True,lazy=
 False,lm=False,jc=16,i2="fixed",nL=
 8,header_mode="primary",i3=False):
 seq=list(seq);n=len(seq);distinct=h7(set(seq));v=len(distinct)
 width_v=max(1,oi(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if i3:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lQ(seq,i,window,max_len,overlap,lm)
  iP=ell<min_match
  if lazy and not iP and i+1<n:
   ra,_dn=lQ(seq,i+1,window,max_len,overlap,lm)
   if ra>=ell+1:
    iP=True
  if iP:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 sr=[];tS=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   tS.append((start,arg))
  else:
   pS=tS[0][0]if tS else start
   sr.append((pS,list(tS),ell,arg));tS=[]
 if tS:
  sr.append((tS[0][0],list(tS),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in sr for _p,sym in lits)
 if i2=="huffman":
  lit_lengths=cT(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def oK(x):
  return 0 if x<15 else(x-15)//255+1
 header=0 if header_mode=="excluded"else 64;sequences=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();mm=0
 split={"token":0,"ll_ext":0,"ml_ext":0,"offset":0,"literal":0}
 for idx,(start,lits,ell,d)in enumerate(sr,1):
  ll=len(lits);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
  ll_ext=8*oK(ll);ml_ext=8*oK(ell-4)if ell else 0
  r0=jc if ell else 0
  charge=(nL+ll_ext+ml_ext+r0+lit_bits);mm+=charge
  split["token"]+=nL;split["ll_ext"]+=ll_ext;split["ml_ext"]+=ml_ext
  split["offset"]+=r0;split["literal"]+=lit_bits
  for pos1,sym in lits:
   allocated[pos1-1]+=lit_lengths[sym]
  if ell:
   mh=start+ll;per=(nL+ll_ext+ml_ext+r0)/ell
   for j in range(ell):
    allocated[mh-1+j]+=per;covered_counts[seq[mh-1+j]]+=1
  sequences.append((idx,start,ll,ell,d,nL,lit_bits,ll_ext,ml_ext,
   r0,charge,mm))
  iJ=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;iJ+=seq[cs-1:cs-1+ell]
  for x in set(iJ):
   covering_counts[x]+=1
 payload=mm;decoded=[]
 o6=[sym for _s,lits,_e,_d in sr for _p,sym in lits];ok=True
 for _start,lits,ell,d in sr:
  ll=len(lits)
  if ll>len(o6):
   ok=False
   break
  decoded.extend(o6[:ll]);o6=o6[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=header+payload;ok=bool(ok and decoded==seq and not o6)
 return{"total":total,"header":header,"payload":payload,"sequences":
  sequences,"raw":raw,"allocated":allocated,"lit_freq":lit_freq,
  "lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def lj(seq,window=65536,max_len=64,min_match=4,overlap=True,lazy
 =False,lm=False,oq="cheapest",i2="fixed",
 ht="primary",sA="primary",i3=False):
 seq=list(seq);n=len(seq);distinct=h7(set(seq));v=len(distinct)
 width_v=max(1,oi(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if i3:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lQ(seq,i,window,max_len,overlap,lm)
  iP=ell<min_match
  if lazy and not iP and i+1<n:
   ra,_dn=lQ(seq,i+1,window,max_len,overlap,lm)
   if ra>=ell+1:
    iP=True
  if iP:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 oD=[];tS=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   tS.append((start,arg))
  else:
   if tS:
    oD.append((tS[0][0],list(tS),0,0));tS=[]
   oD.append((start,[],ell,arg))
 if tS:
  oD.append((tS[0][0],list(tS),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in oD for _p,sym in lits)
 if i2=="huffman":
  lit_lengths=cT(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def pV(ll):
  if sA=="extended":
   return 2
  if ll-1<60:
   return 1
  return min(5,1+max(1,(ll-1).bit_length()//8+(1 if(ll-1).bit_length()%8
   else 0)))
 def kj(ell,d):
  if oq=="copy2":
   return 24,"copy_2"
  if oq=="copy4":
   return 40,"copy_4"
  if 4<=ell<=11 and d<2048:
   return 16,"copy_1"
  if d<65536:
   return 24,"copy_2"
  return 40,"copy_4"
 preamble=0
 if ht!="excluded":
  varint=max(1,(n.bit_length()+6)//7 if n else 1);preamble=8*varint
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 mm=0
 split={"preamble":preamble,"literal_tag":0,"literal_payload":0,"copy_1":
  0,"copy_2":0,"copy_4":0}
 for idx,(start,lits,ell,d)in enumerate(oD,1):
  if lits:
   ll=len(lits);tag=8*pV(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;mm+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    mm))
   iJ=[sym for _p,sym in lits]
  else:
   charge,label=kj(ell,d);mm+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,mm))
   iJ=seq[start-1:start-1+ell]
  for x in set(iJ):
   covering_counts[x]+=1
 payload=mm;decoded=[]
 o6=[sym for _s,lits,_e,_d in oD for _p,sym in lits];ok=True
 for _start,lits,ell,d in oD:
  ll=len(lits)
  if ll>len(o6):
   ok=False
   break
  decoded.extend(o6[:ll]);o6=o6[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=preamble+payload;ok=bool(ok and decoded==seq and not o6)
 return{"total":total,"header":preamble,"preamble":preamble,"payload":
  payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq":
  lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def rK(seq,window=65536,max_len=64,min_match=3,overlap=True,lazy=
 False,lm=False,oq="cheapest",i2="fixed",
 header_mode="primary",sA="primary",i3=False):
 seq=list(seq);n=len(seq);distinct=h7(set(seq));v=len(distinct)
 width_v=max(1,oi(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if i3:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lQ(seq,i,window,max_len,overlap,lm)
  iP=ell<min_match
  if lazy and not iP and i+1<n:
   ra,_dn=lQ(seq,i+1,window,max_len,overlap,lm)
   if ra>=ell+1:
    iP=True
  if iP:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 oD=[];tS=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   tS.append((start,arg))
  else:
   if tS:
    oD.append((tS[0][0],list(tS),0,0));tS=[]
   oD.append((start,[],ell,arg))
 if tS:
  oD.append((tS[0][0],list(tS),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in oD for _p,sym in lits)
 if i2=="huffman":
  lit_lengths=cT(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def pV(ll):
  if sA=="extended":
   return 2
  if ll<=18:
   return 1
  return 1+(ll-18+254)//255
 def kj(ell,d):
  if oq=="medium":
   return 24,"medium_copy"
  if oq=="long":
   extra=(max(0,ell-33)+254)//255
   return 24+8*extra,"long_copy"
  if ell<=8 and d<=16384:
   return 16,"short_copy"
  if ell<=33 and d<=49151:
   return 24,"medium_copy"
  extra=(max(0,ell-33)+254)//255
  return 24+8*extra,"long_copy"
 mR=0
 if header_mode!="excluded":
  mR=48
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 mm=0
 split={"header":mR//2,"literal_tag":0,"literal_payload":0,
  "short_copy":0,"medium_copy":0,"long_copy":0,"eos":mR//2}
 for idx,(start,lits,ell,d)in enumerate(oD,1):
  if lits:
   ll=len(lits);tag=8*pV(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;mm+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    mm))
   iJ=[sym for _p,sym in lits]
  else:
   charge,label=kj(ell,d);mm+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,mm))
   iJ=seq[start-1:start-1+ell]
  for x in set(iJ):
   covering_counts[x]+=1
 payload=mm;decoded=[]
 o6=[sym for _s,lits,_e,_d in oD for _p,sym in lits];ok=True
 for _start,lits,ell,d in oD:
  ll=len(lits)
  if ll>len(o6):
   ok=False
   break
  decoded.extend(o6[:ll]);o6=o6[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=mR+payload;ok=bool(ok and decoded==seq and not o6)
 return{"total":total,"header":mR,"preamble":mR,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def pe(seq,window=4096,max_len=273,min_match=2,overlap=True,lazy=
 False,lm=False,sf=4,i2="fixed",header_mode=
 "primary",i3=False):
 seq=list(seq);n=len(seq);distinct=h7(set(seq));v=len(distinct)
 width_v=max(1,oi(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if i3:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lQ(seq,i,window,max_len,overlap,lm)
  iP=ell<min_match
  if lazy and not iP and i+1<n:
   ra,_dn=lQ(seq,i+1,window,max_len,overlap,lm)
   if ra>=ell+1:
    iP=True
  if iP:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 lit_freq=Counter(arg for _s,kind,arg,_e in raw if kind=="literal")
 if i2=="huffman":
  lit_lengths=cT(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 104
 end_marker=0 if header_mode=="excluded"else 32;mQ=header+end_marker
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 mm=0
 split={"header":header,"literal":0,"rep_match":0,"explicit_match":0,
  "end_marker":end_marker}
 ring=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   charge=2+lit_lengths[arg];pI= -1;d=0;split["literal"]+=charge
   allocated[start-1]+=charge;iJ=[arg]
  else:
   d=arg;rx=oi(ell)
   if sf>0 and d in ring:
    pI=ring.index(d);charge=4+rx;split["rep_match"]+=charge
   else:
    pI= -1;charge=20+rx;split["explicit_match"]+=charge
   if sf>0:
    if d in ring:
     ring.remove(d)
    ring.insert(0,d);del ring[sf:]
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   iJ=seq[start-1:start-1+ell]
  mm+=charge
  elements.append((idx,kind,start,ell,d,pI,charge,mm))
  for x in set(iJ):
   covering_counts[x]+=1
 payload=mm;decoded=[];ok=True
 for _s,kind,arg,ell in raw:
  if kind=="literal":
   decoded.append(arg)
  else:
   if not arg or arg>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-arg])
 total=mQ+payload;ok=bool(ok and decoded==seq)
 return{"total":total,"header":mQ,"preamble":mQ,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "ring":list(ring),"covered_counts":covered_counts,"covering_counts":
  covering_counts,"distinct":distinct,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0}
def rI(seq,window=8192,max_len=262,min_match=3,overlap=True,lazy=
 False,lm=False,t6=32,i2="fixed",header_mode=
 "primary",pY=8,i3=False):
 seq=list(seq);n=len(seq);distinct=h7(set(seq));v=len(distinct)
 width_v=max(1,oi(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if i3:
   raw.append(("literal",i));i+=1
   continue
  ell,d=lQ(seq,i,window,max_len,overlap,lm)
  iP=ell<min_match
  if lazy and not iP and i+1<n:
   ra,_dn=lQ(seq,i+1,window,max_len,overlap,lm)
   if ra>=ell+1:
    iP=True
  if iP:
   raw.append(("literal",i));i+=1
  else:
   raw.append(("match",i,d,ell));i+=ell
 grouped=[];j=0
 while j<len(raw):
  if raw[j][0]=="match":
   grouped.append(raw[j]);j+=1
   continue
  start=raw[j][1];run=0
  while(j<len(raw)and raw[j][0]=="literal"and run<t6):
   run+=1;j+=1
  grouped.append(("literal",start,run))
 lit_freq=Counter()
 for item in grouped:
  if item[0]=="literal":
   for x in seq[item[1]:item[1]+item[2]]:
    lit_freq[x]+=1
 if i2=="huffman":
  lit_lengths=cT(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;elements=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();mm=0
 split={"control":0,"literal_payload":0,"short_match":0,"long_match":0}
 for idx,item in enumerate(grouped,1):
  if item[0]=="literal":
   _k,start,ll=item;jh=sum(lit_lengths[x]for x in seq[start:start+ll])
   charge=8+jh;split["control"]+=8;split["literal_payload"]+=jh
   per=charge/ll
   for t in range(ll):
    allocated[start+t]+=per
   iJ=seq[start:start+ll]
   elements.append((idx,"literal",start+1,ll,0,charge,mm+charge))
  else:
   _k,start,d,ell=item
   if ell<=pY:
    charge=16;split["short_match"]+=charge
   else:
    charge=24;split["long_match"]+=charge
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   iJ=seq[start:start+ell]
   elements.append((idx,"match",start+1,ell,d,charge,mm+charge))
  mm+=charge
  for x in set(iJ):
   covering_counts[x]+=1
 payload=mm;decoded=[];ok=True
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
def pd(seq,window=1024,max_len=10,min_match=3,overlap=True,lazy=
 False,lm=False,block=8,i2="fixed",header_mode=
 "primary",match_charge=16,i3=False):
 seq=list(seq);n=len(seq);distinct=h7(set(seq));v=len(distinct)
 width_v=max(1,oi(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if i3:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=lQ(seq,i,window,max_len,overlap,lm)
  iP=ell<min_match
  if lazy and not iP and i+1<n:
   ra,_dn=lQ(seq,i+1,window,max_len,overlap,lm)
   if ra>=ell+1:
    iP=True
  if iP:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if i2=="huffman":
  lit_lengths=cT(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;tu=len(raw)
 blocks=(tu+block-1)//block if tu else 0;full_blocks=tu//block
 partial_items=tu%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();mm=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  kc=block if idx<=full_blocks*block else partial_items
  nl=8.0/kc if kc else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+nl
   allocated[start]+=charge;iJ=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+nl;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   iJ=seq[start:start+ell]
  mm+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),mm if mm!=int(mm)else int(
   mm)))
  for x in set(iJ):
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
def pg(seq,window=4096,max_len=18,min_match=3,overlap=True,lazy=
 False,lm=False,block=8,i2="fixed",header_mode=
 "primary",match_charge=16,i3=False):
 seq=list(seq);n=len(seq);distinct=h7(set(seq));v=len(distinct)
 width_v=max(1,oi(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if i3:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=lQ(seq,i,window,max_len,overlap,lm)
  iP=ell<min_match
  if lazy and not iP and i+1<n:
   ra,_dn=lQ(seq,i+1,window,max_len,overlap,lm)
   if ra>=ell+1:
    iP=True
  if iP:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if i2=="huffman":
  lit_lengths=cT(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;tu=len(raw)
 blocks=(tu+block-1)//block if tu else 0;full_blocks=tu//block
 partial_items=tu%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();mm=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  kc=block if idx<=full_blocks*block else partial_items
  nl=8.0/kc if kc else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+nl
   allocated[start]+=charge;iJ=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+nl;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   iJ=seq[start:start+ell]
  mm+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),mm if mm!=int(mm)else int(
   mm)))
  for x in set(iJ):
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
def hY(pos):
 for limit,bits in((16,12),(32,11),(64,10),(128,9),(256,8),(512,7),(1024,
  6),(2048,5)):
  if pos<limit:
   return bits
 return 4
def nc(seq,window=4096,chunk_size=4096,min_match=3,overlap=True,
 lazy=False,lm=False,block=8,i2="fixed",header_mode=
 "primary",match_charge=16,i3=False,dS=None):
 seq=list(seq);n=len(seq);distinct=h7(set(seq));v=len(distinct)
 width_v=max(1,oi(v))if v>1 else 1
 chunks=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[];raw=[]
 for ci,chunk in enumerate(chunks):
  base=ci*chunk_size;i=0
  while i<len(chunk):
   if i3:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
    continue
   lb=dS if dS else hY(i);cap=(1<<lb)+2
   eff_w=min(window,i,1<<(16-lb))
   ell,d=lQ(chunk,i,eff_w,cap,overlap,lm);iP=ell<min_match
   if lazy and not iP and i+1<len(chunk):
    lb2=dS if dS else hY(i+1)
    ra,_dn=lQ(chunk,i+1,min(window,i+1,1<<(16-lb2)),(1<<lb2
     )+2,overlap,lm)
    if ra>=ell+1:
     iP=True
   if iP:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
   else:
    raw.append((ci,"match",base+i,i,ell,d,lb));i+=ell
 lit_freq=Counter()
 for _ci,kind,start,_pos,_ell,_d,_lb in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if i2=="huffman":
  lit_lengths=cT(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 16*len(chunks)
 fy=[0]*len(chunks)
 for item in raw:
  fy[item[0]]+=1
 blocks=sum((c+block-1)//block for c in fy)
 full_blocks=sum(c//block for c in fy)
 partial_blocks=sum(1 for c in fy if c%block)
 partial_items=fy[-1]%block if fy else 0;qX=Counter()
 kd=[];mY=[]
 for item in raw:
  ci=item[0];ji=qX[ci];qX[ci]+=1;bi=ji//block
  mY.append((ci,bi))
 kb=Counter(mY);block_starts=[];k7=set()
 for item,key in zip(raw,mY):
  if key not in k7:
   k7.add(key);block_starts.append(item[2]+1)
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 mm=0.0
 split={"chunk_header":header,"flag_mask":8*blocks,"literal":0,"match":0}
 gr=[0]*len(chunks)
 for idx,(ci,kind,start,pos,ell,d,lb)in enumerate(raw,1):
  nl=8.0/kb[mY[idx-1]]
  iW=(16.0/fy[ci]if header else 0.0)
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base
   charge=base+nl+iW;allocated[start]+=charge
   iJ=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+nl+iW
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   iJ=seq[start:start+ell]
  gr[ci]+=base;mm+=charge
  elements.append((idx,ci,kind,start+1,pos,ell,d,lb,charge if charge!=int
   (charge)else int(charge),mm if mm!=int(mm)else
   int(mm)))
  for x in set(iJ):
   covering_counts[x]+=1
 for ci in range(len(chunks)):
  sY=(fy[ci]+block-1)//block
  gr[ci]+=8*sY+(16 if header else 0)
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
 per_chunk=tuple((ci,min(chunk_size,n-ci*chunk_size),fy[ci],
  sum(1 for r in raw if r[0]==ci and r[1]=="literal"),sum(1 for r in raw
  if r[0]==ci and r[1]=="match"),gr[ci])for ci in range(len(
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
def n4(of,ring,k3):
 if k3 and of in ring:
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
 if k3:
  ring[:]=[of,ring[0],ring[1]]
 return slot,extra,value
def rM(seq,window=32768,block_size=32768,min_match=2,max_len=257,
 overlap=True,lazy=False,lm=False,k3=True,i2=
 "huffman",header_mode="primary",mC=0,i3=False):
 seq=list(seq);n=len(seq);distinct=h7(set(seq));v=len(distinct)
 rq={x:i for i,x in enumerate(distinct)}
 width_v=max(1,oi(v))if v>1 else 1
 l5=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 raw=[]
 for bi,block in enumerate(l5):
  base=bi*block_size;ring=[1,1,1];i=0
  while i<len(block):
   if i3:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,rq[block[i]],None
     ))
    i+=1
    continue
   ell,d=lQ(block,i,window,max_len,overlap,lm)
   iP=ell<min_match
   if lazy and not iP and i+1<len(block):
    ra,_dn=lQ(block,i+1,window,max_len,overlap,lm)
    if ra>=ell+1:
     iP=True
   if iP:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,rq[block[i]],None
     ))
    i+=1
   else:
    slot,extra,value=n4(d,ring,k3);lh=min(ell-2,7)
    ls=ell-10 if ell>=10 else None
    raw.append((bi,"match",base+i,ell,d,slot,lh,extra,value,v+slot*8+lh,
     ls))
    i+=ell
 lit_freq=Counter()
 for item in raw:
  if item[1]=="literal":
   lit_freq[seq[item[2]]]+=1
 fx=[0]*len(l5)
 for item in raw:
  fx[item[0]]+=1
 i7=[];gn=[];block_headers=[]
 for bi in range(len(l5)):
  items=[r for r in raw if r[0]==bi];pm=Counter(r[9]for r in items)
  ry=Counter(r[10]for r in items if r[10]is not None)
  ml,_,_=iX(pm);ll,_,_=iX(ry)
  i7.append(ml);gn.append(ll)
  block_headers.append(0 if header_mode=="excluded"else 24+4*len(
   pm)+4*len(ry))
 header=sum(block_headers);elements=[];element_bases=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();mm=0.0
 split={"block_header":header,"main_tree":0,"length_tree":0,
  "extra_offset":0}
 gq=list(block_headers)
 for idx,(bi,kind,start,ell,d,slot,lh,extra,_value,sym,ls)in enumerate(
  raw,1):
  if kind=="literal"and i2=="fixed":
   pl=width_v
  else:
   pl=i7[bi][sym]
  kO=gn[bi][ls]if ls is not None else 0
  mB=extra+(mC if kind=="match"and slot>=3 else 0)
  split["main_tree"]+=pl;split["length_tree"]+=kO
  split["extra_offset"]+=mB;j7=pl+kO+mB
  element_bases.append(j7)
  iW=(block_headers[bi]/fx[bi]if fx[
   bi]else 0.0)
  charge=j7+iW
  if kind=="literal":
   allocated[start]+=charge;iJ=seq[start:start+1]
  else:
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   iJ=seq[start:start+ell]
  gq[bi]+=j7;mm+=charge
  elements.append((idx,bi,kind,start+1,ell,d,slot,lh,extra,charge if
   charge!=int(charge)else int(charge),mm if mm!=int(
   mm)else int(mm)))
  for x in set(iJ):
   covering_counts[x]+=1
 payload=split["main_tree"]+split["length_tree"]+split["extra_offset"];decoded=[]
 ok=True
 for bi,block in enumerate(l5):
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
     if k3:
      ring[:]=[of,ring[0],ring[1]]
    else:
     e=slot-3;of=(1<<e)+value
     if k3:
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
 per_block=tuple((bi,min(block_size,n-bi*block_size),fx[bi],
  sum(1 for r in raw if r[0]==bi and r[1]=="literal"),sum(1 for r in raw
  if r[0]==bi and r[1]=="match"),gq[bi])for bi in range(len(
  l5)))
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"raw":raw,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"width_v":width_v,"split":
  split,"blocks":len(l5),"block_size":block_size,"window":window,
  "min_match":min_match,"max_len":max_len,"block_headers":block_headers,
  "main_distinct":sum(len(x)for x in i7),"length_distinct":sum(
  len(x)for x in gn),"covered_counts":covered_counts,
  "covering_counts":covering_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "per_block":per_block}
def de(t7):
 bits=bin(t7+1)[3:]
 return[int(ch)for ch in reversed(bits)]
def l6(seq,block_size=4096,uk=True,ul=True,um=True
 ,gu=False,group_size=50,header_mode="primary",kB=
 False):
 seq=list(seq);n=len(seq);distinct=h7(set(seq))
 l5=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 elements=[];element_bases=[];element_ends=[];allocated=[0.0]*n
 covering_counts=Counter();covered_counts=Counter()
 split={"block_header":0,"selector":0,"table_header":0,"coded":0};block_headers=[]
 block_overheads=[];per_block=[];tJ=[];zero_runs=[];huff_lengths=[]
 counts=Counter();a_sizes=[];iV=0;mm=0.0;decoded=[];ok=True
 for bi,block in enumerate(l5):
  base=bi*block_size;ge=h7(set(block));sent=la(block)
  if gu:
   alphabet=[sent]+ge
  else:
   alphabet=ge+[sent]
  a_size=len(alphabet);a_sizes.append(a_size)
  rank={x:i for i,x in enumerate(alphabet)}
  if uk:
   ext=block+[sent];order=dn([rank[x]for x in ext])
   last=[ext[i-1]for i in order];primary_index=order.index(0)
   kl=[base+i-1 if i else None for i in order]
  else:
   ext=list(block);last=list(block);primary_index=0
   kl=[base+j for j in range(len(block))]
  if ul:
   mtf=np(last,alphabet)
  else:
   mtf=[]
  tJ.extend(mtf)
  fg=([ln for val,ln in t8(mtf)if val==0]if ul
   else[])
  zero_runs.extend(fg);coded=[]
  if ul:
   j=0
   while j<len(mtf):
    if mtf[j]==0 and um:
     t7=1
     while j+t7<len(mtf)and mtf[j+t7]==0:
      t7+=1
     cover=tuple(range(j,j+t7))
     for sym in de(t7):
      coded.append((sym,"runa"if sym==0 else"runb",cover))
     j+=t7
    elif mtf[j]==0:
     coded.append((0,"zero",(j,)));j+=1
    else:
     coded.append((mtf[j]+1,"nonzero",(j,)));j+=1
   eob=a_size+1;kh=a_size+2
  else:
   for j,x in enumerate(last):
    coded.append((rank[x],"bwt",(j,)))
   eob=a_size;kh=a_size+1
  coded.append((eob,"eob",()));freq=Counter(sym for sym,_k,_c in coded)
  if kB:
   width=max(1,oi(kh))if kh>1 else 1
   lengths={sym:(width if freq.get(sym)else 0)for sym in range(
    kh)}
   nJ=0
  else:
   lengths=cT(freq,list(range(kh)),20);nJ=5
   r9=lengths[0]
   for sym in range(kh):
    nJ+=1+2*abs(lengths[sym]-r9);r9=lengths[sym]
  huff_lengths.extend(lengths[sym]for sym in range(kh))
  groups= -(-len(coded)//group_size);iV+=groups;hy=3+15+groups
  kJ=0 if header_mode=="excluded"else 48+16+16*(-(-a_size//16))
  mg=sum(lengths[sym]for sym,_k,_c in coded)
  r1=(kJ+hy+nJ);block_headers.append(kJ)
  block_overheads.append(r1);split["block_header"]+=kJ
  split["selector"]+=hy;split["table_header"]+=nJ
  split["coded"]+=mg
  per_block.append((bi,len(block),a_size,primary_index,len(
   fg),len(coded),groups,r1+mg))
  spread=(r1+lengths[eob])/len(block)
  for t in range(len(block)):
   allocated[base+t]+=spread
  for sym,kind,cover in coded:
   counts[kind]+=1;element_bases.append(lengths[sym])
   if kind=="eob":
    element_ends.append(len(block))
   else:
    element_ends.append(max(cover)+1)
   charge=lengths[sym]+r1/len(coded);mm+=charge
   elements.append((len(elements)+1,bi,sym,kind,charge if charge!=int(
    charge)else int(charge),mm if mm!=int(mm)else
    int(mm)))
   if kind=="eob":
    continue
   share=lengths[sym]/len(cover);pL=set()
   for j in cover:
    pos=kl[j]
    if pos is None:
     for t in range(len(block)):
      allocated[base+t]+=share/len(block)
    else:
     allocated[pos]+=share;pL.add(seq[pos])
   for x in pL:
    covering_counts[x]+=1
  if ul:
   for j,v in enumerate(mtf):
    if v==0 and kl[j]is not None:
     covered_counts[seq[kl[j]]]+=1
  ug=[sym for sym,_k,_c in coded]
  if kB:
   bitstr="".join(format(sym,"b").zfill(width)for sym in ug)
   got=[int(bitstr[i:i+width],2)for i in range(0,len(bitstr),width)]
   consumed=len(bitstr)
  else:
   codes=lH(lengths,list(range(kh)))
   bitstr="".join(codes[sym]for sym in ug)
   rev={c:sym for sym,c in codes.items()};got=[];cur=""
   for ch in bitstr:
    cur+=ch
    if cur in rev:
     got.append(rev[cur]);cur=""
   consumed=len(bitstr)-len(cur)
   if cur:
    ok=False
  if got!=ug or consumed!=mg:
   ok=False
  if ul:
   tK=[];tS=[]
   for sym in got:
    if sym==eob:
     break
    if um and sym in(0,1):
     tS.append(sym)
     continue
    if tS:
     t7=sum((d+1)*(1<<k)for k,d in enumerate(tS))
     tK.extend([0]*t7);tS=[]
    tK.append(0 if sym==0 else sym-1)
   if tS:
    t7=sum((d+1)*(1<<k)for k,d in enumerate(tS))
    tK.extend([0]*t7)
   lst=list(alphabet);rv=[]
   for idx in tK:
    x=lst[idx];rv.append(x)
    if idx:
     lst.pop(idx);lst.insert(0,x)
  else:
   rv=[alphabet[sym]for sym in got if sym!=eob]
  if uk:
   starts={}
   for pos,x in enumerate(sorted(rv,key=lambda y:rank[y])):
    starts.setdefault(x,pos)
   seen=Counter();lf=[]
   for x in rv:
    lf.append(starts[x]+seen[x]);seen[x]+=1
   op=[];idx=primary_index
   for _ in range(len(rv)):
    op.append(rv[idx]);idx=lf[idx]
   t1=op[::-1];oe=t1[:-1]
   if t1!=ext:
    ok=False
  else:
   oe=rv
  if oe!=block:
   ok=False
  decoded.extend(oe)
 header=split["block_header"];total=sum(split.values());payload=total-header
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"element_ends":
  element_ends,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"blocks":len(l5),"block_size":block_size,"group_size":
  group_size,"block_headers":block_headers,"block_overheads":
  block_overheads,"per_block":tuple(per_block),"mtf":tJ,"zero_runs":
  zero_runs,"huff_lengths":huff_lengths,"counts":counts,"a_sizes":a_sizes
  ,"groups":iV,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def fe(value):
 return 8*(-(-max(1,value.bit_length())//7))
def uu(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,lm=False,sf=4,ex=
 False,ea=True,mb="choice",container_mode=
 "primary",hn=2):
 seq=list(seq);n=len(seq);distinct=h7(set(seq));v=len(distinct)
 wlit=max(1,oi(v))if v else 0
 md=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[
  ]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;chunk_payloads=0;mm=0;decoded=[]
 ok=True
 for ci,chunk in enumerate(md):
  base=ci*chunk_size;m=len(chunk);raw=[];i=0
  while i<m:
   ell,d=lQ(chunk,i,window,max_len,overlap,lm)
   iP=ell<min_match
   if lazy and not iP and i+1<m:
    ra,_dn=lQ(chunk,i+1,window,max_len,overlap,lm)
    if ra>=ell+1:
     iP=True
   if iP:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[];tokens=[];nL=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=hn+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    rx=oi(ell)
    if sf>0 and arg in ring:
     slot=ring.index(arg);charge=4+rx;tkind="rep_match"
    else:
     slot= -1;charge=20+rx;tkind="explicit_match"
    if sf>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[sf:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   nL+=charge
  props=8 if(ea or ci==0)else 0;kS=40+props
  i6=nL+32;hG=24;gB=m*wlit
  if mb=="uncompressed":
   choice="uncompressed"
  elif mb=="lzma":
   choice="lzma"
  else:
   choice=("lzma"if kS+i6<=hG+
    gB else"uncompressed")
  if ex or ci==0:
   reset="dict+state+props"
  elif ea:
   reset="state+props"
  else:
   reset="none"
  if choice=="lzma":
   kJ=kS;jh=i6
  else:
   kJ=hG;jh=gB;reset="uncompressed"
  chunk_headers+=kJ;chunk_payloads+=jh
  ua=(hG+gB-kJ-jh)
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   kJ,jh,ua))
  counts[choice+"_chunk"]+=1;spread=kJ/m
  for t in range(m):
   allocated[base+t]+=spread
  if choice=="lzma":
   mr=32/m
   for t in range(m):
    allocated[base+t]+=mr
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1;mm+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,mm))
    element_bases.append(charge);iJ=chunk[start:start+ell];per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    for x in set(iJ):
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
   mm+=jh
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,
    jh,mm))
   element_bases.append(jh)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   out=list(chunk)
  if out!=chunk:
   ok=False
  decoded.extend(out)
 end_control=8;block_padding=(-(64+chunk_headers+chunk_payloads+end_control))%32
 l9=64
 unpadded= -(-(64+chunk_headers+chunk_payloads+end_control+l9)//8
  )
 varints=(fe(1),fe(unpadded),fe(n)
  )
 oY=8+sum(varints);mW=oY+(-oY)%32+32
 split={"stream_header":96,"block_header":64,"chunk_headers":
  chunk_headers,"chunk_payloads":chunk_payloads,"end_control":end_control
  ,"block_padding":block_padding,"check":l9,"index":mW,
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
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(md),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"unpadded":unpadded,"varints":varints,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
fI=(3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,
 83,99,115,131,163,195,227,258)
eQ=(0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,
 0)
eP=(1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,
 769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577)
ed=(0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11
 ,12,12,13,13)
def el(ml):
 if ml<=3:
  return 257,3,0
 if ml>=258:
  return 285,258,0
 for idx in range(len(fI)-1):
  if fI[idx]<=ml<fI[idx+1]:
   return(257+idx,fI[idx],eQ[idx])
 return 285,258,0
def dz(of):
 of=min(max(of,1),32768)
 for idx in range(len(eP)-1):
  if eP[idx]<=of<eP[idx+1]:
   return(idx,eP[idx],ed[idx])
 return(29,eP[29],ed[29])
def n2(lengths):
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
def oR(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,lm=False,l4="dynamic",container_mode="primary",
 kU=None,dT=0):
 seq=list(seq);n=len(seq);distinct=h7(set(seq));v=len(distinct)
 wlit=max(1,oi(v))if v else 0
 if kU:
  chunks=[seq[i:i+kU]for i in range(0,n,kU)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"gzip_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 mm=0;decoded=[];ok=True;rh=tuple(0 for _ in range(286))
 mH=tuple(0 for _ in range(30));rg=tuple(0 for _ in range(19))
 oM=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*kU if kU else 0);m=len(chunk)
  gg=h7(set(chunk))
  sym_of={x:i for i,x in enumerate(gg)};raw=[]
  if l4=="stored":
   raw=[]
  elif l4=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=lQ(chunk,i,window,max_len,overlap,lm);emit=ell<min_match
    if lazy and not emit and i+1<m:
     ra,_dn=lQ(chunk,i+1,window,max_len,overlap,lm
      )
     if ra>=ell+1:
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
    ll_freq[el(ell)[0]]+=1;dist_freq[dz(arg)[0]]+=1
  if l4!="stored":
   ll_freq[256]+=1
  if l4 in("dynamic","static"):
   i4=cT(ll_freq,list(range(286)),15)
   gi=cT(dist_freq,list(range(30)),15)
  elif l4=="fixed":
   i4={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   gi={x:5 for x in range(30)}
  else:
   i4={x:0 for x in range(286)};gi={x:0 for x in range(30)}
  tz=[i4[x]for x in range(286)]
  ox=[gi[x]for x in range(30)]
  if l4 in("dynamic","static"):
   rle=n2(tz+ox);s3=Counter(sym for sym,_t,_e in rle)
   iD=cT(s3,list(range(19)),7)
   table=sum(iD[sym]+extra for sym,_t,extra in rle);block_header=74
  elif l4=="fixed":
   rle=[];iD={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];iD={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   rh=tuple(tz);mH=tuple(ox)
   rg=tuple(iD[x]for x in range(19));oM=list(rle)
  nL=0;no=0;i8=0
  if l4=="stored":
   nL=m*wlit;mm+=nL
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,nL,
    mm))
   element_bases.append(nL)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=i4[sym_of[arg]];no+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=el(ell);dsym,_db,dextra=dz(arg)
     charge=(i4[lsym]+lextra+gi[dsym]+dextra);i8+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     iJ=chunk[start:start+ell]
     for x in set(iJ):
      covering_counts[x]+=1
     for x in iJ:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    nL+=charge;mm+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     mm))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  rc=(0 if l4=="stored"else i4[256])
  if l4!="stored":
   mm+=rc
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,rc,
    mm))
   element_bases.append(rc);counts["eob"]+=1
  if l4=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+nL+rc))%8
  gzip_header=80+dT;trailer=64;hC=table
  if container_mode=="no_container":
   gzip_header=0;trailer=0
  elif container_mode=="no_header":
   gzip_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   hC=0
  i9=(gzip_header+block_header+hC+nL+
   rc+padding+trailer)
  split["gzip_header"]+=gzip_header;split["block_header"]+=block_header
  split["table"]+=hC;split["tokens"]+=nL;split["eob"]+=rc
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,no+i8,no,i8
   ,gzip_header,block_header,hC,nL,rc,padding,
   trailer,i9))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":rh
  ,"dist_lengths":mH,"cl_lengths":rg,"rle":oM,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def qe(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,lm=False,l4="dynamic",container_mode="primary",
 kU=None,dT=0,cinfo=7,flevel=2,fdict=False):
 seq=list(seq);n=len(seq);distinct=h7(set(seq));v=len(distinct)
 wlit=max(1,oi(v))if v else 0
 if kU:
  chunks=[seq[i:i+kU]for i in range(0,n,kU)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"zlib_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 mm=0;decoded=[];ok=True;rh=tuple(0 for _ in range(286))
 mH=tuple(0 for _ in range(30));rg=tuple(0 for _ in range(19))
 oM=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*kU if kU else 0);m=len(chunk)
  gg=h7(set(chunk))
  sym_of={x:i for i,x in enumerate(gg)};raw=[]
  if l4=="stored":
   raw=[]
  elif l4=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=lQ(chunk,i,window,max_len,overlap,lm);emit=ell<min_match
    if lazy and not emit and i+1<m:
     ra,_dn=lQ(chunk,i+1,window,max_len,overlap,lm
      )
     if ra>=ell+1:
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
    ll_freq[el(ell)[0]]+=1;dist_freq[dz(arg)[0]]+=1
  if l4!="stored":
   ll_freq[256]+=1
  if l4 in("dynamic","static"):
   i4=cT(ll_freq,list(range(286)),15)
   gi=cT(dist_freq,list(range(30)),15)
  elif l4=="fixed":
   i4={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   gi={x:5 for x in range(30)}
  else:
   i4={x:0 for x in range(286)};gi={x:0 for x in range(30)}
  tz=[i4[x]for x in range(286)]
  ox=[gi[x]for x in range(30)]
  if l4 in("dynamic","static"):
   rle=n2(tz+ox);s3=Counter(sym for sym,_t,_e in rle)
   iD=cT(s3,list(range(19)),7)
   table=sum(iD[sym]+extra for sym,_t,extra in rle);block_header=74
  elif l4=="fixed":
   rle=[];iD={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];iD={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   rh=tuple(tz);mH=tuple(ox)
   rg=tuple(iD[x]for x in range(19));oM=list(rle)
  nL=0;no=0;i8=0
  if l4=="stored":
   nL=m*wlit;mm+=nL
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,nL,
    mm))
   element_bases.append(nL)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=i4[sym_of[arg]];no+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=el(ell);dsym,_db,dextra=dz(arg)
     charge=(i4[lsym]+lextra+gi[dsym]+dextra);i8+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     iJ=chunk[start:start+ell]
     for x in set(iJ):
      covering_counts[x]+=1
     for x in iJ:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    nL+=charge;mm+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     mm))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  rc=(0 if l4=="stored"else i4[256])
  if l4!="stored":
   mm+=rc
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,rc,
    mm))
   element_bases.append(rc);counts["eob"]+=1
  if l4=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+nL+rc))%8
  zlib_header=16+dT;trailer=32;hC=table
  if container_mode=="no_container":
   zlib_header=0;trailer=0
  elif container_mode=="no_header":
   zlib_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   hC=0
  i9=(zlib_header+block_header+hC+nL+
   rc+padding+trailer)
  split["zlib_header"]+=zlib_header;split["block_header"]+=block_header
  split["table"]+=hC;split["tokens"]+=nL;split["eob"]+=rc
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,no+i8,no,i8
   ,zlib_header,block_header,hC,nL,rc,padding,
   trailer,i9))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":rh
  ,"dist_lengths":mH,"cl_lengths":rg,"rle":oM,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,"cmf"
  :(cinfo<<4)|8,"flg":((flevel<<6)|(32 if fdict else 0)|((-(((cinfo<<4)|8
  )*256+(flevel<<6)+(32 if fdict else 0)))%31))}
def sN(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,lm=False,l4="dynamic",container_mode="primary",
 kU=None,dT=0):
 seq=list(seq);n=len(seq);distinct=h7(set(seq));v=len(distinct)
 wlit=max(1,oi(v))if v else 0
 if kU:
  chunks=[seq[i:i+kU]for i in range(0,n,kU)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"local_header":0,"central_directory":0,"eocd":0,"extra":0,
  "block_header":0,"table":0,"tokens":0,"eob":0,"padding":0}
 mm=0;decoded=[];ok=True;rh=tuple(0 for _ in range(286))
 mH=tuple(0 for _ in range(30));rg=tuple(0 for _ in range(19))
 oM=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*kU if kU else 0);m=len(chunk)
  gg=h7(set(chunk))
  sym_of={x:i for i,x in enumerate(gg)};raw=[]
  if l4=="stored":
   raw=[]
  elif l4=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=lQ(chunk,i,window,max_len,overlap,lm);emit=ell<min_match
    if lazy and not emit and i+1<m:
     ra,_dn=lQ(chunk,i+1,window,max_len,overlap,lm
      )
     if ra>=ell+1:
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
    ll_freq[el(ell)[0]]+=1;dist_freq[dz(arg)[0]]+=1
  if l4!="stored":
   ll_freq[256]+=1
  if l4 in("dynamic","static"):
   i4=cT(ll_freq,list(range(286)),15)
   gi=cT(dist_freq,list(range(30)),15)
  elif l4=="fixed":
   i4={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   gi={x:5 for x in range(30)}
  else:
   i4={x:0 for x in range(286)};gi={x:0 for x in range(30)}
  tz=[i4[x]for x in range(286)]
  ox=[gi[x]for x in range(30)]
  if l4 in("dynamic","static"):
   rle=n2(tz+ox);s3=Counter(sym for sym,_t,_e in rle)
   iD=cT(s3,list(range(19)),7)
   table=sum(iD[sym]+extra for sym,_t,extra in rle);block_header=74
  elif l4=="fixed":
   rle=[];iD={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];iD={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   rh=tuple(tz);mH=tuple(ox)
   rg=tuple(iD[x]for x in range(19));oM=list(rle)
  nL=0;no=0;i8=0
  if l4=="stored":
   nL=m*wlit;mm+=nL
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,nL,
    mm))
   element_bases.append(nL)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=i4[sym_of[arg]];no+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=el(ell);dsym,_db,dextra=dz(arg)
     charge=(i4[lsym]+lextra+gi[dsym]+dextra);i8+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     iJ=chunk[start:start+ell]
     for x in set(iJ):
      covering_counts[x]+=1
     for x in iJ:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    nL+=charge;mm+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     mm))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  rc=(0 if l4=="stored"else i4[256])
  if l4!="stored":
   mm+=rc
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,rc,
    mm))
   element_bases.append(rc);counts["eob"]+=1
  if l4=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+nL+rc))%8
  local_header=328;central_directory=456;eocd=176 if mi==0 else 0
  extra=dT if mi==0 else 0;hC=table
  if container_mode=="no_container":
   local_header=0;central_directory=0;eocd=0;extra=0
  elif container_mode=="no_local":
   local_header=0
  elif container_mode=="no_cd":
   central_directory=0
  elif container_mode=="no_eocd":
   eocd=0
  elif container_mode=="no_table":
   hC=0
  i9=(local_header+central_directory+eocd+extra+block_header+
   hC+nL+rc+padding)
  split["local_header"]+=local_header;split["central_directory"]+=central_directory
  split["eocd"]+=eocd;split["extra"]+=extra;split["block_header"]+=block_header
  split["table"]+=hC;split["tokens"]+=nL;split["eob"]+=rc
  split["padding"]+=padding;counts["member"]+=1;counts["rle"]+=len(rle)
  per_member.append((mi,m,no+i8,no,i8
   ,local_header,block_header,hC,nL,rc,padding,
   central_directory,eocd,extra,i9))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":rh
  ,"dist_lengths":mH,"cl_lengths":rg,"rle":oM,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "container":(split["local_header"]+split["central_directory"]+split[
  "eocd"]+split["extra"]),"filename_len":11,"entries":len(chunks),
  "method":(0 if l4=="stored"else 8)}
jG=(("name",100),("mode",8),("uid",8),("gid",8),("size",12),(
 "mtime",12),("chksum",8),("typeflag",1),("linkname",100),("magic",6),(
 "version",2),("uname",32),("gname",32),("devmajor",8),("devminor",8),(
 "prefix",155),("padding",12))
def jS(name,size,fmt="ustar",typeflag=b"0",prefix=b""):
 magic=b"ustar "if fmt=="gnu"else b"ustar\x00"
 version=b" \x00"if fmt=="gnu"else b"00"
 parts=[name,b"0000644\x00",b"0000000\x00",b"0000000\x00",("%011o\x00"%
  size).encode(),b"00000000000\x00",b"        ",typeflag,b"",magic,
  version,b"",b"",b"0000000\x00",b"0000000\x00",prefix,b""]
 out=b""
 for(_label,width),val in zip(jG,parts):
  out+=val[:width].ljust(width,b"\x00")
 assert len(out)==512
 return out
def gW(header):
 return sum(header)
def sB(seq,blocking=20,end_blocks=2,record_padding=True,fmt="ustar"
 ,container_mode="primary",data_mode="wlit",mw=None):
 seq=list(seq);n=len(seq);distinct=h7(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,oi(v))if v else 0
 if mw:
  chunks=[seq[i:i+mw]for i in range(0,n,mw)]or[[]]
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
 g8=0;kt=0
 if fmt in("pax","longname"):
  g8=1;kt=1024
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pz=[]
 fj=0;g1=0;gf=0;kJ=0;fk=0
 mm=0;decoded=[];ok=True;iS=None;mI=0;r7=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m
  elif data_mode=="utf8":
   data_bytes=sum(len(str(x).encode())+1 for x in chunk);data_bits=8*data_bytes
  elif data_mode=="dictionary":
   sy=m*wlit;data_bytes=dict_bytes+(sy+7)//8;data_bits=sy
  else:
   data_bits=m*wlit;data_bytes=(data_bits+7)//8
  byte_pad=data_bytes*8-data_bits if data_mode in("wlit","dictionary")else 0
  if data_mode=="dictionary":
   byte_pad=(data_bytes-dict_bytes)*8-data_bits
  iA=((data_bytes+511)//512)*512 if data_bytes else 0
  og=iA-data_bytes
  hdr=jS(name if fmt!="longname"else b"identifiers",data_bytes,
   fmt="gnu"if fmt=="gnu"else"ustar",prefix=prefix)
  if ei==0:
   iS=hdr;mI=data_bytes
  kJ+=4096;fk+=8*iA;fj+=data_bits
  g1+=byte_pad;gf+=og;counts["entry"]+=1
  counts["literal"]+=m;counts["data_block"]+=iA//512
  pz.append((ei,m,fmt,data_mode,m,4096,8*iA,8*og+
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   mm+=wlit if data_mode in("wlit","dictionary")else 8
   charge=wlit if data_mode in("wlit","dictionary")else 8
   elements.append((len(elements)+1,ei,"literal",r7+t+1,1,(x,index[
    x]),charge,mm))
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
  r7+=m
 rb=8*512*end_blocks
 subtotal_bytes=512*g8+(512 if g8 else 0)+sum(512+(
  (r[8]+511)//512)*512 if r[8]else 512 for r in pz)+512*end_blocks
 if record_padding and blocking:
  record_bytes=(-subtotal_bytes)%(512*blocking)
 else:
  record_bytes=0
 k0=8*record_bytes;mB=8*kt;oI=len(chunks)
 split={"header_name":800*oI,"header_rest":3296*oI,
  "extra_entry":mB,"data_bits":fj,"dictionary":8*
  dict_bytes*oI if data_mode=="dictionary"else 0,"byte_padding":
  g1,"block_padding":8*(sum((((r[8]+511)//512)*512-r[8])if r[8
  ]else 0 for r in pz)),"end_blocks":rb,"record_padding":
  k0}
 if data_mode in("byte8","utf8"):
  pass
 total=sum(split.values());payload=fj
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
 checksum=gW(iS)if iS else 0;total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":oI,
  "chunk_size":mw or 0,"window":blocking,"per_chunk":tuple(
  pz),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":fk,"packed_bytes":
  fk//8,"metadata":{"bytes":total_bytes,"pack":oI,
  "unpack":end_blocks,"files":oI+g8,"name_bytes":len(
  name)},"lit_bits":fj,"rep_bits":g1,"exp_bits":
  split["block_padding"],"uncomp_bits":k0,"files":oI+
  g8,"fixed":fixed,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"checksum":checksum
  ,"checksum_octal":"%06o"%checksum,"data_bytes":mI,
  "data_blocks_bytes":((mI+511)//512)*512 if mI else 0,
  "total_bytes":total_bytes,"blocking":blocking,"end_blocks":end_blocks,
  "record_bytes":record_bytes,"subtotal_bytes":subtotal_bytes,
  "dict_bytes":dict_bytes,"decode_ok":ok,"covered":len(decoded),
  "consumed":total if ok else 0,"trailing":0}
hN=(("magic",6),("ino",8),("mode",8),("uid",8),("gid",8),(
 "nlink",8),("mtime",8),("filesize",8),("devMajor",8),("devMinor",8),(
 "rdevMajor",8),("rdevMinor",8),("namesize",8),("check",8))
def hR(name,size,fmt="newc",ino=1,mode=0o100644,nlink=1,check=0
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
def n0(fmt,mS,rS):
 total=mS+rS+1
 if fmt in("newc","newc_crc"):
  return(-total)%4
 if fmt=="binary":
  return total%2
 return 0
def f0(fmt,data_bytes):
 if fmt in("newc","newc_crc"):
  return(-data_bytes)%4
 if fmt=="binary":
  return data_bytes%2
 return 0
def ot(seq,fmt="newc",trailer=True,archive_block=512,pr=
 "primary",extra_entry=None,container_mode="primary",data_mode="wlit",
 mw=None):
 seq=list(seq);n=len(seq);distinct=h7(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,oi(v))if v else 0
 if mw:
  chunks=[seq[i:i+mw]for i in range(0,n,mw)]or[[]]
 else:
  chunks=[seq]
 if pr=="short":
  name=b"x"
 elif pr=="long":
  name=b"a"*101
 else:
  name=b"identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pz=[]
 fj=0;g1=0;mm=0;decoded=[];ok=True;r7=0
 split={"header_magic":0,"header_fields":0,"name":0,"name_padding":0,
  "extra_entry":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0,"trailer_header":0,"trailer_name":0,"trailer_padding":
  0,"archive_padding":0}
 mJ=();mI=0;kz=0;gk=0;subtotal_bytes=0
 def kt(kind):
  if kind=="directory":
   return(b"d",0o040755,b"",2)
  if kind=="symlink":
   return(b"link",0o120777,b"identifiers",2)
  return(name,0o100644,b"",1)
 def n7(kind):
  nonlocal subtotal_bytes;ename,emode,edata,eino=kt(kind)
  hdr,_vals=hR(ename,len(edata),fmt=fmt,ino=eino,mode=emode)
  npad=n0(fmt,len(hdr),len(ename));dpad=f0(fmt,len(edata))
  ui=len(hdr)+len(ename)+1+npad+len(edata)+dpad;split["extra_entry"]+=8*ui
  subtotal_bytes+=ui;counts["extra_entry"]+=1
 if extra_entry in("directory","symlink"):
  n7(extra_entry)
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pU=(data_bits+7)//8;data_bytes=dict_bytes+pU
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
  hdr,vals=hR(name,data_bytes,fmt=fmt,check=check)
  npad=n0(fmt,len(hdr),len(name));dpad=f0(fmt,data_bytes)
  if ei==0:
   mJ=vals;mI=data_bytes;kz=check;gk=dpad
  tD=6 if fmt!="binary"else 2;split["header_magic"]+=8*tD
  split["header_fields"]+=8*(len(hdr)-tD);split["name"]+=8*(len(name)+1)
  split["name_padding"]+=8*npad;split["data_bits"]+=data_bits
  split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
  split["byte_padding"]+=byte_pad;split["data_padding"]+=8*dpad
  ko=len(hdr)+len(name)+1+npad+data_bytes+dpad;subtotal_bytes+=ko
  fj+=data_bits;g1+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  pz.append((ei,m,fmt,data_mode,m,8*(len(hdr)+len(name)+1+npad),8*
   (data_bytes+dpad),byte_pad+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mm+=charge
   elements.append((len(elements)+1,ei,"literal",r7+t+1,1,(x,index[
    x]),charge,mm))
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
  r7+=m
 if extra_entry=="hardlink":
  n7("hardlink")
 trailer_vals=()
 if trailer:
  thdr,trailer_vals=hR(b"TRAILER!!!",0,fmt=fmt,ino=0,mode=0)
  tpad=n0(fmt,len(thdr),10);split["trailer_header"]=8*len(thdr)
  split["trailer_name"]=8*11;split["trailer_padding"]=8*tpad
  subtotal_bytes+=len(thdr)+11+tpad
 if archive_block:
  jV=(-subtotal_bytes)%archive_block
 else:
  jV=0
 split["archive_padding"]=8*jV;total=sum(split.values())
 jh=fj
 if container_mode=="data_only":
  total=jh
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
 header=total-jh
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);oI=len(chunks)
 extra_n=counts.get("extra_entry",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  jh,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  oI,"chunk_size":mw or 0,"window":archive_block,
  "per_chunk":tuple(pz),"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*(mI+gk),
  "packed_bytes":mI+gk,"metadata":{"bytes":
  total_bytes,"pack":oI,"unpack":1 if trailer else 0,"files":
  oI+extra_n+(1 if trailer else 0),"name_bytes":len(name)},
  "lit_bits":fj,"rep_bits":g1,"exp_bits":split[
  "data_padding"],"uncomp_bits":split["archive_padding"],"files":
  oI+extra_n,"extra_n":extra_n,"archive_blocks":total_bytes//512
  if archive_block==512 else(total_bytes+511)//512,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":kz,"check_hex":"%08x"%kz,
  "data_bytes":mI,"data_padded_bytes":mI+gk,
  "total_bytes":total_bytes,"archive_block":archive_block,"trailer":1 if
  trailer else 0,"archive_pad_bytes":jV,"subtotal_bytes":
  subtotal_bytes,"dict_bytes":dict_bytes,"header_vals":mJ,
  "header_hex":tuple("%08x"%x for x in mJ),"trailer_vals":
  trailer_vals,"trailer_hex":tuple("%08x"%x for x in trailer_vals),
  "magic":"070702"if fmt=="newc_crc"else"070707"if fmt in("odc","binary")
  else"070701","namesize":len(name)+1,"mode":0o100644,
  "header_name_padded":pz[0][5]//8 if pz else 0,
  "trailer_padded":(split["trailer_header"]+split["trailer_name"]+split[
  "trailer_padding"])//8,"decode_ok":ok,"covered":len(decoded),"consumed"
  :total if ok else 0,"trailing":0}
lv=(("name",16),("mtime",12),("uid",6),("gid",6),("mode",8),(
 "size",10),("end_magic",2))
nY=b"!<arch>\n"
fE=b"!<thin>\n"
def lF(name_field,size,mtime=0,uid=0,gid=0,mode="100644"):
 vals=(name_field,mtime,uid,gid,mode,size,"`\n")
 renders=(name_field.ljust(16),str(mtime).ljust(12),str(uid).ljust(6),str
  (gid).ljust(6),mode.ljust(8),str(size).ljust(10),"`\n")
 hdr="".join(renders).encode();assert len(hdr)==60,renders
 return hdr,vals,renders
def hP(data_bytes):
 return data_bytes%2
def sW(seq,fmt="primary",pr="primary",extra_member=None,
 container_mode="primary",data_mode="wlit",mw=None,nonzero=False):
 seq=list(seq);n=len(seq);distinct=h7(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,oi(v))if v else 0
 if mw:
  chunks=[seq[i:i+mw]for i in range(0,n,mw)]or[[]]
 else:
  chunks=[seq]
 if pr=="short":
  member_name="x/"
 elif pr=="no_slash":
  member_name="identifiers"
 elif pr=="long":
  member_name="a"*101
 else:
  member_name="identifiers/"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pz=[]
 fj=0;g1=0;mm=0;decoded=[];ok=True;r7=0
 split={"global_magic":64,"header_name":0,"header_mtime":0,"header_uid":0
  ,"header_gid":0,"header_mode":0,"header_size":0,"header_end_magic":0,
  "extra_member":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0}
 mJ=();hd=();mI=0;gk=0;mD=()
 g9=();mtime,uid,gid=(1,1000,1000)if nonzero else(0,0,0)
 def n8(lk):
  nonlocal mD,g9
  hdr,vals,renders=lF("//",len(lk),mtime=mtime,uid=uid,
   gid=gid)
  dpad=hP(len(lk));ui=60+len(lk)+dpad
  split["extra_member"]+=8*ui;counts["extra_member"]+=1;mD=vals
  g9=renders
 if fmt=="gnu"or pr=="long":
  n8((member_name+"\n").encode())
 if extra_member=="symbol_table":
  hdr,vals,renders=lF("/",4,mtime=mtime,uid=uid,gid=gid)
  split["extra_member"]+=8*(60+4);counts["extra_member"]+=1;mD=vals
  g9=renders
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pU=(data_bits+7)//8;data_bytes=dict_bytes+pU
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
   name_field="#1/11";nG=data_bytes+11;split["extra_member"]+=88
   dpad=hP(nG)
  elif fmt=="gnu"or pr=="long":
   name_field="/0";nG=data_bytes;dpad=hP(data_bytes)
  else:
   name_field=member_name;nG=data_bytes;dpad=hP(data_bytes)
  if fmt=="thin":
   dpad=0
  hdr,vals,renders=lF(name_field,nG,mtime=mtime,uid=uid,
   gid=gid)
  if ei==0:
   mJ=vals;hd=renders;mI=data_bytes;gk=dpad
  split["header_name"]+=128;split["header_mtime"]+=96;split["header_uid"]+=48
  split["header_gid"]+=48;split["header_mode"]+=64;split["header_size"]+=80
  split["header_end_magic"]+=16
  if fmt=="thin":
   split["data_bits"]+=0;split["byte_padding"]+=0
  else:
   split["data_bits"]+=data_bits
   split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
   split["byte_padding"]+=byte_pad
  split["data_padding"]+=8*dpad;fj+=data_bits
  g1+=byte_pad if fmt!="thin"else 0;counts["entry"]+=1
  counts["literal"]+=m;stored=0 if fmt=="thin"else data_bytes
  pz.append((ei,m,fmt,data_mode,m,480,8*(stored+dpad),(byte_pad if
   fmt!="thin"else 0)+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mm+=charge
   elements.append((len(elements)+1,ei,"literal",r7+t+1,1,(x,index[
    x]),charge,mm))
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
  r7+=m
 total=sum(split.values());jh=0 if fmt=="thin"else fj
 if container_mode=="data_only":
  total=jh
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
 header=total-jh
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);oI=len(chunks)
 extra_n=counts.get("extra_member",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  jh,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  oI,"chunk_size":mw or 0,"window":68,"per_chunk":tuple(
  pz),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*((0 if fmt=="thin"else mI)+
  gk),"packed_bytes":(0 if fmt=="thin"else mI)+
  gk,"metadata":{"bytes":total_bytes,"pack":oI,
  "unpack":extra_n,"files":oI+extra_n,"name_bytes":len(member_name
  )},"lit_bits":fj,"rep_bits":g1,"exp_bits":split
  ["data_padding"],"uncomp_bits":split["extra_member"],"files":oI+
  extra_n,"extra_n":extra_n,"archive_blocks":oI+extra_n,"fixed":
  header,"covering_counts":covering_counts,"covered_counts":
  covered_counts,"distinct":distinct,"check":mI,"check_hex":str(
  mI).ljust(10),"data_bytes":mI,"data_padded_bytes":
  mI+gk,"total_bytes":total_bytes,"archive_block":2,
  "trailer":0,"archive_pad_bytes":gk,"subtotal_bytes":
  total_bytes,"dict_bytes":dict_bytes,"header_vals":mJ,
  "header_hex":hd,"trailer_vals":mD,"trailer_hex":
  g9,"magic":"!<thin>"if fmt=="thin"else"!<arch>","namesize":
  len(member_name),"mode":"100644","header_name_padded":60,
  "trailer_padded":8,"member_name":member_name,"end_magic":(0x60,0x0A),
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
fM=(0x52,0x61,0x72,0x21,0x1A,0x07,0x01,0x00)
eR=(0x52,0x61,0x72,0x21,0x1A,0x07,0x00)
def n6(value):
 out=[];value=int(value)
 while True:
  byte=value&0x7F;value>>=7
  if value:
   out.append(byte|0x80)
  else:
   out.append(byte)
   return bytes(out)
def h6(value):
 return len(n6(value))
def lU(data):
 crc=0xFFFFFFFF
 for byte in data:
  crc^=byte
  for _ in range(8):
   crc=(crc>>1)^(0xEDB88320 if crc&1 else 0)
 return crc^0xFFFFFFFF
def lT(fields):
 size=len(fields);body=n6(size)+fields;crc=lU(body)
 return crc.to_bytes(4,"little")+body,crc,size
def e8(solid=False):
 fields=(n6(1)+n6(0)+n6(1 if solid else 0))
 return lT(fields)
def f6():
 fields=(n6(5)+n6(0)+n6(0))
 return lT(fields)
def e7(name,data_bytes,sG=None):
 if sG is None:
  sG=data_bytes
 name_b=name.encode();vals=(2,2,data_bytes,0,sG,32,0,2,len(name_b))
 fields=b"".join(n6(x)for x in vals)+name_b;block,crc,size=lT(fields)
 renders=tuple(tuple(n6(x))for x in vals)+(tuple(name_b),)
 widths=(("crc32",4),("header_size",h6(size)),("type",1),(
  "header_flags",1),("data_size",h6(data_bytes)),("file_flags",
  1),("unpacked_size",h6(sG)),("attributes",1),(
  "compression_info",1),("host_os",1),("name_length",h6(len(
  name_b))),("name",len(name_b)))
 return block,crc,size,vals,renders,widths
def sc(seq,rar4=False,solid=False,extra_block=None,pr=
 "primary",container_mode="primary",data_mode="wlit",mw=None,
 hB=False):
 seq=list(seq);n=len(seq);distinct=h7(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,oi(v))if v else 0
 if mw or hB:
  size=mw or 4096;chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pr=="short":
  member_name="x"
 elif pr=="long":
  member_name="a"*101
 elif pr=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pz=[]
 fj=0;g1=0;mm=0;decoded=[];ok=True;r7=0
 split={"signature":0,"main_header":0,"file_crc":0,"file_header_size":0,
  "file_type":0,"file_header_flags":0,"file_data_size":0,"file_flags":0,
  "file_unpacked":0,"file_attributes":0,"file_compression":0,"file_host":
  0,"file_name_length":0,"file_name":0,"extra_block":0,"data_bits":0,
  "dictionary":0,"byte_padding":0,"end_header":0}
 kx={"recovery":24,"encryption":32,"comment":16}
 extra_n=1 if extra_block else 0
 if extra_block:
  split["extra_block"]+=8*kx[extra_block];counts["extra_member"]+=1
 first={};ur=len(chunks)if hB else 1;pP=7 if rar4 else 8
 ni=13 if rar4 else 8;split["signature"]+=8*pP*ur
 split["main_header"]+=8*ni*ur;split["end_header"]+=64*ur
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pU=(data_bits+7)//8;data_bytes=dict_bytes+pU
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
  directory=pr=="directory";stored=0 if directory else data_bytes
  sG=0 if directory else data_bytes
  block,crc,hsize,vals,renders,widths=e7(member_name,stored,
   sG)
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
  fj+=data_bits;g1+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  pz.append((ei,m,"rar4"if rar4 else"rar5",data_mode,m,8*len(block
   ),8*stored,byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mm+=charge
   elements.append((len(elements)+1,ei,"literal",r7+t+1,1,(x,index[
    x]),charge,mm))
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
  r7+=m
 total=sum(split.values())
 jh=0 if pr=="directory"else fj
 if container_mode=="data_only":
  total=jh
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_signature":
  total-=split["signature"];split["signature"]=0
 elif container_mode=="no_headers":
  oA=("main_header","file_crc","file_header_size","file_type",
   "file_header_flags","file_data_size","file_flags","file_unpacked",
   "file_attributes","file_compression","file_host","file_name_length",
   "file_name","extra_block","end_header")
  total-=sum(split[k]for k in oA)
  for k in oA:
   split[k]=0
 elif container_mode=="no_end":
  total-=split["end_header"];split["end_header"]=0
 header=total-jh
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);oI=len(chunks);total_bytes=total//8
 main_block,main_crc,nk=e8(solid)
 oG,ti,oH=f6()
 return{"total":total,"header":header,"preamble":header,"payload":
  jh,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  oI,"chunk_size":(mw or 4096)if(mw or
  hB)else 0,"window":51,"per_chunk":tuple(pz),"counts":
  counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*first["stored"],"packed_bytes":first["stored"],
  "metadata":{"bytes":total_bytes,"pack":oI,"unpack":extra_n,
  "files":oI+extra_n,"name_bytes":len(member_name)},"lit_bits":
  fj,"rep_bits":g1,"exp_bits":split["extra_block"
  ],"uncomp_bits":split["dictionary"],"files":oI+extra_n,"extra_n"
  :extra_n,"archive_blocks":oI+extra_n,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":first["data_bytes"],"check_hex":tuple(
  n6(first["data_bytes"])),"data_bytes":first["data_bytes"],
  "data_padded_bytes":first["stored"],"total_bytes":total_bytes,
  "archive_block":2+oI+extra_n+(2*(ur-1)if hB else
  0),"trailer":8,"archive_pad_bytes":0,"subtotal_bytes":total_bytes,
  "dict_bytes":dict_bytes,"header_vals":first["vals"]+(first["hsize"],
  first["crc"],1 if solid else 0,main_crc,nk,ti,oH),
  "header_hex":first["renders"],"trailer_vals":(5,0,0,oH,ti),
  "trailer_hex":tuple(tuple(n6(x))for x in(5,0,0)),"magic":
  eR if rar4 else fM,"namesize":len(member_name)
  ,"mode":32,"header_name_padded":first["block_bytes"],"trailer_padded":8
  ,"member_name":member_name,"end_magic":(5,0,0),"fields":first["widths"]
  ,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
fF=tuple(b"MSCF")
def qz(value):
 return int(value).to_bytes(2,"little")
def qA(value):
 return int(value).to_bytes(4,"little")
def qS(seq,hF=0,reserved_area=False,pB=False,
 set_id=0,oX=0,pr="primary",container_mode="primary",
 data_mode="wlit",mw=None,kC=None,block_size=32768):
 seq=list(seq);n=len(seq);distinct=h7(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,oi(v))if v else 0
 size=mw or kC
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pr=="short":
  member_name="x"
 elif pr=="long":
  member_name="a"*101
 elif pr=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 directory=pr=="directory";files=len(chunks)
 folders=files if kC else 1
 kt=12 if reserved_area else 24 if pB else 0
 extra_n=1 if reserved_area else 2 if pB else 0
 flags=0x0004 if reserved_area else 0x0003 if pB else 0
 coff_files=36+kt+8*folders;iC=16+len(member_name)+1
 data_start=coff_files+iC*files;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();pz=[];mc=[];fj=0
 g1=0;mm=0;decoded=[];ok=True;r7=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pU=(data_bits+7)//8;data_bytes=dict_bytes+pU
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
  mc.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"blocks":blocks,"byte_pad":byte_pad,"payload":payload}
   )
  fj+=data_bits;g1+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  pz.append((ei,m,"cab",data_mode,m,8*iC,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mm+=charge
   elements.append((len(elements)+1,ei,"literal",r7+t+1,1,(x,index[
    x]),charge,mm))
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
  r7+=m
 total_blocks=sum(r["blocks"]for r in mc)
 jt=sum(r["stored"]for r in mc)
 total_bytes=data_start+jt+8*total_blocks;folder_starts=[]
 cursor=data_start
 if kC:
  for row in mc:
   folder_starts.append(cursor);cursor+=8*row["blocks"]+row["stored"]
 else:
  folder_starts=[data_start]
 c7=[r["blocks"]for r in mc]if kC else[
  total_blocks]
 split={"cfheader_signature":32,"cfheader_reserved1":32,
  "cfheader_cb_cabinet":32,"cfheader_reserved2":32,"cfheader_coff_files":
  32,"cfheader_reserved3":32,"cfheader_version_minor":8,
  "cfheader_version_major":8,"cfheader_c_folders":16,"cfheader_c_files":
  16,"cfheader_flags":16,"cfheader_set_id":16,"cfheader_i_cabinet":16,
  "reserved_area":8*12 if reserved_area else 0,"prev_next_strings":8*24
  if pB else 0,"cffolder_coff_cab_start":32*folders,
  "cffolder_c_cf_data":16*folders,"cffolder_type_compress":16*folders,
  "cffile_cb_file":32*files,"cffile_uoff_folder_start":32*files,
  "cffile_i_folder":16*files,"cffile_date":16*files,"cffile_time":16*
  files,"cffile_attribs":16*files,"cffile_name":8*len(member_name)*files,
  "cffile_nul":8*files,"extra_entry":0,"cfdata_headers":64*total_blocks,
  "data_bits":0 if directory else fj,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":g1}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());jh=0 if directory else fj
 if container_mode=="data_only":
  total=jh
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
 header=total-jh
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=mc[0]
 kA=min(block_size,first["stored"])
 archive_blocks=1+folders+files+total_blocks
 header_vals=(0,total_bytes,0,coff_files,0,3,1,folders,files,flags,set_id
  ,oX,folder_starts[0],total_blocks,hF,first["stored"],
  0,0,0x0021,0,0x20)
 header_hex=(tuple(b"MSCF"),tuple(qA(total_bytes)),tuple(qA(
  coff_files)),tuple(qA(folder_starts[0])),tuple(qz(
  total_blocks)),tuple(qz(hF)),tuple(qA(first[
  "stored"])),tuple(member_name.encode()),(0,))
 fields=(("cfheader",36),("cffolder",8),("cffile_fixed",16),("name",len(
  member_name)),("nul",1),("cfdata_header",8))
 return{"total":total,"header":header,"preamble":header,"payload":
  jh,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":block_size,"per_chunk":tuple(pz)
  ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jt,"packed_bytes":jt,"metadata":{
  "bytes":total_bytes,"pack":folders,"unpack":total_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":fj,"rep_bits":
  g1,"exp_bits":split["reserved_area"]+split[
  "prev_next_strings"],"uncomp_bits":split["dictionary"],"files":files,
  "extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(qA(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  jt,"total_bytes":total//8,"trailer":8,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0,kA,kA,first["blocks"]),
  "trailer_hex":(tuple(qA(0)),tuple(qz(kA)),tuple(
  qz(kA))),"magic":fF,"namesize":len(
  member_name),"mode":0x20,"header_name_padded":iC,
  "trailer_padded":8,"member_name":member_name,"end_magic":(hF
  ,flags,coff_files),"fields":fields,"decode_ok":ok,"covered":len(decoded
  ),"consumed":total if ok else 0,"trailing":0,"folders":folders,
  "folder_starts":tuple(folder_starts),"folder_blocks":tuple(
  c7),"data_start":data_start,"coff_files":coff_files,
  "total_blocks":total_blocks}
sQ=(0x60,0xEA)
def qx(value):
 return int(value).to_bytes(2,"little")
def qy(value):
 return int(value).to_bytes(4,"little")
def qw(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def qM(seq,method=0,oN=None,extended=False,ff=0
 ,file_comment=0,pr="primary",container_mode="primary",data_mode=
 "wlit",mw=None):
 seq=list(seq);n=len(seq);distinct=h7(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,oi(v))if v else 0
 size=mw
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pr=="short":
  member_name="x"
 elif pr=="long":
  member_name="a"*101
 elif pr=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 il="identifiers.arj";directory=pr=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);nj={"volume":0x04,"chapter":0x08}.get(oN,0)
 file_flags=0x01 if oN=="garble"else 0
 extra_n=((1 if extended else 0)+(1 if ff else 0)+(1 if
  file_comment else 0))
 main_block=(34+len(il)+1+ff+1+4+2+(16 if extended
  else 0))
 file_block=(34+len(member_name)+1+file_comment+1+4+2);elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();pz=[];mc=[];fj=0
 g1=0;mm=0;decoded=[];ok=True;r7=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pU=(data_bits+7)//8;data_bytes=dict_bytes+pU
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
  mc.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  fj+=data_bits;g1+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  pz.append((ei,m,"arj",data_mode,m,8*file_block,8*stored,byte_pad
   if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mm+=charge
   elements.append((len(elements)+1,ei,"literal",r7+t+1,1,(x,index[
    x]),charge,mm))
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
  r7+=m
 jt=sum(r["stored"]for r in mc)
 total_bytes=main_block+files*file_block+jt+4
 split={"main_header_id":16,"main_basic_size":16,"main_first_size":8,
  "main_archiver_version":8,"main_min_version":8,"main_host_os":8,
  "main_arj_flags":8,"main_security_version":8,"main_file_type":8,
  "main_reserved":8,"main_time_created":32,"main_time_modified":32,
  "main_archive_size":32,"main_security_offset":32,"main_filespec_pos":16
  ,"main_security_length":16,"main_encryption_version":8,
  "main_last_chapter":8,"main_name":8*len(il),"main_name_nul":8
  ,"main_comment":8*ff,"main_comment_nul":8,"main_crc":32,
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
  directory else fj,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":g1,
  "end_marker_id":16,"end_marker_size":16}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());jh=0 if directory else fj
 if container_mode=="data_only":
  total=jh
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
 header=total-jh
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=mc[0];archive_blocks=files+2
 nh=(qx(0xEA60)+qx(30)+bytes([30,11,1,2,nj,0,
  2,0])+qy(0)+qy(0)+qy(total_bytes)+qy(0)+
  qx(0)+qx(0)+bytes([0,0]))
 assert len(nh)==34
 main_crc=qw(nh+il.encode()+b"\x00"+b"c"*
  ff+b"\x00")
 mF=(qx(0xEA60)+qx(30)+bytes([30,11,1,2,file_flags,
  method,1 if directory else 0,0])+qy(0)+qy(first["stored"])+
  qy(first["stored"])+qy(qw(first["payload"]))+qx
  (0)+qx(0x20)+qx(0))
 assert len(mF)==34
 file_crc=qw(mF+member_name.encode()+b"\x00"+b"c"*
  file_comment+b"\x00")
 header_vals=(0xEA60,30,30,11,1,2,nj,0,2,0,0,0,total_bytes,0,0,0,
  0,0,main_crc,16 if extended else 0,0xEA60,30,30,11,1,2,file_flags,
  method,1 if directory else 0,0,0,first["stored"],first["stored"],
  qw(first["payload"]),0,0x20,0,file_crc,0)
 header_hex=(tuple(nh),tuple(il.encode()),(0,),tuple(
  qy(main_crc)),tuple(mF),tuple(member_name.encode()),(0,),
  tuple(qy(file_crc)),tuple(qx(0xEA60)+qx(0)))
 fields=(("main_header",main_block),("file_header",file_block),(
  "end_marker",4))
 return{"total":total,"header":header,"preamble":header,"payload":
  jh,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":114,"per_chunk":tuple(pz),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jt,"packed_bytes":jt,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":fj,"rep_bits":
  g1,"exp_bits":split["main_comment"]+split["file_comment"]+
  split["main_extended_data"],"uncomp_bits":split["dictionary"],"files":
  files,"extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(qy(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  jt,"total_bytes":total//8,"trailer":4,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0xEA60,0,method,nj,file_flags),"trailer_hex":(
  tuple(qx(0xEA60)),tuple(qx(0)),tuple(qy(main_crc))),
  "magic":sQ,"namesize":len(member_name),"mode":0x20,
  "header_name_padded":file_block,"trailer_padded":4,"member_name":
  member_name,"end_magic":(method,nj,file_flags),"fields":fields,
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0,"main_block":main_block,"file_block":file_block,"main_crc"
  :main_crc,"file_crc":file_crc}
jF="-lh0-"
def qE(value):
 return int(value).to_bytes(2,"little")
def qF(value):
 return int(value).to_bytes(4,"little")
def lP(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def gO(mode):
 if mode=="extended16":
  return bytes(16)
 if mode=="directory":
  return b"\x02identifiers/\x00"
 if mode=="comment16":
  return b"\x3f"+b"c"*16+b"\x00"
 return b""
def rz(seq,method="-lh0-",level=1,g7=None,pr=
 "primary",container_mode="primary",data_mode="wlit",mw=None):
 seq=list(seq);n=len(seq);distinct=h7(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,oi(v))if v else 0
 size=mw
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pr=="short":
  member_name="x"
 elif pr=="long":
  member_name="a"*101
 elif pr=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 directory=pr=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extended_data=gO(g7)
 extra_n=1 if g7 else 0
 if level==0:
  header_block=22+len(member_name)
 elif level==2:
  header_block=28+len(member_name)
 else:
  header_block=27+len(member_name)
 header_block+=len(extended_data)
 dV=(20+len(member_name)if level==0 else 25+len(
  member_name))
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pz=[]
 mc=[];fj=0;g1=0;mm=0;decoded=[];ok=True
 r7=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pU=(data_bits+7)//8;data_bytes=dict_bytes+pU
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
  mc.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  fj+=data_bits;g1+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  pz.append((ei,m,"lha",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mm+=charge
   elements.append((len(elements)+1,ei,"literal",r7+t+1,1,(x,index[
    x]),charge,mm))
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
  r7+=m
 jt=sum(r["stored"]for r in mc)
 total_bytes=files*header_block+jt+1;tq=0 if level==0 else 1
 split={"header_size":(16 if level==2 else 8)*files,"header_checksum":8*
  files,"method_id":40*files,"compressed_size":32*files,"original_size":
  32*files,"timestamp":32*files,"file_attribute":8*files,"level":8*files,
  "filename_length":8*files,"filename":8*len(member_name)*files,"crc16":
  16*tq*files,"os_id":8*tq*files,"extended_size":16*tq*
  files,"extended_data":8*len(extended_data)*files,"extra_entry":0,
  "data_bits":0 if directory else fj,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":g1,"end_marker":8}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());jh=0 if directory else fj
 if container_mode=="data_only":
  total=jh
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
 header=total-jh
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=mc[0];archive_blocks=files+1
 crc16=lP(first["payload"])
 body=(method.encode()+qF(first["stored"])+qF(first["stored"]
  )+qF(0)+bytes([0x20,level,len(member_name)])+member_name.encode()
  )
 if level:
  body+=(qE(crc16)+b"U"+qE(len(extended_data)))
 assert len(body)==dV;checksum=sum(body)%256
 nG=(qE(dV)if level==2 else bytes([
  dV]))
 header_bytes=(nG+bytes([checksum])+body+extended_data)
 assert len(header_bytes)==header_block
 header_vals=(dV,checksum,method,first["stored"],first[
  "stored"],0,0x20,level,len(member_name),crc16 if level else 0,0x55 if
  level else 0,len(extended_data)if level else 0,total_bytes,files,
  header_block,1)
 header_hex=(tuple(nG),(checksum,),tuple(method.encode()),tuple(
  qF(first["stored"])),tuple(member_name.encode()),tuple(qE(
  crc16)),(0x55,)if level else(),tuple(qE(len(extended_data))),(0,)
  )
 fields=(("header",header_block),("end_marker",1))
 return{"total":total,"header":header,"preamble":header,"payload":
  jh,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":39,"per_chunk":tuple(pz),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jt,"packed_bytes":jt,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":fj,"rep_bits":
  g1,"exp_bits":split["extended_data"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(method.encode()),"data_bytes":first["data_bytes"],
  "data_padded_bytes":jt,"total_bytes":total//8,"trailer":1,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,level,len(
  extended_data),files),"trailer_hex":((0,),tuple(method.encode()),tuple(
  qE(crc16))),"magic":tuple(method.encode()),"namesize":len(
  member_name),"mode":0x20,"header_name_padded":header_block,
  "trailer_padded":1,"member_name":member_name,"end_magic":(method,level,
  len(extended_data)),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "header_checksum":checksum,"crc16":crc16,"header_bytes":header_bytes}
jB=2
jA=0x1A
def qu(value):
 return int(value).to_bytes(2,"little")
def qv(value):
 return int(value).to_bytes(4,"little")
def lG(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def qL(seq,method=2,pr="primary",container_mode="primary",
 data_mode="wlit",mw=None):
 seq=list(seq);n=len(seq);distinct=h7(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,oi(v))if v else 0
 size=mw
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pr=="short":
  member_name="x"
 elif pr=="long13":
  member_name="a"*13
 elif pr=="truncated":
  member_name=("a"*101)[:13]
 elif pr=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 mE=member_name[:13];tO=13-len(mE)
 directory=pr=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=29;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();pz=[];mc=[];fj=0
 g1=0;mm=0;decoded=[];ok=True;r7=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pU=(data_bits+7)//8;data_bytes=dict_bytes+pU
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
  mc.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  fj+=data_bits;g1+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  pz.append((ei,m,"arc",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mm+=charge
   elements.append((len(elements)+1,ei,"literal",r7+t+1,1,(x,index[
    x]),charge,mm))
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
  r7+=m
 jt=sum(r["stored"]for r in mc)
 total_bytes=files*header_block+jt+2
 split={"marker":8*files,"method":8*files,"filename":8*len(mE)*
  files,"nul_padding":8*tO*files,"compressed_size":32*files,
  "dos_date":16*files,"dos_time":16*files,"crc16":16*files,
  "original_size":32*files,"extra_entry":0,"data_bits":0 if directory
  else fj,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":g1,
  "end_marker":16}
 total=sum(split.values());jh=0 if directory else fj
 if container_mode=="data_only":
  total=jh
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
 header=total-jh
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=mc[0];archive_blocks=files+1
 crc16=lG(first["payload"]);field=mE.encode()+bytes(tO)
 assert len(field)==13
 header_bytes=(bytes([0x1A,method])+field+qv(first["stored"])+
  qu(0x0021)+qu(0)+qu(crc16)+qv(first["stored"]))
 assert len(header_bytes)==header_block;checksum=crc16
 header_vals=(0x1A,method,mE,first["stored"],0x0021,0,crc16,first
  ["stored"],total_bytes,files,header_block,2,len(mE),tO,13,
  method)
 header_hex=((0x1A,),(method,),tuple(field),tuple(qv(first["stored"
  ])),tuple(qu(0x0021)),tuple(qu(crc16)),tuple(qv(first
  ["stored"])),(0x1A,0),(13,))
 fields=(("header",header_block),("end_marker",2))
 return{"total":total,"header":header,"preamble":header,"payload":
  jh,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":31,"per_chunk":tuple(pz),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jt,"packed_bytes":jt,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":fj,"rep_bits":
  g1,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":jt,"total_bytes":total//8,"trailer":2,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0x1A,0,method,tO,files),
  "trailer_hex":((0x1A,0),tuple(field),tuple(qu(crc16))),"magic":(
  0x1A,method),"namesize":len(mE),"mode":method,
  "header_name_padded":header_block,"trailer_padded":2,"member_name":
  member_name,"end_magic":(method,len(mE),tO),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc16":
  crc16,"header_bytes":header_bytes}
jH=0
qp=0xFDC4A7DC
def qI(value):
 return int(value).to_bytes(2,"little")
def qJ(value):
 return int(value).to_bytes(4,"little")
def lX(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def lY(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def sO(seq,method=0,pr="primary",container_mode="primary",
 data_mode="wlit",mw=None,ff=0,g5=0,
 uq=0,deleted=0):
 seq=list(seq);n=len(seq);distinct=h7(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,oi(v))if v else 0
 size=mw
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pr=="short":
  member_name="x"
 elif pr=="long13":
  member_name="a"*13
 elif pr=="truncated":
  member_name=("a"*101)[:13]
 else:
  member_name="identifiers"
 mE=member_name[:13];tO=13-len(mE);directory=False;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks)
 extra_n=((1 if ff else 0)+(1 if g5 else 0)+(1 if
  uq else 0))
 header_block=56;archive_block_bytes=34;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();pz=[];mc=[];fj=0
 g1=0;mm=0;decoded=[];ok=True;r7=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pU=(data_bits+7)//8;data_bytes=dict_bytes+pU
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
  mc.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  fj+=data_bits;g1+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  pz.append((ei,m,"zoo",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mm+=charge
   elements.append((len(elements)+1,ei,"literal",r7+t+1,1,(x,index[
    x]),charge,mm))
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
  r7+=m
 jt=sum(r["stored"]for r in mc)
 kt=ff+files*(g5+uq)
 total_bytes=archive_block_bytes+ff+files*header_block+kt\
  -ff+jt
 split={"archive_tag":32,"first_offset":32,"zero":32,"major_version":8,
  "minor_version":8,"archive_comment_offset":32,"archive_comment_length":
  16,"reserved":96,"archive_padding":16,"entry_tag":32*files,
  "next_offset":32*files,"entry_offset":32*files,"dos_date":16*files,
  "dos_time":16*files,"crc16":16*files,"original_size":32*files,
  "compressed_size":32*files,"entry_major":8*files,"entry_minor":8*files,
  "deleted":8*files,"structure":8*files,"entry_comment_offset":32*files,
  "entry_comment_length":16*files,"filename":8*len(mE)*files,
  "nul_padding":8*tO*files,"variable_dir_length":8*files,"timezone":
  8*files,"crc32":32*files,"entry_padding":8*files,"extra_entry":8*
  kt,"data_bits":0 if directory else fj,
  "dictionary":8*dict_bytes if data_mode=="dictionary"and not directory
  else 0,"byte_padding":g1}
 total=sum(split.values());jh=0 if directory else fj
 ik=tuple(k for k in split if k in("archive_tag","first_offset"
  ,"zero","major_version","minor_version","archive_comment_offset",
  "archive_comment_length","reserved","archive_padding"))
 mv=tuple(k for k in split if k not in ik and k not in(
  "extra_entry","data_bits","dictionary","byte_padding"))
 if container_mode=="data_only":
  total=jh
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in ik)
  for k in ik:
   split[k]=0
 elif container_mode=="no_entry_header":
  total-=sum(split[k]for k in mv)
  for k in mv:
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
 header=total-jh
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=mc[0];archive_blocks=files+1
 crc16=lX(first["payload"]);field=mE.encode()+bytes(tO)
 assert len(field)==13;first_offset=archive_block_bytes+ff;offsets=[]
 pos=first_offset
 for r in mc:
  offsets.append(pos);pos+=header_block+uq+g5+r["stored"]
 assert pos==total_bytes,(pos,total_bytes);crc16=lX(first["payload"])
 crc32=lY(first["payload"])
 cZ=archive_block_bytes if ff else 0
 dQ=(offsets[0]+header_block+uq if g5 else
  0)
 next_offset=offsets[1]if files>1 else 0
 g0=(qJ(qp)+qJ(first_offset)+qJ(0)+
  bytes([2,10])+qJ(cZ)+qI(ff)+
  bytes(12)+bytes(2))
 assert len(g0)==34
 ko=(qJ(qp)+qJ(next_offset)+qJ(offsets[0
  ])+qI(0x0021)+qI(0)+qI(crc16)+qJ(first["stored"
  ])+qJ(first["stored"])+bytes([2,10,deleted,0])+qJ(
  dQ)+qI(g5)+field+bytes([uq,0])+
  qJ(crc32)+bytes(1))
 assert len(ko)==header_block;header_bytes=g0+ko
 checksum=crc16
 header_vals=(qp,first_offset,0,2,10,cZ,
  ff,12,qp,next_offset,offsets[0],0x0021,0,crc16,first
  ["stored"],first["stored"],2,10,deleted,0,dQ,
  g5,mE,uq,0,crc32,total_bytes,files,
  archive_block_bytes,header_block,len(mE),tO,13,method)
 header_hex=(tuple(qJ(qp)),tuple(qJ(first_offset)),
  tuple(qJ(0)),(2,),(10,),tuple(qJ(cZ)),
  tuple(qI(ff)),tuple(bytes(12)),tuple(bytes(2)),tuple
  (qJ(qp)),tuple(qJ(next_offset)),tuple(qJ(
  offsets[0])),tuple(qI(0x0021)),tuple(qI(0)),tuple(qI(
  crc16)),tuple(qJ(first["stored"])),tuple(qJ(first["stored"]
  )),(2,),(10,),(deleted,),(0,),tuple(qJ(dQ)),tuple(
  qI(g5)),tuple(field),(uq,),(0,),tuple(qJ(
  crc32)),tuple(bytes(1)))
 fields=(("archive_header",archive_block_bytes),("entry_header",
  header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  jh,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":90,"per_chunk":tuple(pz),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jt,"packed_bytes":jt,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":fj,"rep_bits":
  g1,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":jt,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,deleted,tO,files)
  ,"trailer_hex":((0,),tuple(field),tuple(qI(crc16))),"magic":(
  qp,),"namesize":len(mE),"mode":method,
  "header_name_padded":header_block,"trailer_padded":0,"member_name":
  member_name,"end_magic":(method,len(mE),tO),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc32":
  crc32,"archive_block_bytes":archive_block_bytes,"first_offset":
  first_offset,"offsets":tuple(offsets),"crc16":crc16,"header_bytes":
  header_bytes}
lA=b"PACK"
def qG(value):
 return int(value).to_bytes(4,"little")
def r5(seq,pr="primary",container_mode="primary",data_mode=
 "wlit",mw=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=h7(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,oi(v))if v else 0
 size=mw
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pr=="short":
  member_name="x"
 elif pr=="long56":
  member_name="a"*56
 elif pr=="truncated":
  member_name=("a"*101)[:56]
 else:
  member_name="identifiers"
 mE=member_name[:56];tO=56-len(mE);dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=64;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pz=[]
 mc=[];fj=0;g1=0;mm=0;decoded=[];ok=True
 r7=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pU=(data_bits+7)//8;data_bytes=dict_bytes+pU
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
  mc.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  fj+=data_bits;g1+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  pz.append((ei,m,"pak",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mm+=charge
   elements.append((len(elements)+1,ei,"literal",r7+t+1,1,(x,index[
    x]),charge,mm))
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
  r7+=m
 jt=sum(r["stored"]for r in mc);kt=0
 total_bytes=archive_block_bytes+jt+files*header_block
 split={"magic":32,"directory_offset":32,"directory_length":32,"filename"
  :8*len(mE)*files,"nul_padding":8*tO*files,"file_offset":32
  *files,"file_length":32*files,"extra_entry":0,"data_bits":
  fj,"dictionary":8*dict_bytes if data_mode=="dictionary"
  else 0,"byte_padding":g1}
 total=sum(split.values());jh=fj
 ik=("magic","directory_offset","directory_length")
 mv=("filename","nul_padding","file_offset","file_length")
 if container_mode=="data_only":
  total=jh
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in ik)
  for k in ik:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in mv)
  for k in mv:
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
 header=total-jh
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=mc[0];archive_blocks=files+1
 field=mE.encode()+bytes(tO);assert len(field)==56
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in mc:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in mc:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 g0=(lA+qG(dir_offset)+qG(dir_length))
 assert len(g0)==12
 ko=(field+qG(offsets[0])+qG(first["stored"]))
 assert len(ko)==header_block;header_bytes=g0+ko
 header_vals=("PACK",dir_offset,dir_length,mE,offsets[0],first[
  "stored"],total_bytes,files,archive_block_bytes,header_block,len(
  mE),tO,56,0,layout,data_mode)
 header_hex=(tuple(lA),tuple(qG(dir_offset)),tuple(qG
  (dir_length)),tuple(field),tuple(qG(offsets[0])),tuple(qG(
  first["stored"])))
 fields=(("archive_header",archive_block_bytes),("directory",header_block
  ))
 return{"total":total,"header":header,"preamble":header,"payload":
  jh,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":76,"per_chunk":tuple(pz),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jt,"packed_bytes":jt,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":fj,"rep_bits":
  g1,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":jt,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,tO,files),
  "trailer_hex":((0,),tuple(field)),"magic":("PACK",),"namesize":len(
  mE),"mode":0,"header_name_padded":header_block,"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(mE),tO),
  "fields":fields,"decode_ok":ok,"covered":len(decoded),"consumed":total
  if ok else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"crc32":0,"archive_block_bytes":
  archive_block_bytes,"dir_offset":dir_offset,"dir_length":dir_length,
  "offsets":tuple(offsets),"header_bytes":header_bytes}
lC=b"PWAD"
def qH(value):
 return int(value).to_bytes(4,"little")
def sI(seq,pr="primary",ng="primary",container_mode=
 "primary",data_mode="wlit",mw=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=h7(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,oi(v))if v else 0
 size=mw
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pr=="short":
  member_name="X"
 elif pr=="lower":
  member_name="identifi"
 elif pr=="truncated":
  member_name="identifiers".upper()[:8]
 else:
  member_name="IDENTIFI"
 mE=member_name[:8];tO=8-len(mE)
 magic=b"IWAD"if ng=="iwad"else lC;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pz=[]
 mc=[];fj=0;g1=0;mm=0;decoded=[];ok=True
 r7=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pU=(data_bits+7)//8;data_bytes=dict_bytes+pU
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
  mc.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  fj+=data_bits;g1+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  pz.append((ei,m,"wad",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mm+=charge
   elements.append((len(elements)+1,ei,"literal",r7+t+1,1,(x,index[
    x]),charge,mm))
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
  r7+=m
 jt=sum(r["stored"]for r in mc);kt=0
 total_bytes=archive_block_bytes+jt+files*header_block
 split={"magic":32,"numlumps":32,"infotableofs":32,"filepos":32*files,
  "size":32*files,"name_field":8*len(mE)*files,"nul_padding":8*
  tO*files,"extra_entry":0,"data_bits":fj,"dictionary":
  8*dict_bytes if data_mode=="dictionary"else 0,"byte_padding":
  g1}
 total=sum(split.values());jh=fj
 ik=("magic","numlumps","infotableofs")
 mv=("filepos","size","name_field","nul_padding")
 if container_mode=="data_only":
  total=jh
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in ik)
  for k in ik:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in mv)
  for k in mv:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_filepos_size":
  drop=("filepos","size");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-jh
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=mc[0];archive_blocks=files+1
 field=mE.encode()+bytes(tO);assert len(field)==8
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in mc:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in mc:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 g0=(magic+qH(files)+qH(dir_offset))
 assert len(g0)==12
 ko=(qH(offsets[0])+qH(first["stored"])+field)
 assert len(ko)==header_block;header_bytes=g0+ko
 header_vals=(magic.decode(),files,dir_offset,mE,offsets[0],first
  ["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  mE),tO,8,0,layout,data_mode)
 header_hex=(tuple(magic),tuple(qH(files)),tuple(qH(
  dir_offset)),tuple(qH(offsets[0])),tuple(qH(first["stored"]
  )),tuple(field))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  jh,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":28,"per_chunk":tuple(pz),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jt,"packed_bytes":jt,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":fj,"rep_bits":
  g1,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":jt,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,tO,files),
  "trailer_hex":((0,),tuple(field)),"magic":(magic.decode(),),"namesize":
  len(mE),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  mE),tO),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
fH=b"KenSilverman"
def qB(value):
 return int(value).to_bytes(4,"little")
def rl(seq,pr="primary",su="primary",container_mode=
 "primary",data_mode="wlit",mw=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=h7(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,oi(v))if v else 0
 size=mw
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pr=="short":
  member_name="X.DAT"
 elif pr=="lower":
  member_name="identifi.dat"
 elif pr=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFI.DAT"
 mE=member_name[:12];tO=12-len(mE)
 signature=b"kensilverman"if su=="lower_sig"else fH;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=16;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pz=[]
 mc=[];fj=0;g1=0;mm=0;decoded=[];ok=True
 r7=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pU=(data_bits+7)//8;data_bytes=dict_bytes+pU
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
  mc.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  fj+=data_bits;g1+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  pz.append((ei,m,"grp",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mm+=charge
   elements.append((len(elements)+1,ei,"literal",r7+t+1,1,(x,index[
    x]),charge,mm))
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
  r7+=m
 jt=sum(r["stored"]for r in mc);kt=0
 total_bytes=archive_block_bytes+jt+files*header_block
 split={"signature":96,"numfiles":32,"name_field":8*len(mE)*files
  ,"nul_padding":8*tO*files,"size":32*files,"extra_entry":0,
  "data_bits":fj,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":g1}
 total=sum(split.values());jh=fj
 ik=("signature","numfiles");mv=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=jh
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in ik)
  for k in ik:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in mv)
  for k in mv:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-jh
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=mc[0];archive_blocks=files+1
 field=mE.encode()+bytes(tO);assert len(field)==12
 if layout=="dir_after":
  offsets=[];pos=16
  for r in mc:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=16;offsets=[];pos=16+files*header_block
  for r in mc:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 g0=(signature+qB(files));assert len(g0)==16
 ko=(field+qB(first["stored"]));assert len(ko)==header_block
 header_bytes=g0+ko
 header_vals=(signature.decode(),files,dir_offset,mE,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  mE),tO,12,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(qB(files)),tuple(qB(
  dir_offset)),tuple(field),tuple(qB(first["stored"])),tuple(
  qB(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  jh,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":32,"per_chunk":tuple(pz),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jt,"packed_bytes":jt,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":fj,"rep_bits":
  g1,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":jt,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,tO,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(mE),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  mE),tO),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
fJ=b"DHF"
def qC(value):
 return int(value).to_bytes(4,"little")
def ro(seq,pr="primary",su="primary",container_mode=
 "primary",data_mode="wlit",mw=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=h7(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,oi(v))if v else 0
 size=mw
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pr=="short":
  member_name="X.DAT"
 elif pr=="lower":
  member_name="identifiers.d"
 elif pr=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFIERS.D"
 mE=member_name[:13];tO=13-len(mE)
 signature=b"dhf"if su=="lower_sig"else fJ;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=17;archive_block_bytes=7;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pz=[]
 mc=[];fj=0;g1=0;mm=0;decoded=[];ok=True
 r7=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pU=(data_bits+7)//8;data_bytes=dict_bytes+pU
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
  mc.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  fj+=data_bits;g1+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  pz.append((ei,m,"hog",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mm+=charge
   elements.append((len(elements)+1,ei,"literal",r7+t+1,1,(x,index[
    x]),charge,mm))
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
  r7+=m
 jt=sum(r["stored"]for r in mc);kt=0
 total_bytes=archive_block_bytes+jt+files*header_block
 split={"signature":24,"numfiles":32,"name_field":8*len(mE)*files
  ,"nul_padding":8*tO*files,"size":32*files,"extra_entry":0,
  "data_bits":fj,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":g1}
 total=sum(split.values());jh=fj
 ik=("signature","numfiles");mv=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=jh
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in ik)
  for k in ik:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in mv)
  for k in mv:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-jh
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=mc[0];archive_blocks=files+1
 field=mE.encode()+bytes(tO);assert len(field)==13
 if layout=="dir_after":
  offsets=[];pos=7
  for r in mc:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=7;offsets=[];pos=7+files*header_block
  for r in mc:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 g0=(signature+qC(files));assert len(g0)==7
 ko=(field+qC(first["stored"]));assert len(ko)==header_block
 header_bytes=g0+ko
 header_vals=(signature.decode(),files,dir_offset,mE,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  mE),tO,13,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(qC(files)),tuple(qC(
  dir_offset)),tuple(field),tuple(qC(first["stored"])),tuple(
  qC(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  jh,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":24,"per_chunk":tuple(pz),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jt,"packed_bytes":jt,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":fj,"rep_bits":
  g1,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":jt,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,tO,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(mE),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  mE),tO),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
jE=b"(This file must be converted with BinHex 4.0)"
gF=("!\"#$%&'()*+,-012345689@ABCDEFGHIJKLMN"
 "PQRSTUVXYZ[`abcdefhijklmpqr")
assert len(gF)==64
assert len(jE)==45
def lL(data):
 crc=0
 for byte in data:
  crc^=byte<<8
  for _ in range(8):
   crc=((crc<<1)^0x1021)&0xFFFF if crc&0x8000 else(crc<<1)&0xFFFF
 return crc
def eZ(data):
 out=bytearray();escaped=0
 for byte in data:
  out.append(byte)
  if byte==0x90:
   out.append(0);escaped+=1
 return bytes(out),escaped
def hW(data):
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
def lM(data,so):
 out=bytearray();i=0
 while i<len(data):
  byte=data[i]
  if byte==0x90:
   if i+1>=len(data):
    return None
   nxt=data[i+1]
   if nxt==0:
    out.append(0x90);i+=2
   elif so and out:
    out.extend([out[-1]]*nxt);i+=2
   else:
    return None
  else:
   out.append(byte);i+=1
 return bytes(out)
def rp(seq,jX="primary",line_mode="lf",wrap=64,pr=
 "primary",p1="primary",hx="empty",sn="escape",
 container_mode="primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=h7(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,oi(v))if v else 0
 if pr=="short":
  member_name="X.DAT"
 elif pr=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 pZ="BINA"if p1=="bina_muse"else"TEXT"
 s7="MUSE"if p1=="bina_muse"else"????";dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pU=(data_bits+7)//8;data_bytes=dict_bytes+pU
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pU*8-data_bits)).to_bytes(pU,"big")if pU else b""
  else:
   sym=bytes(pU)
  payload=dictionary+sym;byte_pad=pU*8-data_bits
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
 sh=payload if hx=="copy"else b"";name_bytes=member_name.encode()
 mT=(bytes([len(name_bytes)])+name_bytes+bytes([0])+pZ.
  encode()+s7.encode()+(0).to_bytes(2,"big")+data_bytes.to_bytes(4,
  "big")+len(sh).to_bytes(4,"big"))
 mP=lL(mT);q3=lL(payload)
 jl=lL(sh);header=mT+mP.to_bytes(2,"big")
 assert len(header)==22+len(name_bytes)
 if container_mode=="no_header":
  binary=(payload+q3.to_bytes(2,"big")+sh+jl.
   to_bytes(2,"big"))
 elif container_mode=="no_crcs":
  binary=mT+payload+sh
 else:
  binary=(header+payload+q3.to_bytes(2,"big")+sh+jl
   .to_bytes(2,"big"))
 ix=len(binary)
 if sn=="run":
  rle,escaped=hW(binary)
 else:
  rle,escaped=eZ(binary)
 pK=len(rle);encoded_chars=(8*pK+5)//6
 r4=encoded_chars*6-8*pK
 acc=int.from_bytes(rle,"big")<<r4 if pK else 0;chars=[]
 for pos in range(encoded_chars):
  shift=6*(encoded_chars-1-pos);chars.append(gF[(acc>>shift)&63])
 th="".join(chars).encode();assert len(th)==encoded_chars
 width=wrap if wrap else max(1,encoded_chars)
 lines=[th[i:i+width]for i in range(0,encoded_chars,width)]or[b""]
 m3=len(lines)if encoded_chars else 0
 if not encoded_chars:
  lines=[]
 eol=b"\r\n"if line_mode=="crlf"else b"\n";banner=jE
 if jX in("no_banner","banner_excluded"):
  jY=b"";jW=0;gd=0
 elif jX=="banner_no_lf":
  jY=banner;jW=8*len(banner);gd=0
 else:
  jY=banner+eol;jW=8*len(banner);gd=8*len(eol)
 if jX=="colons_lfs_excluded":
  text=banner+th
  split={"banner":jW,"banner_lf":0,"opening_colon":0,
   "encoded_chars":8*encoded_chars,"line_lfs":0,"closing_colon":0,
   "final_lf":0}
 else:
  body=eol.join(lines)
  if lines:
   body+=eol
  text=(jY+b":"+body+b":"+eol)
  split={"banner":jW,"banner_lf":gd,"opening_colon":
   8,"encoded_chars":8*encoded_chars,"line_lfs":8*len(eol)*m3,
   "closing_colon":8,"final_lf":8*len(eol)}
 total=sum(split.values());assert total==8*len(text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split};split["encoded_chars"]=0
 jh=data_bits;kJ=total-jh;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if jX not in("no_banner","banner_excluded",
   "colons_lfs_excluded"):
   if jX=="banner_no_lf":
    assert raw.startswith(banner);raw=raw[len(banner):]
   else:
    assert raw.startswith(banner+eol);raw=raw[len(banner)+len(eol):]
  elif jX=="colons_lfs_excluded":
   assert raw.startswith(banner);raw=raw[len(banner):]
  if jX!="colons_lfs_excluded":
   assert raw.startswith(b":");assert raw.endswith(b":"+eol);raw=raw[1:-1-len(eol)]
   raw=raw.replace(eol,b"")
  if raw!=th:
   ok=False
  rev={c:i for i,c in enumerate(gF)};value=0
  for byte in raw:
   value=(value<<6)|rev[chr(byte)]
  if r4 and value&((1<<r4)-1):
   ok=False
  sm=(value>>r4).to_bytes(pK,"big")if pK else b""
  if sm!=rle:
   ok=False
  j8=lM(sm,sn=="run")
  if j8!=binary:
   ok=False
  if container_mode=="no_header":
   fork=j8[:data_bytes]if j8 else b""
   rest=j8[data_bytes:]if j8 else b""
   if len(rest)!=4+len(sh):
    ok=False
   elif int.from_bytes(rest[:2],"big")!=q3:
    ok=False
   elif rest[2:2+len(sh)]!=sh:
    ok=False
   elif int.from_bytes(rest[2+len(sh):],"big")!=jl:
    ok=False
  elif container_mode=="no_crcs":
   fork=j8[len(mT):len(mT)+data_bytes]if j8 else b""
   if j8[:len(mT)]!=mT:
    ok=False
  else:
   if j8[:len(header)]!=header:
    ok=False
   fork=j8[len(header):len(header)+data_bytes]if j8 else b""
   tail=j8[len(header)+data_bytes:]if j8 else b""
   if len(tail)!=4+len(sh):
    ok=False
   elif int.from_bytes(tail[:2],"big")!=q3:
    ok=False
   elif tail[2:2+len(sh)]!=sh:
    ok=False
   elif int.from_bytes(tail[2+len(sh):],"big")!=jl:
    ok=False
   if lL(mT)!=mP:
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
    packed=int.from_bytes(sym,"big");gx=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gx-wlit*(t+1)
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
 elements=[];element_bases=[];mm=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mm+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mm))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kJ/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kJ\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pz=((0,n,"hqx",data_mode,n,8*len(header),8*data_bytes,byte_pad,
  data_bytes),)
 header_vals=(jE.decode(),member_name,0,pZ,s7,0,
  data_bytes,len(sh),mP,q3,jl,ix,
  pK,escaped,encoded_chars,m3,r4,len(text),wrap,
  data_mode,len(header),byte_pad)
 header_hex=(tuple(name_bytes),tuple(pZ.encode()),tuple(s7.
  encode()),tuple(mP.to_bytes(2,"big")),tuple(q3.to_bytes(2
  ,"big")),tuple(jl.to_bytes(2,"big")))
 fields=(("banner",45),("header",len(header)),("data_fork",data_bytes),(
  "resource_fork",len(sh)),("encoded_chars",encoded_chars),("lines"
  ,m3))
 return{"total":total,"header":kJ,"preamble":kJ,
  "payload":jh,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":0,"window":wrap,"per_chunk":pz,
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*pK,"packed_bytes":pK,"metadata":{"bytes":
  len(text),"pack":1,"unpack":2,"files":1,"name_bytes":len(member_name)},
  "lit_bits":data_bits,"rep_bits":byte_pad,"exp_bits":8*escaped,
  "uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,"archive_blocks":2,
  "fixed":kJ,"covering_counts":Counter(seq),"covered_counts":
  Counter(),"distinct":distinct,"check":ix,"check_hex":tuple(
  name_bytes),"data_bytes":data_bytes,"data_padded_bytes":data_bytes,
  "total_bytes":total//8 if container_mode!="data_only"else data_bytes,
  "trailer":0,"subtotal_bytes":ix,"archive_pad_bytes":r4,
  "archive_block":2,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(mP,q3,
  jl,escaped),"trailer_hex":(tuple(mP.to_bytes(2,"big")
  ),tuple(name_bytes)),"magic":(jE.decode(),),"namesize":len(
  member_name),"mode":0,"header_name_padded":len(header),"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(member_name),0),
  "fields":fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,
  "consumed":total if ok else 0,"trailing":0,"header_block":len(header),
  "main_block":len(header),"file_block":len(header),"crc32":0,
  "archive_block_bytes":41,"dir_offset":len(header),"dir_length":
  m3,"offsets":(len(header),),"header_bytes":header,"hqx_text":
  text,"hqx_binary":binary,"hqx_rle":rle,"hqx_encoded":th}
def dK(data,qc):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];spaces=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    spaces+=1;out.append(96 if qc=="backtick"else 32)
   else:
    out.append(32+group)
 return bytes(out),pad,spaces
def dJ(chars,qc):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if byte==32 or byte==96:
    group=0;want=96 if qc=="backtick"else 32
    if byte!=want:
     return None
   else:
    group=byte-32
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def sH(seq,pA="644",pr="primary",line_mode="lf",
 qc="space",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=h7(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,oi(v))if v else 0
 if pr=="short":
  member_name="X.DAT"
 elif pr=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=pA;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pU=(data_bits+7)//8;data_bytes=dict_bytes+pU
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pU*8-data_bits)).to_bytes(pU,"big")if pU else b""
  else:
   sym=bytes(pU)
  payload=dictionary+sym;byte_pad=pU*8-data_bits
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
 kL=f"begin {perm} {member_name}";kK=kL.encode()+eol
 qb=b"`"if qc=="backtick"else b" ";zero_line=qb+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 nq=len(chunks);g4=[];oP=0;space_count=0;mo=[]
 for chunk in chunks:
  enc,pad,spaces=dK(chunk,qc);oP+=pad
  space_count+=spaces;g4.append(enc)
  if container_mode=="length_excluded":
   mo.append(enc)
  else:
   mo.append(bytes([32+len(chunk)])+enc)
 th=b"".join(g4);encoded_chars=len(th)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 rT=container_mode in("no_header_end","header_end_excluded")
 mL=b""if rT else kK;mM=b""if rT else end_line
 body=b"".join(line+eol for line in mo)
 text=mL+body+zero_line+mM
 split={"header":0 if rT else 8*len(kL),"header_lf":0 if
  rT else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*nq,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*nq,"zero_line":8*len(zero_line),
  "end_line":0 if rT else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jh=data_bits;kJ=total-jh;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rT:
   if not raw.startswith(kK):
    ok=False
   raw=raw[len(kK):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  jg=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=qb:
    length=raw[0]-32;tg=4*((length+2)//3)
    ma=dJ(raw[1:1+tg],qc)
    if ma is None or length<1:
     ok=False
     break
    parts.append(ma[:length]);raw=raw[1+tg:]
   if raw!=qb:
    ok=False
   jg=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=qb:
    ok=False;fi=lines
   else:
    fi=lines[:-1]
   if len(fi)!=nq:
    ok=False
   parts=[]
   for line in fi:
    if container_mode=="length_excluded":
     ma=dJ(line,qc)
     if ma is None:
      ok=False;ma=b""
     parts.append(ma)
    else:
     if not line:
      ok=False
      continue
     length=line[0]-32
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     ma=dJ(line[1:],qc)
     if ma is None:
      ok=False;ma=b""
     parts.append(ma[:length])
   jg=b"".join(parts)
   if container_mode=="length_excluded":
    jg=jg[:data_bytes]
  if jg!=payload:
   ok=False
  fork=jg
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gx=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gx-wlit*(t+1)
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
 elements=[];element_bases=[];mm=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mm+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mm))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kJ/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kJ\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pz=((0,n,"uue",data_mode,n,8*len(kK),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kL,member_name,int(perm),qc,chunk_size,
  data_bytes,nq,len(kK),encoded_chars,oP,byte_pad
  ,len(text),nq,nq,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(kK),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(kL.encode()),tuple(qb),tuple(b"end"))
 fields=(("header",len(kK)),("data_bytes",data_bytes),("chunks",
  nq),("encoded_chars",encoded_chars),("length_chars",nq)
  ,("text_bytes",len(text)))
 return{"total":total,"header":kJ,"preamble":kJ,
  "payload":jh,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":pz,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oP,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kJ,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oP,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oP,"archive_pad_bytes":oP,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nq,encoded_chars,oP,
  space_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode()
  )),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(kK),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kK),"main_block":len
  (kK),"file_block":len(kK),"crc32":0,
  "archive_block_bytes":len(kK)+len(zero_line)+len(end_line),
  "dir_offset":len(kK),"dir_length":nq,"offsets":(len(
  kK),),"header_bytes":kK,"uue_text":text,"uue_data":
  payload,"uue_encoded":th}
hK=(b"+-0123456789ABCDEFGHIJKLMNOPQR"
 b"STUVWXYZabcdefghijklmnopqrstuv"b"wxyz")
def dM(data,alphabet_mode):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];lu=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    lu+=1
   if alphabet_mode=="uue":
    out.append(32+group)
   else:
    out.append(hK[group])
 return bytes(out),pad,lu
def dL(chars,alphabet_mode):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if alphabet_mode=="uue":
    group=byte-32
   elif byte in hK:
    group=hK.index(byte)
   else:
    return None
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def sK(seq,pA="644",pr="primary",line_mode="lf",
 alphabet_mode="xxe",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=h7(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,oi(v))if v else 0
 if pr=="short":
  member_name="X.DAT"
 elif pr=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=pA;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pU=(data_bits+7)//8;data_bytes=dict_bytes+pU
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pU*8-data_bits)).to_bytes(pU,"big")if pU else b""
  else:
   sym=bytes(pU)
  payload=dictionary+sym;byte_pad=pU*8-data_bits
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
 kL=f"begin {perm} {member_name}";kK=kL.encode()+eol
 qb=b" "if alphabet_mode=="uue"else b"+";zero_line=qb+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 nq=len(chunks);g4=[];oP=0;zero_count=0;mo=[]
 for chunk in chunks:
  enc,pad,zeros=dM(chunk,alphabet_mode);oP+=pad
  zero_count+=zeros;g4.append(enc)
  if container_mode=="length_excluded":
   mo.append(enc)
  else:
   if alphabet_mode=="uue":
    kP=bytes([32+len(chunk)])
   else:
    kP=hK[len(chunk):len(chunk)+1]
   mo.append(kP+enc)
 th=b"".join(g4);encoded_chars=len(th)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 rT=container_mode in("no_header_end","header_end_excluded")
 mL=b""if rT else kK;mM=b""if rT else end_line
 body=b"".join(line+eol for line in mo)
 text=mL+body+zero_line+mM
 split={"header":0 if rT else 8*len(kL),"header_lf":0 if
  rT else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*nq,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*nq,"zero_line":8*len(zero_line),
  "end_line":0 if rT else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jh=data_bits;kJ=total-jh;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rT:
   if not raw.startswith(kK):
    ok=False
   raw=raw[len(kK):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  jg=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=qb:
    if alphabet_mode=="uue":
     length=raw[0]-32
    elif raw[0]in hK:
     length=hK.index(raw[0])
    else:
     length= -1
    tg=4*((length+2)//3)
    ma=dL(raw[1:1+tg],alphabet_mode)
    if ma is None or length<1:
     ok=False
     break
    parts.append(ma[:length]);raw=raw[1+tg:]
   if raw!=qb:
    ok=False
   jg=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=qb:
    ok=False;fi=lines
   else:
    fi=lines[:-1]
   if len(fi)!=nq:
    ok=False
   parts=[]
   for line in fi:
    if container_mode=="length_excluded":
     ma=dL(line,alphabet_mode)
     if ma is None:
      ok=False;ma=b""
     parts.append(ma)
    else:
     if not line:
      ok=False
      continue
     if alphabet_mode=="uue":
      length=line[0]-32
     elif line[0]in hK:
      length=hK.index(line[0])
     else:
      length= -1
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     ma=dL(line[1:],alphabet_mode)
     if ma is None:
      ok=False;ma=b""
     parts.append(ma[:length])
   jg=b"".join(parts)
   if container_mode=="length_excluded":
    jg=jg[:data_bytes]
  if jg!=payload:
   ok=False
  fork=jg
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gx=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gx-wlit*(t+1)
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
 elements=[];element_bases=[];mm=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mm+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mm))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kJ/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kJ\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pz=((0,n,"xxe",data_mode,n,8*len(kK),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kL,member_name,int(perm),alphabet_mode,chunk_size,
  data_bytes,nq,len(kK),encoded_chars,oP,byte_pad
  ,len(text),nq,nq,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(kK),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(kL.encode()),tuple(qb),tuple(b"end"))
 fields=(("header",len(kK)),("data_bytes",data_bytes),("chunks",
  nq),("encoded_chars",encoded_chars),("length_chars",nq)
  ,("text_bytes",len(text)))
 return{"total":total,"header":kJ,"preamble":kJ,
  "payload":jh,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":pz,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oP,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kJ,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oP,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oP,"archive_pad_bytes":oP,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nq,encoded_chars,oP,
  zero_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode())
  ),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(kK),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kK),"main_block":len
  (kK),"file_block":len(kK),"crc32":0,
  "archive_block_bytes":len(kK)+len(zero_line)+len(end_line),
  "dir_offset":len(kK),"dir_length":nq,"offsets":(len(
  kK),),"header_bytes":kK,"xxe_text":text,"xxe_data":
  payload,"xxe_encoded":th,"xxe_alphabet":hK}
def ij(payload,line_size,kq,container_mode):
 qZ={0,10,13,61}
 if kq=="tab":
  qZ=qZ|{9}
 emitted=bytearray();p3=0;tl=0;line_start_escapes=0
 for byte in payload:
  c=(byte+42)%256;qN=len(emitted)%line_size==0
  m4=(qN and c in(32,46)and kq!="no_line_start")
  if container_mode=="escapes_excluded":
   emitted.append(c);p3+=1
  elif c in qZ or m4:
   emitted.append(61);emitted.append((c+64)%256);tl+=1
   if m4 and c not in qZ:
    line_start_escapes+=1
  else:
   emitted.append(c);p3+=1
 return(bytes(emitted),p3,tl,line_start_escapes)
def cI(emitted,container_mode):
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
def p9(seq,line_size=128,pr="primary",line_mode="crlf",
 kq="primary",header_mode="primary",container_mode="primary",
 data_mode="wlit"):
 import binascii;seq=list(seq);n=len(seq);distinct=h7(set(seq))
 v=len(distinct);index={x:i for i,x in enumerate(distinct)}
 wlit=max(1,oi(v))if v else 0
 if pr=="short":
  member_name="X.DAT"
 elif pr=="lower":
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
  pU=(data_bits+7)//8;data_bytes=dict_bytes+pU
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pU*8-data_bits)).to_bytes(pU,"big")if pU else b""
  else:
   sym=bytes(pU)
  payload=dictionary+sym;byte_pad=pU*8-data_bits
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
  kL=(f"=ybegin part=1 total=1 "f"line={line_size} size={
   data_bytes} "f"name={member_name}")
 else:
  kL=(f"=ybegin line={line_size} "f"size={data_bytes} "f"name={
   member_name}")
 kE=(f"=yend size={data_bytes} "f"crc32={crc32:08x}")
 if header_mode=="pcrc32":
  kE+=f" pcrc32={crc32:08x}"
 kK=kL.encode()+eol;kD=kE.encode()+eol
 emitted,p3,tl,line_start_escapes=ij(payload,
  line_size,kq,container_mode)
 lines=[emitted[i:i+line_size]for i in range(0,len(emitted),line_size)]
 pu=len(lines)
 rT=container_mode in("no_header_footer","header_footer_excluded")
 mL=b""if rT else kK
 mM=b""if rT else kD;body=b"".join(line+eol for line in lines)
 text=mL+body+mM
 split={"header":0 if rT else 8*len(kL),"header_crlf":0 if
  rT else 8*len(eol),"unescaped_bytes":8*p3,
  "escape_introducers":8*(tl-line_start_escapes),"escaped_bytes":8*(
  tl-line_start_escapes),"line_start_escapes":16*line_start_escapes,
  "encoded_line_crlfs":8*len(eol)*pu,"footer":0 if rT else 8
  *len(kE),"footer_crlf":0 if rT else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jh=data_bits;kJ=total-jh;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rT:
   if not raw.startswith(kK):
    ok=False
   if f"size={data_bytes}"not in kL:
    ok=False
   raw=raw[len(kK):]
   if not raw.endswith(kD):
    ok=False
   if f"crc32={crc32:08x}"not in kE:
    ok=False
   raw=raw[:len(raw)-len(kD)]if kD else raw
  if container_mode=="escapes_excluded":
   parts=[];pos=0;pH=len(emitted)
   while pH>0:
    take=min(line_size,pH);parts.append(raw[pos:pos+take]);pos+=take
    if raw[pos:pos+len(eol)]!=eol:
     ok=False
    pos+=len(eol);pH-=take
   if pos!=len(raw):
    ok=False
   iQ=b"".join(parts)
  elif not eol:
   iQ=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pu:
    ok=False
   iQ=b"".join(rows)
  if iQ!=emitted:
   ok=False
  jg=cI(iQ,container_mode)
  if jg is None:
   ok=False;jg=b""
  if jg!=payload:
   ok=False
  if binascii.crc32(jg)&0xFFFFFFFF!=crc32:
   ok=False
  fork=jg
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gx=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gx-wlit*(t+1)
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
 elements=[];element_bases=[];mm=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mm+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mm))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kJ/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kJ\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pz=((0,n,"yenc",data_mode,n,8*len(kK),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kL,member_name,line_size,kq,line_size,
  data_bytes,pu,len(kK),len(emitted),tl,byte_pad,len
  (text),p3,pu,len(emitted),len(kD),len(
  kD),len(text),line_size,data_mode,len(kK),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"=ybegin"),tuple(str(
  line_size).encode()),tuple(kL.encode()),tuple(kE.
  encode()),tuple(b"=yend"))
 fields=(("header",len(kK)),("data_bytes",data_bytes),("lines",
  pu),("emitted_bytes",len(emitted)),("escape_count",tl),(
  "text_bytes",len(text)))
 return{"total":total,"header":kJ,"preamble":kJ,
  "payload":jh,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pz,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*tl,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,
  "archive_blocks":2,"fixed":kJ,"covering_counts":Counter(seq),
  "covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+tl,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+tl,"archive_pad_bytes":tl,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pu,len(emitted),tl,
  line_start_escapes),"trailer_hex":(tuple(kD),tuple(member_name
  .encode())),"magic":("=ybegin",),"namesize":len(member_name),"mode":
  line_size,"header_name_padded":len(kK),"trailer_padded":0,
  "member_name":member_name,"end_magic":(0,len(member_name),0),"fields":
  fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":
  total if ok else 0,"trailing":0,"header_block":len(kK),
  "main_block":len(kK),"file_block":len(kK),"crc32":
  crc32,"archive_block_bytes":len(kK)+len(kD),
  "dir_offset":len(kK),"dir_length":pu,"offsets":(len(
  kK),),"header_bytes":kK,"yenc_text":text,"yenc_data":
  payload,"yenc_emitted":emitted,"yenc_crc32":crc32}
qm=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789+/")
qn=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789-_")
def fT(payload,alphabet_mode,jf,container_mode):
 alphabet=qn if alphabet_mode=="urlsafe"else qm;chars=[]
 for i in range(0,len(payload),3):
  group=payload[i:i+3];value=int.from_bytes(group.ljust(3,b"\x00"),"big")
  take=len(group)+1
  for shift in(18,12,6,0)[:take]:
   chars.append(alphabet[(value>>shift)&63])
 mn=len(chars);nw=(-mn)%4
 if jf=="none"or container_mode=="padding_excluded":
  pw=0
 else:
  pw=nw
 th=("".join(chars)+"="*pw).encode()
 return th,mn,pw
def b5(th,alphabet_mode):
 alphabet=qn if alphabet_mode=="urlsafe"else qm
 try:
  text=th.decode("ascii")
 except Exception:
  return None
 sx=text.rstrip("=");pw=len(text)-len(sx)
 if pw>2 or"="in sx:
  return None
 if pw and len(text)%4:
  return None
 if len(sx)%4==1:
  return None
 if any(c not in alphabet for c in sx):
  return None
 padded=sx+"="*((-len(sx))%4);out=bytearray()
 for i in range(0,len(padded),4):
  group=padded[i:i+4];value=0
  for c in group:
   value=(value<<6)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(3,"big");take=3-group.count("=");out+=raw[:take]
 return bytes(out)
def j4(seq,line_size=64,alphabet_mode="primary",jf=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=h7(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,oi(v))if v else 0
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
  pU=(data_bits+7)//8;data_bytes=dict_bytes+pU
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pU*8-data_bits)).to_bytes(pU,"big")if pU else b""
  else:
   sym=bytes(pU)
  payload=dictionary+sym;byte_pad=pU*8-data_bits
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
  kL=(f"-----begin {member_name}-----")
  kE=(f"-----end {member_name}-----")
 else:
  kL=(f"-----BEGIN {member_name}-----")
  kE=(f"-----END {member_name}-----")
 kK=kL.encode()+eol;kD=kE.encode()+eol
 th,mn,pw=fT(payload,alphabet_mode,
  jf,container_mode)
 if line_size:
  lines=[th[i:i+line_size]for i in range(0,len(th),line_size)]
 else:
  lines=[th]if th else[]
 pu=len(lines)
 rT=container_mode in("no_header_footer","header_footer_excluded")
 mL=b""if rT else kK
 mM=b""if rT else kD;body=b"".join(line+eol for line in lines)
 text=mL+body+mM
 split={"header":0 if rT else 8*len(kL),"header_crlf":0 if
  rT else 8*len(eol),"encoded_data_chars":8*mn,
  "padding_chars":8*pw,"encoded_line_crlfs":8*len(eol)*pu,
  "footer":0 if rT else 8*len(kE),"footer_crlf":0 if
  rT else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jh=data_bits;kJ=total-jh;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rT:
   if not raw.startswith(kK):
    ok=False
   raw=raw[len(kK):]
   if not raw.endswith(kD):
    ok=False
   raw=raw[:len(raw)-len(kD)]if kD else raw
  if not eol:
   iR=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pu:
    ok=False
   iR=b"".join(rows)
  if iR!=th:
   ok=False
  jg=b5(iR,alphabet_mode)
  if jg is None:
   ok=False;jg=b""
  if jg!=payload:
   ok=False
  if len(jg)!=data_bytes:
   ok=False
  fork=jg
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gx=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gx-wlit*(t+1)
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
 elements=[];element_bases=[];mm=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mm+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mm))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kJ/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kJ\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pz=((0,n,"base64",data_mode,n,8*len(kK),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kL,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pu,len(kK),len(th),pw,byte_pad,
  len(text),mn,pu,len(th),len(kD),len(
  kD),len(text),line_size,data_mode,len(kK),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kL.encode()),tuple(kE.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kK)),("data_bytes",data_bytes),("lines",
  pu),("encoded_chars",len(th)),("padding_count",pw),(
  "text_bytes",len(text)))
 return{"total":total,"header":kJ,"preamble":kJ,
  "payload":jh,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pz,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pw,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kJ,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pw,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pw,"archive_pad_bytes":pw,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pu,len(th),pw,mn)
  ,"trailer_hex":(tuple(kD),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kK),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kK),"main_block":len
  (kK),"file_block":len(kK),"archive_block_bytes":len(
  kK)+len(kD),"dir_offset":len(kK),
  "dir_length":pu,"offsets":(len(kK),),"header_bytes":
  kK,"base64_text":text,"base64_data":payload,"base64_encoded":
  th}
qk=("ABCDEFGHIJKLMNOPQRSTUVWXYZ234567")
qi=("0123456789ABCDEFGHIJKLMNOPQRSTUV")
nZ={0:0,1:2,2:4,3:5,4:7,5:8}
qj={0:0,2:6,4:4,5:3,7:1}
def fP(payload,alphabet_mode,jf,container_mode):
 alphabet=qi if alphabet_mode=="hex"else qk;chars=[]
 for i in range(0,len(payload),5):
  group=payload[i:i+5];value=int.from_bytes(group.ljust(5,b"\x00"),"big")
  take=nZ[len(group)]
  for shift in(35,30,25,20,15,10,5,0)[:take]:
   chars.append(alphabet[(value>>shift)&31])
 mn=len(chars);nw=(-mn)%8
 if jf=="none"or container_mode=="padding_excluded":
  pw=0
 else:
  pw=nw
 th=("".join(chars)+"="*pw).encode()
 return th,mn,pw
def b1(th,alphabet_mode):
 alphabet=qi if alphabet_mode=="hex"else qk
 try:
  text=th.decode("ascii").upper()
 except Exception:
  return None
 sx=text.rstrip("=");pw=len(text)-len(sx)
 if"="in sx:
  return None
 rem=len(sx)%8
 if rem not in qj:
  return None
 if pw and(len(text)%8 or pw!=qj[rem]):
  return None
 if any(c not in alphabet for c in sx):
  return None
 padded=sx+"="*((-len(sx))%8);out=bytearray()
 for i in range(0,len(padded),8):
  group=padded[i:i+8];value=0
  for c in group:
   value=(value<<5)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(5,"big");take=(8-group.count("="))*5//8;out+=raw[:take]
 return bytes(out)
def j0(seq,line_size=64,alphabet_mode="primary",jf=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=h7(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,oi(v))if v else 0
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
  pU=(data_bits+7)//8;data_bytes=dict_bytes+pU
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pU*8-data_bits)).to_bytes(pU,"big")if pU else b""
  else:
   sym=bytes(pU)
  payload=dictionary+sym;byte_pad=pU*8-data_bits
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
  kL=(f"-----begin {member_name}-----")
  kE=(f"-----end {member_name}-----")
 else:
  kL=(f"-----BEGIN {member_name}-----")
  kE=(f"-----END {member_name}-----")
 kK=kL.encode()+eol;kD=kE.encode()+eol
 th,mn,pw=fP(payload,alphabet_mode,
  jf,container_mode)
 if label_mode=="lower_encoded":
  th=th.lower()
 if line_size:
  lines=[th[i:i+line_size]for i in range(0,len(th),line_size)]
 else:
  lines=[th]if th else[]
 pu=len(lines)
 rT=container_mode in("no_header_footer","header_footer_excluded")
 mL=b""if rT else kK
 mM=b""if rT else kD;body=b"".join(line+eol for line in lines)
 text=mL+body+mM
 split={"header":0 if rT else 8*len(kL),"header_crlf":0 if
  rT else 8*len(eol),"encoded_data_chars":8*mn,
  "padding_chars":8*pw,"encoded_line_crlfs":8*len(eol)*pu,
  "footer":0 if rT else 8*len(kE),"footer_crlf":0 if
  rT else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jh=data_bits;kJ=total-jh;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rT:
   if not raw.startswith(kK):
    ok=False
   raw=raw[len(kK):]
   if not raw.endswith(kD):
    ok=False
   raw=raw[:len(raw)-len(kD)]if kD else raw
  if not eol:
   iR=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pu:
    ok=False
   iR=b"".join(rows)
  if iR!=th:
   ok=False
  jg=b1(iR,alphabet_mode)
  if jg is None:
   ok=False;jg=b""
  if jg!=payload:
   ok=False
  if len(jg)!=data_bytes:
   ok=False
  fork=jg
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gx=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gx-wlit*(t+1)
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
 elements=[];element_bases=[];mm=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mm+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mm))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kJ/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kJ\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pz=((0,n,"base32",data_mode,n,8*len(kK),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kL,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pu,len(kK),len(th),pw,byte_pad,
  len(text),mn,pu,len(th),len(kD),len(
  kD),len(text),line_size,data_mode,len(kK),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kL.encode()),tuple(kE.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kK)),("data_bytes",data_bytes),("lines",
  pu),("encoded_chars",len(th)),("padding_count",pw),(
  "text_bytes",len(text)))
 return{"total":total,"header":kJ,"preamble":kJ,
  "payload":jh,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pz,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pw,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kJ,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pw,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pw,"archive_pad_bytes":pw,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pu,len(th),pw,mn)
  ,"trailer_hex":(tuple(kD),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kK),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kK),"main_block":len
  (kK),"file_block":len(kK),"archive_block_bytes":len(
  kK)+len(kD),"dir_offset":len(kK),
  "dir_length":pu,"offsets":(len(kK),),"header_bytes":
  kK,"base32_text":text,"base32_data":payload,"base32_encoded":
  th}
_B16="0123456789ABCDEF"
lw="0123456789abcdef"
def fO(payload,alphabet_mode,jf,container_mode):
 pairs=[_B16[b>>4]+_B16[b&15]for b in payload]
 if alphabet_mode=="lower":
  th="".join(p.lower()for p in pairs)
 elif alphabet_mode=="space":
  th=" ".join(pairs)
 elif alphabet_mode=="colon":
  th=":".join(pairs)
 elif alphabet_mode=="0x":
  th="".join("0x"+p for p in pairs)
 else:
  th="".join(pairs)
 raw=th.encode()
 return raw,len(raw),0
def b0(th,alphabet_mode):
 try:
  text=th.decode("ascii")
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
 alphabet=lw if alphabet_mode=="lower"else _B16
 if len(text)%2:
  return None
 if any(c not in alphabet for c in text):
  return None
 return bytes(int(text[i:i+2],16)for i in range(0,len(text),2))
def jZ(seq,line_size=64,alphabet_mode="primary",jf=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=h7(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,oi(v))if v else 0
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
  pU=(data_bits+7)//8;data_bytes=dict_bytes+pU
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pU*8-data_bits)).to_bytes(pU,"big")if pU else b""
  else:
   sym=bytes(pU)
  payload=dictionary+sym;byte_pad=pU*8-data_bits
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
  kL=(f"-----begin {member_name}-----")
  kE=(f"-----end {member_name}-----")
 else:
  kL=(f"-----BEGIN {member_name}-----")
  kE=(f"-----END {member_name}-----")
 kK=kL.encode()+eol;kD=kE.encode()+eol
 th,mn,pw=fO(payload,alphabet_mode,
  jf,container_mode)
 if line_size:
  lines=[th[i:i+line_size]for i in range(0,len(th),line_size)]
 else:
  lines=[th]if th else[]
 pu=len(lines)
 rT=container_mode in("no_header_footer","header_footer_excluded")
 mL=b""if rT else kK
 mM=b""if rT else kD;body=b"".join(line+eol for line in lines)
 text=mL+body+mM
 split={"header":0 if rT else 8*len(kL),"header_crlf":0 if
  rT else 8*len(eol),"encoded_data_chars":8*mn,
  "padding_chars":8*pw,"encoded_line_crlfs":8*len(eol)*pu,
  "footer":0 if rT else 8*len(kE),"footer_crlf":0 if
  rT else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jh=data_bits;kJ=total-jh;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rT:
   if not raw.startswith(kK):
    ok=False
   raw=raw[len(kK):]
   if not raw.endswith(kD):
    ok=False
   raw=raw[:len(raw)-len(kD)]if kD else raw
  if not eol:
   iR=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pu:
    ok=False
   iR=b"".join(rows)
  if iR!=th:
   ok=False
  jg=b0(iR,alphabet_mode)
  if jg is None:
   ok=False;jg=b""
  if jg!=payload:
   ok=False
  if len(jg)!=data_bytes:
   ok=False
  fork=jg
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gx=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gx-wlit*(t+1)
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
 elements=[];element_bases=[];mm=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mm+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mm))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kJ/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kJ\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pz=((0,n,"base16",data_mode,n,8*len(kK),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kL,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pu,len(kK),len(th),pw,byte_pad,
  len(text),mn,pu,len(th),len(kD),len(
  kD),len(text),line_size,data_mode,len(kK),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kL.encode()),tuple(kE.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kK)),("data_bytes",data_bytes),("lines",
  pu),("encoded_chars",len(th)),("padding_count",pw),(
  "text_bytes",len(text)))
 return{"total":total,"header":kJ,"preamble":kJ,
  "payload":jh,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pz,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pw,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kJ,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pw,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pw,"archive_pad_bytes":pw,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pu,len(th),pw,mn)
  ,"trailer_hex":(tuple(kD),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kK),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kK),"main_block":len
  (kK),"file_block":len(kK),"archive_block_bytes":len(
  kK)+len(kD),"dir_offset":len(kK),
  "dir_length":pu,"offsets":(len(kK),),"header_bytes":
  kK,"base16_text":text,"base16_data":payload,"base16_encoded":
  th}
def fV(payload,alphabet_mode):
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
def fU(payload,alphabet_mode,jf,container_mode):
 groups=fV(payload,alphabet_mode)
 if alphabet_mode=="space":
  th=b" ".join(groups)
 else:
  th=b"".join(groups)
 return th,len(th),0
def b6(th,alphabet_mode):
 try:
  text=th.decode("ascii")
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
   if fV(raw,"primary")[0].decode()!=group:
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
def j5(seq,line_size=64,alphabet_mode="primary",jf=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=h7(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,oi(v))if v else 0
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
  pU=(data_bits+7)//8;data_bytes=dict_bytes+pU
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pU*8-data_bits)).to_bytes(pU,"big")if pU else b""
  else:
   sym=bytes(pU)
  payload=dictionary+sym;byte_pad=pU*8-data_bits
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
  kL=(f"-----begin {member_name}-----")
  kE=(f"-----end {member_name}-----")
 else:
  kL=(f"-----BEGIN {member_name}-----")
  kE=(f"-----END {member_name}-----")
 if alphabet_mode=="adobe":
  kL="<~";kE="~>"
 kK=kL.encode()+eol;kD=kE.encode()+eol
 th,mn,pw=fU(payload,alphabet_mode,
  jf,container_mode)
 if line_size:
  lines=[th[i:i+line_size]for i in range(0,len(th),line_size)]
 else:
  lines=[th]if th else[]
 pu=len(lines)
 rT=container_mode in("no_header_footer","header_footer_excluded")
 mL=b""if rT else kK
 mM=b""if rT else kD;body=b"".join(line+eol for line in lines)
 text=mL+body+mM
 split={"header":0 if rT else 8*len(kL),"header_crlf":0 if
  rT else 8*len(eol),"encoded_data_chars":8*mn,
  "padding_chars":8*pw,"encoded_line_crlfs":8*len(eol)*pu,
  "footer":0 if rT else 8*len(kE),"footer_crlf":0 if
  rT else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jh=data_bits;kJ=total-jh;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rT:
   if not raw.startswith(kK):
    ok=False
   raw=raw[len(kK):]
   if not raw.endswith(kD):
    ok=False
   raw=raw[:len(raw)-len(kD)]if kD else raw
  if not eol:
   iR=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pu:
    ok=False
   iR=b"".join(rows)
  if iR!=th:
   ok=False
  jg=b6(iR,alphabet_mode)
  if jg is None:
   ok=False;jg=b""
  if jg!=payload:
   ok=False
  if len(jg)!=data_bytes:
   ok=False
  fork=jg
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gx=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gx-wlit*(t+1)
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
 elements=[];element_bases=[];mm=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mm+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mm))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kJ/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kJ\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pz=((0,n,"base85",data_mode,n,8*len(kK),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kL,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pu,len(kK),len(th),pw,byte_pad,
  len(text),mn,pu,len(th),len(kD),len(
  kD),len(text),line_size,data_mode,len(kK),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kL.encode()),tuple(kE.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kK)),("data_bytes",data_bytes),("lines",
  pu),("encoded_chars",len(th)),("padding_count",pw),(
  "text_bytes",len(text)))
 return{"total":total,"header":kJ,"preamble":kJ,
  "payload":jh,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pz,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pw,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kJ,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pw,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pw,"archive_pad_bytes":pw,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pu,len(th),pw,mn)
  ,"trailer_hex":(tuple(kD),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kK),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kK),"main_block":len
  (kK),"file_block":len(kK),"archive_block_bytes":len(
  kK)+len(kD),"dir_offset":len(kK),
  "dir_length":pu,"offsets":(len(kK),),"header_bytes":
  kK,"base85_text":text,"base85_data":payload,"base85_encoded":
  th}
ql=("123456789ABCDEFGHJKLMNPQRSTUVWXYZ""abcdefghijkmnopqrstuvwxyz")
jC=("123456789abcdefghijkmnopqrstuvwxyz"
 "ABCDEFGHJKLMNPQRSTUVWXYZ")
jD=("rpshnaf39wBUDNEGHJKLM4PQRST7VWXYZ2bcde"
 "Cg65jkm8oFqi1tuvAxyz")
def ef(alphabet_mode):
 if alphabet_mode=="flickr":
  return jC
 if alphabet_mode=="ripple":
  return jD
 return ql
def fR(payload,alphabet_mode,jf,container_mode):
 alpha=ef(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,58);digits.append(alpha[rem])
 lg="".join(reversed(digits));th=alpha[0]*zeros+lg
 if alphabet_mode=="space":
  groups=[th[i:i+8]for i in range(0,len(th),8)];th=" ".join(groups)
 raw=th.encode()
 return raw,len(raw)-zeros,zeros
def b3(th,alphabet_mode):
 try:
  text=th.decode("ascii")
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
 alpha=ef(alphabet_mode)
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
def j2(seq,line_size=64,alphabet_mode="primary",jf=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=h7(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,oi(v))if v else 0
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
  pU=(data_bits+7)//8;data_bytes=dict_bytes+pU
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pU*8-data_bits)).to_bytes(pU,"big")if pU else b""
  else:
   sym=bytes(pU)
  payload=dictionary+sym;byte_pad=pU*8-data_bits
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
  kL=(f"-----begin {member_name}-----")
  kE=(f"-----end {member_name}-----")
 else:
  kL=(f"-----BEGIN {member_name}-----")
  kE=(f"-----END {member_name}-----")
 kK=kL.encode()+eol;kD=kE.encode()+eol
 th,mn,pw=fR(payload,alphabet_mode,
  jf,container_mode)
 if line_size:
  lines=[th[i:i+line_size]for i in range(0,len(th),line_size)]
 else:
  lines=[th]if th else[]
 pu=len(lines)
 rT=container_mode in("no_header_footer","header_footer_excluded")
 mL=b""if rT else kK
 mM=b""if rT else kD;body=b"".join(line+eol for line in lines)
 text=mL+body+mM
 split={"header":0 if rT else 8*len(kL),"header_crlf":0 if
  rT else 8*len(eol),"encoded_data_chars":8*mn,
  "padding_chars":8*pw,"encoded_line_crlfs":8*len(eol)*pu,
  "footer":0 if rT else 8*len(kE),"footer_crlf":0 if
  rT else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jh=data_bits;kJ=total-jh;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rT:
   if not raw.startswith(kK):
    ok=False
   raw=raw[len(kK):]
   if not raw.endswith(kD):
    ok=False
   raw=raw[:len(raw)-len(kD)]if kD else raw
  if not eol:
   iR=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pu:
    ok=False
   iR=b"".join(rows)
  if iR!=th:
   ok=False
  jg=b3(iR,alphabet_mode)
  if jg is None:
   ok=False;jg=b""
  if jg!=payload:
   ok=False
  if len(jg)!=data_bytes:
   ok=False
  fork=jg
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gx=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gx-wlit*(t+1)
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
 elements=[];element_bases=[];mm=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mm+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mm))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kJ/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kJ\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pz=((0,n,"base58",data_mode,n,8*len(kK),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kL,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pu,len(kK),len(th),pw,byte_pad,
  len(text),mn,pu,len(th),len(kD),len(
  kD),len(text),line_size,data_mode,len(kK),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kL.encode()),tuple(kE.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kK)),("data_bytes",data_bytes),("lines",
  pu),("encoded_chars",len(th)),("padding_count",pw),(
  "text_bytes",len(text)))
 return{"total":total,"header":kJ,"preamble":kJ,
  "payload":jh,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pz,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pw,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kJ,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pw,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pw,"archive_pad_bytes":pw,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pu,len(th),pw,mn)
  ,"trailer_hex":(tuple(kD),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kK),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kK),"main_block":len
  (kK),"file_block":len(kK),"archive_block_bytes":len(
  kK)+len(kD),"dir_offset":len(kK),
  "dir_length":pu,"offsets":(len(kK),),"header_bytes":
  kK,"base58_text":text,"base58_data":payload,"base58_encoded":
  th}
hM=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz")
lz=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789")
ly=("abcdefghijklmnopqrstuvwxyz"
 "ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789")
def eg(alphabet_mode):
 if alphabet_mode=="upper":
  return lz
 if alphabet_mode=="lower":
  return ly
 return hM
def fS(payload,alphabet_mode,jf,container_mode):
 alpha=eg(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,62);digits.append(alpha[rem])
 lg="".join(reversed(digits));th=alpha[0]*zeros+lg
 if alphabet_mode=="space":
  groups=[th[i:i+8]for i in range(0,len(th),8)];th=" ".join(groups)
 raw=th.encode()
 return raw,len(raw)-zeros,zeros
def b4(th,alphabet_mode):
 try:
  text=th.decode("ascii")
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
 alpha=eg(alphabet_mode)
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
def j3(seq,line_size=64,alphabet_mode="primary",jf=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=h7(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,oi(v))if v else 0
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
  pU=(data_bits+7)//8;data_bytes=dict_bytes+pU
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pU*8-data_bits)).to_bytes(pU,"big")if pU else b""
  else:
   sym=bytes(pU)
  payload=dictionary+sym;byte_pad=pU*8-data_bits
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
  kL=(f"-----begin {member_name}-----")
  kE=(f"-----end {member_name}-----")
 else:
  kL=(f"-----BEGIN {member_name}-----")
  kE=(f"-----END {member_name}-----")
 kK=kL.encode()+eol;kD=kE.encode()+eol
 th,mn,pw=fS(payload,alphabet_mode,
  jf,container_mode)
 if line_size:
  lines=[th[i:i+line_size]for i in range(0,len(th),line_size)]
 else:
  lines=[th]if th else[]
 pu=len(lines)
 rT=container_mode in("no_header_footer","header_footer_excluded")
 mL=b""if rT else kK
 mM=b""if rT else kD;body=b"".join(line+eol for line in lines)
 text=mL+body+mM
 split={"header":0 if rT else 8*len(kL),"header_crlf":0 if
  rT else 8*len(eol),"encoded_data_chars":8*mn,
  "padding_chars":8*pw,"encoded_line_crlfs":8*len(eol)*pu,
  "footer":0 if rT else 8*len(kE),"footer_crlf":0 if
  rT else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jh=data_bits;kJ=total-jh;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rT:
   if not raw.startswith(kK):
    ok=False
   raw=raw[len(kK):]
   if not raw.endswith(kD):
    ok=False
   raw=raw[:len(raw)-len(kD)]if kD else raw
  if not eol:
   iR=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pu:
    ok=False
   iR=b"".join(rows)
  if iR!=th:
   ok=False
  jg=b4(iR,alphabet_mode)
  if jg is None:
   ok=False;jg=b""
  if jg!=payload:
   ok=False
  if len(jg)!=data_bytes:
   ok=False
  fork=jg
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gx=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gx-wlit*(t+1)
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
 elements=[];element_bases=[];mm=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mm+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mm))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kJ/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kJ\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pz=((0,n,"base62",data_mode,n,8*len(kK),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kL,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pu,len(kK),len(th),pw,byte_pad,
  len(text),mn,pu,len(th),len(kD),len(
  kD),len(text),line_size,data_mode,len(kK),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kL.encode()),tuple(kE.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kK)),("data_bytes",data_bytes),("lines",
  pu),("encoded_chars",len(th)),("padding_count",pw),(
  "text_bytes",len(text)))
 return{"total":total,"header":kJ,"preamble":kJ,
  "payload":jh,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pz,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pw,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kJ,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pw,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pw,"archive_pad_bytes":pw,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pu,len(th),pw,mn)
  ,"trailer_hex":(tuple(kD),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kK),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kK),"main_block":len
  (kK),"file_block":len(kK),"archive_block_bytes":len(
  kK)+len(kD),"dir_offset":len(kK),
  "dir_length":pu,"offsets":(len(kK),),"header_bytes":
  kK,"base62_text":text,"base62_data":payload,"base62_encoded":
  th}
lx=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"" $%*+-./:")
def fQ(payload,alphabet_mode,jf,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 chars=[];i=0
 while i+1<len(data):
  value=data[i]*256+data[i+1];digits=[value%45,(value//45)%45,value//2025]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(lx[d]for d in digits);i+=2
 mN=len(chars);jp=0
 if i<len(data):
  digits=[data[i]%45,data[i]//45]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(lx[d]for d in digits);jp=2
 th="".join(chars)
 if alphabet_mode=="space":
  groups=[th[j:j+8]for j in range(0,len(th),8)];th=" ".join(groups)
  if groups:
   mN+=len(groups)-1
 raw=th.encode()
 return raw,mN,jp
def b2(th,alphabet_mode):
 try:
  text=th.decode("ascii")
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
 if any(c not in lx for c in text):
  return None
 if len(text)%3==1:
  return None
 idx=[lx.index(c)for c in text];raw=bytearray()
 rk=len(idx)-(2 if len(idx)%3==2 else 0)
 for j in range(0,rk,3):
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
def j1(seq,line_size=64,alphabet_mode="primary",jf=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=h7(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,oi(v))if v else 0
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
  pU=(data_bits+7)//8;data_bytes=dict_bytes+pU
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pU*8-data_bits)).to_bytes(pU,"big")if pU else b""
  else:
   sym=bytes(pU)
  payload=dictionary+sym;byte_pad=pU*8-data_bits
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
  kL=(f"-----begin {member_name}-----")
  kE=(f"-----end {member_name}-----")
 else:
  kL=(f"-----BEGIN {member_name}-----")
  kE=(f"-----END {member_name}-----")
 kK=kL.encode()+eol;kD=kE.encode()+eol
 th,mn,pw=fQ(payload,alphabet_mode,
  jf,container_mode)
 if line_size:
  lines=[th[i:i+line_size]for i in range(0,len(th),line_size)]
 else:
  lines=[th]if th else[]
 pu=len(lines)
 rT=container_mode in("no_header_footer","header_footer_excluded")
 mL=b""if rT else kK
 mM=b""if rT else kD;body=b"".join(line+eol for line in lines)
 text=mL+body+mM
 split={"header":0 if rT else 8*len(kL),"header_crlf":0 if
  rT else 8*len(eol),"full_pair_chars":8*mn,
  "final_single_byte_chars":8*pw,"encoded_line_crlfs":8*len(eol)*
  pu,"footer":0 if rT else 8*len(kE),"footer_crlf":
  0 if rT else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jh=data_bits;kJ=total-jh;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rT:
   if not raw.startswith(kK):
    ok=False
   raw=raw[len(kK):]
   if not raw.endswith(kD):
    ok=False
   raw=raw[:len(raw)-len(kD)]if kD else raw
  if not eol:
   iR=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pu:
    ok=False
   iR=b"".join(rows)
  if iR!=th:
   ok=False
  jg=b2(iR,alphabet_mode)
  if jg is None:
   ok=False;jg=b""
  if jg!=payload:
   ok=False
  if len(jg)!=data_bytes:
   ok=False
  fork=jg
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gx=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gx-wlit*(t+1)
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
 elements=[];element_bases=[];mm=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mm+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mm))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kJ/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kJ\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pz=((0,n,"base45",data_mode,n,8*len(kK),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kL,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pu,len(kK),len(th),pw,byte_pad,
  len(text),mn,pu,th.count(b" "),len(kD),len
  (kD),len(text),line_size,data_mode,len(kK),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kL.encode()),tuple(kE.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kK)),("data_bytes",data_bytes),("lines",
  pu),("encoded_chars",len(th)),("final_single_byte_chars",
  pw),("space_chars",th.count(b" ")),("text_bytes",len(text))
  )
 return{"total":total,"header":kJ,"preamble":kJ,
  "payload":jh,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pz,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pw,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kJ,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pw,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pw,"archive_pad_bytes":pw,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pu,len(th),pw,mn)
  ,"trailer_hex":(tuple(kD),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kK),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kK),"main_block":len
  (kK),"file_block":len(kK),"archive_block_bytes":len(
  kK)+len(kD),"dir_offset":len(kK),
  "dir_length":pu,"offsets":(len(kK),),"header_bytes":
  kK,"base45_text":text,"space_chars":th.count(b" "),
  "base45_data":payload,"base45_encoded":th}
lD=("0123456789abcdefghijklmnopqrstu"
 "vwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ"".-:+=^!/*?&<>()[]{}@%$#")
def jT(payload,alphabet_mode,jf,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 pw=(-len(data))%4;padded=data+bytes(pw);chars=[]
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
  chars.extend(lD[d]for d in digits)
 th="".join(chars)
 if alphabet_mode=="space":
  groups=[th[j:j+8]for j in range(0,len(th),8)];th=" ".join(groups)
 raw=th.encode()
 return raw,len(raw),pw
def cY(th,alphabet_mode):
 try:
  text=th.decode("ascii")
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
 if any(c not in lD for c in text):
  return None
 if len(text)%5!=0:
  return None
 idx=[lD.index(c)for c in text];raw=bytearray()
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
def sM(seq,line_size=64,alphabet_mode="primary",jf=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=h7(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,oi(v))if v else 0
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
  pU=(data_bits+7)//8;data_bytes=dict_bytes+pU
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pU*8-data_bits)).to_bytes(pU,"big")if pU else b""
  else:
   sym=bytes(pU)
  payload=dictionary+sym;byte_pad=pU*8-data_bits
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
  kL=(f"-----begin {member_name}-----")
  kE=(f"-----end {member_name}-----")
 else:
  kL=(f"-----BEGIN {member_name}-----")
  kE=(f"-----END {member_name}-----")
 kK=kL.encode()+eol;kD=kE.encode()+eol
 th,mn,pw=jT(payload,alphabet_mode,
  jf,container_mode)
 if line_size:
  lines=[th[i:i+line_size]for i in range(0,len(th),line_size)]
 else:
  lines=[th]if th else[]
 pu=len(lines)
 rT=container_mode in("no_header_footer","header_footer_excluded")
 mL=b""if rT else kK
 mM=b""if rT else kD;body=b"".join(line+eol for line in lines)
 text=mL+body+mM
 split={"header":0 if rT else 8*len(kL),"header_crlf":0 if
  rT else 8*len(eol),"encoded_chars":8*mn,
  "encoded_line_crlfs":8*len(eol)*pu,"footer":0 if rT else 8
  *len(kE),"footer_crlf":0 if rT else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jh=data_bits;kJ=total-jh;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rT:
   if not raw.startswith(kK):
    ok=False
   raw=raw[len(kK):]
   if not raw.endswith(kD):
    ok=False
   raw=raw[:len(raw)-len(kD)]if kD else raw
  if not eol:
   iR=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pu:
    ok=False
   iR=b"".join(rows)
  if iR!=th:
   ok=False
  jg=cY(iR,alphabet_mode)
  if jg is None:
   ok=False;jg=b""
  mz=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jg)<mz:
   ok=False
  if any(jg[mz:]):
   ok=False
  jg=jg[:mz]
  if alphabet_mode=="check":
   if len(jg)<4:
    ok=False;jg=b""
   else:
    body,chk=(jg[:-4],jg[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jg=body
  if jg!=payload:
   ok=False
  if len(jg)!=data_bytes:
   ok=False
  fork=jg
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gx=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gx-wlit*(t+1)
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
 elements=[];element_bases=[];mm=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mm+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mm))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kJ/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kJ\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pz=((0,n,"z85",data_mode,n,8*len(kK),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kL,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pu,len(kK),len(th),pw,byte_pad,
  len(text),mn,pu,th.count(b" "),len(kD),len
  (kD),len(text),line_size,data_mode,len(kK),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kL.encode()),tuple(kE.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kK)),("data_bytes",data_bytes),("lines",
  pu),("encoded_chars",len(th)),("zero_pad_bytes",pw),
  ("space_chars",th.count(b" ")),("text_bytes",len(text)))
 return{"total":total,"header":kJ,"preamble":kJ,
  "payload":jh,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pz,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pw,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kJ,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pw,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pw,"archive_pad_bytes":pw,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pu,len(th),pw,mn)
  ,"trailer_hex":(tuple(kD),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kK),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kK),"main_block":len
  (kK),"file_block":len(kK),"archive_block_bytes":len(
  kK)+len(kD),"dir_offset":len(kK),
  "dir_length":pu,"offsets":(len(kK),),"header_bytes":
  kK,"z85_text":text,"space_chars":th.count(b" "),
  "z85_data":payload,"z85_encoded":th}
gD=("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789!#$%&()*+,./:;<=>?""@[]^_`{|}~\"")
def gG(mode):
 if mode=="rev_alpha":
  return gD[::-1]
 return gD
def db(data,mode):
 alpha=gG(mode);b=0;n=0;c13=0;c14=0;pairs=0;chars=[]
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
def fW(payload,alphabet_mode,jf,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 th,stats=db(data,alphabet_mode)
 if alphabet_mode=="space":
  groups=[th[j:j+8]for j in range(0,len(th),8)];th=" ".join(groups)
 raw=th.encode()
 return raw,len(raw),stats
def b7(th,alphabet_mode):
 try:
  text=th.decode("ascii")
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
 alpha=gG(alphabet_mode)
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
 back=bytes(raw);again,_stats=db(back,alphabet_mode)
 if again!=text:
  return None
 return back
def j6(seq,line_size=64,alphabet_mode="primary",jf=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=h7(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,oi(v))if v else 0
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
  pU=(data_bits+7)//8;data_bytes=dict_bytes+pU
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pU*8-data_bits)).to_bytes(pU,"big")if pU else b""
  else:
   sym=bytes(pU)
  payload=dictionary+sym;byte_pad=pU*8-data_bits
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
  kL=(f"-----begin {member_name}-----")
  kE=(f"-----end {member_name}-----")
 else:
  kL=(f"-----BEGIN {member_name}-----")
  kE=(f"-----END {member_name}-----")
 kK=kL.encode()+eol;kD=kE.encode()+eol
 th,mn,stats=fW(payload,alphabet_mode,
  jf,container_mode)
 (sZ,s0,pair_count,final_n,final_b,pw)=stats
 if line_size:
  lines=[th[i:i+line_size]for i in range(0,len(th),line_size)]
 else:
  lines=[th]if th else[]
 pu=len(lines)
 rT=container_mode in("no_header_footer","header_footer_excluded")
 mL=b""if rT else kK
 mM=b""if rT else kD;body=b"".join(line+eol for line in lines)
 text=mL+body+mM
 split={"header":0 if rT else 8*len(kL),"header_crlf":0 if
  rT else 8*len(eol),"encoded_chars":8*mn,
  "encoded_line_crlfs":8*len(eol)*pu,"footer":0 if rT else 8
  *len(kE),"footer_crlf":0 if rT else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jh=data_bits;kJ=total-jh;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rT:
   if not raw.startswith(kK):
    ok=False
   raw=raw[len(kK):]
   if not raw.endswith(kD):
    ok=False
   raw=raw[:len(raw)-len(kD)]if kD else raw
  if not eol:
   iR=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pu:
    ok=False
   iR=b"".join(rows)
  if iR!=th:
   ok=False
  jg=b7(iR,alphabet_mode)
  if jg is None:
   ok=False;jg=b""
  mz=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jg)!=mz:
   ok=False
  if alphabet_mode=="check":
   if len(jg)<4:
    ok=False;jg=b""
   else:
    body,chk=(jg[:-4],jg[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jg=body
  if jg!=payload:
   ok=False
  if len(jg)!=data_bytes:
   ok=False
  fork=jg
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gx=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gx-wlit*(t+1)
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
 elements=[];element_bases=[];mm=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mm+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mm))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kJ/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kJ\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pz=((0,n,"base91",data_mode,n,8*len(kK),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kL,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pu,len(kK),len(th),pw,byte_pad,
  len(text),mn,pu,th.count(b" "),len(kD),len
  (kD),len(text),line_size,data_mode,len(kK),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kL.encode()),tuple(kE.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kK)),("data_bytes",data_bytes),("lines",
  pu),("encoded_chars",len(th)),("final_flush_chars",
  pw),("space_chars",th.count(b" ")),("text_bytes",len(text))
  ,("chunk13_count",sZ),("chunk14_count",s0),("pair_count",
  pair_count),("final_n",final_n),("final_b",final_b))
 return{"total":total,"header":kJ,"preamble":kJ,
  "payload":jh,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pz,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pw,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kJ,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pw,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pw,"archive_pad_bytes":pw,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pu,len(th),pw,mn)
  ,"trailer_hex":(tuple(kD),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kK),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kK),"main_block":len
  (kK),"file_block":len(kK),"archive_block_bytes":len(
  kK)+len(kD),"dir_offset":len(kK),
  "dir_length":pu,"offsets":(len(kK),),"header_bytes":
  kK,"base91_text":text,"space_chars":th.count(b" "),
  "base91_data":payload,"base91_encoded":th}
def jP(data,i,cur,limit,mode):
 b=data[i]
 if b in(32,9):
  if mode=="escape_ws"or i==len(data)-1:
   return 3
  nxt=jP(data,i+1,cur+1,limit,mode)
  return 3 if cur+1+nxt>limit else 1
 if(33<=b<=60 or 62<=b<=126)and not(mode=="escape_dot_dash"and b in(46,45
  )):
  return 1
 return 3
def n5(data,i,cur,limit,mode):
 b=data[i];ln=jP(data,i,cur,limit,mode)
 if ln==1:
  kind="litws"if b in(32,9)else"literal"
  return bytes([b]),kind
 fmt="=%02x"if mode=="lower_hex"else"=%02X";kind="escws"if b in(32,9)else"escaped"
 return(fmt%b).encode(),kind
def f5(data,mode,line_size,eol):
 limit=line_size-1 if line_size else 10**9;lines=[];cur=bytearray()
 counts={"literal":0,"escaped":0,"litws":0,"escws":0}
 for i in range(len(data)):
  while True:
   tok,kind=n5(data,i,len(cur),limit,mode)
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
def lS(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return f5(data,alphabet_mode,line_size,eol)
def e3(body,mode,line_size,eol,o3):
 if not body:
  return b""if not o3 else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(o3):
   return None
  qW=[]
  for j,row in enumerate(rows):
   if line_size and len(row)>line_size:
    return None
   if j<len(rows)-1:
    if not row.endswith(b"="):
     return None
    s5=row[:-1]
   else:
    s5=row
   if s5[-1:]in(b" ",b"\t"):
    return None
   qW.append(s5)
 else:
  qW=[];pos=0
  for j,ln in enumerate(o3):
   s5=body[pos:pos+ln]
   if len(s5)!=ln:
    return None
   pos+=ln
   if j<len(o3)-1:
    if body[pos:pos+1]!=b"=":
     return None
    pos+=1
   if s5[-1:]in(b" ",b"\t"):
    return None
   qW.append(s5)
  if pos!=len(body):
   return None
 if[len(c)for c in qW]!=o3:
  return None
 text=b"".join(qW)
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
 back=bytes(out);again,_c,_s,_l=f5(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def tY(seq,line_size=76,alphabet_mode="primary",jf=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=h7(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,oi(v))if v else 0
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
  pU=(data_bits+7)//8;data_bytes=dict_bytes+pU
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pU*8-data_bits)).to_bytes(pU,"big")if pU else b""
  else:
   sym=bytes(pU)
  payload=dictionary+sym;byte_pad=pU*8-data_bits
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
  kL=(f"-----begin {member_name}-----")
  kE=(f"-----end {member_name}-----")
 else:
  kL=(f"-----BEGIN {member_name}-----")
  kE=(f"-----END {member_name}-----")
 kK=kL.encode()+eol;kD=kE.encode()+eol
 th,mn,stats,lines=lS(payload,alphabet_mode,
  line_size,eol)
 (o5,oJ,kR,kr,pw,lI,
  max_line_len,mean_line_len)=stats
 pu=len(lines)
 rT=container_mode in("no_header_footer","header_footer_excluded")
 mL=b""if rT else kK
 mM=b""if rT else kD;body=th+(eol if lines else b"")
 text=mL+body+mM
 split={"header":0 if rT else 8*len(kL),"header_crlf":0 if
  rT else 8*len(eol),"literal_chars":8*o5,"escaped_triplets"
  :24*oJ,"literal_space_tab":8*kR,"escaped_space_tab":24*
  kr,"soft_breaks":8*pw,"soft_break_crlfs":8*len(eol)*
  pw,"final_crlf":8*len(eol)if lines else 0,"footer":0 if rT
  else 8*len(kE),"footer_crlf":0 if rT else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jh=data_bits;kJ=total-jh;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rT:
   if not raw.startswith(kK):
    ok=False
   raw=raw[len(kK):]
   if not raw.endswith(kD):
    ok=False
   raw=raw[:len(raw)-len(kD)]if kD else raw
  iR=raw
  if iR!=body:
   ok=False
  jg=e3(iR,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if jg is None:
   ok=False;jg=b""
  mz=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jg)!=mz:
   ok=False
  if alphabet_mode=="check":
   if len(jg)<4:
    ok=False;jg=b""
   else:
    body,chk=(jg[:-4],jg[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jg=body
  if jg!=payload:
   ok=False
  if len(jg)!=data_bytes:
   ok=False
  fork=jg
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gx=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gx-wlit*(t+1)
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
 elements=[];element_bases=[];mm=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mm+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mm))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kJ/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kJ\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pz=((0,n,"qp",data_mode,n,8*len(kK),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kL,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pu,len(kK),mn,pw,byte_pad,len
  (text),mn,pu,kR,len(kD),len(
  kD),len(text),line_size,data_mode,len(kK),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kL.encode()),tuple(kE.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kK)),("data_bytes",data_bytes),("lines",
  pu),("encoded_chars",mn),("soft_breaks",pw),(
  "literal_space_tab",kR),("text_bytes",len(text)),(
  "literal_count",o5),("escaped_count",oJ),(
  "escaped_space_tab",kr),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":kJ,"preamble":kJ,
  "payload":jh,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pz,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pw,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kJ,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pw,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pw,"archive_pad_bytes":pw,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pu,mn,pw,mn),
  "trailer_hex":(tuple(kD),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kK),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kK),"main_block":len
  (kK),"file_block":len(kK),"archive_block_bytes":len(
  kK)+len(kD),"dir_offset":len(kK),
  "dir_length":pu,"offsets":(len(kK),),"header_bytes":
  kK,"qp_text":text,"space_chars":kR,"qp_data":payload,
  "qp_encoded":th}
lB=set(b"ABCDEFGHIJKLMNOPQRSTUVWXYZ"b"abcdefghijklmnopqrstuvwxyz"
 b"0123456789-._~")
qo=set(b"!$&'()*+,;=")
def h0(byte,mode):
 if mode=="escape_tilde"and byte==126:
  return False
 if byte in lB:
  return True
 if mode=="subdelims"and byte in qo:
  return True
 if mode=="path"and byte in(47,58):
  return True
 return False
def lR(byte,mode):
 if mode=="form_plus"and byte==32:
  return b"+","plus"
 if h0(byte,mode):
  return bytes([byte]),"literal"
 fmt="%%%02x"if mode=="lower_hex"else"%%%02X"
 return(fmt%byte).encode(),"escaped"
def e2(data,mode,line_size,eol):
 lines=[];cur=bytearray();counts={"literal":0,"escaped":0,"space":0,"plus":0}
 for byte in data:
  tok,kind=lR(byte,mode)
  if line_size and cur and len(cur)+len(tok)>line_size:
   lines.append(bytes(cur));cur=bytearray()
  cur+=tok;counts[kind]+=1
  if kind=="plus":
   counts["literal"]+=1
  if byte==32:
   counts["space"]+=1
 if cur:
  lines.append(bytes(cur))
 pw=len(lines)-1 if lines else 0;body=eol.join(lines)
 encoded_chars=sum(len(r)for r in lines);phys=[len(r)for r in lines]
 stats=(counts["literal"],counts["escaped"],counts["space"],counts["plus"
  ],pw,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def jO(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return e2(data,alphabet_mode,line_size,eol)
def eo(body,mode,line_size,eol,o3):
 if not body:
  return b""if not o3 else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(o3):
   return None
  qW=rows
 else:
  qW=[];pos=0
  for ln in o3:
   s5=body[pos:pos+ln]
   if len(s5)!=ln:
    return None
   pos+=ln;qW.append(s5)
  if pos!=len(body):
   return None
 if[len(c)for c in qW]!=o3:
  return None
 for row in qW:
  if line_size and len(row)>line_size:
   return None
  if row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qW)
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
  elif h0(c,mode):
   out.append(c);i+=1
  else:
   return None
 back=bytes(out);again,_c,_s,_l=e2(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def r6(seq,line_size=64,alphabet_mode="primary",jf=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=h7(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,oi(v))if v else 0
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
  pU=(data_bits+7)//8;data_bytes=dict_bytes+pU
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pU*8-data_bits)).to_bytes(pU,"big")if pU else b""
  else:
   sym=bytes(pU)
  payload=dictionary+sym;byte_pad=pU*8-data_bits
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
  kL=(f"-----begin {member_name}-----")
  kE=(f"-----end {member_name}-----")
 else:
  kL=(f"-----BEGIN {member_name}-----")
  kE=(f"-----END {member_name}-----")
 kK=kL.encode()+eol;kD=kE.encode()+eol
 th,mn,stats,lines=jO(payload,alphabet_mode,
  line_size,eol)
 (o5,oJ,kR,kr,pw,lI,
  max_line_len,mean_line_len)=stats
 pu=len(lines)
 rT=container_mode in("no_header_footer","header_footer_excluded")
 mL=b""if rT else kK
 mM=b""if rT else kD;body=th+(eol if lines else b"")
 text=mL+body+mM
 split={"header":0 if rT else 8*len(kL),"header_crlf":0 if
  rT else 8*len(eol),"literal_chars":8*o5,"percent_triplets"
  :24*oJ,"line_crlfs":8*len(eol)*pw,"final_crlf":8*len(eol)
  if lines else 0,"footer":0 if rT else 8*len(kE),
  "footer_crlf":0 if rT else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jh=data_bits;kJ=total-jh;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rT:
   if not raw.startswith(kK):
    ok=False
   raw=raw[len(kK):]
   if not raw.endswith(kD):
    ok=False
   raw=raw[:len(raw)-len(kD)]if kD else raw
  iR=raw
  if iR!=body:
   ok=False
  jg=eo(iR,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if jg is None:
   ok=False;jg=b""
  mz=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jg)!=mz:
   ok=False
  if alphabet_mode=="check":
   if len(jg)<4:
    ok=False;jg=b""
   else:
    body,chk=(jg[:-4],jg[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jg=body
  if jg!=payload:
   ok=False
  if len(jg)!=data_bytes:
   ok=False
  fork=jg
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gx=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gx-wlit*(t+1)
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
 elements=[];element_bases=[];mm=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mm+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mm))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kJ/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kJ\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pz=((0,n,"pct",data_mode,n,8*len(kK),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kL,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pu,len(kK),mn,pw,byte_pad,len
  (text),mn,pu,kR,len(kD),len(
  kD),len(text),line_size,data_mode,len(kK),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kL.encode()),tuple(kE.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kK)),("data_bytes",data_bytes),("lines",
  pu),("encoded_chars",mn),("line_breaks",pw),(
  "space_count",kR),("text_bytes",len(text)),("literal_count",
  o5),("escaped_count",oJ),("plus_count",kr),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len))
 return{"total":total,"header":kJ,"preamble":kJ,
  "payload":jh,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pz,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pw,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kJ,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pw,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pw,"archive_pad_bytes":pw,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pu,mn,pw,mn),
  "trailer_hex":(tuple(kD),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kK),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kK),"main_block":len
  (kK),"file_block":len(kK),"archive_block_bytes":len(
  kK)+len(kD),"dir_offset":len(kK),
  "dir_length":pu,"offsets":(len(kK),),"header_bytes":
  kK,"pct_text":text,"space_chars":kR,"pct_data":
  payload,"pct_encoded":th}
def h5(mode):
 if mode=="offset0200":
  return 0x200
 if mode=="basic":
  return 0
 return 0x100
def h4(data,mode):
 offset=h5(mode)
 return"".join(chr(offset+byte)for byte in data)
def f4(data,mode):
 mapped=h4(data,mode)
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
def ep(data,mode,line_size,eol):
 raw=f4(data,mode);mapped=h4(data,mode)
 basic=sum(1 for ch in mapped if ord(ch)<128);rV=len(mapped)-basic
 ts=raw.count(b"-");iT=raw.find(b"-")
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pw=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(basic,rV,ts,iT,pw,encoded_chars,max(
  phys)if phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def h3(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return ep(data,alphabet_mode,line_size,eol)
def dC(body,mode,line_size,eol,o3):
 if not body:
  return b""if not o3 else None
 qW=[];pos=0
 for idx,ln in enumerate(o3):
  s5=body[pos:pos+ln]
  if len(s5)!=ln:
   return None
  pos+=ln;qW.append(s5)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qW:
  if line_size and len(row)>line_size:
   return None
  if mode!="basic"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qW)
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
 offset=h5(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=ep(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def pC(seq,line_size=64,alphabet_mode="primary",jf=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=h7(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,oi(v))if v else 0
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
  pU=(data_bits+7)//8;data_bytes=dict_bytes+pU
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pU*8-data_bits)).to_bytes(pU,"big")if pU else b""
  else:
   sym=bytes(pU)
  payload=dictionary+sym;byte_pad=pU*8-data_bits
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
  kL=(f"-----begin {member_name}-----")
  kE=(f"-----end {member_name}-----")
 else:
  kL=(f"-----BEGIN {member_name}-----")
  kE=(f"-----END {member_name}-----")
 kK=kL.encode()+eol;kD=kE.encode()+eol
 th,mn,stats,lines=h3(payload,alphabet_mode,
  line_size,eol)
 (o5,oJ,kR,kr,pw,lI,
  max_line_len,mean_line_len)=stats
 pu=len(lines)
 rT=container_mode in("no_header_footer","header_footer_excluded")
 mL=b""if rT else kK
 mM=b""if rT else kD;body=th+(eol if lines else b"")
 text=mL+body+mM
 split={"header":0 if rT else 8*len(kL),"header_crlf":0 if
  rT else 8*len(eol),"punycode_body_chars":8*(mn-
  kR),"delimiter_hyphens":8*kR,"line_crlfs":8*len(eol)*
  pw,"final_crlf":8*len(eol)if lines else 0,"footer":0 if rT
  else 8*len(kE),"footer_crlf":0 if rT else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jh=data_bits;kJ=total-jh;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rT:
   if not raw.startswith(kK):
    ok=False
   raw=raw[len(kK):]
   if not raw.endswith(kD):
    ok=False
   raw=raw[:len(raw)-len(kD)]if kD else raw
  iR=raw
  if iR!=body:
   ok=False
  jg=dC(iR,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if jg is None:
   ok=False;jg=b""
  mz=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jg)!=mz:
   ok=False
  if alphabet_mode=="check":
   if len(jg)<4:
    ok=False;jg=b""
   else:
    body,chk=(jg[:-4],jg[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jg=body
  if jg!=payload:
   ok=False
  if len(jg)!=data_bytes:
   ok=False
  fork=jg
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gx=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gx-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mm=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mm+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mm))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kJ/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kJ\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pz=((0,n,"puny",data_mode,n,8*len(kK),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kL,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pu,len(kK),mn,pw,byte_pad,len
  (text),mn,pu,kR,len(kD),len(
  kD),len(text),line_size,data_mode,len(kK),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kL.encode()),tuple(kE.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kK)),("data_bytes",data_bytes),("lines",
  pu),("encoded_chars",mn),("line_breaks",pw),(
  "delimiter_hyphens",kR),("text_bytes",len(text)),(
  "basic_count",o5),("nonbasic_count",oJ),(
  "first_hyphen_pos",kr),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":kJ,"preamble":kJ,
  "payload":jh,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pz,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pw,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kJ,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pw,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pw,"archive_pad_bytes":pw,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pu,mn,pw,mn),
  "trailer_hex":(tuple(kD),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kK),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kK),"main_block":len
  (kK),"file_block":len(kK),"archive_block_bytes":len(
  kK)+len(kD),"dir_offset":len(kK),
  "dir_length":pu,"offsets":(len(kK),),"header_bytes":
  kK,"puny_text":text,"hyphen_chars":kR,"puny_data":
  payload,"puny_encoded":th}
def ii(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("basic","optional"):
  return 0
 return 0x100
def ih(data,mode):
 offset=ii(mode)
 return"".join(chr(offset+byte)for byte in data)
sR=set("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789'(),-./:? \t\r\n")
def ic(ch,mode):
 if mode=="optional":
  return ch in sR
 return ch.encode("utf-7")==ch.encode("ascii","ignore")and ord(ch)<128
def ig(mapped):
 import base64 as _b64;out=bytearray();i=0
 while i<len(mapped):
  ch=mapped[i]
  if ch=="+":
   out+=b"+-";i+=1
  elif ch in sR:
   out+=ch.encode();i+=1
  else:
   j=i
   while j<len(mapped)and mapped[j]not in sR and mapped[j]!="+":
    j+=1
   raw=mapped[i:j].encode("utf-16-be")
   out+=b"+"+_b64.b64encode(raw).rstrip(b"=")+b"-";i=j
 return bytes(out)
def ga(data,mode):
 mapped=ih(data,mode)
 if mode=="optional":
  return ig(mapped)
 raw=mapped.encode("utf-7")
 if mode=="imap":
  raw=raw.replace(b"/",b",")
 return raw
def lW(raw,mode):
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
def ew(data,mode,line_size,eol):
 raw=ga(data,mode);mapped=ih(data,mode)
 direct=sum(1 for ch in mapped if ic(ch,mode));ud=len(mapped)-direct
 starts,terms=lW(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pw=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(direct,ud,len(starts),starts[0]if starts else-1,pw,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,len(terms),tuple(starts),tuple(terms))
 return body,encoded_chars,stats,lines
def ie(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return ew(data,alphabet_mode,line_size,eol)
def dI(body,mode,line_size,eol,o3):
 if not body:
  return b""if not o3 else None
 qW=[];pos=0
 for idx,ln in enumerate(o3):
  s5=body[pos:pos+ln]
  if len(s5)!=ln:
   return None
  pos+=ln;qW.append(s5)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qW:
  if line_size and len(row)>line_size:
   return None
  if mode not in("basic","optional")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qW)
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
 offset=ii(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=ew(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def p4(seq,line_size=64,alphabet_mode="primary",jf=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=h7(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,oi(v))if v else 0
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
  pU=(data_bits+7)//8;data_bytes=dict_bytes+pU
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pU*8-data_bits)).to_bytes(pU,"big")if pU else b""
  else:
   sym=bytes(pU)
  payload=dictionary+sym;byte_pad=pU*8-data_bits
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
  kL=(f"-----begin {member_name}-----")
  kE=(f"-----end {member_name}-----")
 else:
  kL=(f"-----BEGIN {member_name}-----")
  kE=(f"-----END {member_name}-----")
 kK=kL.encode()+eol;kD=kE.encode()+eol
 th,mn,stats,lines=ie(payload,alphabet_mode,
  line_size,eol)
 (o5,oJ,kR,kr,pw,lI,
  max_line_len,mean_line_len,nK,pR,sC)=stats
 pu=len(lines)
 rT=container_mode in("no_header_footer","header_footer_excluded")
 mL=b""if rT else kK
 mM=b""if rT else kD;body=th+(eol if lines else b"")
 text=mL+body+mM
 split={"header":0 if rT else 8*len(kL),"header_crlf":0 if
  rT else 8*len(eol),"utf7_body_chars":8*(mn-kR-
  nK),"shift_starts":8*kR,"shift_terminators":8*
  nK,"line_crlfs":8*len(eol)*pw,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if rT else 8*len(kE),
  "footer_crlf":0 if rT else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jh=data_bits;kJ=total-jh;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rT:
   if not raw.startswith(kK):
    ok=False
   raw=raw[len(kK):]
   if not raw.endswith(kD):
    ok=False
   raw=raw[:len(raw)-len(kD)]if kD else raw
  iR=raw
  if iR!=body:
   ok=False
  jg=dI(iR,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if jg is None:
   ok=False;jg=b""
  mz=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jg)!=mz:
   ok=False
  if alphabet_mode=="check":
   if len(jg)<4:
    ok=False;jg=b""
   else:
    body,chk=(jg[:-4],jg[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jg=body
  if jg!=payload:
   ok=False
  if len(jg)!=data_bytes:
   ok=False
  fork=jg
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gx=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gx-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mm=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mm+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mm))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kJ/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kJ\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pz=((0,n,"utf7",data_mode,n,8*len(kK),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kL,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pu,len(kK),mn,pw,byte_pad,len
  (text),mn,pu,kR,len(kD),len(
  kD),len(text),line_size,data_mode,len(kK),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kL.encode()),tuple(kE.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kK)),("data_bytes",data_bytes),("lines",
  pu),("encoded_chars",mn),("line_breaks",pw),(
  "shift_starts",kR),("text_bytes",len(text)),("direct_count",
  o5),("shifted_count",oJ),("first_shift_pos",kr),
  ("max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "shift_terminators",nK),("shift_start_positions",pR),(
  "shift_terminator_positions",sC))
 return{"total":total,"header":kJ,"preamble":kJ,
  "payload":jh,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pz,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pw,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kJ,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pw,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pw,"archive_pad_bytes":pw,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pu,mn,pw,mn),
  "trailer_hex":(tuple(kD),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kK),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kK),"main_block":len
  (kK),"file_block":len(kK),"archive_block_bytes":len(
  kK)+len(kD),"dir_offset":len(kK),
  "dir_length":pu,"offsets":(len(kK),),"header_bytes":
  kK,"utf7_text":text,"shift_chars":kR,"utf7_data":
  payload,"utf7_encoded":th}
def ib(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("xesc","chrprint"):
  return 0
 return 0x100
def ia(byte,mode):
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
def f9(data,mode):
 return"".join(ia(byte,mode)for byte in data).encode("ascii")
def lV(raw,mode):
 hexset=set(b"0123456789ABCDEFabcdef");dist=[0]*16;esc=0;first= -1;oT=0;i=0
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
    oT+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 ob=raw.count(92);u_count=raw.count(117)+raw.count(85)
 if mode=="chrprint":
  u_count=esc
 elif mode in("xesc","html"):
  u_count=0
 other=len(raw)-ob-u_count-oT
 return(ob,u_count,esc,first,oT,tuple(dist),other)
def ev(data,mode,line_size,eol):
 raw=f9(data,mode)
 (ob,u_count,esc,first,oT,dist,other)=lV(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pw=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(ob,u_count,esc,first,pw,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oT,
  dist,other)
 return body,encoded_chars,stats,lines
def h9(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return ev(data,alphabet_mode,line_size,eol)
def dH(body,mode,line_size,eol,o3):
 if not body:
  return b""if not o3 else None
 qW=[];pos=0
 for idx,ln in enumerate(o3):
  s5=body[pos:pos+ln]
  if len(s5)!=ln:
   return None
  pos+=ln;qW.append(s5)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qW:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qW)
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
 back=bytes(out);again,_c,_s,_l=ev(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def p2(seq,line_size=64,alphabet_mode="primary",jf=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=h7(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,oi(v))if v else 0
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
  pU=(data_bits+7)//8;data_bytes=dict_bytes+pU
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pU*8-data_bits)).to_bytes(pU,"big")if pU else b""
  else:
   sym=bytes(pU)
  payload=dictionary+sym;byte_pad=pU*8-data_bits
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
  kL=(f"-----begin {member_name}-----")
  kE=(f"-----end {member_name}-----")
 else:
  kL=(f"-----BEGIN {member_name}-----")
  kE=(f"-----END {member_name}-----")
 kK=kL.encode()+eol;kD=kE.encode()+eol
 th,mn,stats,lines=h9(payload,alphabet_mode,
  line_size,eol)
 (o5,oJ,kR,kr,pw,lI,
  max_line_len,mean_line_len,nK,pR,sC)=stats
 pu=len(lines)
 rT=container_mode in("no_header_footer","header_footer_excluded")
 mL=b""if rT else kK
 mM=b""if rT else kD;body=th+(eol if lines else b"")
 text=mL+body+mM
 split={"header":0 if rT else 8*len(kL),"header_crlf":0 if
  rT else 8*len(eol),"backslash_chars":8*o5,"u_chars":8*
  oJ,"hex_digit_chars":8*nK,"other_body_chars":8*sC,
  "line_crlfs":8*len(eol)*pw,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if rT else 8*len(kE),"footer_crlf":0 if
  rT else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jh=data_bits;kJ=total-jh;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rT:
   if not raw.startswith(kK):
    ok=False
   raw=raw[len(kK):]
   if not raw.endswith(kD):
    ok=False
   raw=raw[:len(raw)-len(kD)]if kD else raw
  iR=raw
  if iR!=body:
   ok=False
  jg=dH(iR,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if jg is None:
   ok=False;jg=b""
  mz=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jg)!=mz:
   ok=False
  if alphabet_mode=="check":
   if len(jg)<4:
    ok=False;jg=b""
   else:
    body,chk=(jg[:-4],jg[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jg=body
  if jg!=payload:
   ok=False
  if len(jg)!=data_bytes:
   ok=False
  fork=jg
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gx=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gx-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mm=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mm+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mm))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kJ/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kJ\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pz=((0,n,"uesc",data_mode,n,8*len(kK),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kL,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pu,len(kK),mn,pw,byte_pad,len
  (text),mn,pu,kR,len(kD),len(
  kD),len(text),line_size,data_mode,len(kK),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kL.encode()),tuple(kE.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kK)),("data_bytes",data_bytes),("lines",
  pu),("encoded_chars",mn),("line_breaks",pw),(
  "escape_count",kR),("text_bytes",len(text)),("backslash_count"
  ,o5),("u_count",oJ),("first_escape_pos",kr),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",nK),("hex_digit_distribution",pR),(
  "other_body_chars",sC))
 return{"total":total,"header":kJ,"preamble":kJ,
  "payload":jh,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pz,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pw,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kJ,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pw,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pw,"archive_pad_bytes":pw,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pu,mn,pw,mn),
  "trailer_hex":(tuple(kD),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kK),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kK),"main_block":len
  (kK),"file_block":len(kK),"archive_block_bytes":len(
  kK)+len(kD),"dir_offset":len(kK),
  "dir_length":pu,"offsets":(len(kK),),"header_bytes":
  kK,"uesc_text":text,"escape_chars":kR,"uesc_data":
  payload,"uesc_encoded":th}
def hU(byte,mode):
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
def f1(data,mode):
 return"".join(hU(byte,mode)for byte in data).encode("ascii")
def gM(mode):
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
def lK(raw,mode):
 dist=[0]*16;ent=0;first= -1;oT=0;amp=0;hash_count=0;x_count=0;semi=0
 pat=gM(mode);i=0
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
     oT+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-amp-hash_count-x_count-oT-semi
 return(amp,hash_count,ent,first,oT,tuple(dist),other,x_count,semi
  )
def em(data,mode,line_size,eol):
 raw=f1(data,mode)
 (amp,hash_count,ent,first,oT,dist,other,x_count,semi)=lK(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pw=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(amp,hash_count,ent,first,pw,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oT,dist,
  other,x_count,semi)
 return body,encoded_chars,stats,lines
def hT(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return em(data,alphabet_mode,line_size,eol)
def dA(body,mode,line_size,eol,o3):
 if not body:
  return b""if not o3 else None
 qW=[];pos=0
 for idx,ln in enumerate(o3):
  s5=body[pos:pos+ln]
  if len(s5)!=ln:
   return None
  pos+=ln;qW.append(s5)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qW:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","css")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qW)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=gM(mode)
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
 back=bytes(out);again,_c,_s,_l=em(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def oS(seq,line_size=64,alphabet_mode="primary",jf=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=h7(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,oi(v))if v else 0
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
  pU=(data_bits+7)//8;data_bytes=dict_bytes+pU
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pU*8-data_bits)).to_bytes(pU,"big")if pU else b""
  else:
   sym=bytes(pU)
  payload=dictionary+sym;byte_pad=pU*8-data_bits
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
  kL=(f"-----begin {member_name}-----")
  kE=(f"-----end {member_name}-----")
 else:
  kL=(f"-----BEGIN {member_name}-----")
  kE=(f"-----END {member_name}-----")
 kK=kL.encode()+eol;kD=kE.encode()+eol
 th,mn,stats,lines=hT(payload,alphabet_mode,
  line_size,eol)
 (o5,oJ,kR,kr,pw,lI,
  max_line_len,mean_line_len,nK,pR,sC,x_count,
  nD)=stats
 pu=len(lines)
 rT=container_mode in("no_header_footer","header_footer_excluded")
 mL=b""if rT else kK
 mM=b""if rT else kD;body=th+(eol if lines else b"")
 text=mL+body+mM
 split={"header":0 if rT else 8*len(kL),"header_crlf":0 if
  rT else 8*len(eol),"ampersand_chars":8*o5,"hash_chars":8*
  oJ,"x_chars":8*x_count,"hex_digit_chars":8*nK,
  "semicolon_chars":8*nD,"other_body_chars":8*sC,
  "line_crlfs":8*len(eol)*pw,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if rT else 8*len(kE),"footer_crlf":0 if
  rT else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jh=data_bits;kJ=total-jh;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rT:
   if not raw.startswith(kK):
    ok=False
   raw=raw[len(kK):]
   if not raw.endswith(kD):
    ok=False
   raw=raw[:len(raw)-len(kD)]if kD else raw
  iR=raw
  if iR!=body:
   ok=False
  jg=dA(iR,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if jg is None:
   ok=False;jg=b""
  mz=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jg)!=mz:
   ok=False
  if alphabet_mode=="check":
   if len(jg)<4:
    ok=False;jg=b""
   else:
    body,chk=(jg[:-4],jg[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jg=body
  if jg!=payload:
   ok=False
  if len(jg)!=data_bytes:
   ok=False
  fork=jg
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gx=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gx-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mm=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mm+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mm))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kJ/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kJ\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pz=((0,n,"hent",data_mode,n,8*len(kK),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kL,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pu,len(kK),mn,pw,byte_pad,len
  (text),mn,pu,kR,len(kD),len(
  kD),len(text),line_size,data_mode,len(kK),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kL.encode()),tuple(kE.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kK)),("data_bytes",data_bytes),("lines",
  pu),("encoded_chars",mn),("line_breaks",pw),(
  "entity_count",kR),("text_bytes",len(text)),("ampersand_count"
  ,o5),("hash_count",oJ),("first_entity_pos",kr),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",nK),("hex_digit_distribution",pR),(
  "other_body_chars",sC),("x_count",x_count),("semicolon_count",
  nD),("body_chars",mn))
 return{"total":total,"header":kJ,"preamble":kJ,
  "payload":jh,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pz,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pw,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kJ,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pw,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pw,"archive_pad_bytes":pw,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pu,mn,pw,mn),
  "trailer_hex":(tuple(kD),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kK),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kK),"main_block":len
  (kK),"file_block":len(kK),"archive_block_bytes":len(
  kK)+len(kD),"dir_offset":len(kK),
  "dir_length":pu,"offsets":(len(kK),),"header_bytes":
  kK,"hent_text":text,"entity_chars":kR,"hent_data":
  payload,"hent_encoded":th}
def jJ(byte,mode):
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
def gH(data,mode):
 return"".join(jJ(byte,mode)for byte in data).encode("ascii")
def hS(mode):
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
def n1(raw,mode):
 dist=[0]*16;ent=0;first= -1;oT=0;ob=0;tx=0;space=0
 pat=hS(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);ob+=token.count(92);space+=token.count(32)
   digits=m.group(1);lead=len(digits)-len(digits.lstrip(b"0"));tx+=lead
   for c in digits:
    oT+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-ob-oT-space
 return(ob,tx,ent,first,oT,tuple(dist),other,space,
  oT-tx)
def eU(data,mode,line_size,eol):
 raw=gH(data,mode)
 (ob,tx,ent,first,oT,dist,other,space,si)=n1(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pw=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(ob,tx,ent,first,pw,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oT,
  dist,other,space,si)
 return body,encoded_chars,stats,lines
def jI(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return eU(data,alphabet_mode,line_size,eol)
def ej(body,mode,line_size,eol,o3):
 if not body:
  return b""if not o3 else None
 qW=[];pos=0
 for idx,ln in enumerate(o3):
  s5=body[pos:pos+ln]
  if len(s5)!=ln:
   return None
  pos+=ln;qW.append(s5)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qW:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","minimal","hex4","hex5","hex6space")and row[-
   1:]in(b" ",b"\t"):
   return None
 text=b"".join(qW)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=hS(mode)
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
 back=bytes(out);again,_c,_s,_l=eU(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def q0(seq,line_size=64,alphabet_mode="primary",jf=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=h7(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,oi(v))if v else 0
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
  pU=(data_bits+7)//8;data_bytes=dict_bytes+pU
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pU*8-data_bits)).to_bytes(pU,"big")if pU else b""
  else:
   sym=bytes(pU)
  payload=dictionary+sym;byte_pad=pU*8-data_bits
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
  kL=(f"-----begin {member_name}-----")
  kE=(f"-----end {member_name}-----")
 else:
  kL=(f"-----BEGIN {member_name}-----")
  kE=(f"-----END {member_name}-----")
 kK=kL.encode()+eol;kD=kE.encode()+eol
 th,mn,stats,lines=jI(payload,alphabet_mode,
  line_size,eol)
 (o5,oJ,kR,kr,pw,lI,
  max_line_len,mean_line_len,nK,pR,sC,x_count,
  nD)=stats
 pu=len(lines)
 rT=container_mode in("no_header_footer","header_footer_excluded")
 mL=b""if rT else kK
 mM=b""if rT else kD;body=th+(eol if lines else b"")
 text=mL+body+mM
 split={"header":0 if rT else 8*len(kL),"header_crlf":0 if
  rT else 8*len(eol),"backslash_chars":8*o5,
  "leading_zero_hex_digit_chars":8*oJ,"other_hex_digit_chars":8*
  nD,"space_chars":8*x_count,"other_body_chars":8*sC,
  "line_crlfs":8*len(eol)*pw,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if rT else 8*len(kE),"footer_crlf":0 if
  rT else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jh=data_bits;kJ=total-jh;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rT:
   if not raw.startswith(kK):
    ok=False
   raw=raw[len(kK):]
   if not raw.endswith(kD):
    ok=False
   raw=raw[:len(raw)-len(kD)]if kD else raw
  iR=raw
  if iR!=body:
   ok=False
  jg=ej(iR,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if jg is None:
   ok=False;jg=b""
  mz=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jg)!=mz:
   ok=False
  if alphabet_mode=="check":
   if len(jg)<4:
    ok=False;jg=b""
   else:
    body,chk=(jg[:-4],jg[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jg=body
  if jg!=payload:
   ok=False
  if len(jg)!=data_bytes:
   ok=False
  fork=jg
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gx=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gx-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mm=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mm+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mm))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kJ/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kJ\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pz=((0,n,"css",data_mode,n,8*len(kK),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kL,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pu,len(kK),mn,pw,byte_pad,len
  (text),mn,pu,kR,len(kD),len(
  kD),len(text),line_size,data_mode,len(kK),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kL.encode()),tuple(kE.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kK)),("data_bytes",data_bytes),("lines",
  pu),("encoded_chars",mn),("line_breaks",pw),(
  "escape_count",kR),("text_bytes",len(text)),("backslash_count"
  ,o5),("leading_zero_hex_digit_count",oJ),(
  "first_escape_pos",kr),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",nK),(
  "hex_digit_distribution",pR),("other_body_chars",sC),(
  "space_count",x_count),("other_hex_digit_count",nD),(
  "body_chars",mn))
 return{"total":total,"header":kJ,"preamble":kJ,
  "payload":jh,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pz,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pw,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kJ,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pw,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pw,"archive_pad_bytes":pw,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pu,mn,pw,mn),
  "trailer_hex":(tuple(kD),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kK),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kK),"main_block":len
  (kK),"file_block":len(kK),"archive_block_bytes":len(
  kK)+len(kD),"dir_offset":len(kK),
  "dir_length":pu,"offsets":(len(kK),),"header_bytes":
  kK,"css_text":text,"escape_chars":kR,"css_data":
  payload,"css_encoded":th}
def lO(byte,mode):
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
def hX(data,mode):
 return"".join(lO(byte,mode)for byte in data).encode("ascii")
def jM(mode):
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
def qD(raw,mode):
 dist=[0]*16;ent=0;first= -1;oT=0;ob=0;u_count=0;brace=0;oL=0
 pat=jM(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);ob+=token.count(92);u_count+=token.count(117)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    oL+=1
   for c in digits:
    oT+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-ob-u_count-brace-oT
 return(ob,u_count,ent,first,oT,tuple(dist),other,brace,
  oL)
def f2(data,mode,line_size,eol):
 raw=hX(data,mode)
 (ob,u_count,ent,first,oT,dist,other,brace,oL)=qD(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pw=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(ob,u_count,ent,first,pw,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oT,
  dist,other,brace,oL)
 return body,encoded_chars,stats,lines
def lN(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return f2(data,alphabet_mode,line_size,eol)
def e0(body,mode,line_size,eol,o3):
 if not body:
  return b""if not o3 else None
 qW=[];pos=0
 for idx,ln in enumerate(o3):
  s5=body[pos:pos+ln]
  if len(s5)!=ln:
   return None
  pos+=ln;qW.append(s5)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qW:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qW)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=jM(mode)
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
 back=bytes(out);again,_c,_s,_l=f2(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def tv(seq,line_size=64,alphabet_mode="primary",jf=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=h7(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,oi(v))if v else 0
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
  pU=(data_bits+7)//8;data_bytes=dict_bytes+pU
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pU*8-data_bits)).to_bytes(pU,"big")if pU else b""
  else:
   sym=bytes(pU)
  payload=dictionary+sym;byte_pad=pU*8-data_bits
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
  kL=(f"-----begin {member_name}-----")
  kE=(f"-----end {member_name}-----")
 else:
  kL=(f"-----BEGIN {member_name}-----")
  kE=(f"-----END {member_name}-----")
 kK=kL.encode()+eol;kD=kE.encode()+eol
 th,mn,stats,lines=lN(payload,alphabet_mode,
  line_size,eol)
 (o5,oJ,kR,kr,pw,lI,
  max_line_len,mean_line_len,nK,pR,sC,x_count,
  nD)=stats
 pu=len(lines)
 rT=container_mode in("no_header_footer","header_footer_excluded")
 mL=b""if rT else kK
 mM=b""if rT else kD;body=th+(eol if lines else b"")
 text=mL+body+mM
 split={"header":0 if rT else 8*len(kL),"header_crlf":0 if
  rT else 8*len(eol),"backslash_chars":8*o5,"u_chars":8*
  oJ,"brace_chars":8*x_count,"hex_digit_chars":8*nK,
  "other_body_chars":8*sC,"line_crlfs":8*len(eol)*pw,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if rT else 8*
  len(kE),"footer_crlf":0 if rT else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jh=data_bits;kJ=total-jh;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rT:
   if not raw.startswith(kK):
    ok=False
   raw=raw[len(kK):]
   if not raw.endswith(kD):
    ok=False
   raw=raw[:len(raw)-len(kD)]if kD else raw
  iR=raw
  if iR!=body:
   ok=False
  jg=e0(iR,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if jg is None:
   ok=False;jg=b""
  mz=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jg)!=mz:
   ok=False
  if alphabet_mode=="check":
   if len(jg)<4:
    ok=False;jg=b""
   else:
    body,chk=(jg[:-4],jg[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jg=body
  if jg!=payload:
   ok=False
  if len(jg)!=data_bytes:
   ok=False
  fork=jg
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gx=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gx-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mm=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mm+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mm))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kJ/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kJ\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pz=((0,n,"js",data_mode,n,8*len(kK),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kL,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pu,len(kK),mn,pw,byte_pad,len
  (text),mn,pu,kR,len(kD),len(
  kD),len(text),line_size,data_mode,len(kK),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kL.encode()),tuple(kE.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kK)),("data_bytes",data_bytes),("lines",
  pu),("encoded_chars",mn),("line_breaks",pw),(
  "escape_count",kR),("text_bytes",len(text)),("backslash_count"
  ,o5),("u_count",oJ),("first_escape_pos",kr),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",nK),("hex_digit_distribution",pR),(
  "other_body_chars",sC),("brace_count",x_count),(
  "first_hex_digit_one_count",nD),("body_chars",mn))
 return{"total":total,"header":kJ,"preamble":kJ,
  "payload":jh,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pz,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pw,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kJ,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pw,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pw,"archive_pad_bytes":pw,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pu,mn,pw,mn),
  "trailer_hex":(tuple(kD),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kK),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kK),"main_block":len
  (kK),"file_block":len(kK),"archive_block_bytes":len(
  kK)+len(kD),"dir_offset":len(kK),
  "dir_length":pu,"offsets":(len(kK),),"header_bytes":
  kK,"js_text":text,"escape_chars":kR,"js_data":payload
  ,"js_encoded":th}
def gT(byte,mode):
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
def e9(data,mode):
 return"".join(gT(byte,mode)for byte in data).encode("ascii")
def f7(mode):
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
def jQ(raw,mode):
 dist=[0]*16;ent=0;first= -1;oT=0;ob=0;x_count=0;brace=0;oL=0
 pat=f7(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);ob+=token.count(92);x_count+=token.count(120)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    oL+=1
   for c in digits:
    oT+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-ob-x_count-brace-oT
 return(ob,x_count,ent,first,oT,tuple(dist),other,brace,
  oL)
def dE(data,mode,line_size,eol):
 raw=e9(data,mode)
 (ob,x_count,ent,first,oT,dist,other,brace,oL)=jQ(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pw=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(ob,x_count,ent,first,pw,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oT,
  dist,other,brace,oL)
 return body,encoded_chars,stats,lines
def gS(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dE(data,alphabet_mode,line_size,eol)
def dk(body,mode,line_size,eol,o3):
 if not body:
  return b""if not o3 else None
 qW=[];pos=0
 for idx,ln in enumerate(o3):
  s5=body[pos:pos+ln]
  if len(s5)!=ln:
   return None
  pos+=ln;qW.append(s5)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qW:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qW)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=f7(mode)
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
 back=bytes(out);again,_c,_s,_l=dE(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def nA(seq,line_size=64,alphabet_mode="primary",jf=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=h7(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,oi(v))if v else 0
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
  pU=(data_bits+7)//8;data_bytes=dict_bytes+pU
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pU*8-data_bits)).to_bytes(pU,"big")if pU else b""
  else:
   sym=bytes(pU)
  payload=dictionary+sym;byte_pad=pU*8-data_bits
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
  kL=(f"-----begin {member_name}-----")
  kE=(f"-----end {member_name}-----")
 else:
  kL=(f"-----BEGIN {member_name}-----")
  kE=(f"-----END {member_name}-----")
 kK=kL.encode()+eol;kD=kE.encode()+eol
 th,mn,stats,lines=gS(payload,alphabet_mode,
  line_size,eol)
 (o5,oJ,kR,kr,pw,lI,
  max_line_len,mean_line_len,nK,pR,sC,x_count,
  nD)=stats
 pu=len(lines)
 rT=container_mode in("no_header_footer","header_footer_excluded")
 mL=b""if rT else kK
 mM=b""if rT else kD;body=th+(eol if lines else b"")
 text=mL+body+mM
 split={"header":0 if rT else 8*len(kL),"header_crlf":0 if
  rT else 8*len(eol),"backslash_chars":8*o5,"x_chars":8*
  oJ,"brace_chars":8*x_count,"hex_digit_chars":8*nK,
  "other_body_chars":8*sC,"line_crlfs":8*len(eol)*pw,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if rT else 8*
  len(kE),"footer_crlf":0 if rT else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jh=data_bits;kJ=total-jh;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rT:
   if not raw.startswith(kK):
    ok=False
   raw=raw[len(kK):]
   if not raw.endswith(kD):
    ok=False
   raw=raw[:len(raw)-len(kD)]if kD else raw
  iR=raw
  if iR!=body:
   ok=False
  jg=dk(iR,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if jg is None:
   ok=False;jg=b""
  mz=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jg)!=mz:
   ok=False
  if alphabet_mode=="check":
   if len(jg)<4:
    ok=False;jg=b""
   else:
    body,chk=(jg[:-4],jg[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jg=body
  if jg!=payload:
   ok=False
  if len(jg)!=data_bytes:
   ok=False
  fork=jg
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gx=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gx-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mm=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mm+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mm))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kJ/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kJ\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pz=((0,n,"regex",data_mode,n,8*len(kK),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kL,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pu,len(kK),mn,pw,byte_pad,len
  (text),mn,pu,kR,len(kD),len(
  kD),len(text),line_size,data_mode,len(kK),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kL.encode()),tuple(kE.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kK)),("data_bytes",data_bytes),("lines",
  pu),("encoded_chars",mn),("line_breaks",pw),(
  "escape_count",kR),("text_bytes",len(text)),("backslash_count"
  ,o5),("x_count",oJ),("first_escape_pos",kr),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",nK),("hex_digit_distribution",pR),(
  "other_body_chars",sC),("brace_count",x_count),(
  "first_hex_digit_one_count",nD),("body_chars",mn))
 return{"total":total,"header":kJ,"preamble":kJ,
  "payload":jh,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pz,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pw,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kJ,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pw,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pw,"archive_pad_bytes":pw,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pu,mn,pw,mn),
  "trailer_hex":(tuple(kD),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kK),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kK),"main_block":len
  (kK),"file_block":len(kK),"archive_block_bytes":len(
  kK)+len(kD),"dir_offset":len(kK),
  "dir_length":pu,"offsets":(len(kK),),"header_bytes":
  kK,"regex_text":text,"escape_chars":kR,"regex_data":
  payload,"regex_encoded":th}
fK={}
def sP(n):
 if n<0x80:
  return 1
 if n<0x4000:
  return 2
 if n<0x200000:
  return 3
 if n<0x10000000:
  return 4
 return min(9,5+(max(0,n.bit_length()-28)+7)//8)
def hL(packed_bytes,n,coder="lzma2",pr="identifiers",bcj
 =False,ku=False,files=1,folders=None,he=None,
 iU=None):
 if folders is None:
  folders=1;he=[packed_bytes];iU=[n]
 pack=(1+sP(0)+sP(folders)+1+sum(sP(x)for x in
  he)+1+1+4*folders+1)
 if coder=="lzma1":
  iF=1+3+sP(5)+5
 elif coder=="copy":
  iF=1+1
 else:
  iF=1+1+sP(1)+1
 if bcj:
  iF+=1+4
 unpack=(1+1+sP(folders)+1+folders*(sP(2 if bcj else 1)+
  iF)+1+sum(sP(x)for x in iU)+(sP(n)if bcj
  else 0)+1+1+4*folders+1)
 if pr=="none":
  name_prop=0;name_bytes=0
 elif pr=="x":
  name_bytes=4;name_prop=1+sP(1+4*files)+1+4*files
 else:
  name_bytes=24;name_prop=1+sP(1+24*files)+1+24*files
 mG=(1+sP(files)+name_prop+(32 if ku else 0)+1)
 total=1+1+pack+unpack+1+mG+1
 return{"bytes":total,"pack":pack,"unpack":unpack,"files":mG,
  "name_bytes":name_bytes,"name_prop":name_prop}
def lc(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,lm=False,sf=4,coder="lzma2",
 container_mode="primary",pr="identifiers",solid=None,bcj=False,
 ku=False):
 seq=list(seq);n=len(seq);distinct=h7(set(seq));v=len(distinct)
 wlit=max(1,oi(v))if v else 0
 oC=chunk_size if coder=="lzma2"else max(1,n)
 md=[seq[i:i+oC]for i in range(0,n,oC)]if n else[];elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;eN=0
 lit_bits=rep_bits=exp_bits=0;uncomp_bits=0;fr=0;je=0
 packed_bits=0;mm=0;decoded=[];ok=True;he=[]
 for ci,chunk in enumerate(md):
  base=ci*oC;m=len(chunk)
  if coder=="copy":
   payload=m*wlit;pad=(-payload)%8;kJ=0;counts["uncompressed_chunk"]+=1
   mm+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    mm))
   element_bases.append(payload)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   uncomp_bits+=payload;je+=pad;packed_bits+=payload+pad
   he.append((payload+pad)//8)
   per_chunk.append((ci,m,"copy","copy",0,kJ,payload,pad,0))
   decoded.extend(chunk)
   continue
  raw=[];i=0
  while i<m:
   ell,d=lQ(chunk,i,window,max_len,overlap,lm)
   iP=ell<min_match
   if lazy and not iP and i+1<m:
    ra,_dn=lQ(chunk,i+1,window,max_len,overlap,lm)
    if ra>=ell+1:
     iP=True
   if iP:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[1,1,1,1]if sf>0 else[];tokens=[];nL=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=2+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    rx=oi(ell)
    if sf>0 and arg in ring:
     slot=ring.index(arg);charge=4+rx;tkind="rep_match"
    else:
     slot= -1;charge=20+rx;tkind="explicit_match"
    if sf>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[sf:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   nL+=charge
  if coder=="lzma1":
   choice="lzma";kJ=0;payload=nL+32;pad=(-payload)%8;ua=0
   reset="lzma1"
  else:
   i6=nL+32;rJ=(-i6)%8;gB=m*wlit
   nO=(-gB)%8
   if 48+i6+rJ<=24+gB+nO:
    choice="lzma"
   else:
    choice="uncompressed"
   ua=(24+gB+nO-(48+i6+rJ))
   if choice=="lzma":
    kJ=48;payload=i6;pad=rJ;reset="dict+state+props"
   else:
    kJ=24;payload=gB;pad=nO;reset="uncompressed"
    ua= -ua
  chunk_headers+=kJ;je+=pad;packed_bits+=kJ+payload+pad
  he.append((kJ+payload+pad+8)//8 if solid==
   "nonsolid"else 0)
  counts[choice+"_chunk"]+=1
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   kJ,payload,pad,ua))
  if choice=="lzma":
   eN+=nL;fr+=32
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1
    if tkind=="literal":
     lit_bits+=charge
    elif tkind=="rep_match":
     rep_bits+=charge
    else:
     exp_bits+=charge
    mm+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,mm))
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
   uncomp_bits+=payload;mm+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    mm))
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
 if solid=="nonsolid"and len(md)>1:
  end_control=8*len(md)
 packed_bits+=end_control;packed_bytes=packed_bits//8;files=1
 if solid in("solid","nonsolid"):
  files=max(1,-(-n//4096))if n else 1
 if solid=="nonsolid":
  meta=hL(packed_bytes,n,coder=coder,pr=pr,bcj=
   bcj,ku=ku,files=files,folders=len(md)or 1,
   he=he or[0],iU=[len(c)for c in
   md]or[0])
 else:
  meta=hL(packed_bytes,n,coder=coder,pr=pr,bcj=
   bcj,ku=ku,files=files)
 signature=256;hp=8*meta["bytes"]
 if container_mode=="encoded_header":
  tp=meta["bytes"];hh=24+8*tp+8
  enc=hL(hh//8,tp);oF=1+enc["pack"]+enc["unpack"]+1
  hp=8*oF+hh
  meta=dict(meta,bytes=oF,encoded_header_packed=hh)
 elif container_mode=="no_signature":
  signature=0
 elif container_mode=="no_metadata":
  hp=0
 elif container_mode=="no_container":
  signature=0;hp=0
 hE=eN+uncomp_bits
 split={"signature":signature,"metadata":hp,"chunk_headers":
  chunk_headers,"tokens":hE,"end_marker":fr,
  "padding":je,"end_control":end_control}
 total=sum(split.values());payload=hE+fr;header=total-payload
 fixed=total-hE
 if n:
  per=fixed/n
  for t in range(n):
   allocated[t]+=per
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(md),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"packed_bits":packed_bits,"packed_bytes":
  packed_bytes,"metadata":meta,"lit_bits":lit_bits,"rep_bits":rep_bits,
  "exp_bits":exp_bits,"uncomp_bits":uncomp_bits,"files":files,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
fK={}
def gV(byte,mode):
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
def fa(data,mode):
 return"".join(gV(byte,mode)for byte in data).encode("ascii")
def f8(mode):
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
def jR(raw,mode):
 dist=[0]*16;ent=0;first= -1;oT=0;dollar=0;quote=0;ob=0;u_count=0
 zero=0;one=0;pat=f8(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);ob+=token.count(92);u_count+=token.count(117)
   rest=token.replace(digits,b"",1);zero+=rest.count(48);one+=rest.count(49)
   for c in digits:
    oT+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-ob-u_count-zero-one-oT
 return(dollar,quote,ob,u_count,zero,one,ent,first,oT,tuple
  (dist),other)
def dF(data,mode,line_size,eol):
 raw=fa(data,mode)
 (dollar,quote,ob,u_count,zero,one,ent,first,oT,dist,other)\
  =jR(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pw=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,ob,u_count,zero,one,ent,first,pw,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,oT,dist,other)
 return body,encoded_chars,stats,lines
def gU(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dF(data,alphabet_mode,line_size,eol)
def dl(body,mode,line_size,eol,o3):
 if not body:
  return b""if not o3 else None
 qW=[];pos=0
 for idx,ln in enumerate(o3):
  s5=body[pos:pos+ln]
  if len(s5)!=ln:
   return None
  pos+=ln;qW.append(s5)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qW:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qW)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=f8(mode)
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
 back=bytes(out);again,_c,_s,_l=dF(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def nF(seq,line_size=64,alphabet_mode="primary",jf=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=h7(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,oi(v))if v else 0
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
  pU=(data_bits+7)//8;data_bytes=dict_bytes+pU
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pU*8-data_bits)).to_bytes(pU,"big")if pU else b""
  else:
   sym=bytes(pU)
  payload=dictionary+sym;byte_pad=pU*8-data_bits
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
  kL=(f"-----begin {member_name}-----")
  kE=(f"-----end {member_name}-----")
 else:
  kL=(f"-----BEGIN {member_name}-----")
  kE=(f"-----END {member_name}-----")
 kK=kL.encode()+eol;kD=kE.encode()+eol
 th,mn,stats,lines=gU(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,o5,u_count,zero_count,one_count,
  kR,kr,pw,lI,max_line_len,mean_line_len
  ,nK,pR,sC)=stats
 pu=len(lines)
 rT=container_mode in("no_header_footer","header_footer_excluded")
 mL=b""if rT else kK
 mM=b""if rT else kD;body=th+(eol if lines else b"")
 text=mL+body+mM
 split={"header":0 if rT else 8*len(kL),"header_crlf":0 if
  rT else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*o5,"u_chars":8*u_count,
  "zero_chars":8*zero_count,"one_chars":8*one_count,"hex_digit_chars":8*
  nK,"other_body_chars":8*sC,"line_crlfs":8*len(eol)*
  pw,"final_crlf":8*len(eol)if lines else 0,"footer":0 if rT
  else 8*len(kE),"footer_crlf":0 if rT else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jh=data_bits;kJ=total-jh;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rT:
   if not raw.startswith(kK):
    ok=False
   raw=raw[len(kK):]
   if not raw.endswith(kD):
    ok=False
   raw=raw[:len(raw)-len(kD)]if kD else raw
  iR=raw
  if iR!=body:
   ok=False
  jg=dl(iR,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if jg is None:
   ok=False;jg=b""
  mz=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jg)!=mz:
   ok=False
  if alphabet_mode=="check":
   if len(jg)<4:
    ok=False;jg=b""
   else:
    body,chk=(jg[:-4],jg[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jg=body
  if jg!=payload:
   ok=False
  if len(jg)!=data_bytes:
   ok=False
  fork=jg
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gx=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gx-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mm=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mm+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mm))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kJ/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kJ\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pz=((0,n,"shell",data_mode,n,8*len(kK),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kL,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pu,len(kK),mn,pw,byte_pad,len
  (text),mn,pu,kR,len(kD),len(
  kD),len(text),line_size,data_mode,len(kK),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kL.encode()),tuple(kE.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kK)),("data_bytes",data_bytes),("lines",
  pu),("encoded_chars",mn),("line_breaks",pw),(
  "escape_count",kR),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",o5)
  ,("u_count",u_count),("zero_count",zero_count),("one_count",one_count),
  ("first_escape_pos",kr),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",nK),(
  "hex_digit_distribution",pR),("other_body_chars",sC),(
  "body_chars",mn))
 return{"total":total,"header":kJ,"preamble":kJ,
  "payload":jh,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pz,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pw,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kJ,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pw,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pw,"archive_pad_bytes":pw,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pu,mn,pw,mn),
  "trailer_hex":(tuple(kD),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kK),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kK),"main_block":len
  (kK),"file_block":len(kK),"archive_block_bytes":len(
  kK)+len(kD),"dir_offset":len(kK),
  "dir_length":pu,"offsets":(len(kK),),"header_bytes":
  kK,"shell_text":text,"escape_chars":kR,"shell_data":
  payload,"shell_encoded":th}
hO=("primary","boundary","check","minimal","twodigit",
 "chrprint")
def gQ(byte,mode):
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
def e1(data,mode):
 return"".join(gQ(byte,mode)for byte in data).encode("ascii")
def f3(mode):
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
def jN(raw,mode):
 nt=mode in hO;dist=[0]*(8 if nt else 16);ent=0;first= -1
 dollar=0;quote=0;ob=0;u_count=0;x_count=0;kW=0;oT=0
 pat=f3(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);ob+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if nt:
    kW+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oT+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-ob-u_count-x_count-kW-oT
 return(dollar,quote,ob,u_count,x_count,kW,ent,first,
  oT,tuple(dist),other)
def dB(data,mode,line_size,eol):
 raw=e1(data,mode)
 (dollar,quote,ob,u_count,x_count,kW,ent,first,oT,
  dist,other)=jN(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=gQ(byte,mode).encode("ascii")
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
 pw=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,ob,u_count,x_count,kW,ent,first,
  pw,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,oT,dist,other)
 return body,encoded_chars,stats,lines
def gP(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dB(data,alphabet_mode,line_size,eol)
def df(body,mode,line_size,eol,o3):
 if not body:
  return b""if not o3 else None
 qW=[];pos=0
 for idx,ln in enumerate(o3):
  s5=body[pos:pos+ln]
  if len(s5)!=ln:
   return None
  pos+=ln;qW.append(s5)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qW:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qW)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=f3(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in hO:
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
 back=bytes(out);again,_c,_s,_l=dB(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def ns(seq,line_size=64,alphabet_mode="primary",jf=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=h7(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,oi(v))if v else 0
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
  pU=(data_bits+7)//8;data_bytes=dict_bytes+pU
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pU*8-data_bits)).to_bytes(pU,"big")if pU else b""
  else:
   sym=bytes(pU)
  payload=dictionary+sym;byte_pad=pU*8-data_bits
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
  kL=(f"-----begin {member_name}-----")
  kE=(f"-----end {member_name}-----")
 else:
  kL=(f"-----BEGIN {member_name}-----")
  kE=(f"-----END {member_name}-----")
 kK=kL.encode()+eol;kD=kE.encode()+eol
 th,mn,stats,lines=gP(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,o5,u_count,x_count,octal_digit_count,
  kR,kr,pw,lI,max_line_len,mean_line_len
  ,nK,pR,sC)=stats
 pu=len(lines)
 rT=container_mode in("no_header_footer","header_footer_excluded")
 mL=b""if rT else kK
 mM=b""if rT else kD;body=th+(eol if lines else b"")
 text=mL+body+mM
 split={"header":0 if rT else 8*len(kL),"header_crlf":0 if
  rT else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*o5,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  nK,"other_body_chars":8*sC,"line_crlfs":8*len(eol)*
  pw,"final_crlf":8*len(eol)if lines else 0,"footer":0 if rT
  else 8*len(kE),"footer_crlf":0 if rT else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jh=data_bits;kJ=total-jh;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rT:
   if not raw.startswith(kK):
    ok=False
   raw=raw[len(kK):]
   if not raw.endswith(kD):
    ok=False
   raw=raw[:len(raw)-len(kD)]if kD else raw
  iR=raw
  if iR!=body:
   ok=False
  jg=df(iR,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if jg is None:
   ok=False;jg=b""
  mz=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jg)!=mz:
   ok=False
  if alphabet_mode=="check":
   if len(jg)<4:
    ok=False;jg=b""
   else:
    body,chk=(jg[:-4],jg[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jg=body
  if jg!=payload:
   ok=False
  if len(jg)!=data_bytes:
   ok=False
  fork=jg
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gx=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gx-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mm=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mm+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mm))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kJ/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kJ\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pz=((0,n,"octal",data_mode,n,8*len(kK),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kL,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pu,len(kK),mn,pw,byte_pad,len
  (text),mn,pu,kR,len(kD),len(
  kD),len(text),line_size,data_mode,len(kK),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kL.encode()),tuple(kE.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kK)),("data_bytes",data_bytes),("lines",
  pu),("encoded_chars",mn),("line_breaks",pw),(
  "escape_count",kR),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",o5)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",kr),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  nK),("digit_distribution",pR),("other_body_chars",
  sC),("body_chars",mn))
 return{"total":total,"header":kJ,"preamble":kJ,
  "payload":jh,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pz,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pw,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kJ,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pw,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pw,"archive_pad_bytes":pw,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pu,mn,pw,mn),
  "trailer_hex":(tuple(kD),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kK),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kK),"main_block":len
  (kK),"file_block":len(kK),"archive_block_bytes":len(
  kK)+len(kD),"dir_offset":len(kK),
  "dir_length":pu,"offsets":(len(kK),),"header_bytes":
  kK,"octal_text":text,"escape_chars":kR,"octal_data":
  payload,"octal_encoded":th}
ee=("octalesc",)
def jL(byte,mode):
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
def gN(data,mode):
 return"".join(jL(byte,mode)for byte in data).encode("ascii")
def hV(mode):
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
def n3(raw,mode):
 nt=mode in ee;dist=[0]*(8 if nt else 16);ent=0
 first= -1;dollar=0;quote=0;ob=0;u_count=0;x_count=0;kW=0;oT=0
 pat=hV(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);ob+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if nt:
    kW+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oT+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-ob-u_count-x_count-kW-oT
 return(dollar,quote,ob,u_count,x_count,kW,ent,first,
  oT,tuple(dist),other)
def eY(data,mode,line_size,eol):
 raw=gN(data,mode)
 (dollar,quote,ob,u_count,x_count,kW,ent,first,oT,
  dist,other)=n3(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=jL(byte,mode).encode("ascii")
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
 pw=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,ob,u_count,x_count,kW,ent,first,
  pw,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,oT,dist,other)
 return body,encoded_chars,stats,lines
def jK(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return eY(data,alphabet_mode,line_size,eol)
def en(body,mode,line_size,eol,o3):
 if not body:
  return b""if not o3 else None
 qW=[];pos=0
 for idx,ln in enumerate(o3):
  s5=body[pos:pos+ln]
  if len(s5)!=ln:
   return None
  pos+=ln;qW.append(s5)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qW:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qW)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=hV(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in ee:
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
 back=bytes(out);again,_c,_s,_l=eY(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def rn(seq,line_size=64,alphabet_mode="primary",jf=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=h7(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,oi(v))if v else 0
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
  pU=(data_bits+7)//8;data_bytes=dict_bytes+pU
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pU*8-data_bits)).to_bytes(pU,"big")if pU else b""
  else:
   sym=bytes(pU)
  payload=dictionary+sym;byte_pad=pU*8-data_bits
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
  kL=(f"-----begin {member_name}-----")
  kE=(f"-----end {member_name}-----")
 else:
  kL=(f"-----BEGIN {member_name}-----")
  kE=(f"-----END {member_name}-----")
 kK=kL.encode()+eol;kD=kE.encode()+eol
 th,mn,stats,lines=jK(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,o5,u_count,x_count,octal_digit_count,
  kR,kr,pw,lI,max_line_len,mean_line_len
  ,nK,pR,sC)=stats
 pu=len(lines)
 rT=container_mode in("no_header_footer","header_footer_excluded")
 mL=b""if rT else kK
 mM=b""if rT else kD;body=th+(eol if lines else b"")
 text=mL+body+mM
 split={"header":0 if rT else 8*len(kL),"header_crlf":0 if
  rT else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*o5,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  nK,"other_body_chars":8*sC,"line_crlfs":8*len(eol)*
  pw,"final_crlf":8*len(eol)if lines else 0,"footer":0 if rT
  else 8*len(kE),"footer_crlf":0 if rT else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jh=data_bits;kJ=total-jh;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rT:
   if not raw.startswith(kK):
    ok=False
   raw=raw[len(kK):]
   if not raw.endswith(kD):
    ok=False
   raw=raw[:len(raw)-len(kD)]if kD else raw
  iR=raw
  if iR!=body:
   ok=False
  jg=en(iR,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if jg is None:
   ok=False;jg=b""
  mz=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jg)!=mz:
   ok=False
  if alphabet_mode=="check":
   if len(jg)<4:
    ok=False;jg=b""
   else:
    body,chk=(jg[:-4],jg[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jg=body
  if jg!=payload:
   ok=False
  if len(jg)!=data_bytes:
   ok=False
  fork=jg
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gx=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gx-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mm=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mm+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mm))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kJ/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kJ\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pz=((0,n,"hex",data_mode,n,8*len(kK),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kL,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pu,len(kK),mn,pw,byte_pad,len
  (text),mn,pu,kR,len(kD),len(
  kD),len(text),line_size,data_mode,len(kK),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kL.encode()),tuple(kE.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kK)),("data_bytes",data_bytes),("lines",
  pu),("encoded_chars",mn),("line_breaks",pw),(
  "escape_count",kR),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",o5)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",kr),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  nK),("digit_distribution",pR),("other_body_chars",
  sC),("body_chars",mn))
 return{"total":total,"header":kJ,"preamble":kJ,
  "payload":jh,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pz,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pw,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kJ,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pw,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pw,"archive_pad_bytes":pw,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pu,mn,pw,mn),
  "trailer_hex":(tuple(kD),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kK),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kK),"main_block":len
  (kK),"file_block":len(kK),"archive_block_bytes":len(
  kK)+len(kD),"dir_offset":len(kK),
  "dir_length":pu,"offsets":(len(kK),),"header_bytes":
  kK,"hex_text":text,"escape_chars":kR,"hex_data":
  payload,"hex_encoded":th}
gE=("primary","boundary","check","minimal","prefix0b",
 "grouped","chrprint")
cQ=("octalesc",)
def fZ(byte,mode):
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
def eh(data,mode):
 return"".join(fZ(byte,mode)for byte in data).encode("ascii")
def eS(mode):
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
def fX(m,mode):
 if mode=="grouped":
  return m.group(1)+m.group(2)
 return m.group(1)
def hQ(raw,mode):
 ka=mode in gE;nt=mode in cQ
 if ka:
  dist=[0]*2
 elif nt:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;b_count=0;one_count=0;ob=0;zero_count=0;x_count=0
 kW=0;oT=0;iy=0;pat=eS(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=fX(m,mode);b_count+=token.count(98)
   ob+=token.count(92);x_count+=token.count(120)
   if ka:
    iy+=len(digits);zero_count+=digits.count(48)
    one_count+=digits.count(49);dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif nt:
    kW+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oT+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-b_count-one_count-ob-zero_count-x_count-kW\
  -oT
 return(b_count,one_count,ob,zero_count,x_count,kW,ent,
  first,oT,tuple(dist),other,iy)
def dc(data,mode,line_size,eol):
 raw=eh(data,mode)
 (b_count,one_count,ob,zero_count,x_count,kW,ent,first,
  oT,dist,other,iy)=hQ(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=fZ(byte,mode).encode("ascii")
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
 pw=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(b_count,one_count,ob,zero_count,x_count,kW,ent,
  first,pw,encoded_chars,max(phys)if phys else 0,round(sum(phys)/
  len(phys),12)if phys else 0.0,oT,dist,other,iy)
 return body,encoded_chars,stats,lines
def fY(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dc(data,alphabet_mode,line_size,eol)
def cR(body,mode,line_size,eol,o3):
 if not body:
  return b""if not o3 else None
 qW=[];pos=0
 for idx,ln in enumerate(o3):
  s5=body[pos:pos+ln]
  if len(s5)!=ln:
   return None
  pos+=ln;qW.append(s5)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qW:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qW)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=eS(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=fX(m,mode)
   if mode in gE:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in cQ:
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
 back=bytes(out);again,_c,_s,_l=dc(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def j9(seq,line_size=64,alphabet_mode="primary",jf=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=h7(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,oi(v))if v else 0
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
  pU=(data_bits+7)//8;data_bytes=dict_bytes+pU
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pU*8-data_bits)).to_bytes(pU,"big")if pU else b""
  else:
   sym=bytes(pU)
  payload=dictionary+sym;byte_pad=pU*8-data_bits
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
  kL=(f"-----begin {member_name}-----")
  kE=(f"-----end {member_name}-----")
 else:
  kL=(f"-----BEGIN {member_name}-----")
  kE=(f"-----END {member_name}-----")
 kK=kL.encode()+eol;kD=kE.encode()+eol
 th,mn,stats,lines=fY(payload,alphabet_mode,
  line_size,eol)
 (b_count,one_count,o5,zero_count,x_count,octal_digit_count,
  kR,kr,pw,lI,max_line_len,mean_line_len
  ,nK,pR,sC,binary_digit_count)=stats
 pu=len(lines)
 rT=container_mode in("no_header_footer","header_footer_excluded")
 mL=b""if rT else kK
 mM=b""if rT else kD;body=th+(eol if lines else b"")
 text=mL+body+mM
 split={"header":0 if rT else 8*len(kL),"header_crlf":0 if
  rT else 8*len(eol),"b_chars":8*b_count,"one_bit_chars":8*
  one_count,"backslash_chars":8*o5,"zero_bit_chars":8*zero_count,
  "x_chars":8*x_count,"octal_digit_chars":8*octal_digit_count,
  "hex_digit_chars":8*nK,"other_body_chars":8*sC,
  "line_crlfs":8*len(eol)*pw,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if rT else 8*len(kE),"footer_crlf":0 if
  rT else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jh=data_bits;kJ=total-jh;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rT:
   if not raw.startswith(kK):
    ok=False
   raw=raw[len(kK):]
   if not raw.endswith(kD):
    ok=False
   raw=raw[:len(raw)-len(kD)]if kD else raw
  iR=raw
  if iR!=body:
   ok=False
  jg=cR(iR,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if jg is None:
   ok=False;jg=b""
  mz=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jg)!=mz:
   ok=False
  if alphabet_mode=="check":
   if len(jg)<4:
    ok=False;jg=b""
   else:
    body,chk=(jg[:-4],jg[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jg=body
  if jg!=payload:
   ok=False
  if len(jg)!=data_bytes:
   ok=False
  fork=jg
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gx=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gx-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mm=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mm+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mm))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kJ/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kJ\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pz=((0,n,"binary",data_mode,n,8*len(kK),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kL,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pu,len(kK),mn,pw,byte_pad,len
  (text),mn,pu,kR,len(kD),len(
  kD),len(text),line_size,data_mode,len(kK),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kL.encode()),tuple(kE.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kK)),("data_bytes",data_bytes),("lines",
  pu),("encoded_chars",mn),("line_breaks",pw),(
  "escape_count",kR),("text_bytes",len(text)),("b_count",b_count
  ),("one_count",one_count),("backslash_count",o5),("zero_count",
  zero_count),("x_count",x_count),("octal_digit_count",octal_digit_count)
  ,("first_escape_pos",kr),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",nK),(
  "digit_distribution",pR),("other_body_chars",sC),(
  "body_chars",mn),("binary_digit_count",binary_digit_count))
 return{"total":total,"header":kJ,"preamble":kJ,
  "payload":jh,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pz,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pw,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kJ,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pw,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pw,"archive_pad_bytes":pw,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pu,mn,pw,mn),
  "trailer_hex":(tuple(kD),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kK),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kK),"main_block":len
  (kK),"file_block":len(kK),"archive_block_bytes":len(
  kK)+len(kD),"dir_offset":len(kK),
  "dir_length":pu,"offsets":(len(kK),),"header_bytes":
  kK,"binary_text":text,"escape_chars":kR,"binary_data"
  :payload,"binary_encoded":th}
fG=("primary","boundary","check","minimal","chrprint")
cy=("primary","boundary","check","minimal","chrprint",
 "dent")
cj=("binesc",)
cz=("octalesc",)
def eX(byte,mode):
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
def dy(data,mode):
 return"".join(eX(byte,mode)for byte in data).encode("ascii"
  )
def ek(mode):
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
def eV(m,mode):
 return m.group(1)
def gI(raw,mode):
 iL=mode in cy;ka=mode in cj
 nt=mode in cz
 if iL:
  dist=[0]*10
 elif ka:
  dist=[0]*2
 elif nt:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;d_count=0;decimal_digit_count=0;ob=0;binary_digit_count=0
 x_count=0;kW=0;oT=0;pat=ek(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=eV(m,mode);d_count+=token.count(100)
   ob+=token.count(92);x_count+=token.count(120)
   if iL:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif ka:
    binary_digit_count+=len(digits);dist[0]+=digits.count(48)
    dist[1]+=digits.count(49)
   elif nt:
    kW+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oT+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-d_count-decimal_digit_count-ob-binary_digit_count-x_count\
  -kW-oT
 total_digit_count=decimal_digit_count+binary_digit_count+kW+oT
 return(d_count,decimal_digit_count,ob,binary_digit_count,x_count,
  kW,ent,first,oT,tuple(dist),other,total_digit_count)
def cS(data,mode,line_size,eol):
 raw=dy(data,mode)
 (d_count,decimal_digit_count,ob,binary_digit_count,x_count,
  kW,ent,first,oT,dist,other,total_digit_count)=gI(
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
 pw=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(d_count,decimal_digit_count,ob,binary_digit_count,x_count,
  kW,ent,first,pw,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,oT,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def eW(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cS(data,alphabet_mode,line_size,eol)
def cE(body,mode,line_size,eol,o3):
 if not body:
  return b""if not o3 else None
 qW=[];pos=0
 for idx,ln in enumerate(o3):
  s5=body[pos:pos+ln]
  if len(s5)!=ln:
   return None
  pos+=ln;qW.append(s5)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qW:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qW)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=ek(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=eV(m,mode)
   if mode in fG:
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in cj:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in cz:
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
 back=bytes(out);again,_c,_s,_l=cS(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def iK(seq,line_size=64,alphabet_mode="primary",jf=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=h7(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,oi(v))if v else 0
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
  pU=(data_bits+7)//8;data_bytes=dict_bytes+pU
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pU*8-data_bits)).to_bytes(pU,"big")if pU else b""
  else:
   sym=bytes(pU)
  payload=dictionary+sym;byte_pad=pU*8-data_bits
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
  kL=(f"-----begin {member_name}-----")
  kE=(f"-----end {member_name}-----")
 else:
  kL=(f"-----BEGIN {member_name}-----")
  kE=(f"-----END {member_name}-----")
 kK=kL.encode()+eol;kD=kE.encode()+eol
 th,mn,stats,lines=eW(payload,alphabet_mode,
  line_size,eol)
 (d_count,decimal_digit_count,o5,binary_digit_count,x_count,
  octal_digit_count,kR,kr,pw,lI,
  max_line_len,mean_line_len,nK,pR,sC,
  total_digit_count)=stats
 pu=len(lines)
 rT=container_mode in("no_header_footer","header_footer_excluded")
 mL=b""if rT else kK
 mM=b""if rT else kD;body=th+(eol if lines else b"")
 text=mL+body+mM
 split={"header":0 if rT else 8*len(kL),"header_crlf":0 if
  rT else 8*len(eol),"d_chars":8*d_count,"decimal_digit_chars":8*
  decimal_digit_count,"backslash_chars":8*o5,"binary_digit_chars":
  8*binary_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*nK,"other_body_chars":8*
  sC,"line_crlfs":8*len(eol)*pw,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if rT else 8*len(kE),
  "footer_crlf":0 if rT else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jh=data_bits;kJ=total-jh;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rT:
   if not raw.startswith(kK):
    ok=False
   raw=raw[len(kK):]
   if not raw.endswith(kD):
    ok=False
   raw=raw[:len(raw)-len(kD)]if kD else raw
  iR=raw
  if iR!=body:
   ok=False
  jg=cE(iR,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if jg is None:
   ok=False;jg=b""
  mz=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jg)!=mz:
   ok=False
  if alphabet_mode=="check":
   if len(jg)<4:
    ok=False;jg=b""
   else:
    body,chk=(jg[:-4],jg[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jg=body
  if jg!=payload:
   ok=False
  if len(jg)!=data_bytes:
   ok=False
  fork=jg
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gx=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gx-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mm=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mm+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mm))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kJ/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kJ\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pz=((0,n,"decimal",data_mode,n,8*len(kK),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kL,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pu,len(kK),mn,pw,byte_pad,len
  (text),mn,pu,kR,len(kD),len(
  kD),len(text),line_size,data_mode,len(kK),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kL.encode()),tuple(kE.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kK)),("data_bytes",data_bytes),("lines",
  pu),("encoded_chars",mn),("line_breaks",pw),(
  "escape_count",kR),("text_bytes",len(text)),("d_count",d_count
  ),("decimal_digit_count",decimal_digit_count),("backslash_count",
  o5),("binary_digit_count",binary_digit_count),("x_count",x_count
  ),("octal_digit_count",octal_digit_count),("first_escape_pos",
  kr),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",nK),("digit_distribution",
  pR),("other_body_chars",sC),("body_chars",mn),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":kJ,"preamble":kJ,
  "payload":jh,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pz,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pw,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kJ,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pw,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pw,"archive_pad_bytes":pw,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pu,mn,pw,mn),
  "trailer_hex":(tuple(kD),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kK),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kK),"main_block":len
  (kK),"file_block":len(kK),"archive_block_bytes":len(
  kK)+len(kD),"dir_offset":len(kK),
  "dir_length":pu,"offsets":(len(kK),),"header_bytes":
  kK,"decimal_text":text,"escape_chars":kR,
  "decimal_data":payload,"decimal_encoded":th}
fN=("primary","boundary","check","minimal","chrprint")
cC=("primary","boundary","check","minimal","chrprint")
bZ=("descesc","dent")
cl=("binesc",)
cD=("octalesc",)
def fb(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def et(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def fd(byte,mode):
 if mode=="minimal":
  return"\\t"+et(byte)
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
  return"\\t"+fb(byte)
 return"\\t"+fb(byte)
def dG(data,mode):
 return"".join(fd(byte,mode)for byte in data).encode("ascii"
  )
def eu(mode):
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
def dm(m,mode):
 return m.group(1)
def gX(raw,mode):
 jw=mode in cC
 iL=mode in bZ
 ka=mode in cl;nt=mode in cD
 if jw:
  dist=[0]*3
 elif iL:
  dist=[0]*10
 elif ka:
  dist=[0]*2
 elif nt:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;t_count=0;ternary_digit_count=0;ob=0;decimal_digit_count=0
 x_count=0;kW=0;oT=0;pat=eu(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=dm(m,mode)
   t_count+=token.count(116);ob+=token.count(92);x_count+=token.count(120)
   if jw:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif iL:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif ka:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif nt:
    kW+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oT+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-t_count-ternary_digit_count-ob-decimal_digit_count\
  -x_count-kW-oT
 total_digit_count=ternary_digit_count+decimal_digit_count+kW+oT
 return(t_count,ternary_digit_count,ob,decimal_digit_count,x_count
  ,kW,ent,first,oT,tuple(dist),other,total_digit_count)
def cX(data,mode,line_size,eol):
 raw=dG(data,mode)
 (t_count,ternary_digit_count,ob,decimal_digit_count,x_count,
  kW,ent,first,oT,dist,other,total_digit_count)=gX(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=fd(byte,mode).encode("ascii")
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
 pw=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(t_count,ternary_digit_count,ob,decimal_digit_count,x_count
  ,kW,ent,first,pw,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,oT,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def fc(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cX(data,alphabet_mode,line_size,eol)
def cH(body,mode,line_size,eol,o3):
 if not body:
  return b""if not o3 else None
 qW=[];pos=0
 for idx,ln in enumerate(o3):
  s5=body[pos:pos+ln]
  if len(s5)!=ln:
   return None
  pos+=ln;qW.append(s5)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qW:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qW)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=eu(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=dm(m,mode)
   if mode in fN:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in cl:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in cD:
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
 back=bytes(out);again,_c,_s,_l=cX(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def jv(seq,line_size=64,alphabet_mode="primary",jf=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=h7(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,oi(v))if v else 0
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
  pU=(data_bits+7)//8;data_bytes=dict_bytes+pU
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pU*8-data_bits)).to_bytes(pU,"big")if pU else b""
  else:
   sym=bytes(pU)
  payload=dictionary+sym;byte_pad=pU*8-data_bits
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
  kL=(f"-----begin {member_name}-----")
  kE=(f"-----end {member_name}-----")
 else:
  kL=(f"-----BEGIN {member_name}-----")
  kE=(f"-----END {member_name}-----")
 kK=kL.encode()+eol;kD=kE.encode()+eol
 th,mn,stats,lines=fc(payload,alphabet_mode,
  line_size,eol)
 (t_count,ternary_digit_count,o5,decimal_digit_count,x_count,
  octal_digit_count,kR,kr,pw,lI,
  max_line_len,mean_line_len,nK,pR,sC,
  total_digit_count)=stats
 pu=len(lines)
 rT=container_mode in("no_header_footer","header_footer_excluded")
 mL=b""if rT else kK
 mM=b""if rT else kD;body=th+(eol if lines else b"")
 text=mL+body+mM
 split={"header":0 if rT else 8*len(kL),"header_crlf":0 if
  rT else 8*len(eol),"t_chars":8*t_count,"ternary_digit_chars":8*
  ternary_digit_count,"backslash_chars":8*o5,"decimal_digit_chars"
  :8*decimal_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*nK,"other_body_chars":8*
  sC,"line_crlfs":8*len(eol)*pw,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if rT else 8*len(kE),
  "footer_crlf":0 if rT else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jh=data_bits;kJ=total-jh;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rT:
   if not raw.startswith(kK):
    ok=False
   raw=raw[len(kK):]
   if not raw.endswith(kD):
    ok=False
   raw=raw[:len(raw)-len(kD)]if kD else raw
  iR=raw
  if iR!=body:
   ok=False
  jg=cH(iR,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if jg is None:
   ok=False;jg=b""
  mz=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jg)!=mz:
   ok=False
  if alphabet_mode=="check":
   if len(jg)<4:
    ok=False;jg=b""
   else:
    body,chk=(jg[:-4],jg[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jg=body
  if jg!=payload:
   ok=False
  if len(jg)!=data_bytes:
   ok=False
  fork=jg
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gx=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gx-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mm=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mm+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mm))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kJ/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kJ\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pz=((0,n,"ternary",data_mode,n,8*len(kK),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kL,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pu,len(kK),mn,pw,byte_pad,len
  (text),mn,pu,kR,len(kD),len(
  kD),len(text),line_size,data_mode,len(kK),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kL.encode()),tuple(kE.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kK)),("data_bytes",data_bytes),("lines",
  pu),("encoded_chars",mn),("line_breaks",pw),(
  "escape_count",kR),("text_bytes",len(text)),("t_count",t_count
  ),("ternary_digit_count",ternary_digit_count),("backslash_count",
  o5),("decimal_digit_count",decimal_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  kr),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",nK),("digit_distribution",
  pR),("other_body_chars",sC),("body_chars",mn),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":kJ,"preamble":kJ,
  "payload":jh,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pz,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pw,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kJ,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pw,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pw,"archive_pad_bytes":pw,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pu,mn,pw,mn),
  "trailer_hex":(tuple(kD),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kK),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kK),"main_block":len
  (kK),"file_block":len(kK),"archive_block_bytes":len(
  kK)+len(kD),"dir_offset":len(kK),
  "dir_length":pu,"offsets":(len(kK),),"header_bytes":
  kK,"ternary_text":text,"escape_chars":kR,
  "ternary_data":payload,"ternary_encoded":th}
dx=("primary","boundary","check","minimal","chrprint")
bR=("primary","boundary","check","minimal",
 "chrprint")
bJ=("ternesc",)
bI=("descesc","dent")
bP=("binesc",)
bS=("octalesc",)
def dg(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def cU(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def bE(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def di(byte,mode):
 if mode=="minimal":
  return"\\q"+cU(byte)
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
  return"\\q"+dg(byte)
 return"\\q"+dg(byte)
def cF(data,mode):
 return"".join(di(byte,mode)for byte in data).encode(
  "ascii")
def cV(mode):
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
def cm(m,mode):
 return m.group(1)
def eq(raw,mode):
 fA=mode in bR
 jw=mode in bJ
 iL=mode in bI
 ka=mode in bP
 nt=mode in bS
 if fA:
  dist=[0]*4
 elif jw:
  dist=[0]*3
 elif iL:
  dist=[0]*10
 elif ka:
  dist=[0]*2
 elif nt:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;q_count=0;quaternary_digit_count=0;ob=0;ternary_digit_count=0
 x_count=0;kW=0;oT=0;pat=cV(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=cm(m,mode)
   q_count+=token.count(113);ob+=token.count(92);x_count+=token.count(120)
   if fA:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif jw:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif iL:
    for c in digits:
     dist[c-48]+=1
   elif ka:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif nt:
    kW+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oT+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-q_count-quaternary_digit_count-ob-ternary_digit_count\
  -x_count-kW-oT
 total_digit_count=quaternary_digit_count+ternary_digit_count+kW\
  +oT
 return(q_count,quaternary_digit_count,ob,ternary_digit_count,
  x_count,kW,ent,first,oT,tuple(dist),other,
  total_digit_count)
def b8(data,mode,line_size,eol):
 raw=cF(data,mode)
 (q_count,quaternary_digit_count,ob,ternary_digit_count,x_count,
  kW,ent,first,oT,dist,other,total_digit_count)=eq(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=di(byte,mode).encode("ascii")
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
 pw=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(q_count,quaternary_digit_count,ob,ternary_digit_count,
  x_count,kW,ent,first,pw,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oT,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def dh(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return b8(data,alphabet_mode,line_size,eol)
def bT(body,mode,line_size,eol,o3):
 if not body:
  return b""if not o3 else None
 qW=[];pos=0
 for idx,ln in enumerate(o3):
  s5=body[pos:pos+ln]
  if len(s5)!=ln:
   return None
  pos+=ln;qW.append(s5)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qW:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qW)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=cV(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=cm(m,mode)
   if mode in dx:
    value=int(digits,4)
   elif mode in bJ:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in bP:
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
def fz(seq,line_size=64,alphabet_mode="primary",jf
 ="primary",line_mode="crlf",label_mode="primary",container_mode=
 "primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=h7(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,oi(v))if v else 0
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
  pU=(data_bits+7)//8;data_bytes=dict_bytes+pU
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pU*8-data_bits)).to_bytes(pU,"big")if pU else b""
  else:
   sym=bytes(pU)
  payload=dictionary+sym;byte_pad=pU*8-data_bits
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
  kL=(f"-----begin {member_name}-----")
  kE=(f"-----end {member_name}-----")
 else:
  kL=(f"-----BEGIN {member_name}-----")
  kE=(f"-----END {member_name}-----")
 kK=kL.encode()+eol;kD=kE.encode()+eol
 th,mn,stats,lines=dh(payload,alphabet_mode,
  line_size,eol)
 (q_count,quaternary_digit_count,o5,ternary_digit_count,x_count,
  octal_digit_count,kR,kr,pw,lI,
  max_line_len,mean_line_len,nK,pR,sC,
  total_digit_count)=stats
 pu=len(lines)
 rT=container_mode in("no_header_footer","header_footer_excluded")
 mL=b""if rT else kK
 mM=b""if rT else kD;body=th+(eol if lines else b"")
 text=mL+body+mM
 split={"header":0 if rT else 8*len(kL),"header_crlf":0 if
  rT else 8*len(eol),"q_chars":8*q_count,"quaternary_digit_chars":8
  *quaternary_digit_count,"backslash_chars":8*o5,
  "ternary_digit_chars":8*ternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*nK,
  "other_body_chars":8*sC,"line_crlfs":8*len(eol)*pw,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if rT else 8*
  len(kE),"footer_crlf":0 if rT else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jh=data_bits;kJ=total-jh;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rT:
   if not raw.startswith(kK):
    ok=False
   raw=raw[len(kK):]
   if not raw.endswith(kD):
    ok=False
   raw=raw[:len(raw)-len(kD)]if kD else raw
  iR=raw
  if iR!=body:
   ok=False
  jg=bT(iR,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if jg is None:
   ok=False;jg=b""
  mz=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jg)!=mz:
   ok=False
  if alphabet_mode=="check":
   if len(jg)<4:
    ok=False;jg=b""
   else:
    body,chk=(jg[:-4],jg[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jg=body
  if jg!=payload:
   ok=False
  if len(jg)!=data_bytes:
   ok=False
  fork=jg
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gx=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gx-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mm=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mm+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mm))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kJ/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kJ\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pz=((0,n,"quaternary",data_mode,n,8*len(kK),8*data_bytes
  ,byte_pad,data_bytes),)
 header_vals=(kL,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pu,len(kK),mn,pw,byte_pad,len
  (text),mn,pu,kR,len(kD),len(
  kD),len(text),line_size,data_mode,len(kK),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kL.encode()),tuple(kE.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kK)),("data_bytes",data_bytes),("lines",
  pu),("encoded_chars",mn),("line_breaks",pw),(
  "escape_count",kR),("text_bytes",len(text)),("q_count",q_count
  ),("quaternary_digit_count",quaternary_digit_count),("backslash_count",
  o5),("ternary_digit_count",ternary_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  kr),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",nK),("digit_distribution",
  pR),("other_body_chars",sC),("body_chars",mn),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":kJ,"preamble":kJ,
  "payload":jh,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pz,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pw,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kJ,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pw,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pw,"archive_pad_bytes":pw,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pu,mn,pw,mn),
  "trailer_hex":(tuple(kD),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kK),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kK),"main_block":len
  (kK),"file_block":len(kK),"archive_block_bytes":len(
  kK)+len(kD),"dir_offset":len(kK),
  "dir_length":pu,"offsets":(len(kK),),"header_bytes":
  kK,"quaternary_text":text,"escape_chars":kR,
  "quaternary_data":payload,"quaternary_encoded":th}
fL=("primary","boundary","check","minimal","chrprint")
cA=("primary","boundary","check","minimal","chrprint")
bK=("quatesc",)
bY=("ternesc",)
bX=("descesc","dent")
ck=("binesc",)
cB=("octalesc",)
def e4(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def er(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def bF(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def bU(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def e6(byte,mode):
 if mode=="minimal":
  return"\\5"+er(byte)
 if mode=="quatesc":
  return"\\q"+bF(byte)
 if mode=="ternesc":
  return"\\t"+bU(byte)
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
  return"\\5"+e4(byte)
 return"\\5"+e4(byte)
def dD(data,mode):
 return"".join(e6(byte,mode)for byte in data).encode("ascii"
  )
def es(mode):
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
def dj(m,mode):
 return m.group(1)
def gR(raw,mode):
 jk=mode in cA
 fA=mode in bK
 jw=mode in bY
 iL=mode in bX
 ka=mode in ck;nt=mode in cB
 if jk:
  dist=[0]*5
 elif fA:
  dist=[0]*4
 elif jw:
  dist=[0]*3
 elif iL:
  dist=[0]*10
 elif ka:
  dist=[0]*2
 elif nt:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;five_count=0;senary_digit_count=0;ob=0
 quaternary_digit_count=0;x_count=0;kW=0;oT=0
 pat=es(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=dj(m,mode)
   if jk:
    five_count+=token.count(53)
   ob+=token.count(92);x_count+=token.count(120)
   if jk:
    senary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif fA:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif jw:
    for c in digits:
     dist[c-48]+=1
   elif iL:
    for c in digits:
     dist[c-48]+=1
   elif ka:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif nt:
    kW+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oT+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-five_count-senary_digit_count-ob-quaternary_digit_count\
  -x_count-kW-oT
 total_digit_count=senary_digit_count+quaternary_digit_count+kW+oT
 return(five_count,senary_digit_count,ob,quaternary_digit_count,
  x_count,kW,ent,first,oT,tuple(dist),other,
  total_digit_count)
def cW(data,mode,line_size,eol):
 raw=dD(data,mode)
 (five_count,senary_digit_count,ob,quaternary_digit_count,x_count,
  kW,ent,first,oT,dist,other,total_digit_count)=gR(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=e6(byte,mode).encode("ascii")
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
 pw=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(five_count,senary_digit_count,ob,quaternary_digit_count,
  x_count,kW,ent,first,pw,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oT,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def e5(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cW(data,alphabet_mode,line_size,eol)
def cG(body,mode,line_size,eol,o3):
 if not body:
  return b""if not o3 else None
 qW=[];pos=0
 for idx,ln in enumerate(o3):
  s5=body[pos:pos+ln]
  if len(s5)!=ln:
   return None
  pos+=ln;qW.append(s5)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qW:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qW)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=es(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=dj(m,mode)
   if mode in fL:
    value=int(digits,5)
   elif mode in bK:
    value=int(digits,4)
   elif mode in bY:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in ck:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in cB:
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
 back=bytes(out);again,_c,_s,_l=cW(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def jj(seq,line_size=64,alphabet_mode="primary",jf=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=h7(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,oi(v))if v else 0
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
  pU=(data_bits+7)//8;data_bytes=dict_bytes+pU
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pU*8-data_bits)).to_bytes(pU,"big")if pU else b""
  else:
   sym=bytes(pU)
  payload=dictionary+sym;byte_pad=pU*8-data_bits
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
  kL=(f"-----begin {member_name}-----")
  kE=(f"-----end {member_name}-----")
 else:
  kL=(f"-----BEGIN {member_name}-----")
  kE=(f"-----END {member_name}-----")
 kK=kL.encode()+eol;kD=kE.encode()+eol
 th,mn,stats,lines=e5(payload,alphabet_mode,
  line_size,eol)
 (five_count,senary_digit_count,o5,quaternary_digit_count,x_count,
  octal_digit_count,kR,kr,pw,lI,
  max_line_len,mean_line_len,nK,pR,sC,
  total_digit_count)=stats
 pu=len(lines)
 rT=container_mode in("no_header_footer","header_footer_excluded")
 mL=b""if rT else kK
 mM=b""if rT else kD;body=th+(eol if lines else b"")
 text=mL+body+mM
 split={"header":0 if rT else 8*len(kL),"header_crlf":0 if
  rT else 8*len(eol),"five_chars":8*five_count,"senary_digit_chars"
  :8*senary_digit_count,"backslash_chars":8*o5,
  "quaternary_digit_chars":8*quaternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*nK,
  "other_body_chars":8*sC,"line_crlfs":8*len(eol)*pw,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if rT else 8*
  len(kE),"footer_crlf":0 if rT else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jh=data_bits;kJ=total-jh;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rT:
   if not raw.startswith(kK):
    ok=False
   raw=raw[len(kK):]
   if not raw.endswith(kD):
    ok=False
   raw=raw[:len(raw)-len(kD)]if kD else raw
  iR=raw
  if iR!=body:
   ok=False
  jg=cG(iR,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if jg is None:
   ok=False;jg=b""
  mz=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jg)!=mz:
   ok=False
  if alphabet_mode=="check":
   if len(jg)<4:
    ok=False;jg=b""
   else:
    body,chk=(jg[:-4],jg[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jg=body
  if jg!=payload:
   ok=False
  if len(jg)!=data_bytes:
   ok=False
  fork=jg
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gx=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gx-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mm=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mm+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mm))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kJ/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kJ\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pz=((0,n,"quinary",data_mode,n,8*len(kK),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kL,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pu,len(kK),mn,pw,byte_pad,len
  (text),mn,pu,kR,len(kD),len(
  kD),len(text),line_size,data_mode,len(kK),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kL.encode()),tuple(kE.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kK)),("data_bytes",data_bytes),("lines",
  pu),("encoded_chars",mn),("line_breaks",pw),(
  "escape_count",kR),("text_bytes",len(text)),("five_count",
  five_count),("senary_digit_count",senary_digit_count),(
  "backslash_count",o5),("quaternary_digit_count",
  quaternary_digit_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",kr),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  nK),("digit_distribution",pR),("other_body_chars",
  sC),("body_chars",mn),("total_digit_count",
  total_digit_count))
 return{"total":total,"header":kJ,"preamble":kJ,
  "payload":jh,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pz,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pw,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kJ,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pw,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pw,"archive_pad_bytes":pw,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pu,mn,pw,mn),
  "trailer_hex":(tuple(kD),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kK),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kK),"main_block":len
  (kK),"file_block":len(kK),"archive_block_bytes":len(
  kK)+len(kD),"dir_offset":len(kK),
  "dir_length":pu,"offsets":(len(kK),),"header_bytes":
  kK,"quinary_text":text,"escape_chars":kR,
  "quinary_data":payload,"quinary_encoded":th}
def ce(seq,line_size=64,alphabet_mode="primary",
 jf="primary",line_mode="crlf",label_mode="primary",
 container_mode="primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=h7(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,oi(v))if v else 0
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
  pU=(data_bits+7)//8;data_bytes=dict_bytes+pU
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pU*8-data_bits)).to_bytes(pU,"big")if pU else b""
  else:
   sym=bytes(pU)
  payload=dictionary+sym;byte_pad=pU*8-data_bits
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
  kL=(f"-----begin {member_name}-----")
  kE=(f"-----end {member_name}-----")
 else:
  kL=(f"-----BEGIN {member_name}-----")
  kE=(f"-----END {member_name}-----")
 kK=kL.encode()+eol;kD=kE.encode()+eol
 th,mn,stats,lines=bM(payload,
  alphabet_mode,line_size,eol)
 (x_marker_count,tetraquadragesary_digit_count,o5,
  triquadragesary_digit_count,x_count,octal_digit_count,kR,
  kr,pw,lI,max_line_len,mean_line_len,nK,
  pR,sC,total_digit_count)=stats
 pu=len(lines)
 rT=container_mode in("no_header_footer","header_footer_excluded")
 mL=b""if rT else kK
 mM=b""if rT else kD;body=th+(eol if lines else b"")
 text=mL+body+mM
 split={"header":0 if rT else 8*len(kL),"header_crlf":0 if
  rT else 8*len(eol),"x_marker_chars":8*x_marker_count,
  "tetraquadragesary_digit_chars":8*tetraquadragesary_digit_count,
  "backslash_chars":8*o5,"triquadragesary_digit_chars":8*
  triquadragesary_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*nK,"other_body_chars":8*
  sC,"line_crlfs":8*len(eol)*pw,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if rT else 8*len(kE),
  "footer_crlf":0 if rT else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jh=data_bits;kJ=total-jh;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rT:
   if not raw.startswith(kK):
    ok=False
   raw=raw[len(kK):]
   if not raw.endswith(kD):
    ok=False
   raw=raw[:len(raw)-len(kD)]if kD else raw
  iR=raw
  if iR!=body:
   ok=False
  jg=bA(iR,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if jg is None:
   ok=False;jg=b""
  mz=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jg)!=mz:
   ok=False
  if alphabet_mode=="check":
   if len(jg)<4:
    ok=False;jg=b""
   else:
    body,chk=(jg[:-4],jg[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jg=body
  if jg!=payload:
   ok=False
  if len(jg)!=data_bytes:
   ok=False
  fork=jg
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gx=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gx-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mm=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mm+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mm))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kJ/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kJ\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pz=((0,n,"icosididary",data_mode,n,8*len(kK),8*
  data_bytes,byte_pad,data_bytes),)
 header_vals=(kL,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pu,len(kK),mn,pw,byte_pad,len
  (text),mn,pu,kR,len(kD),len(
  kD),len(text),line_size,data_mode,len(kK),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kL.encode()),tuple(kE.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kK)),("data_bytes",data_bytes),("lines",
  pu),("encoded_chars",mn),("line_breaks",pw),(
  "escape_count",kR),("text_bytes",len(text)),("x_marker_count",
  x_marker_count),("tetraquadragesary_digit_count",
  tetraquadragesary_digit_count),("backslase_count",o5),(
  "triquadragesary_digit_count",triquadragesary_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  kr),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",nK),("digit_distribution",
  pR),("other_body_chars",sC),("body_chars",mn),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":kJ,"preamble":kJ,
  "payload":jh,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pz,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pw,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kJ,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pw,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pw,"archive_pad_bytes":pw,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pu,mn,pw,mn),
  "trailer_hex":(tuple(kD),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kK),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kK),"main_block":len
  (kK),"file_block":len(kK),"archive_block_bytes":len(
  kK)+len(kD),"dir_offset":len(kK),
  "dir_length":pu,"offsets":(len(kK),),"header_bytes":
  kK,"tetraquadragesary_text":text,"escape_chars":kR,
  "tetraquadragesary_data":payload,"tetraquadragesary_encoded":th}
def bO(ids):
 key=tuple(ids)
 if key in fK:
  return fK[key]
 result=ba(list(ids));fK[key]=result
 return result
def ba(ids):
 freq=kF(ids);n,v=len(ids),len(freq);vk=vk_of(freq)
 freqs=list(freq.values());v1,v2=vk.get(1,0),vk.get(2,0)
 h=eK(freq)if n else 0.0;h_bits=h/math.log(2)
 ln_v=math.log(v)if v>1 else 0.0;even=ratio(h,ln_v)
 plugin=(r12(h),r12(h_bits),r12(h/math.log(10)),r12(math.exp(h))if n else
  0.0,r12(even),r12(1-even)if ln_v>0 else 0.0,r12(ln_v-h)if v else 0.0)
 core=ce(ids)
 cx=float(ce(ids,alphabet_mode=
  "triquadragesc")["total"])
 cn=float(ce(ids,alphabet_mode=
  "duoquadragesc")["total"])
 ca=float(ce(ids,alphabet_mode=
  "henaquadragesc")["total"])
 dw=float(ce(ids,alphabet_mode=
  "quadragesc")["total"])
 b9=float(ce(ids,alphabet_mode=
  "enneatriacontesc")["total"])
 cu=float(ce(ids,alphabet_mode=
  "octatriacontesc")["total"])
 cb=float(ce(ids,alphabet_mode=
  "heptatriacontesc")["total"])
 ct=float(ce(ids,alphabet_mode=
  "hexatriacontesc")["total"])
 cd=float(ce(ids,alphabet_mode=
  "pentatriacontesc")["total"])
 cg=float(ce(ids,alphabet_mode=
  "tetratriacontesc")["total"])
 cP=float(ce(ids,alphabet_mode=
  "tritriacontesc")["total"])
 c5=float(ce(ids,alphabet_mode=
  "dotriacontesc")["total"])
 cK=float(ce(ids,alphabet_mode=
  "hentriacontesc")["total"])
 ec=float(ce(ids,alphabet_mode=
  "triacontesc")["total"])
 dq=float(ce(ids,alphabet_mode=
  "enneaicosesc")["total"])
 d6=float(ce(ids,alphabet_mode=
  "octaicosesc")["total"])
 dt=float(ce(ids,alphabet_mode=
  "heptaicosesc")["total"])
 dY=float(ce(ids,alphabet_mode=
  "hexaicosesc")["total"])
 dv=float(ce(ids,alphabet_mode=
  "pentaicosesc")["total"])
 cM=float(ce(ids,alphabet_mode=
  "icositetresc")["total"])
 du=float(ce(ids,alphabet_mode=
  "icositriesc")["total"])
 dZ=float(ce(ids,alphabet_mode=
  "icosididesc")["total"])
 d0=float(ce(ids,alphabet_mode=
  "icosihenesc")["total"])
 hj=float(ce(ids,alphabet_mode="icosaesc")
  ["total"])
 dO=float(ce(ids,alphabet_mode=
  "enneaesc")["total"])
 eI=float(ce(ids,alphabet_mode=
  "octaesc")["total"])
 dW=float(ce(ids,alphabet_mode=
  "heptaesc")["total"])
 eB=float(ce(ids,alphabet_mode=
  "hexaesc")["total"])
 d7=float(ce(ids,alphabet_mode=
  "pentaesc")["total"])
 eb=float(ce(ids,alphabet_mode=
  "tetraesc")["total"])
 fC=float(ce(ids,alphabet_mode="triesc")
  ["total"])
 fn=float(ce(ids,alphabet_mode="duoesc")
  ["total"])
 gC=float(ce(ids,alphabet_mode="unesc")[
  "total"])
 jb=float(ce(ids,alphabet_mode="nonesc")[
  "total"])
 go=float(ce(ids,alphabet_mode="octesc")[
  "total"])
 fB=float(ce(ids,alphabet_mode="septesc"
  )["total"])
 jm=float(ce(ids,alphabet_mode="senesc")[
  "total"])
 hv=float(jj(ids)["total"])
 eL=float(fz(ids)["total"])
 hD=float(jv(ids)["total"])
 g2=float(iK(ids)["total"])
 iz=float(j9(ids)["total"])
 oU=float(rn(ids)["total"]);kX=float(ns(ids)["total"])
 le=float(nF(ids)["total"])
 k1=float(nA(ids)["total"]);rt=float(tv(ids)["total"])
 ou=float(q0(ids)["total"]);mU=float(oS(ids)["total"])
 nN=float(p2(ids)["total"]);nR=float(p4(ids)["total"])
 ny=float(pC(ids)["total"]);py=float(r6(ids)["total"])
 sb=float(tY(ids)["total"]);iw=float(j6(ids)["total"])
 qa=float(sM(ids)["total"])
 iq=float(j1(ids)["total"])
 it=float(j3(ids)["total"])
 ir=float(j2(ids)["total"])
 iv=float(j5(ids)["total"])
 io=float(jZ(ids)["total"])
 ip=float(j0(ids)["total"])
 iu=float(j4(ids)["total"])
 nV=float(p9(ids)["total"]);p8=float(sK(ids)["total"])
 p5=float(sH(ids)["total"]);oW=float(rp(ids)["total"])
 oV=float(ro(ids)["total"]);oQ=float(rl(ids)["total"])
 p6=float(sI(ids)["total"]);px=float(r5(ids)["total"])
 qf=float(sO(ids)["total"]);n9=float(qL(ids)["total"])
 o2=float(rz(ids)["total"]);oa=float(qM(ids)["total"])
 oh=float(qS(ids)["total"]);pG=float(sc(ids)["total"])
 qK=float(sW(ids)["total"]);mk=float(ot(ids)["total"])
 pX=float(sB(ids)["total"])
 jn=float(lc(ids)["total"])
 qd=float(sN(ids)["total"]);nW=float(qe(ids)["total"])
 mO=float(oR(ids)["total"]);sL=float(uu(ids)["total"])
 kf=float(l6(ids)["total"]);pk=float(rM(ids)["total"])
 gb=float(gY(ids,0.5)[0])if n else 0.0
 kT=float(nc(ids)["total"])
 nd=float(pg(ids)["total"]);m9=float(pd(ids)["total"])
 pb=float(rI(ids)["total"]);na=float(pe(ids)["total"])
 pf=float(rK(ids)["total"])
 jq=float(lj(ids)["total"])
 pa=float(rF(ids)["total"]);nX=float(qg(ids)["total"])
 iB=float(ke(ids)["total"])
 g3=float(iM(ids)["total"]);b_lz=float(core["total"])
 per_token=ratio(b_lz,n);occ_lengths=core["allocated"];tf=mq(ids)
 pm_c=tT(ids);gol=kH(ids);rans_c=pF(ids);tans_c=pW(ids)
 o1,_,_=iX(freq)
 mV=float(sum(f*o1[x]for x,f in freq.items()))
 hA=float(sum(f*(0 if f==n else math.ceil(-math.log2(f/n)))for
  f in freq.values()))if n else 0.0
 tw=n*h_bits;_,rH=tA(ids);bwt=qR(ids);ppm=r8(ids)
 ctw=q1(ids);rep=gs(ids);dmc=q7(ids)
 ne=float(pj(ids)["total"])
 jd=[("tetraquadragesary",b_lz),("triquadragesary",
  cx),("duoquadragesary",cn),(
  "henaquadragesary",ca),("quadragesary",
  dw),("enneatriacontary",b9),(
  "octatriacontary",cu),("heptatriacontary",
  cb),("hexatriacontary",ct),(
  "pentatriacontary",cd),("tetratriacontary",
  cg),("tritriacontary",cP),(
  "dotriacontary",c5),("hentriacontary",
  cK),("triacontary",ec),("enneaicosary"
  ,dq),("octaicosary",d6),("heptaicosary",
  dt),("hexaicosary",dY),("pentaicosary",
  dv),("icositetradary",cM),(
  "icositridary",du),("icosididary",dZ),(
  "icosihenary",d0),("icosary",hj),(
  "enneadecary",dO),("octodecary",eI),(
  "heptadecary",dW),("hexadecary",eB),(
  "pentadecary",d7),("tetradecary",eb),(
  "tridecary",fC),("duodecary",fn),("undecary",
  gC),("nonary",jb),("octonary",go),(
  "septenary",fB),("senary",jm),("quinary",
  hv),("quaternary",eL),("ternary",hD
  ),("decimal",g2),("binary",iz),("hex",oU),(
  "octal",kX),("shell",le),("regex",k1),("js",
  rt),("css",ou),("hent",mU),("uesc",nN),(
  "utf7",nR),("puny",ny),("pct",py),("qp",sb
  ),("base91",iw),("z85",qa),("base45",iq),(
  "base62",it),("base58",ir),("base85",iv),
  ("base16",io),("base32",ip),("base64",iu)
  ,("yenc",nV),("xxe",p8),("uue",p5),("hqx",
  oW),("hog",oV),("grp",oQ),("wad",p6),("pak"
  ,px),("zoo",qf),("arc",n9),("lha",o2),(
  "arj",oa),("cab",oh),("rar",pG),("ar",qK),(
  "cpio",mk),("tar",pX),("7z",jn),("zip",
  qd),("zlib",nW),("gzip",mO),("xz",sL),(
  "bzip2",kf),("lzx",pk),("lznt1",kT),("lzrw",
  nd),("lzjb",m9),("lzf",pb),("lzma",na),(
  "lzo",pf),("snappy",jq),("lz4",pa),("zstd",
  nX),("brotli",iB),("deflate",g3),("lzss",
  ne),("lzw",float(rL(ids)["total"])),("lz77",ne),(
  "adaptive_huffman",float(gZ(ids))),("elias_delta",float(
  tf["totals"]["delta"])),("elias_gamma",float(tf["totals"][
  "gamma"])),("elias_omega",float(tf["totals"]["omega"])),(
  "package_merge",float(pm_c["total"])),("golomb",float(gol["total"])),(
  "huffman",mV),("shannon_length",hA),("fixed_length",
  float(n*oi(v))if v>1 else 0.0),("byte_8n",float(8*n)),(
  "arithmetic_ideal",tw),("arithmetic_terminated",tw+2 if n
  else 0.0),("adaptive_arithmetic",gb),("tans",tans_c[
  "total_bits"]),("rans",rans_c["total_bits"]),("dmc",dmc["total_bits"]),
  ("repair",rep["b_fixed"]),("ctw",ctw["total_bits"]),("ppm",ppm[
  "total_bits"]),("bwt_mtf",bwt["b_mtf"]),("lz78",rH)]
 ki=tuple((label,r12(other),r12(b_lz-other),r12(ratio(b_lz,other
  )),r12(other-b_lz),r12(ratio(other,b_lz)))for label,other in
  jd)
 elems=core["elements"];counts=core["counts"];o7=counts.get("literal",0)
 rep_n=0;mA=0;uh=o7;i5=core["archive_blocks"]
 gA=core["extra_n"];s1=core["chunks"]
 def pT(vals):
  return(r12(tI(vals)),r12(pp(vals)),min(vals)if vals else 0,
   max(vals)if vals else 0,r12(tU(vals)))
 def oy(vals):
  cnts=Counter(vals)
  return tuple((x,cnts[x],r12(ratio(cnts[x],len(vals))))for x in sorted(
   cnts))
 def me(pairs):
  tot=sum(c for _lab,c in pairs)
  return tuple((lab,c,r12(ratio(c,tot)))for lab,c in pairs)
 lit_freq=core["lit_freq"];rB=[(x,lit_freq.get(x,0))for x in core["distinct"]]
 ty=sorted(rB,key=lambda r:(-r[1],repr(r[0])))[:10]
 m5=sorted(rB,key=lambda r:(r[1],repr(r[0])))[:10]
 width_v=oi(v)if v>1 else 0;header=core["header"];payload=core["payload"]
 split=core["split"]
 nH=tuple((label,bits,r12(ratio(bits,b_lz)))for label,bits in((
  "header",split["header"]),("header_crlf",split["header_crlf"]),(
  "x_marker_chars",split["x_marker_chars"]),(
  "tetraquadragesary_digit_chars",split["tetraquadragesary_digit_chars"])
  ,("backslash_chars",split["backslash_chars"]),(
  "triquadragesary_digit_chars",split["triquadragesary_digit_chars"]),(
  "x_chars",split["x_chars"]),("octal_digit_chars",split[
  "octal_digit_chars"]),("hex_digit_chars",split["hex_digit_chars"]),(
  "other_body_chars",split["other_body_chars"]),("line_crlfs",split[
  "line_crlfs"]),("final_crlf",split["final_crlf"]),("footer",split[
  "footer"]),("footer_crlf",split["footer_crlf"]),))
 ua=tuple((label,r12(other),r12(other-b_lz),r12(ratio(other,b_lz)))
  for label,other in(("fixed_length",float(n*width_v)),("stored",float(8+
  8*n)),("byte_8n",float(8*n))))
 ml_vals=core["ml_vals"];of_vals=core["of_vals"];kg=[e[6]for e in elems]
 hu=(core["total"],r12(per_token),r12(ratio(payload,n)),r12(
  per_token-h_bits),r12(ratio(per_token,h_bits)),r12(ratio(h_bits,
  per_token)),r12(b_lz-tw),header,payload,r12(ratio(header,b_lz)),
  r12(ratio(payload,b_lz)),uh,o7,rep_n,mA,s1,
  i5,gA,n,r12(ratio(uh,n)),r12(ratio(n,n)),r12
  (ratio(rep_n+mA,uh)),pT(ml_vals),pT(of_vals)
  ,pT(kg),oy(ml_vals),oy(of_vals),oy
  (core["rep_slots"]),oy([e[2]for e in elems]),nH,(core[
  "wlit"],core["chunk_size"],core["window"]),(s1,i5,
  gA),(uh,s1,n),tuple(ty),tuple(m5),(
  core["decode_ok"],core["covered"],core["consumed"],core["trailing"]),
  ua,me((("ml_2",sum(1 for x in ml_vals if x==2)),("ml_3",
  sum(1 for x in ml_vals if x==3)),("ml_4_6",sum(1 for x in ml_vals if 4
  <=x<=6)),("ml_7_12",sum(1 for x in ml_vals if 7<=x<=12)),("ml_13_32",
  sum(1 for x in ml_vals if 13<=x<=32)),("ml_33_plus",sum(1 for x in
  ml_vals if x>=33)))),me((("of_1",sum(1 for x in of_vals if x==1
  )),("of_2",sum(1 for x in of_vals if x==2)),("of_3_4",sum(1 for x in
  of_vals if 3<=x<=4)),("of_5_8",sum(1 for x in of_vals if 5<=x<=8)),(
  "of_9_32",sum(1 for x in of_vals if 9<=x<=32)),("of_33_plus",sum(1 for
  x in of_vals if x>=33)))),tuple((lab,c,r12(ratio(c,tot)))for lab,c,tot
  in(("entry",s1,s1),("header_block",i5,s1),(
  "extra_block",gA,s1),("token",uh,uh),(
  "literal",o7,uh),("rep_match",rep_n,uh),(
  "explicit_match",mA,uh),("match",rep_n+mA,uh)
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
 lq=(list(elems[:10]),list(elems[max(0,len(elems)-10):]))
 ks=sorted({k for k in(1,2,4,8,16,32,64,128,256)if k<=n}|({n}if n else
  set()))
 kZ,prev=[],None
 for k in ks:
  pc=ce(ids[:k]);pay_k=pc["total"];elem_k=len(pc["elements"])
  vals=(float(pay_k),ratio(pay_k,k),ratio(pay_k,k))
  if prev is None:
   tb=(0.0,)*6
  else:
   tb=(r12(vals[0]-prev[0]),r12(ratio(vals[0],prev[0])),r12(vals[1]-
    prev[1]),r12(ratio(vals[1],prev[1])),r12(vals[2]-prev[2]),r12(ratio(
    vals[2],prev[2])))
  kZ.append((k,elem_k,pay_k,r12(vals[1]),r12(vals[2]))+tb);prev=vals
 bW=(hu,ki,lq,tuple(
  kZ))
 primary=per_token
 def lr(label,seq=None,**kw):
  if seq is None:
   seq=ids
  seq=list(seq);c=ce(seq,**kw);bpt=ratio(c["total"],len(seq))
  return(label,c["total"],r12(bpt),c["header"],c["payload"],len(c[
   "elements"]),c["counts"].get("rep_match",0)+c["counts"].get(
   "explicit_match",0),c["counts"].get("uncompressed_chunk",0),r12(bpt-
   per_token),r12(ratio(bpt,per_token)),c["decode_ok"])
 hapax={x for x,f in freq.items()if f==1};dis={x for x,f in freq.items()if f<2}
 def l7(cap_k):
  seen=Counter();out=[]
  for x in ids:
   seen[x]+=1;out.append(x if seen[x]<=cap_k else"__overflow__")
  return out
 jx=[lr("line_76",line_size=76),lr("line_72",
  line_size=72),lr("no_wrapping",line_size=0),lr(
  "escape_boundary_60",alphabet_mode="boundary",line_size=60),lr
  ("minimal_tetraquadragesary",alphabet_mode="minimal"),lr(
  "triquadragesary_escape",alphabet_mode="triquadragesc"),lr(
  "duoquadragesary_escape",alphabet_mode="duoquadragesc"),lr(
  "henaquadragesary_escape",alphabet_mode="henaquadragesc"),lr(
  "quadragesary_escape",alphabet_mode="quadragesc"),lr(
  "enneatriacontary_escape",alphabet_mode="enneatriacontesc"),lr
  ("octatriacontary_escape",alphabet_mode="octatriacontesc"),lr(
  "heptatriacontary_escape",alphabet_mode="heptatriacontesc"),lr
  ("hexatriacontary_escape",alphabet_mode="hexatriacontesc"),lr(
  "pentatriacontary_escape",alphabet_mode="pentatriacontesc"),lr
  ("tetratriacontary_escape",alphabet_mode="tetratriacontesc"),
  lr("tritriacontary_escape",alphabet_mode="tritriacontesc"),
  lr("dotriacontary_escape",alphabet_mode="dotriacontesc"),
  lr("hentriacontary_escape",alphabet_mode="hentriacontesc"),
  lr("triacontary_escape",alphabet_mode="triacontesc"),
  lr("enneaicosary_escape",alphabet_mode="enneaicosesc"),
  lr("octaicosary_escape",alphabet_mode="octaicosesc"),
  lr("heptaicosary_escape",alphabet_mode="heptaicosesc"),
  lr("hexaicosary_escape",alphabet_mode="hexaicosesc"),
  lr("pentaicosary_escape",alphabet_mode="pentaicosesc"),
  lr("icositetradary_escape",alphabet_mode="icositetresc"),
  lr("icositridary_escape",alphabet_mode="icositriesc"),
  lr("icosididary_escape",alphabet_mode="icosididesc"),
  lr("icosihenary_escape",alphabet_mode="icosihenesc"),
  lr("icosary_escape",alphabet_mode="icosaesc"),lr(
  "enneadecary_escape",alphabet_mode="enneaesc"),lr(
  "octodecary_escape",alphabet_mode="octaesc"),lr(
  "heptadecary_escape",alphabet_mode="heptaesc"),lr(
  "hexadecary_escape",alphabet_mode="hexaesc"),lr(
  "pentadecary_escape",alphabet_mode="pentaesc"),lr(
  "tetradecary_escape",alphabet_mode="tetraesc"),lr(
  "tridecary_escape",alphabet_mode="triesc"),lr(
  "duodecary_escape",alphabet_mode="duoesc"),lr(
  "undecary_escape",alphabet_mode="unesc"),lr("nonary_escape",
  alphabet_mode="nonesc"),lr("octonary_escape",alphabet_mode=
  "octesc"),lr("septenary_escape",alphabet_mode="septesc"),
  lr("senary_escape",alphabet_mode="senesc"),lr(
  "quinary_escape",alphabet_mode="quinesc"),lr(
  "quaternary_escape",alphabet_mode="quatesc"),lr(
  "ternary_escape",alphabet_mode="ternesc"),lr("decimal_escape",
  alphabet_mode="descesc"),lr("decimal_entity",alphabet_mode=
  "dent"),lr("binary_escape",alphabet_mode="binesc"),lr
  ("hex_escape",alphabet_mode="hexesc"),lr("octal_escape",
  alphabet_mode="octalesc"),lr("shell_escape",alphabet_mode=
  "shellesc"),lr("regex_escape",alphabet_mode="regexesc"),
  lr("js_escape",alphabet_mode="jsesc"),lr("css_escape"
  ,alphabet_mode="cssesc"),lr("html_entity",alphabet_mode="hent"
  ),lr("chr_printable",alphabet_mode="chrprint"),lr(
  "checksum_double_sha256",alphabet_mode="check"),lr("lf",
  line_mode="lf"),lr("longer_label",label_mode="longer"),
  lr("no_header_footer",container_mode="no_header_footer"),
  lr("header_footer_excluded",container_mode=
  "header_footer_excluded"),lr("crlfs_excluded",container_mode=
  "crlfs_excluded"),lr("container_excluded",container_mode=
  "data_only"),lr("data_8bit",data_mode="byte8"),lr(
  "data_utf8_newline",data_mode="utf8"),lr("data_dictionary",
  data_mode="dictionary"),lr("reversed",list(reversed(ids))),
  lr("hapax_merged",["__hapax__"if x in hapax else x for x in
  ids]),lr("hapax_removed",[x for x in ids if x not in hapax]),
  lr("dis_merged",["__dis__"if x in dis else x for x in ids])]
 for cap_k in(2,3,5):
  jx.append(lr(f"cap_{cap_k}_overflow",l7(
   cap_k)))
 half=n//2
 tP=[lr("first_half",ids[:half]),lr("second_half",
  ids[half:]),lr("even_positions",ids[1::2]),lr(
  "odd_positions",ids[0::2])]
 if hapax:
  oB=h7(hapax)[0];q8=[x for x in ids if x!=oB]
 else:
  q8=list(ids)
 td=[]
 for x in ids:
  td.append(x)
  if x in hapax:
   td.append(x)
 k9=[lr("drop_one_hapax_type",q8),lr(
  "duplicate_hapax",td)]
 variants=(tuple(jx),tuple(tP),tuple(k9))
 sgt=uc(freq)if n else{"h":0.0,"p0":0.0}
 ss=(sgt["h"]-sgt["p0"]*math.log(sgt["p0"]/v1)if sgt["p0"]>0 and v1
  >0 else sgt["h"])
 sb_h=nC(freq)[0];katz_h=iZ(freq)[0];jm_h=mt(jm_qs(freqs))
 kn_h,mkn_h,_=m0(freq);wb_h,p7,_=nT(freq)
 tj,sk,sd_b=fh(ids);huff_l=ratio(mV,n)
 pO=ratio(hA,n);tm=float(oi(v))if v>1 else 0.0
 jU=(gY(ids,0.5)[0]/n if n else 0.0);lz_pt=ratio(rH,n)
 lz_c=len(m8(ids)["phrases"]);tC=lz_c*math.log2(n)/n if n>1 else 0.0
 ln2=math.log(2);ppm_pt=ratio(ppm["total_bits"],n)
 tV=ratio(sum(ppm["escape_counts"].values()),n)
 tj=[("tetraquadragesary",ratio(b_lz,n)*ln2),("triquadragesary",
  ratio(cx,n)*ln2),("duoquadragesary",ratio(
  cn,n)*ln2),("henaquadragesary",ratio(
  ca,n)*ln2),("quadragesary",ratio(dw
  ,n)*ln2),("enneatriacontary",ratio(b9,n)*ln2),(
  "octatriacontary",ratio(cu,n)*ln2),(
  "heptatriacontary",ratio(cb,n)*ln2),(
  "hexatriacontary",ratio(ct,n)*ln2),(
  "pentatriacontary",ratio(cd,n)*ln2),(
  "tetratriacontary",ratio(cg,n)*ln2),(
  "tritriacontary",ratio(cP,n)*ln2),("dotriacontary",
  ratio(c5,n)*ln2),("hentriacontary",ratio(
  cK,n)*ln2),("triacontary",ratio(ec,n)*
  ln2),("enneaicosary",ratio(dq,n)*ln2),("octaicosary",
  ratio(d6,n)*ln2),("heptaicosary",ratio(
  dt,n)*ln2),("hexaicosary",ratio(dY,n)*
  ln2),("pentaicosary",ratio(dv,n)*ln2),("icositetradary"
  ,ratio(cM,n)*ln2),("icositridary",ratio(
  du,n)*ln2),("icosididary",ratio(dZ,n)*
  ln2),("icosihenary",ratio(d0,n)*ln2),("icosary",ratio(
  hj,n)*ln2),("enneadecary",ratio(dO,n)*ln2),(
  "octodecary",ratio(eI,n)*ln2),("heptadecary",ratio(
  dW,n)*ln2),("hexadecary",ratio(eB,n)*ln2),
  ("pentadecary",ratio(d7,n)*ln2),("tetradecary",ratio(
  eb,n)*ln2),("tridecary",ratio(fC,n)*ln2),(
  "duodecary",ratio(fn,n)*ln2),("undecary",ratio(
  gC,n)*ln2),("nonary",ratio(jb,n)*ln2),("octonary"
  ,ratio(go,n)*ln2),("septenary",ratio(fB,n)*ln2
  ),("senary",ratio(jm,n)*ln2),("quinary",ratio(hv,n
  )*ln2),("quaternary",ratio(eL,n)*ln2),("ternary",ratio(
  hD,n)*ln2),("decimal",ratio(g2,n)*ln2),("binary",
  ratio(iz,n)*ln2),("hex",ratio(oU,n)*ln2),("octal",
  ratio(kX,n)*ln2),("shell",ratio(le,n)*ln2),("regex",
  ratio(k1,n)*ln2),("js",ratio(rt,n)*ln2),("css",ratio(
  ou,n)*ln2),("hent",ratio(mU,n)*ln2),("uesc",ratio(
  nN,n)*ln2),("utf7",ratio(nR,n)*ln2),("puny",ratio(
  ny,n)*ln2),("pct",ratio(py,n)*ln2),("qp",ratio(sb,
  n)*ln2),("base91",ratio(iw,n)*ln2),("z85",ratio(qa,n)*
  ln2),("base45",ratio(iq,n)*ln2),("base62",ratio(it,
  n)*ln2),("base58",ratio(ir,n)*ln2),("base85",ratio(
  iv,n)*ln2),("base16",ratio(io,n)*ln2),("base32",
  ratio(ip,n)*ln2),("base64",ratio(iu,n)*ln2),("yenc"
  ,ratio(nV,n)*ln2),("xxe",ratio(p8,n)*ln2),("uue",ratio(
  p5,n)*ln2),("hqx",ratio(oW,n)*ln2),("hog",ratio(oV
  ,n)*ln2),("grp",ratio(oQ,n)*ln2),("wad",ratio(p6,n)*ln2),
  ("pak",ratio(px,n)*ln2),("zoo",ratio(qf,n)*ln2),("arc",
  ratio(n9,n)*ln2),("lha",ratio(o2,n)*ln2),("arj",ratio(
  oa,n)*ln2),("cab",ratio(oh,n)*ln2),("rar",ratio(pG
  ,n)*ln2),("ar",ratio(qK,n)*ln2),("cpio",ratio(mk,n)*ln2),
  ("tar",ratio(pX,n)*ln2),("7z",ratio(jn,n)*ln2),("zip",
  ratio(qd,n)*ln2),("zlib",ratio(nW,n)*ln2),("gzip",ratio(
  mO,n)*ln2),("xz",ratio(sL,n)*ln2),("bzip2",ratio(
  kf,n)*ln2),("lzx",ratio(pk,n)*ln2),("lznt1",ratio(
  kT,n)*ln2),("lzrw",ratio(nd,n)*ln2),("lzjb",ratio(
  m9,n)*ln2),("lzf",ratio(pb,n)*ln2),("lzma",ratio(
  na,n)*ln2),("lzo",ratio(pf,n)*ln2),("snappy",ratio(
  jq,n)*ln2),("lz4",ratio(pa,n)*ln2),("zstd",ratio(
  nX,n)*ln2),("brotli",ratio(iB,n)*ln2),("deflate",
  ratio(g3,n)*ln2),("lzss",ratio(ne,n)*ln2),("lzw",
  ratio(rL(ids)["total"],n)*ln2),("lz77",ratio(ne,n)*ln2),(
  "adaptive_huffman",ratio(gZ(ids),n)*ln2),("elias_delta",
  ratio(tf["totals"]["delta"],n)*ln2),("elias_gamma",ratio(tf[
  "totals"]["gamma"],n)*ln2),("elias_omega",ratio(tf["totals"][
  "omega"],n)*ln2),("package_merge",ratio(pm_c["total"],n)*ln2),(
  "package_merge_l",10.0 if n else 0.0),("golomb",ratio(gol["total"],n)*
  ln2),("golomb_m",float(gol["m"])if n else 0.0),("tans",ratio(tans_c[
  "total_bits"],n)*ln2),("tans_e",float(tans_c["e"])if n else 0.0),(
  "rans",ratio(rans_c["total_bits"],n)*ln2),("rans_e",float(rans_c["e"])
  if n else 0.0),("dmc",ratio(dmc["total_bits"],n)*ln2),("dmc_states",
  float(len(dmc["states"]))if n else 0.0),("repair",rep["per_token"]*ln2)
  ,("repair_g_over_n",rep["g_over_n"]),("ctw",ratio(ctw["total_bits"],n)*
  ln2),("ppm",ppm_pt*ln2),("ppm_escapes_per_token",tV),("bwt_mtf",
  bwt["per_token"]*ln2),("bwt_run_count_share",ratio(bwt["run_count"],bwt
  ["m"])),("lz78",lz_pt*ln2),("lz78_normalized_complexity",tC),(
  "huffman",huff_l*ln2),("shannon_length",pO*ln2),("fixed_length",
  tm*ln2),("arithmetic_ideal",h_bits*ln2),("arithmetic_terminated",
  ratio(tw+2,n)*ln2 if n else 0.0),("adaptive_arithmetic_alpha_0p5",
  jU*ln2),("simple_good_turing",sgt["h"]),(
  "simple_good_turing_full",ss),("stupid_backoff",sb_h),(
  "katz_backoff",katz_h),("jelinek_mercer",jm_h),("kneser_ney",kn_h),(
  "modified_kneser_ney",mkn_h),("witten_bell",wb_h),("witten_bell_full",
  p7),("perks",iN(freqs,ratio(1,v))[0]),("laplace",
  iN(freqs,1.0)[0]),("jeffreys",iN(freqs,0.5)[0]),(
  "wolpert_wolf",iN(freqs,1/math.sqrt(n)if n else 0.0)[0]),(
  "nsb",tN(freqs)["primary"])]+tj
 nz={"package_merge_l","golomb_m","tans_e","rans_e","simpson",
  "gini_simpson","berger_parker","lz78_normalized_complexity",
  "bwt_run_count_share","ppm_escapes_per_token","repair_g_over_n",
  "dmc_states"}
 ub=sd_b/ln2;entropy_comp=[]
 for label,val in tj:
  val_b=val if label in nz else val/ln2
  entropy_comp.append((label,r12(val_b),r12(val_b-h_bits),r12(ratio(val_b
   ,h_bits)),r12(val_b-per_token),r12(ratio(val_b,per_token)),r12(ratio(
   val_b-h_bits,ub)),r12(ratio(val_b-per_token,ub))))
 exp_h=math.exp(h)if n else 0.0;two_lz=2.0**min(per_token,1000.0)if n else 0.0
 richness_comp=[(label,r12(val),r12(val-exp_h),r12(ratio(val,exp_h)),r12(
  val-two_lz),r12(ratio(val,two_lz)))for label,val in sk]
 shares=(r12(ratio(v1,v)),r12(ratio(v2,v)),r12(ratio(v-v1,v)),r12(ratio(
  v1,n)),r12(ratio(2*v2,n)))
 first_pos={}
 for _i,_x in enumerate(ids,1):
  first_pos.setdefault(_x,_i)
 spectrum=[];q2=ov=s8=cum_lz=0.0
 for k in range(1,11):
  group=[x for x in freq if freq[x]==k];count=len(group);q2+=ratio(count,v)
  ov+=ratio(k*count,n)
  oO=(count*(k/n)*(-math.log(k/n))/h if n and h>0 else 0.0);s8+=oO
  idx=[i for i,x in enumerate(ids)if freq[x]==k]
  rG=ratio(sum(occ_lengths[i]for i in idx),b_lz);cum_lz+=rG
  spectrum.append((k,count,r12(ratio(count,v)),r12(ratio(k*count,n)),r12(
   q2),r12(ov),r12(oO),r12(s8),r12(rG),r12
   (cum_lz),r12(tI([occ_lengths[i]for i in idx])),r12(tI([
   first_pos[x]for x in group]))))
 gt=[x for x in freq if freq[x]>10]
 gt_ent=sum((freq[x]/n)*(-math.log(freq[x]/n))/h for x in gt)if n and h>0 else 0.0
 gt_idx=[i for i,x in enumerate(ids)if freq[x]>10]
 gt_lz=ratio(sum(occ_lengths[i]for i in gt_idx),b_lz)
 spectrum.append(("gt10",len(gt),r12(ratio(len(gt),v)),r12(ratio(sum(freq
  [x]for x in gt),n)),r12(ratio(v,v)),r12(ratio(n,n)),r12(gt_ent),r12(
  s8+gt_ent),r12(gt_lz),r12(cum_lz+gt_lz),r12(tI([occ_lengths[i
  ]for i in gt_idx])),r12(tI([first_pos[x]for x in gt]))))
 os=(h_bits,per_token)
 iO=h7(x for x,f in freq.items()if f>=3);per_id=[]
 t0,tZ={},{}
 for ident in iO:
  f=freq[ident];p=ratio(f,n);pM= -math.log2(p)if p>0 else 0.0
  term= -p*math.log(p)if p>0 else 0.0;tQ=list(ids);tQ.remove(ident)
  sF=[x for x in ids if x!=ident]
  def leave(seq):
   sq=kF(seq)
   hb=(eK(sq)/math.log(2)if seq else 0.0)
   vals=(hb,ratio(ce(seq)["total"],len(seq)))
   out=[r12(x)for x in vals]
   for val,base in zip(vals,os):
    out.append(r12(val-base));out.append(r12(ratio(val,base)))
   return tuple(out),vals
  occ,rY=leave(tQ);typ,sE=leave(sF)
  t0[ident]=sE[1]-os[1];tZ[ident]=rY[1]-os[1]
  lZ=sum(occ_lengths[i]for i,x in enumerate(ids)if x==ident)
  per_id.append((ident,f,r12(p),r12(pM),r12(term),r12(ratio(term,h
   )),core["covering_counts"].get(ident,0),core["covered_counts"].get(
   ident,0),r12(lZ),r12(ratio(lZ,b_lz)))+occ+typ)
 if iO:
  oc=[lambda d:d< -0.1,lambda d:-0.1<=d< -0.01,lambda d:-0.01<=d<0
   ,lambda d:0<=d<0.01,lambda d:0.01<=d<0.1,lambda d:d>=0.1]
  sX=[h7(x for x in iO if test(t0[x]))for
   test in oc]
  oE=sorted(iO,key=lambda x:(-freq[x],repr(x)))
  q9=sorted(iO,key=lambda x:(freq[x],repr(x)))
  def entry(x):
   p=ratio(freq[x],n)
   return(x,freq[x],r12(-math.log2(p))if p>0 else 0.0,r12(sum(occ_lengths
    [i]for i,y in enumerate(ids)if y==x)),r12(t0[x]),r12(tZ[x])
    )
  eligible=(len(iO),stats4([t0[x]for x in iO]),
   stats4([tZ[x]for x in iO]),[(len(bd),bd)for bd in
   sX],[entry(x)for x in oE[:10]],[entry(x)for x in q9[
   :10]],per_id)
 else:
  eligible=(0,(0.0,)*4,(0.0,)*4,[(0,[])]*6,[],[],[])
 if n and v:
  vals=list(freq.values())
  summary=[r12(v/n),r12(n/v),r12(pp(vals)),r12(tU(vals))]
  bands={"above_mean":h7(x for x,f in freq.items()if f*v>n),
   "at_mean":h7(x for x,f in freq.items()if f*v==n),
   "below_mean":h7(x for x,f in freq.items()if f*v<n)}
 else:
  summary=[0.0,0.0,0.0,0.0];bands={"above_mean":[],"at_mean":[],"below_mean":[]}
 return{"plugin":plugin,"tetraquadragesary":bW,
  "primary":r12(primary),"variants":variants,"entropy_comp":entropy_comp,
  "richness_comp":richness_comp,"shares":shares,"spectrum":spectrum,
  "eligible":eligible,"summary":summary,"bands":bands}
def nM(ids):
 freq=kF(ids);n=len(ids)
 if not n:
  return[0.0,0.0,0.0]
 desc=sorted(freq.values(),reverse=True)
 return[r12(sum(desc[:min(k,len(desc))])/n)for k in(1,5,10)]
def oz():
 return[p.read_text(errors="replace")for p in sorted(REPO.rglob("*.md"))]
def kn():
 out=[]
 for text in oz():
  out+=re.findall(r"analyze_results identifier-tetraquadragesary-escape",
   text,flags=re.IGNORECASE)
 return out
def fm():
 return sum(len(re.findall(r"identifier-tetraquadragesary-escape",t,flags
  =re.IGNORECASE))for t in oz())
def test_analyze_results_identifier_tetraquadragesary_escape_total():
 ids=d5();assert len(ids)==EXPECTED_TOTAL
 assert len(set(ids))==EXPECTED_DISTINCT
def test_analyze_results_identifier_tetraquadragesary_escape_maximum():
 ids=d5()
 assert max(kF(ids).values())==EXPECTED_MAX_FREQUENCY
 assert im(ids,EXPECTED_MAX_FREQUENCY)==EXPECTED_MAX_SORTED
def test_analyze_results_identifier_tetraquadragesary_escape_minimum():
 ids=d5()
 assert min(kF(ids).values())==EXPECTED_MIN_FREQUENCY
 assert im(ids,EXPECTED_MIN_FREQUENCY)==EXPECTED_MIN_SORTED
def test_analyze_results_identifier_tetraquadragesary_escape_plugin():
 tX=bO(d5())
 assert tX["plugin"]==EXPECTED_PLUGIN;h=EXPECTED_PLUGIN[0]
 assert abs(EXPECTED_PLUGIN[1]-h/math.log(2))<1e-9
 assert abs(EXPECTED_PLUGIN[3]-math.exp(h))<1e-9
def test_analyze_results_identifier_tetraquadragesary_escape_primary():
 tX=bO(d5())
 assert tX["tetraquadragesary"]==EXPECTED_TETRAQUADRAGESARY
 assert tX["primary"]==EXPECTED_PRIMARY;prim=EXPECTED_TETRAQUADRAGESARY[0]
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
  "tetraquadragesary_digit_chars","backslash_chars",
  "triquadragesary_digit_chars","x_chars","octal_digit_chars",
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
 assert sum(prim[42][22][17][1])==2*prim[42][23];assert len(prim[42][22][17][1])==44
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
 assert prim[42][39]==(0,11,0);assert len(EXPECTED_TETRAQUADRAGESARY[1])==123
 assert EXPECTED_TETRAQUADRAGESARY[1][0][0]=="tetraquadragesary"
 assert EXPECTED_TETRAQUADRAGESARY[1][1][0]=="triquadragesary"
 assert EXPECTED_TETRAQUADRAGESARY[1][2][0]=="duoquadragesary"
 assert EXPECTED_TETRAQUADRAGESARY[1][3][0]=="henaquadragesary"
 assert EXPECTED_TETRAQUADRAGESARY[1][4][0]=="quadragesary"
 assert EXPECTED_TETRAQUADRAGESARY[1][5][0]=="enneatriacontary"
 assert EXPECTED_TETRAQUADRAGESARY[1][6][0]=="octatriacontary"
 assert EXPECTED_TETRAQUADRAGESARY[1][7][0]=="heptatriacontary"
 assert EXPECTED_TETRAQUADRAGESARY[1][8][0]=="hexatriacontary"
 assert EXPECTED_TETRAQUADRAGESARY[1][9][0]=="pentatriacontary"
 assert EXPECTED_TETRAQUADRAGESARY[1][10][0]=="tetratriacontary"
 assert EXPECTED_TETRAQUADRAGESARY[1][11][0]=="tritriacontary"
 assert EXPECTED_TETRAQUADRAGESARY[1][12][0]=="dotriacontary"
 assert EXPECTED_TETRAQUADRAGESARY[1][13][0]=="hentriacontary"
 assert EXPECTED_TETRAQUADRAGESARY[1][14][0]=="triacontary"
 assert EXPECTED_TETRAQUADRAGESARY[1][15][0]=="enneaicosary"
 assert EXPECTED_TETRAQUADRAGESARY[1][16][0]=="octaicosary"
 assert EXPECTED_TETRAQUADRAGESARY[1][17][0]=="heptaicosary"
 assert EXPECTED_TETRAQUADRAGESARY[1][18][0]=="hexaicosary"
 assert EXPECTED_TETRAQUADRAGESARY[1][19][0]=="pentaicosary"
 assert EXPECTED_TETRAQUADRAGESARY[1][20][0]=="icositetradary"
 assert EXPECTED_TETRAQUADRAGESARY[1][21][0]=="icositridary"
 assert EXPECTED_TETRAQUADRAGESARY[1][22][0]=="icosididary"
 assert EXPECTED_TETRAQUADRAGESARY[1][23][0]=="icosihenary"
 assert EXPECTED_TETRAQUADRAGESARY[1][24][0]=="icosary"
 assert EXPECTED_TETRAQUADRAGESARY[1][25][0]=="enneadecary"
 assert EXPECTED_TETRAQUADRAGESARY[1][26][0]=="octodecary"
 assert EXPECTED_TETRAQUADRAGESARY[1][27][0]=="heptadecary"
 assert EXPECTED_TETRAQUADRAGESARY[1][28][0]=="hexadecary"
 assert EXPECTED_TETRAQUADRAGESARY[1][29][0]=="pentadecary"
 assert EXPECTED_TETRAQUADRAGESARY[1][30][0]=="tetradecary"
 assert EXPECTED_TETRAQUADRAGESARY[1][31][0]=="tridecary"
 assert EXPECTED_TETRAQUADRAGESARY[1][32][0]=="duodecary"
 assert EXPECTED_TETRAQUADRAGESARY[1][33][0]=="undecary"
 assert EXPECTED_TETRAQUADRAGESARY[1][34][0]=="nonary"
 assert EXPECTED_TETRAQUADRAGESARY[1][35][0]=="octonary"
 assert EXPECTED_TETRAQUADRAGESARY[1][36][0]=="septenary"
 assert EXPECTED_TETRAQUADRAGESARY[1][37][0]=="senary"
 assert EXPECTED_TETRAQUADRAGESARY[1][38][0]=="quinary"
 assert EXPECTED_TETRAQUADRAGESARY[1][39][0]=="quaternary"
 assert EXPECTED_TETRAQUADRAGESARY[1][40][0]=="ternary"
 assert EXPECTED_TETRAQUADRAGESARY[1][41][0]=="decimal"
 assert EXPECTED_TETRAQUADRAGESARY[1][42][0]=="binary"
 assert EXPECTED_TETRAQUADRAGESARY[1][43][0]=="hex"
 assert EXPECTED_TETRAQUADRAGESARY[1][44][0]=="octal"
 assert EXPECTED_TETRAQUADRAGESARY[1][45][0]=="shell"
 assert EXPECTED_TETRAQUADRAGESARY[1][46][0]=="regex"
 assert EXPECTED_TETRAQUADRAGESARY[1][47][0]=="js"
 assert EXPECTED_TETRAQUADRAGESARY[1][48][0]=="css"
 assert EXPECTED_TETRAQUADRAGESARY[1][49][0]=="hent"
 assert EXPECTED_TETRAQUADRAGESARY[1][50][0]=="uesc"
 assert EXPECTED_TETRAQUADRAGESARY[1][51][0]=="utf7"
 assert EXPECTED_TETRAQUADRAGESARY[1][52][0]=="puny"
 assert EXPECTED_TETRAQUADRAGESARY[1][53][0]=="pct"
 assert EXPECTED_TETRAQUADRAGESARY[1][54][0]=="qp"
 assert EXPECTED_TETRAQUADRAGESARY[1][55][0]=="base91"
 assert EXPECTED_TETRAQUADRAGESARY[1][56][0]=="z85"
 assert EXPECTED_TETRAQUADRAGESARY[1][57][0]=="base45"
 assert EXPECTED_TETRAQUADRAGESARY[1][58][0]=="base62"
 assert EXPECTED_TETRAQUADRAGESARY[1][59][0]=="base58"
 assert EXPECTED_TETRAQUADRAGESARY[1][60][0]=="base85"
 assert EXPECTED_TETRAQUADRAGESARY[1][61][0]=="base16"
 assert EXPECTED_TETRAQUADRAGESARY[1][62][0]=="base32"
 assert EXPECTED_TETRAQUADRAGESARY[1][63][0]=="base64"
 assert EXPECTED_TETRAQUADRAGESARY[1][64][0]=="yenc"
 assert EXPECTED_TETRAQUADRAGESARY[1][65][0]=="xxe"
 assert EXPECTED_TETRAQUADRAGESARY[1][66][0]=="uue"
 assert EXPECTED_TETRAQUADRAGESARY[1][67][0]=="hqx"
 assert EXPECTED_TETRAQUADRAGESARY[1][68][0]=="hog"
 assert EXPECTED_TETRAQUADRAGESARY[1][69][0]=="grp"
 assert EXPECTED_TETRAQUADRAGESARY[1][70][0]=="wad"
 assert EXPECTED_TETRAQUADRAGESARY[1][71][0]=="pak"
 assert EXPECTED_TETRAQUADRAGESARY[1][72][0]=="zoo"
 assert EXPECTED_TETRAQUADRAGESARY[1][73][0]=="arc"
 assert EXPECTED_TETRAQUADRAGESARY[1][74][0]=="lha"
 assert EXPECTED_TETRAQUADRAGESARY[1][75][0]=="arj"
 assert EXPECTED_TETRAQUADRAGESARY[1][76][0]=="cab"
 assert EXPECTED_TETRAQUADRAGESARY[1][77][0]=="rar"
 assert EXPECTED_TETRAQUADRAGESARY[1][78][0]=="ar"
 assert EXPECTED_TETRAQUADRAGESARY[1][79][0]=="cpio"
 assert EXPECTED_TETRAQUADRAGESARY[1][80][0]=="tar"
 assert EXPECTED_TETRAQUADRAGESARY[1][81][0]=="7z"
 assert EXPECTED_TETRAQUADRAGESARY[1][82][0]=="zip"
 assert EXPECTED_TETRAQUADRAGESARY[1][83][0]=="zlib"
 assert EXPECTED_TETRAQUADRAGESARY[1][84][0]=="gzip"
 assert prim[42][22][7][0]=="x_marker_count"
 assert prim[42][22][8][0]=="tetraquadragesary_digit_count"
 assert prim[42][22][9][0]=="backslase_count"
 assert prim[42][22][10][0]=="triquadragesary_digit_count"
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
 assert EXPECTED_TETRAQUADRAGESARY[1][85][0]=="xz"
 for row in EXPECTED_TETRAQUADRAGESARY[1]:
  assert abs(row[2]-(prim[0]-row[1]))<1e-9;assert abs(row[4]-(row[1]-prim[0]))<1e-9
 token=EXPECTED_TETRAQUADRAGESARY[2];assert len(token[0])==min(10,prim[11]+prim[17])
 assert len(token[1])==min(10,prim[11]+prim[17])
 for elem in token[0]+token[1]:
  assert elem[2]in("literal","rep_match","explicit_match","uncompressed")
  assert elem[6]>0
  if elem[2]=="literal":
   assert elem[4]==1
  elif elem[2]in("rep_match","explicit_match"):
   assert elem[4]>=2;assert elem[5]>=1
def test_analyze_results_identifier_tetraquadragesary_escape_prefix():
 rows=EXPECTED_TETRAQUADRAGESARY[3];prim=EXPECTED_TETRAQUADRAGESARY[0]
 assert rows[-1][0]==EXPECTED_TOTAL;assert rows[-1][2]==prim[0]
 for row in rows:
  assert abs(row[3]-row[2]/row[0])<1e-9;assert abs(row[4]-row[2]/row[0])<1e-9
def test_analyze_results_identifier_tetraquadragesary_escape_variants():
 tX=bO(d5())
 assert tX["variants"]==EXPECTED_VARIANTS;rows=EXPECTED_VARIANTS[0]
 assert len(rows)==73
 for row in rows:
  assert row[3]+row[4]==row[1];assert row[5]>=row[7]
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
  assert row[10]is True or(row[0]=="data_8bit"and EXPECTED_DISTINCT>256),row[
   0]
def test_analyze_results_identifier_tetraquadragesary_escape_nv_sens():
 nv=EXPECTED_VARIANTS[1]
 assert[r[0]for r in nv]==["first_half","second_half","even_positions",
  "odd_positions"]
 for row in nv:
  assert row[3]+row[4]==row[1];assert row[10]is True
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
 sens=EXPECTED_VARIANTS[2];assert len(sens)==2
 for row in sens:
  assert row[10]is True;assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_tetraquadragesary_escape_comp():
 tX=bO(d5())
 assert tX["entropy_comp"]==EXPECTED_ENTROPY_COMP
 assert len(EXPECTED_ENTROPY_COMP)==156
 assert[r[0]for r in EXPECTED_ENTROPY_COMP[:6]]==["tetraquadragesary",
  "triquadragesary","duoquadragesary","henaquadragesary","quadragesary",
  "enneatriacontary"]
 for row in EXPECTED_ENTROPY_COMP:
  assert abs(row[2]-(row[1]-EXPECTED_PLUGIN[1]))<1e-9
  assert abs(row[4]-(row[1]-EXPECTED_PRIMARY))<1e-9
 assert tX["richness_comp"]==EXPECTED_RICHNESS_COMP
 assert len(EXPECTED_RICHNESS_COMP)==14;assert tX["shares"]==EXPECTED_SHARES
 assert abs(EXPECTED_RICHNESS_COMP[-1][1]-EXPECTED_DISTINCT/
  EXPECTED_TOTAL)<1e-9
def test_analyze_results_identifier_tetraquadragesary_escape_spectrum():
 tX=bO(d5())
 assert tX["spectrum"]==EXPECTED_SPECTRUM
 assert[r[0]for r in EXPECTED_SPECTRUM]==list(range(1,11))+["gt10"]
 assert sum(r[1]for r in EXPECTED_SPECTRUM)==EXPECTED_DISTINCT
 assert EXPECTED_SPECTRUM[-1][4]==1.0;assert EXPECTED_SPECTRUM[-1][5]==1.0
 assert EXPECTED_SPECTRUM[-1][9]==1.0
def test_analyze_results_identifier_tetraquadragesary_escape_eligible():
 tX=bO(d5())
 assert tX["eligible"]==EXPECTED_ELIGIBLE
def test_analyze_results_identifier_tetraquadragesary_escape_elig_ids():
 qO=[]
 for count,band in EXPECTED_ELIGIBLE[3]:
  assert count==len(band);assert band==sorted(band);qO+=band
 assert len(EXPECTED_ELIGIBLE[3])==6;assert len(qO)==EXPECTED_ELIGIBLE[0]
 assert len(set(qO))==len(qO);per_id=EXPECTED_ELIGIBLE[6]
 assert[e[0]for e in per_id]==sorted(qO);assert all(e[1]>=3 for e in per_id)
 for entry in per_id:
  assert len(entry)==22;assert abs(entry[2]-entry[1]/EXPECTED_TOTAL)<1e-9
  assert abs(entry[3]+math.log2(entry[2]))<1e-9;assert entry[6]>=1
  assert entry[7]<=entry[1];assert entry[8]>=0.0;assert 0.0<=entry[9]<=1.0
  assert abs(entry[14]-(entry[11]-EXPECTED_PRIMARY))<1e-9
  assert abs(entry[20]-(entry[17]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_tetraquadragesary_escape_elig_order():
 top_f=[e[1]for e in EXPECTED_ELIGIBLE[4]]
 qQ=[e[1]for e in EXPECTED_ELIGIBLE[5]]
 assert top_f==sorted(top_f,reverse=True);assert qQ==sorted(qQ)
 for stats in EXPECTED_ELIGIBLE[1:3]:
  assert stats[2]<=stats[1]<=stats[3];assert stats[2]<=stats[0]<=stats[3]
def test_analyze_results_identifier_tetraquadragesary_escape_summary():
 tX=bO(d5())
 assert tX["summary"]==EXPECTED_SUMMARY
 assert abs(EXPECTED_SUMMARY[0]-EXPECTED_DISTINCT/EXPECTED_TOTAL)<1e-9
 assert abs(EXPECTED_SUMMARY[1]-EXPECTED_TOTAL/EXPECTED_DISTINCT)<1e-9
def test_analyze_results_identifier_tetraquadragesary_escape_bands():
 tX=bO(d5())
 assert tX["bands"]==EXPECTED_BANDS
 counts={k:len(v)for k,v in EXPECTED_BANDS.items()}
 assert counts==EXPECTED_BAND_COUNTS;assert sum(counts.values())==EXPECTED_DISTINCT
def test_analyze_results_identifier_tetraquadragesary_escape_top_shares():
 ids=d5();assert nM(ids)==EXPECTED_TOP_SHARES
 assert EXPECTED_TOP_SHARES[0]<=EXPECTED_TOP_SHARES[1]
 assert EXPECTED_TOP_SHARES[1]<=EXPECTED_TOP_SHARES[2]
def test_analyze_results_identifier_tetraquadragesary_escape_top10():
 freq=kF(d5())
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_TOP10
def test_analyze_results_identifier_tetraquadragesary_escape_bottom10():
 freq=kF(d5())
 ranked=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_BOTTOM10
def test_analyze_results_identifier_tetraquadragesary_escape_dist():
 freq=kF(d5())
 dist=dict(sorted(Counter(freq.values()).items()));assert dist==EXPECTED_FOF
 assert sum(dist.values())==EXPECTED_DISTINCT
 assert sum(f*c for f,c in dist.items())==EXPECTED_TOTAL
def test_analyze_results_identifier_tetraquadragesary_escape_probes():
 gamma=0.5772156649015328606;assert abs(tc(1)+gamma)<1e-9
 assert abs(sD(1)-math.pi**2/6)<1e-9;assert gl(5)=="00101"
 assert gh(5)=="01101";assert gp(4)=="101000"
 assert de(1)==[0];assert de(2)==[1]
 assert de(3)==[0,0];assert de(4)==[1,0]
 assert fe(0)==8
 assert bM(b"","primary",64,b"\r\n")==(b"",0,(0,0,
  0,0,0,0,0,-1,0,0,0,0.0,0,(0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0
  ,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0),0,0),[])
 assert bM(b"\x00","primary",64,b"\r\n")[0]==b"\\x00"
 assert bM(b"Hello","primary",64,b"\r\n")[0]==b"\\x1S\\x2D\\x2K"b"\\x2K\\x2N"
 assert bM(b"\x00\xff","primary",64,b"\r\n")[0]==b"\\x00\\x5Z"
 assert bM(b"\x00\x01\x0a\xff","minimal",64,
  b"\r\n")[0]==b"\\x0\\x1\\xA\\x5Z"
 assert bM(b"\x00\xff","heptaicosesc",64,b"\r\n")[
  0]==b"\\a00\\a9C"
 assert bA(b"\\a00\\a9C\r\n","heptaicosesc",
  64,b"\r\n",[8])==b"\x00\xff"
 assert bA(b"\\a9D\r\n","heptaicosesc",64,
  b"\r\n",[4])is None
 assert bM(b"\x00\xff","triquadragesc",64,b"\r\n")[
  0]==b"\\x00\\x5e"
 assert bA(b"\\x00\\x5e\r\n","triquadragesc",
  64,b"\r\n",[8])==b"\x00\xff"
 assert bA(b"\\x5f\r\n","triquadragesc",64,
  b"\r\n",[4])is None
 assert bM(b"\x00\xff","duoquadragesc",64,b"\r\n")[
  0]==b"\\x00\\x63"
 assert bA(b"\\x00\\x63\r\n","duoquadragesc",
  64,b"\r\n",[8])==b"\x00\xff"
 assert bA(b"\\x64\r\n","duoquadragesc",64,
  b"\r\n",[4])is None
 assert bM(b"\x00\xff","henaquadragesc",64,b"\r\n"
  )[0]==b"\\x00\\x69"
 assert bA(b"\\x00\\x69\r\n","henaquadragesc"
  ,64,b"\r\n",[8])==b"\x00\xff"
 assert bA(b"\\x6A\r\n","henaquadragesc",64,
  b"\r\n",[4])is None
 assert bM(b"\x00\xff","quadragesc",64,b"\r\n")[0]\
  ==b"\\x00\\x6F"
 assert bA(b"\\x00\\x6F\r\n","quadragesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bA(b"\\x6G\r\n","quadragesc",64,
  b"\r\n",[4])is None
 assert bM(b"\x00\xff","enneatriacontesc",64,
  b"\r\n")[0]==b"\\x00\\x6L"
 assert bA(b"\\x00\\x6L\r\n",
  "enneatriacontesc",64,b"\r\n",[8])==b"\x00\xff"
 assert bA(b"\\x6M\r\n","enneatriacontesc",64
  ,b"\r\n",[4])is None
 assert bM(b"\x00\xff","octatriacontesc",64,
  b"\r\n")[0]==b"\\x00\\x6R"
 assert bA(b"\\x00\\x6R\r\n",
  "octatriacontesc",64,b"\r\n",[8])==b"\x00\xff"
 assert bA(b"\\x6S\r\n","octatriacontesc",64,
  b"\r\n",[4])is None
 assert bM(b"\x00\xff","heptatriacontesc",64,
  b"\r\n")[0]==b"\\x00\\x6X"
 assert bA(b"\\x00\\x6X\r\n",
  "heptatriacontesc",64,b"\r\n",[8])==b"\x00\xff"
 assert bA(b"\\x6Y\r\n","heptatriacontesc",64
  ,b"\r\n",[4])is None
 assert bM(b"\x00\xff","hexatriacontesc",64,
  b"\r\n")[0]==b"\\x00\\x73"
 assert bA(b"\\x00\\x73\r\n",
  "hexatriacontesc",64,b"\r\n",[8])==b"\x00\xff"
 assert bA(b"\\x74\r\n","hexatriacontesc",64,
  b"\r\n",[4])is None
 assert bM(b"\x00\xff","pentatriacontesc",64,
  b"\r\n")[0]==b"\\x00\\x7A"
 assert bA(b"\\x00\\x7A\r\n",
  "pentatriacontesc",64,b"\r\n",[8])==b"\x00\xff"
 assert bA(b"\\x7B\r\n","pentatriacontesc",64
  ,b"\r\n",[4])is None
 assert bM(b"\x00\xff","tetratriacontesc",64,
  b"\r\n")[0]==b"\\v00\\v7H"
 assert bA(b"\\v00\\v7H\r\n",
  "tetratriacontesc",64,b"\r\n",[8])==b"\x00\xff"
 assert bA(b"\\v7I\r\n","tetratriacontesc",64
  ,b"\r\n",[4])is None
 assert bM(b"\x00\xff","tritriacontesc",64,b"\r\n"
  )[0]==b"\\b00\\b7O"
 assert bA(b"\\b00\\b7O\r\n","tritriacontesc"
  ,64,b"\r\n",[8])==b"\x00\xff"
 assert bA(b"\\b7P\r\n","tritriacontesc",64,
  b"\r\n",[4])is None
 assert bM(b"\x00\xff","dotriacontesc",64,b"\r\n")[
  0]==b"\\r00\\r7V"
 assert bA(b"\\r00\\r7V\r\n","dotriacontesc",
  64,b"\r\n",[8])==b"\x00\xff"
 assert bA(b"\\r80\r\n","dotriacontesc",64,
  b"\r\n",[4])is None
 assert bM(b"\x00\xff","hentriacontesc",64,b"\r\n"
  )[0]==b"\\f00\\f87"
 assert bA(b"\\f00\\f87\r\n","hentriacontesc"
  ,64,b"\r\n",[8])==b"\x00\xff"
 assert bA(b"\\f88\r\n","hentriacontesc",64,
  b"\r\n",[4])is None
 assert bM(b"\x00\xff","triacontesc",64,b"\r\n")[0
  ]==b"\\m00\\m8F"
 assert bA(b"\\m00\\m8F\r\n","triacontesc",64
  ,b"\r\n",[8])==b"\x00\xff"
 assert bA(b"\\m8G\r\n","triacontesc",64,
  b"\r\n",[4])is None
 assert bM(b"\x00\xff","enneaicosesc",64,b"\r\n")[
  0]==b"\\l00\\l8N"
 assert bA(b"\\l00\\l8N\r\n","enneaicosesc",
  64,b"\r\n",[8])==b"\x00\xff"
 assert bA(b"\\l8O\r\n","enneaicosesc",64,
  b"\r\n",[4])is None
 assert bM(b"\x00\xff","octaicosesc",64,b"\r\n")[0
  ]==b"\\j00\\j93"
 assert bA(b"\\j00\\j93\r\n","octaicosesc",64
  ,b"\r\n",[8])==b"\x00\xff"
 assert bA(b"\\j94\r\n","octaicosesc",64,
  b"\r\n",[4])is None
 assert bM(b"\x00\xff","hexaicosesc",64,b"\r\n")[0
  ]==b"\\z00\\z9L"
 assert bA(b"\\z00\\z9L\r\n","hexaicosesc",64
  ,b"\r\n",[8])==b"\x00\xff"
 assert bA(b"\\z9M\r\n","hexaicosesc",64,
  b"\r\n",[4])is None
 assert bM(b"\x00\xff","pentaicosesc",64,b"\r\n")[
  0]==b"\\y00\\yA5"
 assert bA(b"\\y00\\yA5\r\n","pentaicosesc",
  64,b"\r\n",[8])==b"\x00\xff"
 assert bA(b"\\yA6\r\n","pentaicosesc",64,
  b"\r\n",[4])is None
 assert bM(b"\x00\xff","icositetresc",64,b"\r\n")[
  0]==b"\\k00\\kAF"
 assert bA(b"\\k00\\kAF\r\n","icositetresc",
  64,b"\r\n",[8])==b"\x00\xff"
 assert bA(b"\\kB0\r\n","icositetresc",64,
  b"\r\n",[4])is None
 assert bM(b"\x00\xff","icositriesc",64,b"\r\n")[0
  ]==b"\\g00\\gB2"
 assert bA(b"\\g00\\gB2\r\n","icositriesc",64
  ,b"\r\n",[8])==b"\x00\xff"
 assert bA(b"\\gB3\r\n","icositriesc",64,
  b"\r\n",[4])is None
 assert bM(b"\x00\xff","icosididesc",64,b"\r\n")[0
  ]==b"\\v00\\vBD"
 assert bA(b"\\v00\\vBD\r\n","icosididesc",64
  ,b"\r\n",[8])==b"\x00\xff"
 assert bA(b"\\vBE\r\n","icosididesc",64,
  b"\r\n",[4])is None
 assert bM(b"\x00\xff","icosihenesc",64,b"\r\n")[0
  ]==b"\\w00\\wC3"
 assert bA(b"\\w00\\wC3\r\n","icosihenesc",64
  ,b"\r\n",[8])==b"\x00\xff"
 assert bA(b"\\wC4\r\n","icosihenesc",64,
  b"\r\n",[4])is None
 assert bM(b"\x00\xff","icosaesc",64,b"\r\n")[0]==b"\\i00\\iCF"
 assert bA(b"\\i00\\iCF\r\n","icosaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bA(b"\\iCG\r\n","icosaesc",64,b"\r\n"
  ,[4])is None
 assert bM(b"\x00\xff","enneaesc",64,b"\r\n")[0]==b"\\n00\\nD8"
 assert bA(b"\\n00\\nD8\r\n","enneaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bA(b"\\nD9\r\n","enneaesc",64,b"\r\n"
  ,[4])is None
 assert bM(b"\x00\xff","octaesc",64,b"\r\n")[0]==b"\\o00\\oE3"
 assert bA(b"\\o00\\oE3\r\n","octaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bA(b"\\oE4\r\n","octaesc",64,b"\r\n",
  [4])is None
 assert bM(b"\x00\xff","heptaesc",64,b"\r\n")[0]==b"\\e00\\eF0"
 assert bA(b"\\e00\\eF0\r\n","heptaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bA(b"\\eF1\r\n","heptaesc",64,b"\r\n"
  ,[4])is None
 assert bM(b"\x00\xff","hexaesc",64,b"\r\n")[0]==b"\\h00\\hFF"
 assert bA(b"\\h00\\hFF\r\n","hexaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bA(b"\\hff\r\n","hexaesc",64,b"\r\n",
  [4])is None
 assert bM(b"\x00\xff","pentaesc",64,b"\r\n")[0]==b"\\p000\\p120"
 assert bA(b"\\p000\\p120\r\n","pentaesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bA(b"\\p121\r\n","pentaesc",64,
  b"\r\n",[5])is None
 assert bM(b"\x00\xff","tetraesc",64,b"\r\n")[0]==b"\\q000\\q143"
 assert bA(b"\\q000\\q143\r\n","tetraesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bA(b"\\q144\r\n","tetraesc",64,
  b"\r\n",[5])is None
 assert bM(b"\x00\xff","triesc",64,b"\r\n")[0]==b"\\t000\\t168"
 assert bA(b"\\t000\\t168\r\n","triesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bA(b"\\t169\r\n","triesc",64,b"\r\n",
  [5])is None
 assert bM(b"\x00\xff","duoesc",64,b"\r\n")[0]==b"\\d000\\d193"
 assert bM(b"\x00\xff","unesc",64,b"\r\n")[0]==b"\\u000\\u212"
 assert bM(b"\x00\xff","nonesc",64,b"\r\n")[0]==b"\\9000\\9313"
 assert bM(b"\x00\xff","octesc",64,b"\r\n")[0]==b"\\8000\\8377"
 assert bM(b"\x00\xff","septesc",64,b"\r\n")[0]==b"\\7000\\7513"
 assert bM(b"\x00\xff","ternesc",64,b"\r\n")[0]==b"\\t000000\\t100110"
 assert bM(b"Hi&<>$'\\\x00","chrprint",64,b"\r\n")[
  0]==b"Hi&<>$'\\x24\\x00"
 assert bA(b"\\x00\r\n","primary",64,b"\r\n",
  [4])==b"\x00"
 assert bA(b"\\x1S\\x2D\r\n","primary",64,
  b"\r\n",[8])==b"He"
 assert bA(b"\\x5Z\r\n","primary",64,b"\r\n",
  [4])==b"\xff"
 assert bA(b"\\x0a\r\n","primary",64,b"\r\n",
  [4])==b"$"
 assert bA(b"\\x0b\r\n","primary",64,b"\r\n",
  [4])==b"%"
 assert bA(b"\\x0c\r\n","primary",64,b"\r\n",
  [4])==b"&"
 assert bA(b"\\x0d\r\n","primary",64,b"\r\n",
  [4])==b"'"
 assert bA(b"\\x0e\r\n","primary",64,b"\r\n",
  [4])==b"("
 assert bA(b"\\x0f\r\n","primary",64,b"\r\n",
  [4])==b")"
 assert bA(b"\\x0g\r\n","primary",64,b"\r\n",
  [4])==b"*"
 assert bA(b"\\x0h\r\n","primary",64,b"\r\n",
  [4])==b"+"
 assert bA(b"\\x0i\r\n","primary",64,b"\r\n",
  [4])is None
 assert bA(b"\\x0j\r\n","primary",64,b"\r\n",
  [4])is None
 assert bA(b"\\x0k\r\n","primary",64,b"\r\n",
  [4])is None
 assert bA(b"\\x0l\r\n","primary",64,b"\r\n",
  [4])is None
 assert bA(b"\\x0m\r\n","primary",64,b"\r\n",
  [4])is None
 assert bA(b"\\x0n\r\n","primary",64,b"\r\n",
  [4])is None
 assert bA(b"\\x0o\r\n","primary",64,b"\r\n",
  [4])is None
 assert bA(b"\\x0p\r\n","primary",64,b"\r\n",
  [4])is None
 assert bA(b"\\x0q\r\n","primary",64,b"\r\n",
  [4])is None
 assert bA(b"\\x0r\r\n","primary",64,b"\r\n",
  [4])is None
 assert bA(b"\\x0s\r\n","primary",64,b"\r\n",
  [4])is None
 assert bA(b"\\x0t\r\n","primary",64,b"\r\n",
  [4])is None
 assert bA(b"\\x0u\r\n","primary",64,b"\r\n",
  [4])is None
 assert bA(b"\\x0v\r\n","primary",64,b"\r\n",
  [4])is None
 assert bA(b"\\x0w\r\n","primary",64,b"\r\n",
  [4])is None
 assert bA(b"\\x0x\r\n","primary",64,b"\r\n",
  [4])is None
 assert bA(b"\\x0y\r\n","primary",64,b"\r\n",
  [4])is None
 assert bA(b"\\x0z\r\n","primary",64,b"\r\n",
  [4])is None
 assert bA(b"\\x5a\r\n","primary",64,b"\r\n",
  [4])is None
 assert bA(b"\\xhh\r\n","primary",64,b"\r\n",
  [4])is None
 assert bA(b"\\x0Z\r\n","primary",64,b"\r\n",
  [4])==b"#"
 assert bA(b"\\v00\r\n","primary",64,b"\r\n",
  [4])is None
 assert bA(b"x00\r\n","primary",64,b"\r\n",[3
  ])is None
 assert bA(b"\\x0\r\n","primary",64,b"\r\n",[
  3])is None
 assert bA(b"\\x0\\x1\\xA\\x5Z\r\n","minimal"
  ,64,b"\r\n",[13])==b"\x00\x01\x0a\xff"
 assert bA(b"\\x00\r\n","minimal",64,b"\r\n",
  [4])is None
 assert bA(b"\\d000\\d193\r\n","duoesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bA(b"\\d194\r\n","duoesc",64,b"\r\n",
  [5])is None
 assert bA(b"\\u000\\u212\r\n","unesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bA(b"\\u213\r\n","unesc",64,b"\r\n",[
  5])is None
 assert bA(b"\\9000\\9313\r\n","nonesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bA(b"\\9314\r\n","nonesc",64,b"\r\n",
  [5])is None
 assert bA(b"\\8000\\8377\r\n","octesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bA(b"\\8400\r\n","octesc",64,b"\r\n",
  [5])is None
 assert bA(b"\\7000\\7513\r\n","septesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bA(b"\\7514\r\n","septesc",64,b"\r\n"
  ,[5])is None
 assert bA(b"\\t000000\\t100110\r\n",
  "ternesc",64,b"\r\n",[16])==b"\x00\xff"
 assert bA(b"\\t100111\r\n","ternesc",64,
  b"\r\n",[8])is None
 assert bM(b"\x00\xff","quinesc",64,b"\r\n")[0]==b"\\50000\\52010"
 assert bA(b"\\50000\\52010\r\n","quinesc",64
  ,b"\r\n",[12])==b"\x00\xff"
 assert bM(b"\x00\xff","quatesc",64,b"\r\n")[0]==b"\\q0000\\q3333"
 assert bA(b"\\q0000\\q3333\r\n","quatesc",64
  ,b"\r\n",[12])==b"\x00\xff"
 assert bA(b"Hi&<>$'\\x24\\x00\r\n",
  "chrprint",64,b"\r\n",[15])==b"Hi&<>$'\\\x00"
 assert bA(b"\\x00 \r\n","primary",64,b"\r\n"
  ,[5])is None
 assert bA(b"\\x00\t\r\n","primary",64,
  b"\r\n",[5])is None
 assert bA(b"\xff\\n00\r\n","primary",64,
  b"\r\n",[5])is None
 oj=bM(b"foob","check",64,b"\r\n")
 sd=bA(oj[0]+b"\r\n","check",64,
  b"\r\n",[len(r)for r in oj[3]])
 assert sd[:4]==b"foob";assert len(sd)==8
 single=ce(["a","a","a","a","a"])
 assert single["decode_ok"]is True;assert single["chunks"]==1
 assert single["total"]==sum(single["split"].values())
 assert single["header"]+single["payload"]==single["total"]
 assert single["header_vals"][1]=="IDENTIFIERS";assert single["header_vals"][2]==64
 assert single["header_bytes"]==(b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["tetraquadragesary_text"].startswith(
  b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["tetraquadragesary_text"].endswith(
  b"-----END IDENTIFIERS-----\r\n")
 assert single["fields"][7]==("x_marker_count",single["data_bytes"])
 assert single["fields"][8]==("tetraquadragesary_digit_count",2*single[
  "data_bytes"])
 assert single["fields"][9]==("backslase_count",single["data_bytes"])
 assert single["fields"][10]==("triquadragesary_digit_count",0)
 assert single["fields"][11]==("x_count",0)
 assert single["fields"][12]==("octal_digit_count",0)
 assert single["fields"][16]==("hex_digit_count",0)
 assert single["fields"][20]==("total_digit_count",2*single["data_bytes"]
  )
 assert single["fields"][5][1]==single["data_bytes"]
 assert single["fields"][13][1]==0;assert single["fields"][14][1]<=64
 pair=ce(["a","b","a","b","a","b"])
 assert pair["decode_ok"]is True;assert pair["wlit"]==1
 seq=["_a"]*20+["B"]*5+["c","d","e"];core=ce(seq)
 assert core["decode_ok"]is True;assert core["covered"]==len(seq)
 assert core["trailing"]==0;assert core["header"]+core["payload"]==core["total"]
 rD=ce([f"x{i}"for i in range(70)])
 assert rD["chunks"]==1;assert rD["decode_ok"]is True
 for kw in({"line_size":76},{"line_size":72},{"line_size":0},{
  "alphabet_mode":"boundary","line_size":60},{"alphabet_mode":"minimal"},
  {"alphabet_mode":"triquadragesc"},{"alphabet_mode":"duoquadragesc"},{
  "alphabet_mode":"henaquadragesc"},{"alphabet_mode":"quadragesc"},{
  "alphabet_mode":"enneatriacontesc"},{"alphabet_mode":"octatriacontesc"}
  ,{"alphabet_mode":"heptatriacontesc"},{"alphabet_mode":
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
  assert ce(seq,**kw)["decode_ok"]is True,kw
 assert jj(seq)["decode_ok"]is True
 assert fz(seq)["decode_ok"]is True
 assert jv(seq)["decode_ok"]is True
 assert nF(seq)["decode_ok"]is True
 assert nA(seq)["decode_ok"]is True;assert tv(seq)["decode_ok"]is True
 assert q0(seq)["decode_ok"]is True;assert oS(seq)["decode_ok"]is True
 assert pC(seq)["decode_ok"]is True;assert r6(seq)["decode_ok"]is True
 assert j6(seq)["decode_ok"]is True;assert sM(seq)["decode_ok"]is True
 assert j1(seq)["decode_ok"]is True
 assert j1(seq)["decode_ok"]is True
 assert j3(seq)["decode_ok"]is True;assert sI(seq)["decode_ok"]is True
 assert r5(seq)["decode_ok"]is True;assert qL(seq)["decode_ok"]is True
 assert qM(seq)["decode_ok"]is True;assert qS(seq)["decode_ok"]is True
 assert sc(seq)["decode_ok"]is True;assert sW(seq)["decode_ok"]is True
 assert ot(seq)["decode_ok"]is True
 assert lc(seq)["decode_ok"]is True;assert sN(seq)["decode_ok"]is True
 assert qe(seq)["decode_ok"]is True;assert oR(seq)["decode_ok"]is True
 assert uu(seq)["decode_ok"]is True;assert l6(seq)["decode_ok"]is True
 assert rM(seq)["decode_ok"]is True;assert nc(seq)["decode_ok"]is True
 assert pd(seq)["decode_ok"]is True;assert rI(seq)["decode_ok"]is True
 assert pe(seq)["decode_ok"]is True;assert rK(seq)["decode_ok"]is True
 assert lj(seq)["decode_ok"]is True;assert rF(seq)["decode_ok"]is True
 assert qg(seq)["decode_ok"]is True
 assert ke(seq)["decode_ok"]is True
 assert iM(seq)["decode_ok"]is True
 assert pj(seq)["decode_ok"]is True;assert sV(seq)["decode_ok"]is True
 assert gZ(seq)==sV(seq)["total"];empty=bO([])
 assert empty["primary"]==0.0;assert empty["eligible"][0]==0
 assert empty["summary"]==[0.0,0.0,0.0,0.0];assert empty["tetraquadragesary"][3]==()
 sg=bO(["a"]*20);assert sg["eligible"][0]==1
 assert sg["plugin"][0]==0.0;assert sg["primary"]>0.0
 pq=["a","b","a","c","a","b"];mixed=bO(pq)
 assert mixed["primary"]>0.0
 h_bits= -(0.5*math.log2(0.5)+(1/3)*math.log2(1/3)+(1/6)*math.log2(1/6))
 assert abs(mixed["plugin"][1]-h_bits)<1e-9;assert tT(seq)["decode_ok"]is True
 assert kH(seq)["decode_ok"]is True
 assert pW(seq)["decode_ok"]is True;assert pF(seq)["decode_ok"]is True
 assert mq(seq)["decode_ok"]is True;assert rL(seq)["decode_ok"]is True
def test_analyze_results_identifier_tetraquadragesary_escape_first_last():
 ids=d5();assert ids[:10]==EXPECTED_FIRST10
 assert ids[-10:]==EXPECTED_LAST10
 digest=hashlib.sha256(repr(ids).encode()).hexdigest();assert digest==EXPECTED_SHA256
 assert kn()==EXPECTED_DOC_ANCHORS
 assert fm()==EXPECTED_DOC_OCCURRENCES
