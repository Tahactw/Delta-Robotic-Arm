"""Static parity contract (#9704): scripts/analyze_results.py identifier-enneatriacontary-escape
item-sequence codelength profile vs documented
anchors (none invented); assumptions in PR body.
EXPECTED tables and comparator core segment live in
analyze_results_ident_enneatriacontary_expected.py (split to stay under the 1048576-byte
inventory threshold)."""
import ast
import hashlib
import heapq
import math
import re
from collections import Counter
from pathlib import Path
from analyze_results_ident_enneatriacontary_expected import (
    EXPECTED_TOTAL,
    EXPECTED_DISTINCT,
    EXPECTED_MAX_FREQUENCY,
    EXPECTED_MAX_SORTED,
    EXPECTED_MIN_FREQUENCY,
    EXPECTED_MIN_SORTED,
    EXPECTED_PLUGIN,
    EXPECTED_ENNEATRIACONTARY,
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
    bG,
    bo,
    ay,
    aP,
    ax,
    aS,
    an,
    ar,
    ap,
    aj,
    ad,
    ai,
    ae,
    af,
    aM,
    aA,
    ao,
    az,
    aN,
    aO,
    bf,
    aK,
    aX,
    aL,
    aW,
    aQ,
    aR,
    a5,
    a3,
    a9,
    bm,
    a8,
    a4,
    bn,
    bg,
    aY,
    bh,
    be,
    bl,
    bp,
    bC,
    bz,
    ah,
    aa,
    ag,
    ab,
    au,
    aG,
    at,
    aJ,
    ak,
    aq,
    am,
    ac,
    aD,
    aw,
    al,
    av,
    aE,
    aF,
    ba,
    aB,
    aU,
    aC,
    aT,
    aH,
    aI,
    a2,
    aZ,
    a7,
    bj,
    a6,
    a1,
    bk,
    bb,
    aV,
    bc,
    bE,
    bt,
    bA,
    bs,
    bW,
    br,
    bD,
    bq,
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
def dJ():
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
def kh(ids):
 return Counter(ids)
def hY(ids,target):
 return sorted(x for x,f in kh(ids).items()if f==target)
def o2(vals):
 if not vals:
  return 0.0
 vals=sorted(vals);h=(len(vals)-1)*0.5;lo,hi=math.floor(h),math.ceil(h)
 return vals[lo]+(h-lo)*(vals[hi]-vals[lo])
def to(vals):
 return sum(vals)/len(vals)if vals else 0.0
def tA(vals):
 if not vals:
  return 0.0
 mu=to(vals)
 return math.sqrt(sum((v-mu)**2 for v in vals)/len(vals))
def stats4(vals):
 if not vals:
  return(0.0,0.0,0.0,0.0)
 return(r12(to(vals)),r12(o2(vals)),r12(min(vals)),r12(max(
  vals)))
def vk_of(freq):
 return Counter(f for f in freq.values()if f>0)
def eq(freq):
 freq={x:f for x,f in freq.items()if f>0};n=sum(freq.values())
 if not n:
  return 0.0
 return-sum((f/n)*math.log(f/n)for f in freq.values())
def sR(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result-=1.0/x;x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(math.log(x)-0.5*inv-inv2/12.0+inv2**2/120.0-inv2**3/252.0)
 return result
def sh(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result+=1.0/(x*x);x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(inv+0.5*inv2+inv*inv2/6.0-inv2**2*inv/30.0+inv2**3*inv/42.0)
 return result
ALPHAS=[10**(-3+0.25*j)for j in range(17)]
def tt(freqs,n=None,v=None,js=None,oO=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 if js is None:
  js=list(range(17))
 if oO is None:
  oO=[0.0]*len(js)
 rows=[]
 for j,lp in zip(js,oO):
  a=ALPHAS[j];big_a=n+v*a
  if big_a>0 and v>0:
   e_val=sR(big_a+1)-sum(((f+a)/big_a)*sR(f+a+1)for f in freqs)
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
 primary=sum(r["w"]*r["e"]for r in rows);tk=rows[0]if rows else None
 for r in rows:
  if tk is None or r["w"]>tk["w"]:
   tk=r
 return{"rows":rows,"primary":primary,"map":tk,"n":n,"v":v}
je=0.5772156649015328606
def ee(k):
 q0=sum(1/j for j in range(1,k));psi_k= -je+q0
 alt=sum(((-1)**(j-1))/j for j in range(1,k))
 q5=(math.log(2)-((-1)**(k-1))*(math.log(2)-alt))
 return-psi_k+((-1)**k)*q5
def ej(freq):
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
def eX(ids):
 freq=kh(ids);n,v=len(ids),len(freq)
 l6=("miller_madow","panzeri_treves","grassberger",
  "hausser_strimmer","chao_shen","basharin_sd","jackknife_entropy",
  "simpson","gini_simpson","renyi_2","berger_parker")
 kK=("chao1","chao1_bc","zelterman","chao_bunge10","chao_lee",
  "efron_thisted10","good_toulmin10","jackknife1","jackknife2",
  "bootstrap","good_turing_v_over_c","margalef","menhinick","ttr")
 if not n or not v:
  return([(label,0.0)for label in l6],[(label,0.0)for label in
   kK],0.0)
 vk=vk_of(freq);v1,v2=vk.get(1,0),vk.get(2,0);h=eq(freq)
 corr=(v-1)/(2*n);s_val=sum(n/f for f in freq.values())
 tx=h+corr+(s_val-1)/(12*n*n)
 grassberger=sum((f/n)*(math.log(n)+ee(f))for f in freq.
  values())
 qE=1-v1/n;h_cs=0.0
 for f in freq.values():
  ph=qE*f/n;denom=1-(1-ph)**n
  if ph>0 and denom>0:
   h_cs-=ph*math.log(ph)/denom
 m2=sum((f/n)*math.log(f/n)**2 for f in freq.values());q_var=max(m2-h*h,0.0)
 sd_b=math.sqrt(q_var/n+(v-1)/(2*n*n))
 if n>=2:
  rj=0.0
  for ident,f in freq.items():
   tI=dict(freq);tI[ident]-=1;rj+=(f/n)*eq(tI)
  oF=n*h-(n-1)*rj
 else:
  oF=h
 ps=[f/n for f in freq.values()];simpson=sum(p*p for p in ps)
 sZ=[("miller_madow",h+corr),("panzeri_treves",tx),(
  "grassberger",grassberger),("hausser_strimmer",ej(freq)),
  ("chao_shen",h_cs),("basharin_sd",sd_b),("jackknife_entropy",oF)
  ,("simpson",simpson),("gini_simpson",1-simpson),("renyi_2",-math.log(
  simpson)if simpson>0 else 0.0),("berger_parker",max(ps)),]
 chao1=(v+v1**2/(2*v2)if v2>0 else v+v1*(v1-1)/2);chao1_bc=v+v1*(v1-1)/(2*(v2+1))
 lam_z=2*v2/v1 if v1 else 0.0;q_z=1-math.exp(-lam_z)
 zelterman=v/q_z if q_z>0 else float(v);n_rare=sum(k*vk.get(k,0)for k in range(1,11))
 q_rare=sum(k*k*vk.get(k,0)for k in range(1,11))
 theta=(1-v1*q_rare/n_rare**2 if n_rare else 0.0)
 tP=sum(1 for f in freq.values()if f>10)
 sO=sum(1 for f in freq.values()if 2<=f<=10)
 lM=(tP+sO/theta if theta>0 else float(v))
 if qE>0 and n>1:
  kk=sum(f*(f-1)for f in freq.values());gamma2=max(v/qE*kk/(n*(n-1))-1.0,0.0)
  chao_lee=v/qE+v1/qE*gamma2
 else:
  chao_lee=float(v)
 s10=v+sum(((-1)**(k+1))*vk.get(k,0)for k in range(1,11));jack1=v+v1*(n-1)/n
 jack2=(v+v1*(2*n-3)/n-v2*(n-2)**2/(n*(n-1))if n>=2 else 0.0)
 bootstrap=v+sum((1-f/n)**n for f in freq.values())
 kl=(v/qE if qE>0 else float(v))
 rZ=[("chao1",chao1),("chao1_bc",chao1_bc),("zelterman",zelterman),
  ("chao_bunge10",lM),("chao_lee",chao_lee),("efron_thisted10",
  float(s10)),("good_toulmin10",float(s10)),("jackknife1",jack1),(
  "jackknife2",jack2),("bootstrap",bootstrap),("good_turing_v_over_c",
  kl),("margalef",(v-1)/math.log(n)if n>1 else 0.0),("menhinick"
  ,v/math.sqrt(n)),("ttr",v/n),]
 return sZ,rZ,sd_b
def it(freqs,beta,n=None,v=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 big_a=n+v*beta
 if big_a<=0 or not freqs:
  return 0.0,0.0,big_a
 h_val=sR(big_a+1)-sum(((f+beta)/big_a)*sR(f+beta+1)for f in
  freqs)
 hq= -sum(((f+beta)/big_a)*math.log((f+beta)/big_a)for f in freqs if f+
  beta>0)
 return h_val,hq,big_a
def ho(freqs,tJ):
 freqs=[f for f in freqs if f>0];n=sum(freqs)
 if not n or tJ>=1:
  return 0.0
 return-sum((1-tJ)*(f/n)*math.log((1-tJ)*(f/n))for f in freqs)
def t8(freqs,tJ,split):
 base=ho(freqs,tJ)
 if tJ>0 and split>0:
  return base+tJ*math.log(split/tJ)
 return base
def nz(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values());n=sum(freqs)
 if not n:
  return 0.0,0.0,0.0
 v1=sum(1 for f in freqs if f==1);tJ=v1/(n+v1)if n+v1>0 else 0.0
 return(ho(freqs,tJ),t8(freqs,tJ,v1),tJ)
def l7(qs):
 return-sum(q*math.log(q)for q in qs if q>0)
def j1(ps,qs):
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
def kn_qs(freqs,qL=0.75,lam=None,lower=None):
 freqs=[f for f in freqs if f>0];n,v=sum(freqs),len(freqs)
 if not n or not v:
  return[],0.0
 if lam is None:
  lam=qL*v/n
 if lower is None:
  lower=[1/v]*v
 qs=[max(f-qL,0.0)/n+lam*u for f,u in zip(freqs,lower)]
 return qs,lam
def g4(freq):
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
 _,_,_,_,c1,c2,c3=g4(freq)
 def disc(f):
  return c1 if f==1 else c2 if f==2 else c3
 lam=sum(disc(f)for f in freqs)/n;qs=[max(f-disc(f),0.0)/n+lam/v for f in freqs]
 return qs,lam
def mG(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0,0.0
 qs,lam=kn_qs(freqs);qms,_=mkn_qs(freq)
 return l7(qs),l7(qms),lam
def iG(freq):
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
def mF(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0
 return(l7(jm_qs(freqs)),iG(freq))
def q7(freq,pE=5,qL=0.75,lower=None,n_q=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"alpha":0.0,"r":0.0,"qs":[],"seen":[],"sum_seen":0.0}
 seen=[f>pE for f in freqs];sP=n if n_q is None else n_q
 qs=[(f-qL)/sP if s else 0.0 for f,s in zip(freqs,seen)]
 sum_seen=sum(q for q,s in zip(qs,seen)if s);tJ=1.0-sum_seen
 if not any(not s for s in seen):
  alpha=0.0
  if sum_seen>0:
   qs=[q/sum_seen if s else 0.0 for q,s in zip(qs,seen)];sum_seen=sum(qs)
 else:
  if lower is None:
   u_val=1.0/(v if v_u is None else v_u)if(v if v_u is None else v_u)else 0.0
   lower=[u_val]*v
  tU=sum(u for u,s in zip(lower,seen)if not s)
  alpha=tJ/tU if tU else 0.0
  qs=[q if s else alpha*u for q,s,u in zip(qs,seen,lower)]
 return{"h":l7(qs),"alpha":alpha,"r":tJ,"qs":qs,"seen":seen,
  "sum_seen":sum_seen}
def iF(freq):
 raw=q7(freq)
 return raw["h"],raw["alpha"],raw["r"]
def sb_raw(freq,pE=5,alpha=0.4,lower=None,n_s=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"z":0.0,"qs":[],"rs":[],"seen":[]}
 seen=[f>pE for f in freqs];sP=n if n_s is None else n_s
 if lower is None:
  vv=v if v_u is None else v_u;u_val=1.0/vv if vv else 0.0;lower=[u_val]*v
 rs=[f/sP if s and sP else alpha*u if not s else 0.0 for f,s,u
  in zip(freqs,seen,lower)]
 z=sum(rs);qs=[r/z if z else 0.0 for r in rs]
 return{"h":l7(qs),"z":z,"qs":qs,"rs":rs,"seen":seen}
def nh(freq):
 raw=sb_raw(freq)
 return raw["h"],raw["z"]
def gb(freq,kmax=10,sn=False,use_z=True,kV=
 None):
 freq={x:f for x,f in freq.items()if f>0};vk=vk_of(freq)
 rD=sorted(k for k,c in vk.items()if c>0);z_of_k={}
 for idx,k in enumerate(rD):
  q=rD[idx-1]if idx else 0;t=(rD[idx+1]if idx+1<len(rD)else 2*k-q)
  z_of_k[k]=ratio(2*vk[k],t-q)
 ks=[k for k in rD if kmax is None or k<=kmax]
 if not ks:
  return ks,z_of_k,0.0,0.0,0.0,[]
 ys=[math.log(z_of_k[k])if use_z and z_of_k[k]>0 else math.log(vk[k])if
  not use_z else 0.0 for k in ks]
 xs=[math.log(k)for k in ks]
 if kV is not None:
  b=kV;a=to([y-b*x for x,y in zip(xs,ys)])
 elif len(ks)<2:
  b,a=0.0,ys[0]
 else:
  ws=[vk[k]if sn else 1.0 for k in ks];sw=sum(ws)
  mx=sum(w*x for w,x in zip(ws,xs))/sw;my=sum(w*y for w,y in zip(ws,ys))/sw
  denom=sum(w*(x-mx)**2 for w,x in zip(ws,xs))
  b=(sum(w*(x-mx)*(y-my)for w,x,y in zip(ws,xs,ys))/denom if denom else
   0.0)
  a=my-b*mx
 residuals=[y-(a+b*x)for x,y in zip(xs,ys)];my=to(ys)
 ss_tot=sum((y-my)**2 for y in ys);ss_res=sum(r*r for r in residuals)
 r2=1-ss_res/ss_tot if ss_tot>0 else 0.0
 return ks,z_of_k,a,b,r2,residuals
def pt(k,b):
 if k<1:
  return 0.0
 return(k+1)*(1+1/k)**b
def tS(freq,kmax=10,sn=False,use_z=True,kV=None,
 tJ=None,qL="smoothed"):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 ks,z_of_k,a,b,r2,residuals=gb(freq,kmax=kmax,sn=
  sn,use_z=use_z,kV=kV)
 if not n or not v:
  return{"h":0.0,"p0":0.0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":z_of_k,
   "residuals":residuals,"qs":[],"fstars":[],"sum_fstar":0.0}
 vk=vk_of(freq);v1=vk.get(1,0);p0=ratio(v1,n)if tJ is None else tJ
 def qX(k):
  if qL=="none":
   return float(k)
  if qL=="raw_turing"and vk.get(k+1,0)>0 and vk.get(k,0):
   return(k+1)*vk[k+1]/vk[k]
  return pt(k,b)
 fstars=[qX(f)for f in freqs];sum_fstar=sum(fstars)
 qs=[(1-p0)*fs/sum_fstar if sum_fstar else 0.0 for fs in fstars]
 return{"h":l7(qs),"p0":p0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":
  z_of_k,"residuals":residuals,"qs":qs,"fstars":fstars,"sum_fstar":
  sum_fstar}
def kS(freq):
 raw=tS(freq)
 return raw["h"],raw["p0"],raw["a"],raw["b"]
def em(ids):
 left={x:set()for x in set(ids)};right={x:set()for x in set(ids)}
 for prev,cur in zip(ids,ids[1:]):
  left[cur].add(prev);right[prev].add(cur)
 return({x:len(s)for x,s in left.items()},{x:len(s)for x,s in right.items
  ()})
def iD(t9):
 items=sorted(t9.items())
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
def i4(freq):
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
def e9(freq):
 freq={x:f for x,f in freq.items()if f>0};n,v=sum(freq.values()),len(freq)
 if not n or not v:
  return(0.0,0.0,0.0,0)
 lengths,_,_=iD(freq);h_bits=eq(freq)/math.log(2)
 length=sum(f*lengths[x]for x,f in freq.items())/n
 return(length,h_bits,length-h_bits,max(lengths.values()))
def gE(ids,alpha,ks=()):
 v=len(set(ids));counts={};total=0.0;prefix={};wanted=set(ks)
 for t,ident in enumerate(ids,start=1):
  before=counts.get(ident,0.0)+alpha;denom=(t-1)+alpha*v
  if denom>0 and before>0:
   total-=math.log2(before/denom)
  counts[ident]=counts.get(ident,0.0)+1
  if t in wanted:
   prefix[t]=total
 return total,prefix
def nX(x):
 return math.ceil(math.log2(x))if x>1 else 0
def mM(seq):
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
def tg(seq,ny=None):
 parse=mM(seq);v=(len(set(seq))if ny is None else ny)
 literal=nX(max(v,1))
 bits=sum(nX(max(b,1))+literal for b in parse["bounds"])
 if parse["incomplete"]is not None:
  bits+=nX(max(parse["dict_size"],1))
 return parse,float(bits)
def th(seq):
 n=len(seq);freq=kh(seq)
 h_bits=(eq(freq)/math.log(2)if n else 0.0);parse,bits=tg(seq)
 c=len(parse["phrases"]);norm=(c*math.log2(n)/n if n>1 else 0.0)
 return(h_bits,c,bits,ratio(bits,n),norm)
def nn(x):
 return(1,x)if isinstance(x,str)else(0,x)
def kQ(seq):
 sent="__sentinel__";tC=set(seq)
 while sent in tC:
  sent+="_"
 return sent
def i9(ranks):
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
def c5(ranks):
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
def m4(seq,alphabet):
 lst=list(alphabet);out=[]
 for x in seq:
  idx=lst.index(x);out.append(idx)
  if idx:
   lst.pop(idx);lst.insert(0,x)
 return out
def tO(seq):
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
def qx(seq,hd="first",rx=None):
 seq=list(seq);n=len(seq);alphabet=sorted(set(seq),key=nn)
 if hd=="none":
  sent=None;ext=seq;rank={x:i for i,x in enumerate(alphabet)}
  order=c5([rank[x]for x in ext])
  last=[ext[i-1]for i in order]if n else[];primary_index=order.index(0)if n else 0
 else:
  sent=kQ(seq);ext=seq+[sent]
  if hd=="last":
   rank={x:i for i,x in enumerate(alphabet)};rank[sent]=len(alphabet)
  else:
   rank={sent:0};rank.update({x:i+1 for i,x in enumerate(alphabet)})
  order=i9([rank[x]for x in ext]);last=[ext[i-1]for i in order]
  primary_index=order.index(0)
 m=len(ext);runs=tO(last)
 if rx is not None:
  iQ=list(rx)
 elif sent is not None:
  iQ=[sent]+alphabet
 else:
  iQ=alphabet
 mtf=m4(last,iQ)
 h_mtf_bits=cK(Counter(mtf).values(),m);b_mtf=m*h_mtf_bits
 h_l_bits=cK(Counter(last).values(),m);starts={}
 for pos,x in enumerate(sorted(last,key=lambda y:rank[y])):
  starts.setdefault(x,pos)
 seen=Counter();lf=[]
 for x in last:
  lf.append(starts[x]+seen[x]);seen[x]+=1
 n3=[];idx=primary_index
 for _ in range(m):
  n3.append(last[idx]);idx=lf[idx]
 tH=n3[::-1]
 return{"n":n,"m":m,"sentinel":sent,"primary_index":primary_index,"last":
  last,"runs":runs,"run_count":len(runs),"mtf":mtf,"zero_share":ratio(mtf
  .count(0),m),"h_mtf_bits":h_mtf_bits,"b_mtf":b_mtf,"per_token":ratio(
  b_mtf,n),"h_l_bits":h_l_bits,"b_bwt0":m*h_l_bits,"lf":lf,"inverse_ok":
  tH==ext,}
def rN(seq,o1=2,method="C",nu=True,rv=None):
 seq=list(seq);n=len(seq);t4=len(set(seq))
 t5=(t4 if rv is None else rv)
 contexts={o:{}for o in range(o1+1)};bits=[];probs=[];coded=[]
 escape_counts=Counter()
 for t,x in enumerate(seq):
  prob=1.0;kE=None
  for order in range(o1,-1,-1):
   if order>t:
    escape_counts[order]+=1
    continue
   ctx=tuple(seq[t-order:t])if order else();sL=contexts[order].get(ctx)
   if not sL:
    escape_counts[order]+=1
    continue
   total=sum(sL.values());distinct=len(sL);c=sL.get(x,0)
   if c>0:
    if method=="A":
     factor=c/(total+1)
    elif method=="B":
     factor=(c-0.5)/total
    elif method=="D":
     factor=(2*c-1)/(2*total)
    else:
     factor=c/(total+distinct)
    prob*=factor;kE=order
    break
   if method=="A":
    factor=1/(total+1)
   elif method in("B","D"):
    factor=distinct/(2*total)
   else:
    factor=distinct/(total+distinct)
   prob*=factor;escape_counts[order]+=1
  if kE is None:
   kE= -1;prob*=(1/t5 if t5>0 else 1.0)
  probs.append(prob);bits.append(-math.log2(prob)if prob>0 else 0.0)
  coded.append(kE)
  if nu or kE<0:
   top=o1
  else:
   top=kE
  for order in range(min(top,t)+1):
   ctx=tuple(seq[t-order:t])if order else()
   sL=contexts[order].setdefault(ctx,Counter());sL[x]+=1
 return{"bits":bits,"probs":probs,"coded":coded,"escape_counts":
  escape_counts,"contexts":contexts,"total_bits":sum(bits)}
def oP(a,b):
 m=max(a,b)
 return m+math.log(math.exp(a-m)+math.exp(b-m))
def qH(seq,o0=2,alpha=0.5,prior=0.5,lG=None):
 seq=list(seq);n=len(seq);t4=len(set(seq))
 t3=(t4 if lG is None else lG);nodes={};bits=[];probs=[]
 kt_bits=[[],[],[]]
 def ts(ctx):
  node=nodes.get(ctx)
  if node is None:
   node={"counts":Counter(),"total":0,"log_pe":0.0,"log_pw":0.0,
    "sum_child":0.0}
   nodes[ctx]=node
  return node
 for t,x in enumerate(seq):
  path=[tuple(seq[t-d:t])if d else()for d in range(min(o0,t)+1)]
  for ctx in path:
   ts(ctx)
  for d in range(3):
   ctx=(tuple(seq[t-d:t])if d and t>=d else());node=nodes.get(ctx)
   c=node["counts"].get(x,0)if node else 0;total=node["total"]if node else 0
   q=((c+alpha)/(total+alpha*t3)if t3>0 else 1.0)
   kt_bits[d].append(-math.log2(q)if q>0 else 0.0)
  kL=nodes[()]["log_pw"]
  for ctx in path:
   node=nodes[ctx]
   if t3>0:
    node["log_pe"]+=math.log((node["counts"].get(x,0)+alpha)/(node[
     "total"]+alpha*t3))
  n0=None;nZ=None
  for depth in range(len(path)-1,-1,-1):
   node=nodes[path[depth]];old_pw=node["log_pw"]
   if depth==o0:
    new_pw=node["log_pe"]
   else:
    if n0 is not None:
     node["sum_child"]+=(nZ-n0)
    new_pw=oP(math.log(prior)+node["log_pe"],math.log(1-prior)+
     node["sum_child"])
   node["log_pw"]=new_pw;n0,nZ=old_pw,new_pw
  delta=nodes[()]["log_pw"]-kL;probs.append(math.exp(delta))
  bits.append(-delta/math.log(2))
  for ctx in path:
   node=nodes[ctx];node["counts"][x]+=1;node["total"]+=1
 return{"bits":bits,"probs":probs,"total_bits":sum(bits),"nodes":nodes,
  "kt_bits":kt_bits}
def rA(node,depth,o0=2,prior=0.5):
 if depth==o0:
  return 1.0
 return math.exp(math.log(prior)+node["log_pe"]-node["log_pw"])
def kI(seq,tie="min_repr",lW="overlap",pE=2,cap=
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
  if lW=="nonoverlap":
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
  if best<pE:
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
def gM(sym,rules):
 if sym[0]=="T":
  return[sym[1]]
 a,b=rules[sym[1]]
 return gM(a,rules)+gM(b,rules)
def f8(seq,**kw):
 seq=list(seq);n=len(seq);v=len(set(seq));core=kI(seq,**kw)
 r_count=len(core["rules"]);m=len(core["final"]);g=m+2*r_count;alphabet=v+r_count
 b_fixed=float(g*nX(alphabet))if alphabet>1 else 0.0
 return{"core":core,"n":n,"v":v,"r_count":r_count,"m":m,"g":g,"alphabet":
  alphabet,"b_fixed":b_fixed,"per_token":ratio(b_fixed,n),"g_over_n":
  ratio(g,n)}
def qN(seq,alpha0=0.5,pE=4,beta=0.5,guard=True,reset=True):
 seq=list(seq);v=len(set(seq))
 def o5(b,total):
  return{"b":b,"e":{},"C":total,"next":{},"default":0,"tc":{},"visits":0}
 states=[o5(alpha0,v*alpha0)];current=0;clones=0;bits=[];probs=[];coded_at=[]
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
  c6=states[dest]["visits"]-(1 if dest==current else 0);cloned=False
  if st["tc"][x]>=pE and(not guard or c6>st["tc"][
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
def pg(vals,q):
 if not vals:
  return 0.0
 s=sorted(vals)
 if len(s)==1:
  return float(s[0])
 pos=q*(len(s)-1);lo=math.floor(pos);hi=math.ceil(pos)
 if lo==hi:
  return float(s[int(pos)])
 return s[lo]+(s[hi]-s[lo])*(pos-lo)
def hL(syms):
 try:
  return sorted(syms)
 except TypeError:
  return sorted(syms,key=repr)
def p7(freq,m,alloc="primary"):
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
def pk(seq,m=None,alloc="primary",fS="asc",s4=
 False,lower=1<<23,flush=4):
 seq=list(seq);freq=kh(seq);n,v=len(seq),len(freq)
 if m is None:
  m=4096 if v<=4096 else 1
  while m<2*v:
   m<<=1
 elif m<v:
  m=1
  while m<2*v:
   m<<=1
 mbits=int(math.log2(m))if m>0 else 0
 if fS=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=hL(freq)
 q=p7(freq,m,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/m)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/m)*math.log2(q[x]/m)for x in alphabet)if v else 0.0)
 o7=(list(range(n))if s4 else list(range(n-1,-1,-1)));state=lower
 emitted=[];rows=[]
 for pos in o7:
  x=seq[pos];before=state;qq,cc=q[x],cum[x];x_max=((lower>>mbits)<<8)*qq;cnt=0
  while state>=x_max:
   emitted.append(state&255);state>>=8;cnt+=1
  state=((state//qq)<<mbits)+(state%qq)+cc
  rows.append((pos+1,x,qq,cc,before,cnt,state))
 x_final=state;sT=len(emitted)
 if not n:
  total_bits=0.0
 elif flush is None:
  total_bits=8*sT+math.log2(x_final)
 else:
  total_bits=float(8*(sT+flush))
 stack=list(emitted);dstate=x_final;decoded=[];r9=[None]*m if v else[]
 for x in alphabet:
  for slot in range(cum[x],cum[x]+q[x]):
   r9[slot]=x
 ok=True
 for _ in range(n):
  slot=dstate&(m-1);x=r9[slot]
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
 qT=list(reversed(seq))if s4 else list(seq)
 decode_ok=bool(ok and decoded==qT)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"m":m,"mbits":
  mbits,"lower":lower,"ideal":ideal,"cross":cross,"h_q":h_q,"x_final":
  x_final,"emitted":emitted,"e":sT,"total_bits":total_bits,"rows":
  rows,"decode_ok":decode_ok,"decode_final":dstate,"consumed":sT-len
  (stack),"decoded":decoded}
def hM(slot,table_l,r_bits,spread):
 if spread=="bitrev":
  rank=0;x=slot
  for _ in range(r_bits):
   rank=(rank<<1)|(x&1);x>>=1
  return rank
 return(slot*spread)%table_l
def pC(seq,table_l=None,alloc="primary",fS="asc",
 s4=False,end_state=None,i7=None,spread=2654435761):
 seq=list(seq);freq=kh(seq);n,v=len(seq),len(freq)
 if table_l is None:
  table_l=4096 if v<=4096 else 1
  while table_l<2*v:
   table_l<<=1
 elif table_l<v:
  table_l=1
  while table_l<2*v:
   table_l<<=1
 r_bits=int(math.log2(table_l))if table_l>0 else 0
 if fS=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=hL(freq)
 q=p7(freq,table_l,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/table_l)*math.log2(q[x]/table_l)for x in alphabet)if v
  else 0.0)
 ends=[cum[x]+q[x]for x in alphabet];slot_symbol=[];slot_rank=[]
 for slot in range(table_l):
  rank=hM(slot,table_l,r_bits,spread);slot_rank.append(rank)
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
 o7=(list(range(n))if s4 else list(range(n-1,-1,-1)));cur=end_state
 emitted=[];rows=[];nb_by_pos=[0]*n
 for pos in o7:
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
 initial=cur;sT=sum(nb_by_pos)
 if i7 is None:
  i7=r_bits
 total_bits=float(i7+sT)if n else 0.0;stack=list(emitted)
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
 qT=list(reversed(seq))if s4 else list(seq)
 decode_ok=bool(ok and decoded==qT and dstate==end_state and not
  stack)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"l":table_l,"r":
  r_bits,"ideal":ideal,"cross":cross,"h_q":h_q,"slot_symbol":slot_symbol,
  "slot_rank":slot_rank,"slots_of":slots_of,"slot_j":slot_j,"slot_t":
  slot_t,"slot_nb":slot_nb,"initial":initial,"end_state":end_state,
  "emitted":emitted,"e":sT,"total_bits":total_bits,"rows":rows,
  "nb_by_pos":nb_by_pos,"decode_ok":decode_ok,"decode_final":dstate,
  "consumed":sT if decode_ok else 0,"decoded":decoded,"visits":
  visits,"spread":spread}
def gV(m):
 b=0 if m==1 else(m-1).bit_length()
 return b,(1<<b)-m
def gU(n,m):
 q,rem=divmod(n,m)
 if m==1:
  return q+1
 b,cutoff=gV(m)
 return q+1+(b-1 if rem<cutoff else b)
def e7(n,m,unary="zeros_one"):
 q,rem=divmod(n,m)
 if unary=="ones_zero":
  prefix="1"*q+"0"
 else:
  prefix="0"*q+"1"
 if m==1:
  return prefix
 b,cutoff=gV(m)
 if rem<cutoff:
  return prefix+(format(rem,f"0{b-1}b")if b>1 else"")
 return prefix+format(rem+cutoff,f"0{b}b")
def g9(ids,freq,mode="freq_desc"):
 if mode=="id_asc":
  return hL(freq)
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
def kj(ids,pj="freq_desc",s3=None,unary="zeros_one"):
 ids=list(ids);freq=kh(ids);order=g9(ids,freq,pj)
 ranks={x:i for i,x in enumerate(order)};occ_ranks=[ranks[x]for x in ids]
 if s3 is not None:
  m_star=s3
 elif ids:
  m_star=min(range(1,65),key=lambda m:(sum(gU(r,m)for r in
   occ_ranks),m))
 else:
  m_star=1
 lengths=[gU(r,m_star)for r in occ_ranks]
 codewords={x:e7(ranks[x],m_star,unary)for x in order}
 bits="".join(codewords[x]for x in ids);decoded=[];pos=0
 b,cutoff=gV(m_star);ok=True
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
def e4(v):
 return 2*(v.bit_length()-1)+1
def e3(v):
 fl=v.bit_length()-1
 return e4(fl+1)+fl
def e5(v):
 total=1;k=v
 while k>1:
  bits=k.bit_length();total+=bits;k=bits-1
 return total
def gQ(v):
 a,b=1,2;k=2
 while b<=v:
  a,b=b,a+b;k+=1
 return k
def f1(v):
 fl=v.bit_length()-1
 return"0"*fl+format(v,"b")
def fX(v):
 fl=v.bit_length()-1;suffix=(format(v-(1<<fl),f"0{fl}b")if fl else"")
 return f1(fl+1)+suffix
def f5(v):
 groups=[];k=v
 while k>1:
  groups.append(format(k,"b"));k=len(groups[-1])-1
 return"".join(reversed(groups))+"0"
def c9(v):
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
def ge(v):
 return"0"*(v-1)+"1"
jd=(("delta",fX,e3),("gamma",
 f1,e4),("omega",f5,e5)
 ,("fibonacci",c9,gQ),("unary",ge,
 lambda v:v))
def gp(bits,pos):
 z=0
 while pos<len(bits)and bits[pos]=="0":
  z+=1;pos+=1
 if pos+z+1>len(bits):
  return None,pos
 return int(bits[pos:pos+z+1],2),pos+z+1
def go(bits,pos):
 head,pos=gp(bits,pos)
 if head is None:
  return None,pos
 fl=head-1
 if pos+fl>len(bits):
  return None,pos
 suffix=int(bits[pos:pos+fl],2)if fl else 0
 return(1<<fl)+suffix,pos+fl
def gq(bits,pos):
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
fh={"delta":go,"gamma":gp,"omega":
 gq}
def l4(ids,pj="freq_desc",offset=0):
 ids=list(ids);freq=kh(ids);order=g9(ids,freq,pj)
 ranks={x:i+1 for i,x in enumerate(order)};coded={x:ranks[x]+offset for x in order}
 totals,codewords,lengths={},{},{}
 for label,cw_fn,len_fn in jd:
  codewords[label]={x:cw_fn(coded[x])for x in order}
  lengths[label]={x:len_fn(coded[x])for x in order}
  totals[label]=sum(lengths[label][x]for x in ids)
 occ_lengths=[lengths["delta"][x]for x in ids];decode={}
 for label in("delta","gamma","omega"):
  bits="".join(codewords[label][x]for x in ids);inv={coded[x]:x for x in order}
  decoded,pos,ok=[],0,True
  for _ in ids:
   value,pos=fh[label](bits,pos)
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
def nc(freq,limit=10,oG=False,sd=False,
 f2=False):
 freq={x:f for x,f in freq.items()if f>0};v=len(freq)
 if not v:
  return{},True,limit
 feasible=v<=(1<<limit);used=limit if feasible else nX(v)
 if v==1:
  return{next(iter(freq)):1},feasible,used
 asc=hL(freq);rank={x:i for i,x in enumerate(asc)}
 def tV(x):
  return-rank[x]if sd else rank[x]
 tW=[(freq[x],0,tV(x),x)for x in asc]
 tW.sort(key=lambda t:(t[0],t[1],t[2]))
 if f2:
  queue=sorted(tW,key=lambda t:(-t[0],repr(t[3])))
 else:
  queue=list(tW)
 for _level in range(used,1,-1):
  rI=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];rI.append((a[0]+b[0],1,len(rI),(a,b)))
  merged=tW+rI
  merged.sort(key=lambda t:(t[0],-t[1]if oG else t[1],t[2]));queue=merged
 lengths={x:0 for x in freq}
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*v-2]:
  count(item)
 return lengths,feasible,used
def tz(ids,limit=10,**kw):
 ids=list(ids);freq=kh(ids)
 lengths,feasible,used=nc(freq,limit,**kw);codewords={}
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
pW="\uffffNYT"
def p6(counts,distinct,m6,kp,gZ):
 rank={x:i for i,x in enumerate(distinct)};heap=[]
 for x in distinct:
  if x in counts or gZ is not None:
   weight=counts.get(x,0)+(gZ or 0.0)
   heap.append((weight,0,x,rank[x],("leaf",x)))
 if kp:
  heap.append((m6,0,pW,len(distinct),("leaf",pW)))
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
def ld(seq,bitstring,distinct,width,mD,m6,
 ng,gZ):
 counts={};pos=0;decoded=[];v=len(distinct)
 for _ in range(len(seq)):
  s9=(ng or gZ is not None or len(counts)<v)
  root,_paths,sz=p6(counts,distinct,m6,s9,
   gZ)
  if root is None:
   return False,pos,len(bitstring)-pos
  node=root
  while node[0]!="leaf":
   if pos>=len(bitstring):
    return False,pos,0
   bit=bitstring[pos];pos+=1;node=node[1]if bit=="0"else node[2]
  if node[1]==pW:
   if width:
    chunk=bitstring[pos:pos+width]
    if len(chunk)<width:
     return False,pos,0
    pos+=width;idx=int(chunk,2)
   else:
    idx=0
   if idx>=len(mD):
    return False,pos,len(bitstring)-pos
   symbol=mD[idx]
  else:
   symbol=node[1]
  decoded.append(symbol);counts[symbol]=counts.get(symbol,0)+1
 ok=decoded==list(seq)and pos==len(bitstring)
 return ok,pos,len(bitstring)-pos
def sB(seq,m6=1.0,ng=False,kq="id_asc",
 k1=False,hn=False,gZ=None):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct)
 if k1:
  width=nX(v+1)
 else:
  width=nX(v)
 if kq=="first":
  mD=[]
  for x in seq:
   if x not in mD:
    mD.append(x)
 else:
  mD=list(distinct)
 q4={x:i for i,x in enumerate(mD)};counts={};rows=[];nT=[]
 attributed={};first_pos={};first_bits={};split=[0,0,0];new_count=0;repeat_count=0
 cum=0
 for pos,x in enumerate(seq,1):
  kM=x in counts;im=counts.get(x,0)
  if hn:
   counts[x]=im+1
  s9=(ng or gZ is not None or len(counts)<v)
  _root,paths,sz=p6(counts,distinct,m6,s9,
   gZ)
  if kM:
   repeat_count+=1
  else:
   new_count+=1;first_pos[x]=pos
  if gZ is not None or kM or hn:
   code=paths[x]
   if kM:
    split[2]+=len(code)
   else:
    split[0]+=len(code)
  else:
   rC=paths[pW];fixed=format(q4[x],"b").zfill(width)if width else""
   code=rC+fixed;split[0]+=len(rC);split[1]+=width
  if not kM:
   first_bits[x]=len(code)
  cum+=len(code);nT.append(code);attributed[x]=attributed.get(x,0)+len(code)
  rows.append((pos,x,kM,im,code,len(code),cum))
  if not hn:
   counts[x]=im+1
 bitstring="".join(nT)
 gY=(ng or gZ is not None or len(counts)<v)
 _root,final_paths,final_depths=p6(counts,distinct,m6,
  gY,gZ)
 if hn:
  decode_ok=False;consumed=0;trailing=len(bitstring)
 elif seq:
  decode_ok,consumed,trailing=ld(seq,bitstring,distinct,width,
   mD,m6,ng,gZ)
 else:
  decode_ok,consumed,trailing=True,0,0
 return{"total":cum,"rows":rows,"bitstring":bitstring,"occ_lengths":[r[5]
  for r in rows],"attributed":attributed,"first_pos":first_pos,
  "first_bits":first_bits,"split":tuple(split),"new_count":new_count,
  "repeat_count":repeat_count,"final_paths":final_paths,"final_depths":
  final_depths,"decode_ok":decode_ok,"consumed":consumed,"trailing":
  trailing,"width":width,"distinct":distinct}
def gF(seq):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct);width=nX(v)
 rank={x:i for i,x in enumerate(distinct)};counts={};total=0;pop=heapq.heappop
 push=heapq.heappush;s7=heapq.heapify
 for x in seq:
  nyt=x not in counts;leaves=[(c,0,s,rank[s],s==x)for s,c in counts.items()]
  if len(counts)<v:
   leaves.append((1.0,0,pW,v,nyt))
  s7(leaves);seqn=v+1;depth=0
  while len(leaves)>1:
   w1,h1,m1,_a,c1=pop(leaves);w2,h2,m2,_b,c2=pop(leaves);qB=c1 or c2
   if qB:
    depth+=1
   push(leaves,(w1+w2,1+(h1 if h1>h2 else h2),m1 if m1<m2 else m2,seqn,
    qB))
   seqn+=1
  total+=depth+(width if nyt else 0);counts[x]=counts.get(x,0)+1
 return total
def lw(seq,i,window,max_len,overlap,kY):
 n=len(seq);qv,best_d=0,0;tm=min(max_len,n-i)
 for d in range(1,min(window,i)+1):
  ell=0;limit=tm if overlap else min(tm,d)
  while ell<limit and seq[i+ell]==seq[i-d+ell]:
   ell+=1
  if ell>qv or(kY and ell==qv and ell>0):
   qv,best_d=ell,d
   if qv==tm and not kY:
    break
 return qv,best_d
def oW(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,kY=False,iH=True,mZ=True,g2=
 "sorted",width_v=None):
 seq=list(seq);n=len(seq);v=len(set(seq))if width_v is None else width_v
 width=nX(v)if v>1 else 0;mK=(1 if iH else 0)+width
 n9=nX(window)if window>1 else 0
 q9=nX(max_len-min_match+1)if max_len>=min_match else 0;tokens=[]
 allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter();cum=0;i=0
 while i<n:
  ell,d=lw(seq,i,window,max_len,overlap,kY)
  iv=ell<min_match
  if lazy and not iv and i+1<n:
   qQ,sy=lw(seq,i+1,window,max_len,overlap,kY
    )
   if qQ>=ell+1:
    iv=True
  if iv:
   charge=mK;cum+=charge
   tokens.append((i+1,"literal",seq[i],1,charge,cum,(seq[i],)));allocated[i]+=charge
   lit_counts[seq[i]]+=1;i+=1
  else:
   charge=((1 if mZ else 0)+n9+q9);cum+=charge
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
def hF(seq,order):
 freq=kh(seq)
 if order=="freq_desc":
  return[x for x,_f in sorted(freq.items(),key=lambda kv:(-kv[1],repr(kv[
   0])))]
 if order=="first":
  seen=[]
  for x in seq:
   if x not in seen:
    seen.append(x)
  return seen
 return hL(freq)
def mS(codes,initial,offset=0,cap=None,qz=None,m0=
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
  out.extend(cur);skip=(m0 is not None and len(prev)>=m0)
  if not skip:
   if cap is not None and qz=="freeze"and next_code>=cap:
    pass
   else:
    dictionary[next_code]=prev+(cur[0],);next_code+=1
    if cap is not None and qz=="reset"and next_code>=cap and cap>len(
     initial):
     dictionary={offset+i:(x,)for i,x in enumerate(initial)}
     next_code=offset+len(initial)
  prev=cur
 return{"ok":ok,"out":out,"kwkwk":kwkwk,"final_size":len(dictionary),
  "next_code":next_code}
def rq(seq,order="sorted",offset=0,cap=None,qz=None,
 m0=None,nA="primary",width_v=None):
 seq=list(seq);n=len(seq);initial=hF(seq,order);v=len(initial)
 dictionary={(x,):offset+i for i,x in enumerate(initial)};next_code=offset+v;raw=[]
 additions=[]
 if n:
  w=(seq[0],);start=1
  for i in range(1,n):
   c=seq[i]
   if m0 is not None and len(w)>=m0:
    raw.append((start,dictionary[w],w,next_code));w=(c,);start=i+1
   elif w+(c,)in dictionary:
    w=w+(c,)
   else:
    raw.append((start,dictionary[w],w,next_code))
    if cap is not None and qz=="freeze"and next_code>=cap:
     pass
    else:
     phrase=w+(c,);dictionary[phrase]=next_code
     additions.append((next_code,phrase,len(phrase),len(raw)));next_code+=1
     if cap is not None and qz=="reset"and next_code>=cap and cap>v:
      dictionary={(x,):offset+j for j,x in enumerate(initial)};next_code=offset+v
    w=(c,);start=i+1
  raw.append((start,dictionary[w],w,next_code))
 final_size=len(dictionary);widths=[]
 for _start,code,sA,tr in raw:
  if nA=="fixed_final":
   width=nX(max(2,final_size))
  elif nA=="fixed_initial":
   vv=v if width_v is None else width_v;width=max(1,nX(vv))
  elif nA=="code_value":
   width=max(1,code.bit_length())
  elif v<=1:
   width=1
  elif offset:
   width=max(1,nX(tr+1))
  else:
   width=max(1,nX(tr))
  widths.append(width)
 emissions=[];allocated=[0.0]*n;contain_counts=Counter();multi_counts=Counter();cum=0
 for idx,((start,code,phrase,tr),width)in enumerate(zip(raw,widths),
  1):
  cum+=width;emissions.append((idx,start,code,phrase,len(phrase),width,cum,tr))
  for j,x in enumerate(phrase):
   allocated[start-1+j]+=width/len(phrase)
   if len(phrase)>1:
    multi_counts[x]+=1
  for x in set(phrase):
   contain_counts[x]+=1
 dec=mS([e[2]for e in emissions],initial,offset=offset,cap=cap,
  qz=qz,m0=m0)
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
 feasible=m<=(1<<limit);nw=limit if feasible else nX(m)
 order={x:i for i,x in enumerate(alphabet)}
 tW=sorted([(freq[x],0,order[x],x)for x in used],key=lambda t:(t[0],
  t[1],t[2]))
 queue=list(tW)
 for _level in range(nw,1,-1):
  rI=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];rI.append((a[0]+b[0],1,len(rI),(a,b)))
  queue=sorted(tW+rI,key=lambda t:(t[0],t[1],t[2]))
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*m-2]:
  count(item)
 return lengths
def li(lengths,alphabet):
 codes={};code,prev=0,0
 for x in sorted((x for x in alphabet if lengths.get(x,0)>0),key=lambda x
  :(lengths[x],alphabet.index(x))):
  ln=lengths[x];code<<=(ln-prev);codes[x]=format(code,"b").zfill(ln);code+=1;prev=ln
 return codes
def ir(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,kY=False,header_mode="primary",j4=4,rt=15,
 qW=False,mn=False,qA=False,iJ=False,
 dB=None):
 seq=list(seq);n=len(seq);distinct=hL(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if iJ:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lw(seq,i,window,max_len,overlap,kY)
  iv=ell<min_match
  if lazy and not iv and i+1<n:
   qQ,_dn=lw(seq,i+1,window,max_len,overlap,kY)
   if qQ>=ell+1:
    iv=True
  if iv:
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
 if qA:
  alphabet=(distinct+len_syms+[("dist",d)for d in dist_alphabet]+[("eob",
   )])
  freq=Counter(ll_freq)
  for d,c in dist_freq.items():
   freq[("dist",d)]+=c
  lengths=cB(freq,alphabet,rt)
  ll_lengths={x:lengths[x]for x in ll_alphabet}
  dist_lengths={d:lengths[("dist",d)]for d in dist_alphabet}
  codes=li(lengths,alphabet)
  rh={x:codes[x]for x in ll_alphabet if x in codes}
  l3={d:codes[("dist",d)]for d in dist_alphabet if("dist",d)in
   codes}
 else:
  if qW:
   w_ll=nX(v+16)if v+16>1 else 1;ll_lengths={x:w_ll for x in ll_alphabet}
  else:
   ll_lengths=cB(ll_freq,ll_alphabet,rt)
  if mn:
   dist_lengths={d:6 for d in dist_alphabet}
  else:
   dist_lengths=cB(dist_freq,dist_alphabet,rt)
  rh=li(ll_lengths,ll_alphabet)
  l3=li(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 elif header_mode=="three_only":
  header=3
 elif qA:
  header=3+j4*len(alphabet)
 else:
  mL=(len(ll_alphabet)if dB is None else
   dB)
  header=(3+j4*mL+j4*window)
 tokens=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;lH=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   ll_len=ll_lengths[arg];d_len=0;charge=ll_len;shown=arg
   lH.append(rh[arg]);lit_counts[arg]+=1;covering_counts[arg]+=1
  else:
   ll_len=ll_lengths[("len",ell)];d_len=dist_lengths[arg];charge=ll_len+d_len
   shown=(ell,arg);lH.append(rh[("len",ell)])
   lH.append(l3[arg])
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
 lH.append(rh[("eob",)]);bits="".join(lH)
 rev_ll={c:x for x,c in rh.items()}
 rX={c:x for x,c in l3.items()}
 max_ll=max((len(c)for c in rev_ll),default=0)
 max_d=max((len(c)for c in rX),default=0);decoded=[];pos=0;ok=True;trailing=0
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
    if bits[pos:end]in rX:
     hit_d=bits[pos:end]
     break
   if hit_d is None:
    ok=False
    break
   pos+=len(hit_d);d=rX[hit_d]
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
def ez(seq,pos,gR,mode):
 if mode=="single":
  return 0
 if gR:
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
  if gR:
   return 0
  return 1 if base in(1,2)else 2
 if mode=="eight":
  return 2*base+(pos%2)
 raise ValueError(mode)
def cR(mode):
 return{"primary":4,"single":1,"two":3,"eight":8}[mode]
def jU(seq,window=128,max_len=24,min_match=2,overlap=True,lazy=
 False,kY=False,il="primary",po=4,j4=4
 ,header_mode="primary",rt=15,iJ=False):
 seq=list(seq);n=len(seq);distinct=hL(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if iJ:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lw(seq,i,window,max_len,overlap,kY)
  iv=ell<min_match
  if lazy and not iv and i+1<n:
   qQ,_dn=lw(seq,i+1,window,max_len,overlap,kY)
   if qQ>=ell+1:
    iv=True
  if iv:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 ik=[];ty=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   ty.append((start,arg))
  else:
   pw=ty[0][0]if ty else start
   ik.append((pw,list(ty),ell,arg));ty=[]
 if ty:
  ik.append((ty[0][0],list(ty),0,0))
 n_ctx=cR(il);lit_freq=[Counter()for _ in range(n_ctx)]
 lit_contexts={};gR=True
 for _start,lits,_ell,_d in ik:
  for pos1,sym in lits:
   ctx=ez(seq,pos1-1,gR,il);gR=False
   lit_contexts[pos1]=ctx;lit_freq[ctx][sym]+=1
 lit_lengths=[cB(lit_freq[c],distinct,64 if rt is
  None else rt)for c in range(n_ctx)]
 oK=[li(lit_lengths[c],distinct)for c in range(n_ctx)]
 n2=sorted({(len(lits),ell)for _s,lits,ell,_d in ik})
 cmd_alphabet=n2+[("eob",)];cmd_freq=Counter()
 for _s,lits,ell,_d in ik:
  cmd_freq[(len(lits),ell)]+=1
 cmd_freq[("eob",)]+=1
 cmd_lengths=cB(cmd_freq,cmd_alphabet,64 if rt is
  None else rt)
 n1=li(cmd_lengths,cmd_alphabet)
 dist_alphabet=([("short",k)for k in range(po)]+[("dist",d)for d
  in range(1,window+1)])
 dist_freq=Counter();ring=[];ring_hits=[0]*po;explicit=0;ii=[]
 for _s,_lits,ell,d in ik:
  if not ell:
   ii.append(None)
   continue
  if po and d in ring:
   slot=ring.index(d);sym=("short",slot);ring_hits[slot]+=1
  else:
   sym=("dist",d);explicit+=1
  dist_freq[sym]+=1;ii.append(sym)
  if po:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:po]
 dist_lengths=cB(dist_freq,dist_alphabet,64 if rt
  is None else rt)
 l3=li(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 else:
  header=(6+2+j4*(n_ctx*v+len(cmd_alphabet)+len(dist_alphabet))+
   10*(len(cmd_alphabet)-1))
 commands=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;lH=[]
 for idx,(start,lits,ell,d)in enumerate(ik,1):
  pair=(len(lits),ell);sJ=cmd_lengths[pair];lH.append(n1[pair])
  rf=[];contexts=[]
  for pos1,sym in lits:
   ctx=lit_contexts[pos1];contexts.append(ctx);ln=lit_lengths[ctx][sym]
   rf.append(ln);lH.append(oK[ctx][sym]);allocated[pos1-1]+=ln
   lit_counts[sym]+=1
  qM=0
  if ell:
   sym_d=ii[idx-1];qM=dist_lengths[sym_d]
   lH.append(l3[sym_d]);lV=start+len(lits)
   for j in range(ell):
    allocated[lV-1+j]+=(sJ+qM)/ell
    covered_counts[seq[lV-1+j]]+=1
  charge=sJ+sum(rf)+qM;payload+=charge
  commands.append((idx,start,len(lits),ell,d,tuple(contexts),sJ,
   qM,tuple(rf),sum(rf),charge,payload))
  io=[sym for _p,sym in lits]
  if ell:
   cs=start+len(lits);io+=seq[cs-1:cs-1+ell]
  for x in set(io):
   covering_counts[x]+=1
 eob_len=cmd_lengths[("eob",)];payload+=eob_len
 lH.append(n1[("eob",)]);bits="".join(lH)
 tK={c:x for x,c in n1.items()}
 tL=[{c:x for x,c in codes.items()}for codes in oK]
 rX={c:x for x,c in l3.items()}
 tl=max((len(c)for c in tK),default=0)
 tn=[max((len(c)for c in rev),default=0)for rev in tL]
 ru=max((len(c)for c in rX),default=0)
 def rS(rev,pos,maxlen):
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];pos=0;ok=True;trailing=0;qK=[];du=True
 while True:
  sym,pos2=rS(tK,pos,tl)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   trailing=len(bits)-pos
   break
  ins,ell=sym
  for _ in range(ins):
   if il=="single":
    ctx=0
   elif du:
    base=0;ctx=(2*base+(len(decoded)%2)if il=="eight"else base)
   else:
    prev=decoded[-1]
    if isinstance(prev,str)and prev.startswith("_"):
     base=1
    elif isinstance(prev,str)and prev[:1].isupper():
     base=2
    else:
     base=3
    if il=="primary":
     ctx=base
    elif il=="two":
     ctx=1 if base in(1,2)else 2
    else:
     ctx=2*base+(len(decoded)%2)
   du=False;lit,pos2=rS(tL[ctx],pos,tn[ctx])
   if lit is None:
    ok=False
    break
   pos=pos2;decoded.append(lit)
  if not ok:
   break
  if ell:
   dsym,pos2=rS(rX,pos,ru)
   if dsym is None:
    ok=False
    break
   pos=pos2
   if dsym[0]=="short":
    if dsym[1]>=len(qK):
     ok=False
     break
    d=qK[dsym[1]]
   else:
    d=dsym[1]
   if d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
   if po:
    qK=[d]+[x for x in qK if x!=d];qK=qK[:po]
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
def lk(t9,alphabet,table_l):
 v=len(alphabet)
 if not v:
  return{}
 q={x:1 for x in alphabet};rest=table_l-v
 tZ=sum(t9.get(x,0)for x in alphabet)
 if rest<=0 or tZ<=0:
  return q
 raw={x:rest*t9.get(x,0)/tZ for x in alphabet}
 base={x:math.floor(raw[x])for x in alphabet}
 for x in alphabet:
  q[x]+=base[x]
 rem=rest-sum(base.values())
 order=sorted(alphabet,key=lambda x:(-(raw[x]-base[x]),-t9.get(x,0),
  repr(x)))
 for x in order[:rem]:
  q[x]+=1
 return q
def pV(seq,window=128,max_len=24,min_match=3,overlap=True,lazy=
 False,kY=False,po=3,fse_l=4096,iI="fse",
 j4=4,header_mode="primary",rt=15,iJ=False):
 seq=list(seq);n=len(seq);distinct=hL(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if iJ:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lw(seq,i,window,max_len,overlap,kY)
  iv=ell<min_match
  if lazy and not iv and i+1<n:
   qQ,_dn=lw(seq,i+1,window,max_len,overlap,kY)
   if qQ>=ell+1:
    iv=True
  if iv:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 r6=[];ty=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   ty.append((start,arg))
  else:
   py=ty[0][0]if ty else start
   r6.append((py,list(ty),ell,arg));ty=[]
 if ty:
  r6.append((ty[0][0],list(ty),0,0))
 g0=[];ku=[]
 for _s,lits,_ell,_d in r6:
  for pos1,sym in lits:
   g0.append(pos1);ku.append(sym)
 lit_n=len(ku);lit_freq=Counter(ku);table_l=fse_l
 while table_l<max(2,v):
  table_l<<=1
 r_bits=int(math.log2(table_l));q=lk(lit_freq,distinct,table_l);cum={};run=0
 for x in distinct:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in distinct};nb_by_pos={}
 if iI=="huffman":
  lit_lengths=cB(lit_freq,distinct,64 if rt is
   None else rt)
  for pos1,sym in zip(g0,ku):
   nb_by_pos[pos1]=lit_lengths[sym]
  renorm_bits=sum(nb_by_pos.values());final_bits=0;lit_bits=renorm_bits
  ki=list(ku);fse_ok=True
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
   x=ku[idx];found=None
   for nb in range(r_bits+1):
    t=cur>>nb
    if q[x]<=t<2*q[x]and nb==r_bits-(t.bit_length()-1):
     found=(t-q[x],nb,t)
     break
   if found is None:
    raise ValueError("FSE encode state")
   j,nb,t=found;emitted.append(cur-(t<<nb));nb_by_pos[g0[idx]]=nb
   cur=table_l+slots_of[x][j]
  initial=cur;renorm_bits=sum(nb_by_pos.values());final_bits=r_bits if lit_n else 0
  lit_bits=renorm_bits+final_bits;stack=list(emitted);dstate=initial;ki=[]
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
   ki.append(x);t=slot_t[slot];nb=slot_nb[slot]
   value=stack.pop()if stack else 0;dstate=(t<<nb)+value
  fse_ok=bool(fse_ok and ki==ku and dstate==table_l and
   not stack)
 ll_values=sorted({len(lits)for _s,lits,_e,_d in r6})
 ll_alphabet=ll_values+[("eob",)]
 ll_freq=Counter(len(lits)for _s,lits,_e,_d in r6);ll_freq[("eob",)]+=1
 ml_alphabet=sorted({ell for _s,_l,ell,_d in r6 if ell})
 ml_freq=Counter(ell for _s,_l,ell,_d in r6 if ell);ring=[]
 ring_hits=[0]*po;explicit=0;repeat_n=0;nj=[]
 for _s,_lits,ell,d in r6:
  if not ell:
   nj.append(None)
   continue
  if po and d in ring:
   slot=ring.index(d);sym=("R",slot+1);ring_hits[slot]+=1;repeat_n+=1
  else:
   sym=("OF",d);explicit+=1
  nj.append(sym)
  if po:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:po]
 m9={s for s in nj if s}
 of_alphabet=([("R",k+1)for k in range(po)if("R",k+1)in m9
  ]+sorted((s for s in m9 if s[0]=="OF"),key=lambda s:s[1]))
 of_freq=Counter(s for s in nj if s)
 limit=64 if rt is None else rt
 ll_lengths=cB(ll_freq,ll_alphabet,limit)
 ml_lengths=cB(ml_freq,ml_alphabet,limit)
 of_lengths=cB(of_freq,of_alphabet,limit)
 rh=li(ll_lengths,ll_alphabet)
 rw=li(ml_lengths,ml_alphabet)
 rF=li(of_lengths,of_alphabet)
 dy=sum(1 for s in of_alphabet if s[0]=="OF")
 if header_mode=="excluded":
  header=0
 else:
  header=(8+j4*(v+len(ll_alphabet)+len(ml_alphabet)+len(
   of_alphabet))+6*(len(ll_values)+len(ml_alphabet))+8*dy)
 sequences=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 r4=0;lY=0;lH=[];ka=ratio(final_bits,lit_n)
 for idx,(start,lits,ell,d)in enumerate(r6,1):
  ll=len(lits);ll_len=ll_lengths[ll];ml_len=ml_lengths[ell]if ell else 0
  of_sym=nj[idx-1];of_len=of_lengths[of_sym]if ell else 0
  lit_nb=sum(nb_by_pos[pos1]for pos1,_sym in lits)
  for pos1,_sym in lits:
   allocated[pos1-1]+=nb_by_pos[pos1]+ka
  if ell:
   lV=start+ll
   for j in range(ell):
    allocated[lV-1+j]+=(ll_len+ml_len+of_len)/ell
    covered_counts[seq[lV-1+j]]+=1
  charge=lit_nb+ll_len+ml_len+of_len;lY+=charge
  r4+=ll_len+ml_len+of_len;lH.append(rh[ll])
  if ell:
   lH.append(rw[ell]);lH.append(rF[of_sym])
  lT=(of_sym[0]+str(of_sym[1])if of_sym and of_sym[0]=="R"else d)
  sequences.append((idx,start,ll,ell,d,lT,lit_nb,ll_len,ml_len,
   of_len,charge,lY))
  io=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;io+=seq[cs-1:cs-1+ell]
  for x in set(io):
   covering_counts[x]+=1
 eob_len=ll_lengths[("eob",)];r4+=eob_len;lH.append(rh[("eob",)])
 bits="".join(lH);payload=lit_bits+r4
 rev_ll={c:x for x,c in rh.items()};rev_ml={c:x for x,c in rw.items()}
 rev_of={c:x for x,c in rF.items()}
 def rS(rev,pos):
  maxlen=max((len(c)for c in rev),default=0)
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];oM=list(ki);pos=0;ok=fse_ok;qK=[]
 while ok:
  sym,pos2=rS(rev_ll,pos)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   break
  ll=sym
  if ll>len(oM):
   ok=False
   break
  decoded.extend(oM[:ll]);oM=oM[ll:]
  if len(decoded)==n:
   continue
  if len(decoded)>n:
   ok=False
   break
  ml,pos2=rS(rev_ml,pos)
  if ml is None:
   ok=False
   break
  pos=pos2;of_sym,pos2=rS(rev_of,pos)
  if of_sym is None:
   ok=False
   break
  pos=pos2
  if of_sym[0]=="R":
   if of_sym[1]-1>=len(qK):
    ok=False
    break
   d=qK[of_sym[1]-1]
  else:
   d=of_sym[1]
  if d>len(decoded)or not d:
   ok=False
   break
  for _ in range(ml):
   decoded.append(decoded[-d])
  if po:
   qK=[d]+[x for x in qK if x!=d];qK=qK[:po]
 trailing=len(bits)-pos;consumed=lit_bits+pos
 ok=bool(ok and decoded==seq and not oM and pos==r4==len(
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
def rk(seq,window=256,max_len=64,min_match=4,overlap=True,lazy=
 False,kY=False,iS=16,iI="fixed",nq=
 8,header_mode="primary",iJ=False):
 seq=list(seq);n=len(seq);distinct=hL(set(seq));v=len(distinct)
 width_v=max(1,nX(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if iJ:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lw(seq,i,window,max_len,overlap,kY)
  iv=ell<min_match
  if lazy and not iv and i+1<n:
   qQ,_dn=lw(seq,i+1,window,max_len,overlap,kY)
   if qQ>=ell+1:
    iv=True
  if iv:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 r6=[];ty=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   ty.append((start,arg))
  else:
   py=ty[0][0]if ty else start
   r6.append((py,list(ty),ell,arg));ty=[]
 if ty:
  r6.append((ty[0][0],list(ty),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in r6 for _p,sym in lits)
 if iI=="huffman":
  lit_lengths=cB(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def op(x):
  return 0 if x<15 else(x-15)//255+1
 header=0 if header_mode=="excluded"else 64;sequences=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();lY=0
 split={"token":0,"ll_ext":0,"ml_ext":0,"offset":0,"literal":0}
 for idx,(start,lits,ell,d)in enumerate(r6,1):
  ll=len(lits);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
  ll_ext=8*op(ll);ml_ext=8*op(ell-4)if ell else 0
  rG=iS if ell else 0
  charge=(nq+ll_ext+ml_ext+rG+lit_bits);lY+=charge
  split["token"]+=nq;split["ll_ext"]+=ll_ext;split["ml_ext"]+=ml_ext
  split["offset"]+=rG;split["literal"]+=lit_bits
  for pos1,sym in lits:
   allocated[pos1-1]+=lit_lengths[sym]
  if ell:
   lV=start+ll;per=(nq+ll_ext+ml_ext+rG)/ell
   for j in range(ell):
    allocated[lV-1+j]+=per;covered_counts[seq[lV-1+j]]+=1
  sequences.append((idx,start,ll,ell,d,nq,lit_bits,ll_ext,ml_ext,
   rG,charge,lY))
  io=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;io+=seq[cs-1:cs-1+ell]
  for x in set(io):
   covering_counts[x]+=1
 payload=lY;decoded=[]
 oM=[sym for _s,lits,_e,_d in r6 for _p,sym in lits];ok=True
 for _start,lits,ell,d in r6:
  ll=len(lits)
  if ll>len(oM):
   ok=False
   break
  decoded.extend(oM[:ll]);oM=oM[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=header+payload;ok=bool(ok and decoded==seq and not oM)
 return{"total":total,"header":header,"payload":payload,"sequences":
  sequences,"raw":raw,"allocated":allocated,"lit_freq":lit_freq,
  "lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def kW(seq,window=65536,max_len=64,min_match=4,overlap=True,lazy
 =False,kY=False,n4="cheapest",iI="fixed",
 g6="primary",se="primary",iJ=False):
 seq=list(seq);n=len(seq);distinct=hL(set(seq));v=len(distinct)
 width_v=max(1,nX(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if iJ:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lw(seq,i,window,max_len,overlap,kY)
  iv=ell<min_match
  if lazy and not iv and i+1<n:
   qQ,_dn=lw(seq,i+1,window,max_len,overlap,kY)
   if qQ>=ell+1:
    iv=True
  if iv:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 oh=[];ty=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   ty.append((start,arg))
  else:
   if ty:
    oh.append((ty[0][0],list(ty),0,0));ty=[]
   oh.append((start,[],ell,arg))
 if ty:
  oh.append((ty[0][0],list(ty),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in oh for _p,sym in lits)
 if iI=="huffman":
  lit_lengths=cB(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def pB(ll):
  if se=="extended":
   return 2
  if ll-1<60:
   return 1
  return min(5,1+max(1,(ll-1).bit_length()//8+(1 if(ll-1).bit_length()%8
   else 0)))
 def jZ(ell,d):
  if n4=="copy2":
   return 24,"copy_2"
  if n4=="copy4":
   return 40,"copy_4"
  if 4<=ell<=11 and d<2048:
   return 16,"copy_1"
  if d<65536:
   return 24,"copy_2"
  return 40,"copy_4"
 preamble=0
 if g6!="excluded":
  varint=max(1,(n.bit_length()+6)//7 if n else 1);preamble=8*varint
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 lY=0
 split={"preamble":preamble,"literal_tag":0,"literal_payload":0,"copy_1":
  0,"copy_2":0,"copy_4":0}
 for idx,(start,lits,ell,d)in enumerate(oh,1):
  if lits:
   ll=len(lits);tag=8*pB(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;lY+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    lY))
   io=[sym for _p,sym in lits]
  else:
   charge,label=jZ(ell,d);lY+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,lY))
   io=seq[start-1:start-1+ell]
  for x in set(io):
   covering_counts[x]+=1
 payload=lY;decoded=[]
 oM=[sym for _s,lits,_e,_d in oh for _p,sym in lits];ok=True
 for _start,lits,ell,d in oh:
  ll=len(lits)
  if ll>len(oM):
   ok=False
   break
  decoded.extend(oM[:ll]);oM=oM[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=preamble+payload;ok=bool(ok and decoded==seq and not oM)
 return{"total":total,"header":preamble,"preamble":preamble,"payload":
  payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq":
  lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def rp(seq,window=65536,max_len=64,min_match=3,overlap=True,lazy=
 False,kY=False,n4="cheapest",iI="fixed",
 header_mode="primary",se="primary",iJ=False):
 seq=list(seq);n=len(seq);distinct=hL(set(seq));v=len(distinct)
 width_v=max(1,nX(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if iJ:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lw(seq,i,window,max_len,overlap,kY)
  iv=ell<min_match
  if lazy and not iv and i+1<n:
   qQ,_dn=lw(seq,i+1,window,max_len,overlap,kY)
   if qQ>=ell+1:
    iv=True
  if iv:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 oh=[];ty=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   ty.append((start,arg))
  else:
   if ty:
    oh.append((ty[0][0],list(ty),0,0));ty=[]
   oh.append((start,[],ell,arg))
 if ty:
  oh.append((ty[0][0],list(ty),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in oh for _p,sym in lits)
 if iI=="huffman":
  lit_lengths=cB(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def pB(ll):
  if se=="extended":
   return 2
  if ll<=18:
   return 1
  return 1+(ll-18+254)//255
 def jZ(ell,d):
  if n4=="medium":
   return 24,"medium_copy"
  if n4=="long":
   extra=(max(0,ell-33)+254)//255
   return 24+8*extra,"long_copy"
  if ell<=8 and d<=16384:
   return 16,"short_copy"
  if ell<=33 and d<=49151:
   return 24,"medium_copy"
  extra=(max(0,ell-33)+254)//255
  return 24+8*extra,"long_copy"
 mv=0
 if header_mode!="excluded":
  mv=48
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 lY=0
 split={"header":mv//2,"literal_tag":0,"literal_payload":0,
  "short_copy":0,"medium_copy":0,"long_copy":0,"eos":mv//2}
 for idx,(start,lits,ell,d)in enumerate(oh,1):
  if lits:
   ll=len(lits);tag=8*pB(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;lY+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    lY))
   io=[sym for _p,sym in lits]
  else:
   charge,label=jZ(ell,d);lY+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,lY))
   io=seq[start-1:start-1+ell]
  for x in set(io):
   covering_counts[x]+=1
 payload=lY;decoded=[]
 oM=[sym for _s,lits,_e,_d in oh for _p,sym in lits];ok=True
 for _start,lits,ell,d in oh:
  ll=len(lits)
  if ll>len(oM):
   ok=False
   break
  decoded.extend(oM[:ll]);oM=oM[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=mv+payload;ok=bool(ok and decoded==seq and not oM)
 return{"total":total,"header":mv,"preamble":mv,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def oT(seq,window=4096,max_len=273,min_match=2,overlap=True,lazy=
 False,kY=False,rT=4,iI="fixed",header_mode=
 "primary",iJ=False):
 seq=list(seq);n=len(seq);distinct=hL(set(seq));v=len(distinct)
 width_v=max(1,nX(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if iJ:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lw(seq,i,window,max_len,overlap,kY)
  iv=ell<min_match
  if lazy and not iv and i+1<n:
   qQ,_dn=lw(seq,i+1,window,max_len,overlap,kY)
   if qQ>=ell+1:
    iv=True
  if iv:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 lit_freq=Counter(arg for _s,kind,arg,_e in raw if kind=="literal")
 if iI=="huffman":
  lit_lengths=cB(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 104
 end_marker=0 if header_mode=="excluded"else 32;mt=header+end_marker
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 lY=0
 split={"header":header,"literal":0,"rep_match":0,"explicit_match":0,
  "end_marker":end_marker}
 ring=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   charge=2+lit_lengths[arg];pn= -1;d=0;split["literal"]+=charge
   allocated[start-1]+=charge;io=[arg]
  else:
   d=arg;ra=nX(ell)
   if rT>0 and d in ring:
    pn=ring.index(d);charge=4+ra;split["rep_match"]+=charge
   else:
    pn= -1;charge=20+ra;split["explicit_match"]+=charge
   if rT>0:
    if d in ring:
     ring.remove(d)
    ring.insert(0,d);del ring[rT:]
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   io=seq[start-1:start-1+ell]
  lY+=charge
  elements.append((idx,kind,start,ell,d,pn,charge,lY))
  for x in set(io):
   covering_counts[x]+=1
 payload=lY;decoded=[];ok=True
 for _s,kind,arg,ell in raw:
  if kind=="literal":
   decoded.append(arg)
  else:
   if not arg or arg>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-arg])
 total=mt+payload;ok=bool(ok and decoded==seq)
 return{"total":total,"header":mt,"preamble":mt,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "ring":list(ring),"covered_counts":covered_counts,"covering_counts":
  covering_counts,"distinct":distinct,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0}
def rn(seq,window=8192,max_len=262,min_match=3,overlap=True,lazy=
 False,kY=False,tM=32,iI="fixed",header_mode=
 "primary",pE=8,iJ=False):
 seq=list(seq);n=len(seq);distinct=hL(set(seq));v=len(distinct)
 width_v=max(1,nX(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if iJ:
   raw.append(("literal",i));i+=1
   continue
  ell,d=lw(seq,i,window,max_len,overlap,kY)
  iv=ell<min_match
  if lazy and not iv and i+1<n:
   qQ,_dn=lw(seq,i+1,window,max_len,overlap,kY)
   if qQ>=ell+1:
    iv=True
  if iv:
   raw.append(("literal",i));i+=1
  else:
   raw.append(("match",i,d,ell));i+=ell
 grouped=[];j=0
 while j<len(raw):
  if raw[j][0]=="match":
   grouped.append(raw[j]);j+=1
   continue
  start=raw[j][1];run=0
  while(j<len(raw)and raw[j][0]=="literal"and run<tM):
   run+=1;j+=1
  grouped.append(("literal",start,run))
 lit_freq=Counter()
 for item in grouped:
  if item[0]=="literal":
   for x in seq[item[1]:item[1]+item[2]]:
    lit_freq[x]+=1
 if iI=="huffman":
  lit_lengths=cB(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;elements=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();lY=0
 split={"control":0,"literal_payload":0,"short_match":0,"long_match":0}
 for idx,item in enumerate(grouped,1):
  if item[0]=="literal":
   _k,start,ll=item;iX=sum(lit_lengths[x]for x in seq[start:start+ll])
   charge=8+iX;split["control"]+=8;split["literal_payload"]+=iX
   per=charge/ll
   for t in range(ll):
    allocated[start+t]+=per
   io=seq[start:start+ll]
   elements.append((idx,"literal",start+1,ll,0,charge,lY+charge))
  else:
   _k,start,d,ell=item
   if ell<=pE:
    charge=16;split["short_match"]+=charge
   else:
    charge=24;split["long_match"]+=charge
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   io=seq[start:start+ell]
   elements.append((idx,"match",start+1,ell,d,charge,lY+charge))
  lY+=charge
  for x in set(io):
   covering_counts[x]+=1
 payload=lY;decoded=[];ok=True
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
def oS(seq,window=1024,max_len=10,min_match=3,overlap=True,lazy=
 False,kY=False,block=8,iI="fixed",header_mode=
 "primary",match_charge=16,iJ=False):
 seq=list(seq);n=len(seq);distinct=hL(set(seq));v=len(distinct)
 width_v=max(1,nX(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if iJ:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=lw(seq,i,window,max_len,overlap,kY)
  iv=ell<min_match
  if lazy and not iv and i+1<n:
   qQ,_dn=lw(seq,i+1,window,max_len,overlap,kY)
   if qQ>=ell+1:
    iv=True
  if iv:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if iI=="huffman":
  lit_lengths=cB(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;ta=len(raw)
 blocks=(ta+block-1)//block if ta else 0;full_blocks=ta//block
 partial_items=ta%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();lY=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  jS=block if idx<=full_blocks*block else partial_items
  mY=8.0/jS if jS else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+mY
   allocated[start]+=charge;io=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+mY;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   io=seq[start:start+ell]
  lY+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),lY if lY!=int(lY)else int(
   lY)))
  for x in set(io):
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
def oV(seq,window=4096,max_len=18,min_match=3,overlap=True,lazy=
 False,kY=False,block=8,iI="fixed",header_mode=
 "primary",match_charge=16,iJ=False):
 seq=list(seq);n=len(seq);distinct=hL(set(seq));v=len(distinct)
 width_v=max(1,nX(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if iJ:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=lw(seq,i,window,max_len,overlap,kY)
  iv=ell<min_match
  if lazy and not iv and i+1<n:
   qQ,_dn=lw(seq,i+1,window,max_len,overlap,kY)
   if qQ>=ell+1:
    iv=True
  if iv:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if iI=="huffman":
  lit_lengths=cB(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;ta=len(raw)
 blocks=(ta+block-1)//block if ta else 0;full_blocks=ta//block
 partial_items=ta%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();lY=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  jS=block if idx<=full_blocks*block else partial_items
  mY=8.0/jS if jS else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+mY
   allocated[start]+=charge;io=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+mY;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   io=seq[start:start+ell]
  lY+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),lY if lY!=int(lY)else int(
   lY)))
  for x in set(io):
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
def hE(pos):
 for limit,bits in((16,12),(32,11),(64,10),(128,9),(256,8),(512,7),(1024,
  6),(2048,5)):
  if pos<limit:
   return bits
 return 4
def mP(seq,window=4096,chunk_size=4096,min_match=3,overlap=True,
 lazy=False,kY=False,block=8,iI="fixed",header_mode=
 "primary",match_charge=16,iJ=False,dz=None):
 seq=list(seq);n=len(seq);distinct=hL(set(seq));v=len(distinct)
 width_v=max(1,nX(v))if v>1 else 1
 chunks=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[];raw=[]
 for ci,chunk in enumerate(chunks):
  base=ci*chunk_size;i=0
  while i<len(chunk):
   if iJ:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
    continue
   lb=dz if dz else hE(i);cap=(1<<lb)+2
   eff_w=min(window,i,1<<(16-lb))
   ell,d=lw(chunk,i,eff_w,cap,overlap,kY);iv=ell<min_match
   if lazy and not iv and i+1<len(chunk):
    lb2=dz if dz else hE(i+1)
    qQ,_dn=lw(chunk,i+1,min(window,i+1,1<<(16-lb2)),(1<<lb2
     )+2,overlap,kY)
    if qQ>=ell+1:
     iv=True
   if iv:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
   else:
    raw.append((ci,"match",base+i,i,ell,d,lb));i+=ell
 lit_freq=Counter()
 for _ci,kind,start,_pos,_ell,_d,_lb in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if iI=="huffman":
  lit_lengths=cB(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 16*len(chunks)
 fc=[0]*len(chunks)
 for item in raw:
  fc[item[0]]+=1
 blocks=sum((c+block-1)//block for c in fc)
 full_blocks=sum(c//block for c in fc)
 partial_blocks=sum(1 for c in fc if c%block)
 partial_items=fc[-1]%block if fc else 0;qD=Counter()
 jT=[];mE=[]
 for item in raw:
  ci=item[0];iY=qD[ci];qD[ci]+=1;bi=iY//block
  mE.append((ci,bi))
 jR=Counter(mE);block_starts=[];kN=set()
 for item,key in zip(raw,mE):
  if key not in kN:
   kN.add(key);block_starts.append(item[2]+1)
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 lY=0.0
 split={"chunk_header":header,"flag_mask":8*blocks,"literal":0,"match":0}
 f7=[0]*len(chunks)
 for idx,(ci,kind,start,pos,ell,d,lb)in enumerate(raw,1):
  mY=8.0/jR[mE[idx-1]]
  iC=(16.0/fc[ci]if header else 0.0)
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base
   charge=base+mY+iC;allocated[start]+=charge
   io=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+mY+iC
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   io=seq[start:start+ell]
  f7[ci]+=base;lY+=charge
  elements.append((idx,ci,kind,start+1,pos,ell,d,lb,charge if charge!=int
   (charge)else int(charge),lY if lY!=int(lY)else
   int(lY)))
  for x in set(io):
   covering_counts[x]+=1
 for ci in range(len(chunks)):
  sE=(fc[ci]+block-1)//block
  f7[ci]+=8*sE+(16 if header else 0)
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
 per_chunk=tuple((ci,min(chunk_size,n-ci*chunk_size),fc[ci],
  sum(1 for r in raw if r[0]==ci and r[1]=="literal"),sum(1 for r in raw
  if r[0]==ci and r[1]=="match"),f7[ci])for ci in range(len(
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
def nK(of,ring,kJ):
 if kJ and of in ring:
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
 if kJ:
  ring[:]=[of,ring[0],ring[1]]
 return slot,extra,value
def rr(seq,window=32768,block_size=32768,min_match=2,max_len=257,
 overlap=True,lazy=False,kY=False,kJ=True,iI=
 "huffman",header_mode="primary",md=0,iJ=False):
 seq=list(seq);n=len(seq);distinct=hL(set(seq));v=len(distinct)
 q4={x:i for i,x in enumerate(distinct)}
 width_v=max(1,nX(v))if v>1 else 1
 lJ=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 raw=[]
 for bi,block in enumerate(lJ):
  base=bi*block_size;ring=[1,1,1];i=0
  while i<len(block):
   if iJ:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,q4[block[i]],None
     ))
    i+=1
    continue
   ell,d=lw(block,i,window,max_len,overlap,kY)
   iv=ell<min_match
   if lazy and not iv and i+1<len(block):
    qQ,_dn=lw(block,i+1,window,max_len,overlap,kY)
    if qQ>=ell+1:
     iv=True
   if iv:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,q4[block[i]],None
     ))
    i+=1
   else:
    slot,extra,value=nK(d,ring,kJ);lh=min(ell-2,7)
    ls=ell-10 if ell>=10 else None
    raw.append((bi,"match",base+i,ell,d,slot,lh,extra,value,v+slot*8+lh,
     ls))
    i+=ell
 lit_freq=Counter()
 for item in raw:
  if item[1]=="literal":
   lit_freq[seq[item[2]]]+=1
 fb=[0]*len(lJ)
 for item in raw:
  fb[item[0]]+=1
 iN=[];f3=[];block_headers=[]
 for bi in range(len(lJ)):
  items=[r for r in raw if r[0]==bi];oZ=Counter(r[9]for r in items)
  rb=Counter(r[10]for r in items if r[10]is not None)
  ml,_,_=iD(oZ);ll,_,_=iD(rb)
  iN.append(ml);f3.append(ll)
  block_headers.append(0 if header_mode=="excluded"else 24+4*len(
   oZ)+4*len(rb))
 header=sum(block_headers);elements=[];element_bases=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();lY=0.0
 split={"block_header":header,"main_tree":0,"length_tree":0,
  "extra_offset":0}
 f6=list(block_headers)
 for idx,(bi,kind,start,ell,d,slot,lh,extra,_value,sym,ls)in enumerate(
  raw,1):
  if kind=="literal"and iI=="fixed":
   oY=width_v
  else:
   oY=iN[bi][sym]
  kr=f3[bi][ls]if ls is not None else 0
  mc=extra+(md if kind=="match"and slot>=3 else 0)
  split["main_tree"]+=oY;split["length_tree"]+=kr
  split["extra_offset"]+=mc;jN=oY+kr+mc
  element_bases.append(jN)
  iC=(block_headers[bi]/fb[bi]if fb[
   bi]else 0.0)
  charge=jN+iC
  if kind=="literal":
   allocated[start]+=charge;io=seq[start:start+1]
  else:
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   io=seq[start:start+ell]
  f6[bi]+=jN;lY+=charge
  elements.append((idx,bi,kind,start+1,ell,d,slot,lh,extra,charge if
   charge!=int(charge)else int(charge),lY if lY!=int(
   lY)else int(lY)))
  for x in set(io):
   covering_counts[x]+=1
 payload=split["main_tree"]+split["length_tree"]+split["extra_offset"];decoded=[]
 ok=True
 for bi,block in enumerate(lJ):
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
     if kJ:
      ring[:]=[of,ring[0],ring[1]]
    else:
     e=slot-3;of=(1<<e)+value
     if kJ:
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
 per_block=tuple((bi,min(block_size,n-bi*block_size),fb[bi],
  sum(1 for r in raw if r[0]==bi and r[1]=="literal"),sum(1 for r in raw
  if r[0]==bi and r[1]=="match"),f6[bi])for bi in range(len(
  lJ)))
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"raw":raw,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"width_v":width_v,"split":
  split,"blocks":len(lJ),"block_size":block_size,"window":window,
  "min_match":min_match,"max_len":max_len,"block_headers":block_headers,
  "main_distinct":sum(len(x)for x in iN),"length_distinct":sum(
  len(x)for x in f3),"covered_counts":covered_counts,
  "covering_counts":covering_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "per_block":per_block}
def cS(tN):
 bits=bin(tN+1)[3:]
 return[int(ch)for ch in reversed(bits)]
def lK(seq,block_size=4096,t0=True,t1=True,t2=True
 ,f9=False,group_size=50,header_mode="primary",kd=
 False):
 seq=list(seq);n=len(seq);distinct=hL(set(seq))
 lJ=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 elements=[];element_bases=[];element_ends=[];allocated=[0.0]*n
 covering_counts=Counter();covered_counts=Counter()
 split={"block_header":0,"selector":0,"table_header":0,"coded":0};block_headers=[]
 block_overheads=[];per_block=[];tp=[];zero_runs=[];huff_lengths=[]
 counts=Counter();a_sizes=[];iB=0;lY=0.0;decoded=[];ok=True
 for bi,block in enumerate(lJ):
  base=bi*block_size;fU=hL(set(block));sent=kQ(block)
  if f9:
   alphabet=[sent]+fU
  else:
   alphabet=fU+[sent]
  a_size=len(alphabet);a_sizes.append(a_size)
  rank={x:i for i,x in enumerate(alphabet)}
  if t0:
   ext=block+[sent];order=c5([rank[x]for x in ext])
   last=[ext[i-1]for i in order];primary_index=order.index(0)
   j0=[base+i-1 if i else None for i in order]
  else:
   ext=list(block);last=list(block);primary_index=0
   j0=[base+j for j in range(len(block))]
  if t1:
   mtf=m4(last,alphabet)
  else:
   mtf=[]
  tp.extend(mtf)
  eW=([ln for val,ln in tO(mtf)if val==0]if t1
   else[])
  zero_runs.extend(eW);coded=[]
  if t1:
   j=0
   while j<len(mtf):
    if mtf[j]==0 and t2:
     tN=1
     while j+tN<len(mtf)and mtf[j+tN]==0:
      tN+=1
     cover=tuple(range(j,j+tN))
     for sym in cS(tN):
      coded.append((sym,"runa"if sym==0 else"runb",cover))
     j+=tN
    elif mtf[j]==0:
     coded.append((0,"zero",(j,)));j+=1
    else:
     coded.append((mtf[j]+1,"nonzero",(j,)));j+=1
   eob=a_size+1;jX=a_size+2
  else:
   for j,x in enumerate(last):
    coded.append((rank[x],"bwt",(j,)))
   eob=a_size;jX=a_size+1
  coded.append((eob,"eob",()));freq=Counter(sym for sym,_k,_c in coded)
  if kd:
   width=max(1,nX(jX))if jX>1 else 1
   lengths={sym:(width if freq.get(sym)else 0)for sym in range(
    jX)}
   no=0
  else:
   lengths=cB(freq,list(range(jX)),20);no=5
   rO=lengths[0]
   for sym in range(jX):
    no+=1+2*abs(lengths[sym]-rO);rO=lengths[sym]
  huff_lengths.extend(lengths[sym]for sym in range(jX))
  groups= -(-len(coded)//group_size);iB+=groups;hc=3+15+groups
  km=0 if header_mode=="excluded"else 48+16+16*(-(-a_size//16))
  lU=sum(lengths[sym]for sym,_k,_c in coded)
  rH=(km+hc+no);block_headers.append(km)
  block_overheads.append(rH);split["block_header"]+=km
  split["selector"]+=hc;split["table_header"]+=no
  split["coded"]+=lU
  per_block.append((bi,len(block),a_size,primary_index,len(
   eW),len(coded),groups,rH+lU))
  spread=(rH+lengths[eob])/len(block)
  for t in range(len(block)):
   allocated[base+t]+=spread
  for sym,kind,cover in coded:
   counts[kind]+=1;element_bases.append(lengths[sym])
   if kind=="eob":
    element_ends.append(len(block))
   else:
    element_ends.append(max(cover)+1)
   charge=lengths[sym]+rH/len(coded);lY+=charge
   elements.append((len(elements)+1,bi,sym,kind,charge if charge!=int(
    charge)else int(charge),lY if lY!=int(lY)else
    int(lY)))
   if kind=="eob":
    continue
   share=lengths[sym]/len(cover);pq=set()
   for j in cover:
    pos=j0[j]
    if pos is None:
     for t in range(len(block)):
      allocated[base+t]+=share/len(block)
    else:
     allocated[pos]+=share;pq.add(seq[pos])
   for x in pq:
    covering_counts[x]+=1
  if t1:
   for j,v in enumerate(mtf):
    if v==0 and j0[j]is not None:
     covered_counts[seq[j0[j]]]+=1
  tW=[sym for sym,_k,_c in coded]
  if kd:
   bitstr="".join(format(sym,"b").zfill(width)for sym in tW)
   got=[int(bitstr[i:i+width],2)for i in range(0,len(bitstr),width)]
   consumed=len(bitstr)
  else:
   codes=li(lengths,list(range(jX)))
   bitstr="".join(codes[sym]for sym in tW)
   rev={c:sym for sym,c in codes.items()};got=[];cur=""
   for ch in bitstr:
    cur+=ch
    if cur in rev:
     got.append(rev[cur]);cur=""
   consumed=len(bitstr)-len(cur)
   if cur:
    ok=False
  if got!=tW or consumed!=lU:
   ok=False
  if t1:
   tq=[];ty=[]
   for sym in got:
    if sym==eob:
     break
    if t2 and sym in(0,1):
     ty.append(sym)
     continue
    if ty:
     tN=sum((d+1)*(1<<k)for k,d in enumerate(ty))
     tq.extend([0]*tN);ty=[]
    tq.append(0 if sym==0 else sym-1)
   if ty:
    tN=sum((d+1)*(1<<k)for k,d in enumerate(ty))
    tq.extend([0]*tN)
   lst=list(alphabet);q8=[]
   for idx in tq:
    x=lst[idx];q8.append(x)
    if idx:
     lst.pop(idx);lst.insert(0,x)
  else:
   q8=[alphabet[sym]for sym in got if sym!=eob]
  if t0:
   starts={}
   for pos,x in enumerate(sorted(q8,key=lambda y:rank[y])):
    starts.setdefault(x,pos)
   seen=Counter();lf=[]
   for x in q8:
    lf.append(starts[x]+seen[x]);seen[x]+=1
   n3=[];idx=primary_index
   for _ in range(len(q8)):
    n3.append(q8[idx]);idx=lf[idx]
   tH=n3[::-1];nU=tH[:-1]
   if tH!=ext:
    ok=False
  else:
   nU=q8
  if nU!=block:
   ok=False
  decoded.extend(nU)
 header=split["block_header"];total=sum(split.values());payload=total-header
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"element_ends":
  element_ends,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"blocks":len(lJ),"block_size":block_size,"group_size":
  group_size,"block_headers":block_headers,"block_overheads":
  block_overheads,"per_block":tuple(per_block),"mtf":tp,"zero_runs":
  zero_runs,"huff_lengths":huff_lengths,"counts":counts,"a_sizes":a_sizes
  ,"groups":iB,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def eU(value):
 return 8*(-(-max(1,value.bit_length())//7))
def ua(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,kY=False,rT=4,ec=
 False,dN=True,lP="choice",container_mode=
 "primary",g1=2):
 seq=list(seq);n=len(seq);distinct=hL(set(seq));v=len(distinct)
 wlit=max(1,nX(v))if v else 0
 lR=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[
  ]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;chunk_payloads=0;lY=0;decoded=[]
 ok=True
 for ci,chunk in enumerate(lR):
  base=ci*chunk_size;m=len(chunk);raw=[];i=0
  while i<m:
   ell,d=lw(chunk,i,window,max_len,overlap,kY)
   iv=ell<min_match
   if lazy and not iv and i+1<m:
    qQ,_dn=lw(chunk,i+1,window,max_len,overlap,kY)
    if qQ>=ell+1:
     iv=True
   if iv:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[];tokens=[];nq=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=g1+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    ra=nX(ell)
    if rT>0 and arg in ring:
     slot=ring.index(arg);charge=4+ra;tkind="rep_match"
    else:
     slot= -1;charge=20+ra;tkind="explicit_match"
    if rT>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[rT:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   nq+=charge
  props=8 if(dN or ci==0)else 0;ky=40+props
  iM=nq+32;hl=24;gg=m*wlit
  if lP=="uncompressed":
   choice="uncompressed"
  elif lP=="lzma":
   choice="lzma"
  else:
   choice=("lzma"if ky+iM<=hl+
    gg else"uncompressed")
  if ec or ci==0:
   reset="dict+state+props"
  elif dN:
   reset="state+props"
  else:
   reset="none"
  if choice=="lzma":
   km=ky;iX=iM
  else:
   km=hl;iX=gg;reset="uncompressed"
  chunk_headers+=km;chunk_payloads+=iX
  tQ=(hl+gg-km-iX)
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   km,iX,tQ))
  counts[choice+"_chunk"]+=1;spread=km/m
  for t in range(m):
   allocated[base+t]+=spread
  if choice=="lzma":
   l5=32/m
   for t in range(m):
    allocated[base+t]+=l5
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1;lY+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,lY))
    element_bases.append(charge);io=chunk[start:start+ell];per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    for x in set(io):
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
   lY+=iX
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,
    iX,lY))
   element_bases.append(iX)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   out=list(chunk)
  if out!=chunk:
   ok=False
  decoded.extend(out)
 end_control=8;block_padding=(-(64+chunk_headers+chunk_payloads+end_control))%32
 lN=64
 unpadded= -(-(64+chunk_headers+chunk_payloads+end_control+lN)//8
  )
 varints=(eU(1),eU(unpadded),eU(n)
  )
 oE=8+sum(varints);mC=oE+(-oE)%32+32
 split={"stream_header":96,"block_header":64,"chunk_headers":
  chunk_headers,"chunk_payloads":chunk_payloads,"end_control":end_control
  ,"block_padding":block_padding,"check":lN,"index":mC,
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
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(lR),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"unpadded":unpadded,"varints":varints,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
fn=(3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,
 83,99,115,131,163,195,227,258)
ew=(0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,
 0)
ev=(1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,
 769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577)
dQ=(0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11
 ,12,12,13,13)
def dX(ml):
 if ml<=3:
  return 257,3,0
 if ml>=258:
  return 285,258,0
 for idx in range(len(fn)-1):
  if fn[idx]<=ml<fn[idx+1]:
   return(257+idx,fn[idx],ew[idx])
 return 285,258,0
def df(of):
 of=min(max(of,1),32768)
 for idx in range(len(ev)-1):
  if ev[idx]<=of<ev[idx+1]:
   return(idx,ev[idx],dQ[idx])
 return(29,ev[29],dQ[29])
def nI(lengths):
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
def ox(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,kY=False,lI="dynamic",container_mode="primary",
 kA=None,dA=0):
 seq=list(seq);n=len(seq);distinct=hL(set(seq));v=len(distinct)
 wlit=max(1,nX(v))if v else 0
 if kA:
  chunks=[seq[i:i+kA]for i in range(0,n,kA)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"gzip_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 lY=0;decoded=[];ok=True;qV=tuple(0 for _ in range(286))
 mj=tuple(0 for _ in range(30));qU=tuple(0 for _ in range(19))
 os=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*kA if kA else 0);m=len(chunk)
  fW=hL(set(chunk))
  sym_of={x:i for i,x in enumerate(fW)};raw=[]
  if lI=="stored":
   raw=[]
  elif lI=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=lw(chunk,i,window,max_len,overlap,kY);emit=ell<min_match
    if lazy and not emit and i+1<m:
     qQ,_dn=lw(chunk,i+1,window,max_len,overlap,kY
      )
     if qQ>=ell+1:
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
    ll_freq[dX(ell)[0]]+=1;dist_freq[df(arg)[0]]+=1
  if lI!="stored":
   ll_freq[256]+=1
  if lI in("dynamic","static"):
   iK=cB(ll_freq,list(range(286)),15)
   fY=cB(dist_freq,list(range(30)),15)
  elif lI=="fixed":
   iK={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   fY={x:5 for x in range(30)}
  else:
   iK={x:0 for x in range(286)};fY={x:0 for x in range(30)}
  tf=[iK[x]for x in range(286)]
  oa=[fY[x]for x in range(30)]
  if lI in("dynamic","static"):
   rle=nI(tf+oa);sI=Counter(sym for sym,_t,_e in rle)
   ih=cB(sI,list(range(19)),7)
   table=sum(ih[sym]+extra for sym,_t,extra in rle);block_header=74
  elif lI=="fixed":
   rle=[];ih={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];ih={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   qV=tuple(tf);mj=tuple(oa)
   qU=tuple(ih[x]for x in range(19));os=list(rle)
  nq=0;m3=0;iO=0
  if lI=="stored":
   nq=m*wlit;lY+=nq
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,nq,
    lY))
   element_bases.append(nq)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=iK[sym_of[arg]];m3+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=dX(ell);dsym,_db,dextra=df(arg)
     charge=(iK[lsym]+lextra+fY[dsym]+dextra);iO+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     io=chunk[start:start+ell]
     for x in set(io):
      covering_counts[x]+=1
     for x in io:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    nq+=charge;lY+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     lY))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  qS=(0 if lI=="stored"else iK[256])
  if lI!="stored":
   lY+=qS
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,qS,
    lY))
   element_bases.append(qS);counts["eob"]+=1
  if lI=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+nq+qS))%8
  gzip_header=80+dA;trailer=64;hg=table
  if container_mode=="no_container":
   gzip_header=0;trailer=0
  elif container_mode=="no_header":
   gzip_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   hg=0
  iP=(gzip_header+block_header+hg+nq+
   qS+padding+trailer)
  split["gzip_header"]+=gzip_header;split["block_header"]+=block_header
  split["table"]+=hg;split["tokens"]+=nq;split["eob"]+=qS
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,m3+iO,m3,iO
   ,gzip_header,block_header,hg,nq,qS,padding,
   trailer,iP))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":qV
  ,"dist_lengths":mj,"cl_lengths":qU,"rle":os,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def pT(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,kY=False,lI="dynamic",container_mode="primary",
 kA=None,dA=0,cinfo=7,flevel=2,fdict=False):
 seq=list(seq);n=len(seq);distinct=hL(set(seq));v=len(distinct)
 wlit=max(1,nX(v))if v else 0
 if kA:
  chunks=[seq[i:i+kA]for i in range(0,n,kA)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"zlib_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 lY=0;decoded=[];ok=True;qV=tuple(0 for _ in range(286))
 mj=tuple(0 for _ in range(30));qU=tuple(0 for _ in range(19))
 os=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*kA if kA else 0);m=len(chunk)
  fW=hL(set(chunk))
  sym_of={x:i for i,x in enumerate(fW)};raw=[]
  if lI=="stored":
   raw=[]
  elif lI=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=lw(chunk,i,window,max_len,overlap,kY);emit=ell<min_match
    if lazy and not emit and i+1<m:
     qQ,_dn=lw(chunk,i+1,window,max_len,overlap,kY
      )
     if qQ>=ell+1:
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
    ll_freq[dX(ell)[0]]+=1;dist_freq[df(arg)[0]]+=1
  if lI!="stored":
   ll_freq[256]+=1
  if lI in("dynamic","static"):
   iK=cB(ll_freq,list(range(286)),15)
   fY=cB(dist_freq,list(range(30)),15)
  elif lI=="fixed":
   iK={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   fY={x:5 for x in range(30)}
  else:
   iK={x:0 for x in range(286)};fY={x:0 for x in range(30)}
  tf=[iK[x]for x in range(286)]
  oa=[fY[x]for x in range(30)]
  if lI in("dynamic","static"):
   rle=nI(tf+oa);sI=Counter(sym for sym,_t,_e in rle)
   ih=cB(sI,list(range(19)),7)
   table=sum(ih[sym]+extra for sym,_t,extra in rle);block_header=74
  elif lI=="fixed":
   rle=[];ih={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];ih={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   qV=tuple(tf);mj=tuple(oa)
   qU=tuple(ih[x]for x in range(19));os=list(rle)
  nq=0;m3=0;iO=0
  if lI=="stored":
   nq=m*wlit;lY+=nq
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,nq,
    lY))
   element_bases.append(nq)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=iK[sym_of[arg]];m3+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=dX(ell);dsym,_db,dextra=df(arg)
     charge=(iK[lsym]+lextra+fY[dsym]+dextra);iO+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     io=chunk[start:start+ell]
     for x in set(io):
      covering_counts[x]+=1
     for x in io:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    nq+=charge;lY+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     lY))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  qS=(0 if lI=="stored"else iK[256])
  if lI!="stored":
   lY+=qS
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,qS,
    lY))
   element_bases.append(qS);counts["eob"]+=1
  if lI=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+nq+qS))%8
  zlib_header=16+dA;trailer=32;hg=table
  if container_mode=="no_container":
   zlib_header=0;trailer=0
  elif container_mode=="no_header":
   zlib_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   hg=0
  iP=(zlib_header+block_header+hg+nq+
   qS+padding+trailer)
  split["zlib_header"]+=zlib_header;split["block_header"]+=block_header
  split["table"]+=hg;split["tokens"]+=nq;split["eob"]+=qS
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,m3+iO,m3,iO
   ,zlib_header,block_header,hg,nq,qS,padding,
   trailer,iP))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":qV
  ,"dist_lengths":mj,"cl_lengths":qU,"rle":os,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,"cmf"
  :(cinfo<<4)|8,"flg":((flevel<<6)|(32 if fdict else 0)|((-(((cinfo<<4)|8
  )*256+(flevel<<6)+(32 if fdict else 0)))%31))}
def sr(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,kY=False,lI="dynamic",container_mode="primary",
 kA=None,dA=0):
 seq=list(seq);n=len(seq);distinct=hL(set(seq));v=len(distinct)
 wlit=max(1,nX(v))if v else 0
 if kA:
  chunks=[seq[i:i+kA]for i in range(0,n,kA)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"local_header":0,"central_directory":0,"eocd":0,"extra":0,
  "block_header":0,"table":0,"tokens":0,"eob":0,"padding":0}
 lY=0;decoded=[];ok=True;qV=tuple(0 for _ in range(286))
 mj=tuple(0 for _ in range(30));qU=tuple(0 for _ in range(19))
 os=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*kA if kA else 0);m=len(chunk)
  fW=hL(set(chunk))
  sym_of={x:i for i,x in enumerate(fW)};raw=[]
  if lI=="stored":
   raw=[]
  elif lI=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=lw(chunk,i,window,max_len,overlap,kY);emit=ell<min_match
    if lazy and not emit and i+1<m:
     qQ,_dn=lw(chunk,i+1,window,max_len,overlap,kY
      )
     if qQ>=ell+1:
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
    ll_freq[dX(ell)[0]]+=1;dist_freq[df(arg)[0]]+=1
  if lI!="stored":
   ll_freq[256]+=1
  if lI in("dynamic","static"):
   iK=cB(ll_freq,list(range(286)),15)
   fY=cB(dist_freq,list(range(30)),15)
  elif lI=="fixed":
   iK={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   fY={x:5 for x in range(30)}
  else:
   iK={x:0 for x in range(286)};fY={x:0 for x in range(30)}
  tf=[iK[x]for x in range(286)]
  oa=[fY[x]for x in range(30)]
  if lI in("dynamic","static"):
   rle=nI(tf+oa);sI=Counter(sym for sym,_t,_e in rle)
   ih=cB(sI,list(range(19)),7)
   table=sum(ih[sym]+extra for sym,_t,extra in rle);block_header=74
  elif lI=="fixed":
   rle=[];ih={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];ih={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   qV=tuple(tf);mj=tuple(oa)
   qU=tuple(ih[x]for x in range(19));os=list(rle)
  nq=0;m3=0;iO=0
  if lI=="stored":
   nq=m*wlit;lY+=nq
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,nq,
    lY))
   element_bases.append(nq)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=iK[sym_of[arg]];m3+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=dX(ell);dsym,_db,dextra=df(arg)
     charge=(iK[lsym]+lextra+fY[dsym]+dextra);iO+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     io=chunk[start:start+ell]
     for x in set(io):
      covering_counts[x]+=1
     for x in io:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    nq+=charge;lY+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     lY))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  qS=(0 if lI=="stored"else iK[256])
  if lI!="stored":
   lY+=qS
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,qS,
    lY))
   element_bases.append(qS);counts["eob"]+=1
  if lI=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+nq+qS))%8
  local_header=328;central_directory=456;eocd=176 if mi==0 else 0
  extra=dA if mi==0 else 0;hg=table
  if container_mode=="no_container":
   local_header=0;central_directory=0;eocd=0;extra=0
  elif container_mode=="no_local":
   local_header=0
  elif container_mode=="no_cd":
   central_directory=0
  elif container_mode=="no_eocd":
   eocd=0
  elif container_mode=="no_table":
   hg=0
  iP=(local_header+central_directory+eocd+extra+block_header+
   hg+nq+qS+padding)
  split["local_header"]+=local_header;split["central_directory"]+=central_directory
  split["eocd"]+=eocd;split["extra"]+=extra;split["block_header"]+=block_header
  split["table"]+=hg;split["tokens"]+=nq;split["eob"]+=qS
  split["padding"]+=padding;counts["member"]+=1;counts["rle"]+=len(rle)
  per_member.append((mi,m,m3+iO,m3,iO
   ,local_header,block_header,hg,nq,qS,padding,
   central_directory,eocd,extra,iP))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":qV
  ,"dist_lengths":mj,"cl_lengths":qU,"rle":os,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "container":(split["local_header"]+split["central_directory"]+split[
  "eocd"]+split["extra"]),"filename_len":11,"entries":len(chunks),
  "method":(0 if lI=="stored"else 8)}
jl=(("name",100),("mode",8),("uid",8),("gid",8),("size",12),(
 "mtime",12),("chksum",8),("typeflag",1),("linkname",100),("magic",6),(
 "version",2),("uname",32),("gname",32),("devmajor",8),("devminor",8),(
 "prefix",155),("padding",12))
def jy(name,size,fmt="ustar",typeflag=b"0",prefix=b""):
 magic=b"ustar "if fmt=="gnu"else b"ustar\x00"
 version=b" \x00"if fmt=="gnu"else b"00"
 parts=[name,b"0000644\x00",b"0000000\x00",b"0000000\x00",("%011o\x00"%
  size).encode(),b"00000000000\x00",b"        ",typeflag,b"",magic,
  version,b"",b"",b"0000000\x00",b"0000000\x00",prefix,b""]
 out=b""
 for(_label,width),val in zip(jl,parts):
  out+=val[:width].ljust(width,b"\x00")
 assert len(out)==512
 return out
def gC(header):
 return sum(header)
def sf(seq,blocking=20,end_blocks=2,record_padding=True,fmt="ustar"
 ,container_mode="primary",data_mode="wlit",l9=None):
 seq=list(seq);n=len(seq);distinct=hL(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nX(v))if v else 0
 if l9:
  chunks=[seq[i:i+l9]for i in range(0,n,l9)]or[[]]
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
 gO=0;j7=0
 if fmt in("pax","longname"):
  gO=1;j7=1024
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pb=[]
 eZ=0;gH=0;fV=0;km=0;e0=0
 lY=0;decoded=[];ok=True;iy=None;mk=0;rM=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m
  elif data_mode=="utf8":
   data_bytes=sum(len(str(x).encode())+1 for x in chunk);data_bits=8*data_bytes
  elif data_mode=="dictionary":
   sc=m*wlit;data_bytes=dict_bytes+(sc+7)//8;data_bits=sc
  else:
   data_bits=m*wlit;data_bytes=(data_bits+7)//8
  byte_pad=data_bytes*8-data_bits if data_mode in("wlit","dictionary")else 0
  if data_mode=="dictionary":
   byte_pad=(data_bytes-dict_bytes)*8-data_bits
  ic=((data_bytes+511)//512)*512 if data_bytes else 0
  nV=ic-data_bytes
  hdr=jy(name if fmt!="longname"else b"identifiers",data_bytes,
   fmt="gnu"if fmt=="gnu"else"ustar",prefix=prefix)
  if ei==0:
   iy=hdr;mk=data_bytes
  km+=4096;e0+=8*ic;eZ+=data_bits
  gH+=byte_pad;fV+=nV;counts["entry"]+=1
  counts["literal"]+=m;counts["data_block"]+=ic//512
  pb.append((ei,m,fmt,data_mode,m,4096,8*ic,8*nV+
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   lY+=wlit if data_mode in("wlit","dictionary")else 8
   charge=wlit if data_mode in("wlit","dictionary")else 8
   elements.append((len(elements)+1,ei,"literal",rM+t+1,1,(x,index[
    x]),charge,lY))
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
  rM+=m
 qR=8*512*end_blocks
 subtotal_bytes=512*gO+(512 if gO else 0)+sum(512+(
  (r[8]+511)//512)*512 if r[8]else 512 for r in pb)+512*end_blocks
 if record_padding and blocking:
  record_bytes=(-subtotal_bytes)%(512*blocking)
 else:
  record_bytes=0
 kG=8*record_bytes;mc=8*j7;on=len(chunks)
 split={"header_name":800*on,"header_rest":3296*on,
  "extra_entry":mc,"data_bits":eZ,"dictionary":8*
  dict_bytes*on if data_mode=="dictionary"else 0,"byte_padding":
  gH,"block_padding":8*(sum((((r[8]+511)//512)*512-r[8])if r[8
  ]else 0 for r in pb)),"end_blocks":qR,"record_padding":
  kG}
 if data_mode in("byte8","utf8"):
  pass
 total=sum(split.values());payload=eZ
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
 checksum=gC(iy)if iy else 0;total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":on,
  "chunk_size":l9 or 0,"window":blocking,"per_chunk":tuple(
  pb),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":e0,"packed_bytes":
  e0//8,"metadata":{"bytes":total_bytes,"pack":on,
  "unpack":end_blocks,"files":on+gO,"name_bytes":len(
  name)},"lit_bits":eZ,"rep_bits":gH,"exp_bits":
  split["block_padding"],"uncomp_bits":kG,"files":on+
  gO,"fixed":fixed,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"checksum":checksum
  ,"checksum_octal":"%06o"%checksum,"data_bytes":mk,
  "data_blocks_bytes":((mk+511)//512)*512 if mk else 0,
  "total_bytes":total_bytes,"blocking":blocking,"end_blocks":end_blocks,
  "record_bytes":record_bytes,"subtotal_bytes":subtotal_bytes,
  "dict_bytes":dict_bytes,"decode_ok":ok,"covered":len(decoded),
  "consumed":total if ok else 0,"trailing":0}
ht=(("magic",6),("ino",8),("mode",8),("uid",8),("gid",8),(
 "nlink",8),("mtime",8),("filesize",8),("devMajor",8),("devMinor",8),(
 "rdevMajor",8),("rdevMinor",8),("namesize",8),("check",8))
def hx(name,size,fmt="newc",ino=1,mode=0o100644,nlink=1,check=0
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
def nG(fmt,mw,ry):
 total=mw+ry+1
 if fmt in("newc","newc_crc"):
  return(-total)%4
 if fmt=="binary":
  return total%2
 return 0
def fG(fmt,data_bytes):
 if fmt in("newc","newc_crc"):
  return(-data_bytes)%4
 if fmt=="binary":
  return data_bytes%2
 return 0
def n6(seq,fmt="newc",trailer=True,archive_block=512,o4=
 "primary",extra_entry=None,container_mode="primary",data_mode="wlit",
 l9=None):
 seq=list(seq);n=len(seq);distinct=hL(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nX(v))if v else 0
 if l9:
  chunks=[seq[i:i+l9]for i in range(0,n,l9)]or[[]]
 else:
  chunks=[seq]
 if o4=="short":
  name=b"x"
 elif o4=="long":
  name=b"a"*101
 else:
  name=b"identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pb=[]
 eZ=0;gH=0;lY=0;decoded=[];ok=True;rM=0
 split={"header_magic":0,"header_fields":0,"name":0,"name_padding":0,
  "extra_entry":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0,"trailer_header":0,"trailer_name":0,"trailer_padding":
  0,"archive_padding":0}
 mm=();mk=0;kb=0;f0=0;subtotal_bytes=0
 def j7(kind):
  if kind=="directory":
   return(b"d",0o040755,b"",2)
  if kind=="symlink":
   return(b"link",0o120777,b"identifiers",2)
  return(name,0o100644,b"",1)
 def nN(kind):
  nonlocal subtotal_bytes;ename,emode,edata,eino=j7(kind)
  hdr,_vals=hx(ename,len(edata),fmt=fmt,ino=eino,mode=emode)
  npad=nG(fmt,len(hdr),len(ename));dpad=fG(fmt,len(edata))
  tY=len(hdr)+len(ename)+1+npad+len(edata)+dpad;split["extra_entry"]+=8*tY
  subtotal_bytes+=tY;counts["extra_entry"]+=1
 if extra_entry in("directory","symlink"):
  nN(extra_entry)
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pA=(data_bits+7)//8;data_bytes=dict_bytes+pA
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
  hdr,vals=hx(name,data_bytes,fmt=fmt,check=check)
  npad=nG(fmt,len(hdr),len(name));dpad=fG(fmt,data_bytes)
  if ei==0:
   mm=vals;mk=data_bytes;kb=check;f0=dpad
  tj=6 if fmt!="binary"else 2;split["header_magic"]+=8*tj
  split["header_fields"]+=8*(len(hdr)-tj);split["name"]+=8*(len(name)+1)
  split["name_padding"]+=8*npad;split["data_bits"]+=data_bits
  split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
  split["byte_padding"]+=byte_pad;split["data_padding"]+=8*dpad
  j3=len(hdr)+len(name)+1+npad+data_bytes+dpad;subtotal_bytes+=j3
  eZ+=data_bits;gH+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  pb.append((ei,m,fmt,data_mode,m,8*(len(hdr)+len(name)+1+npad),8*
   (data_bytes+dpad),byte_pad+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lY+=charge
   elements.append((len(elements)+1,ei,"literal",rM+t+1,1,(x,index[
    x]),charge,lY))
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
  rM+=m
 if extra_entry=="hardlink":
  nN("hardlink")
 trailer_vals=()
 if trailer:
  thdr,trailer_vals=hx(b"TRAILER!!!",0,fmt=fmt,ino=0,mode=0)
  tpad=nG(fmt,len(thdr),10);split["trailer_header"]=8*len(thdr)
  split["trailer_name"]=8*11;split["trailer_padding"]=8*tpad
  subtotal_bytes+=len(thdr)+11+tpad
 if archive_block:
  jB=(-subtotal_bytes)%archive_block
 else:
  jB=0
 split["archive_padding"]=8*jB;total=sum(split.values())
 iX=eZ
 if container_mode=="data_only":
  total=iX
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
 header=total-iX
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);on=len(chunks)
 extra_n=counts.get("extra_entry",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  iX,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  on,"chunk_size":l9 or 0,"window":archive_block,
  "per_chunk":tuple(pb),"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*(mk+f0),
  "packed_bytes":mk+f0,"metadata":{"bytes":
  total_bytes,"pack":on,"unpack":1 if trailer else 0,"files":
  on+extra_n+(1 if trailer else 0),"name_bytes":len(name)},
  "lit_bits":eZ,"rep_bits":gH,"exp_bits":split[
  "data_padding"],"uncomp_bits":split["archive_padding"],"files":
  on+extra_n,"extra_n":extra_n,"archive_blocks":total_bytes//512
  if archive_block==512 else(total_bytes+511)//512,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":kb,"check_hex":"%08x"%kb,
  "data_bytes":mk,"data_padded_bytes":mk+f0,
  "total_bytes":total_bytes,"archive_block":archive_block,"trailer":1 if
  trailer else 0,"archive_pad_bytes":jB,"subtotal_bytes":
  subtotal_bytes,"dict_bytes":dict_bytes,"header_vals":mm,
  "header_hex":tuple("%08x"%x for x in mm),"trailer_vals":
  trailer_vals,"trailer_hex":tuple("%08x"%x for x in trailer_vals),
  "magic":"070702"if fmt=="newc_crc"else"070707"if fmt in("odc","binary")
  else"070701","namesize":len(name)+1,"mode":0o100644,
  "header_name_padded":pb[0][5]//8 if pb else 0,
  "trailer_padded":(split["trailer_header"]+split["trailer_name"]+split[
  "trailer_padding"])//8,"decode_ok":ok,"covered":len(decoded),"consumed"
  :total if ok else 0,"trailing":0}
k3=(("name",16),("mtime",12),("uid",6),("gid",6),("mode",8),(
 "size",10),("end_magic",2))
nE=b"!<arch>\n"
fi=b"!<thin>\n"
def le(name_field,size,mtime=0,uid=0,gid=0,mode="100644"):
 vals=(name_field,mtime,uid,gid,mode,size,"`\n")
 renders=(name_field.ljust(16),str(mtime).ljust(12),str(uid).ljust(6),str
  (gid).ljust(6),mode.ljust(8),str(size).ljust(10),"`\n")
 hdr="".join(renders).encode();assert len(hdr)==60,renders
 return hdr,vals,renders
def hv(data_bytes):
 return data_bytes%2
def sC(seq,fmt="primary",o4="primary",extra_member=None,
 container_mode="primary",data_mode="wlit",l9=None,nonzero=False):
 seq=list(seq);n=len(seq);distinct=hL(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nX(v))if v else 0
 if l9:
  chunks=[seq[i:i+l9]for i in range(0,n,l9)]or[[]]
 else:
  chunks=[seq]
 if o4=="short":
  member_name="x/"
 elif o4=="no_slash":
  member_name="identifiers"
 elif o4=="long":
  member_name="a"*101
 else:
  member_name="identifiers/"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pb=[]
 eZ=0;gH=0;lY=0;decoded=[];ok=True;rM=0
 split={"global_magic":64,"header_name":0,"header_mtime":0,"header_uid":0
  ,"header_gid":0,"header_mode":0,"header_size":0,"header_end_magic":0,
  "extra_member":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0}
 mm=();gS=();mk=0;f0=0;me=()
 gP=();mtime,uid,gid=(1,1000,1000)if nonzero else(0,0,0)
 def nO(kX):
  nonlocal me,gP
  hdr,vals,renders=le("//",len(kX),mtime=mtime,uid=uid,
   gid=gid)
  dpad=hv(len(kX));tY=60+len(kX)+dpad
  split["extra_member"]+=8*tY;counts["extra_member"]+=1;me=vals
  gP=renders
 if fmt=="gnu"or o4=="long":
  nO((member_name+"\n").encode())
 if extra_member=="symbol_table":
  hdr,vals,renders=le("/",4,mtime=mtime,uid=uid,gid=gid)
  split["extra_member"]+=8*(60+4);counts["extra_member"]+=1;me=vals
  gP=renders
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pA=(data_bits+7)//8;data_bytes=dict_bytes+pA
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
   name_field="#1/11";nl=data_bytes+11;split["extra_member"]+=88
   dpad=hv(nl)
  elif fmt=="gnu"or o4=="long":
   name_field="/0";nl=data_bytes;dpad=hv(data_bytes)
  else:
   name_field=member_name;nl=data_bytes;dpad=hv(data_bytes)
  if fmt=="thin":
   dpad=0
  hdr,vals,renders=le(name_field,nl,mtime=mtime,uid=uid,
   gid=gid)
  if ei==0:
   mm=vals;gS=renders;mk=data_bytes;f0=dpad
  split["header_name"]+=128;split["header_mtime"]+=96;split["header_uid"]+=48
  split["header_gid"]+=48;split["header_mode"]+=64;split["header_size"]+=80
  split["header_end_magic"]+=16
  if fmt=="thin":
   split["data_bits"]+=0;split["byte_padding"]+=0
  else:
   split["data_bits"]+=data_bits
   split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
   split["byte_padding"]+=byte_pad
  split["data_padding"]+=8*dpad;eZ+=data_bits
  gH+=byte_pad if fmt!="thin"else 0;counts["entry"]+=1
  counts["literal"]+=m;stored=0 if fmt=="thin"else data_bytes
  pb.append((ei,m,fmt,data_mode,m,480,8*(stored+dpad),(byte_pad if
   fmt!="thin"else 0)+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lY+=charge
   elements.append((len(elements)+1,ei,"literal",rM+t+1,1,(x,index[
    x]),charge,lY))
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
  rM+=m
 total=sum(split.values());iX=0 if fmt=="thin"else eZ
 if container_mode=="data_only":
  total=iX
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
 header=total-iX
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);on=len(chunks)
 extra_n=counts.get("extra_member",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  iX,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  on,"chunk_size":l9 or 0,"window":68,"per_chunk":tuple(
  pb),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*((0 if fmt=="thin"else mk)+
  f0),"packed_bytes":(0 if fmt=="thin"else mk)+
  f0,"metadata":{"bytes":total_bytes,"pack":on,
  "unpack":extra_n,"files":on+extra_n,"name_bytes":len(member_name
  )},"lit_bits":eZ,"rep_bits":gH,"exp_bits":split
  ["data_padding"],"uncomp_bits":split["extra_member"],"files":on+
  extra_n,"extra_n":extra_n,"archive_blocks":on+extra_n,"fixed":
  header,"covering_counts":covering_counts,"covered_counts":
  covered_counts,"distinct":distinct,"check":mk,"check_hex":str(
  mk).ljust(10),"data_bytes":mk,"data_padded_bytes":
  mk+f0,"total_bytes":total_bytes,"archive_block":2,
  "trailer":0,"archive_pad_bytes":f0,"subtotal_bytes":
  total_bytes,"dict_bytes":dict_bytes,"header_vals":mm,
  "header_hex":gS,"trailer_vals":me,"trailer_hex":
  gP,"magic":"!<thin>"if fmt=="thin"else"!<arch>","namesize":
  len(member_name),"mode":"100644","header_name_padded":60,
  "trailer_padded":8,"member_name":member_name,"end_magic":(0x60,0x0A),
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
fr=(0x52,0x61,0x72,0x21,0x1A,0x07,0x01,0x00)
ex=(0x52,0x61,0x72,0x21,0x1A,0x07,0x00)
def nM(value):
 out=[];value=int(value)
 while True:
  byte=value&0x7F;value>>=7
  if value:
   out.append(byte|0x80)
  else:
   out.append(byte)
   return bytes(out)
def hK(value):
 return len(nM(value))
def lA(data):
 crc=0xFFFFFFFF
 for byte in data:
  crc^=byte
  for _ in range(8):
   crc=(crc>>1)^(0xEDB88320 if crc&1 else 0)
 return crc^0xFFFFFFFF
def lz(fields):
 size=len(fields);body=nM(size)+fields;crc=lA(body)
 return crc.to_bytes(4,"little")+body,crc,size
def eO(solid=False):
 fields=(nM(1)+nM(0)+nM(1 if solid else 0))
 return lz(fields)
def fM():
 fields=(nM(5)+nM(0)+nM(0))
 return lz(fields)
def eN(name,data_bytes,sk=None):
 if sk is None:
  sk=data_bytes
 name_b=name.encode();vals=(2,2,data_bytes,0,sk,32,0,2,len(name_b))
 fields=b"".join(nM(x)for x in vals)+name_b;block,crc,size=lz(fields)
 renders=tuple(tuple(nM(x))for x in vals)+(tuple(name_b),)
 widths=(("crc32",4),("header_size",hK(size)),("type",1),(
  "header_flags",1),("data_size",hK(data_bytes)),("file_flags",
  1),("unpacked_size",hK(sk)),("attributes",1),(
  "compression_info",1),("host_os",1),("name_length",hK(len(
  name_b))),("name",len(name_b)))
 return block,crc,size,vals,renders,widths
def rQ(seq,rar4=False,solid=False,extra_block=None,o4=
 "primary",container_mode="primary",data_mode="wlit",l9=None,
 hf=False):
 seq=list(seq);n=len(seq);distinct=hL(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nX(v))if v else 0
 if l9 or hf:
  size=l9 or 4096;chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if o4=="short":
  member_name="x"
 elif o4=="long":
  member_name="a"*101
 elif o4=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pb=[]
 eZ=0;gH=0;lY=0;decoded=[];ok=True;rM=0
 split={"signature":0,"main_header":0,"file_crc":0,"file_header_size":0,
  "file_type":0,"file_header_flags":0,"file_data_size":0,"file_flags":0,
  "file_unpacked":0,"file_attributes":0,"file_compression":0,"file_host":
  0,"file_name_length":0,"file_name":0,"extra_block":0,"data_bits":0,
  "dictionary":0,"byte_padding":0,"end_header":0}
 j9={"recovery":24,"encryption":32,"comment":16}
 extra_n=1 if extra_block else 0
 if extra_block:
  split["extra_block"]+=8*j9[extra_block];counts["extra_member"]+=1
 first={};t7=len(chunks)if hf else 1;pv=7 if rar4 else 8
 mV=13 if rar4 else 8;split["signature"]+=8*pv*t7
 split["main_header"]+=8*mV*t7;split["end_header"]+=64*t7
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pA=(data_bits+7)//8;data_bytes=dict_bytes+pA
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
  directory=o4=="directory";stored=0 if directory else data_bytes
  sk=0 if directory else data_bytes
  block,crc,hsize,vals,renders,widths=eN(member_name,stored,
   sk)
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
  eZ+=data_bits;gH+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  pb.append((ei,m,"rar4"if rar4 else"rar5",data_mode,m,8*len(block
   ),8*stored,byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lY+=charge
   elements.append((len(elements)+1,ei,"literal",rM+t+1,1,(x,index[
    x]),charge,lY))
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
  rM+=m
 total=sum(split.values())
 iX=0 if o4=="directory"else eZ
 if container_mode=="data_only":
  total=iX
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_signature":
  total-=split["signature"];split["signature"]=0
 elif container_mode=="no_headers":
  od=("main_header","file_crc","file_header_size","file_type",
   "file_header_flags","file_data_size","file_flags","file_unpacked",
   "file_attributes","file_compression","file_host","file_name_length",
   "file_name","extra_block","end_header")
  total-=sum(split[k]for k in od)
  for k in od:
   split[k]=0
 elif container_mode=="no_end":
  total-=split["end_header"];split["end_header"]=0
 header=total-iX
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);on=len(chunks);total_bytes=total//8
 main_block,main_crc,mX=eO(solid)
 ol,sX,om=fM()
 return{"total":total,"header":header,"preamble":header,"payload":
  iX,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  on,"chunk_size":(l9 or 4096)if(l9 or
  hf)else 0,"window":51,"per_chunk":tuple(pb),"counts":
  counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*first["stored"],"packed_bytes":first["stored"],
  "metadata":{"bytes":total_bytes,"pack":on,"unpack":extra_n,
  "files":on+extra_n,"name_bytes":len(member_name)},"lit_bits":
  eZ,"rep_bits":gH,"exp_bits":split["extra_block"
  ],"uncomp_bits":split["dictionary"],"files":on+extra_n,"extra_n"
  :extra_n,"archive_blocks":on+extra_n,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":first["data_bytes"],"check_hex":tuple(
  nM(first["data_bytes"])),"data_bytes":first["data_bytes"],
  "data_padded_bytes":first["stored"],"total_bytes":total_bytes,
  "archive_block":2+on+extra_n+(2*(t7-1)if hf else
  0),"trailer":8,"archive_pad_bytes":0,"subtotal_bytes":total_bytes,
  "dict_bytes":dict_bytes,"header_vals":first["vals"]+(first["hsize"],
  first["crc"],1 if solid else 0,main_crc,mX,sX,om),
  "header_hex":first["renders"],"trailer_vals":(5,0,0,om,sX),
  "trailer_hex":tuple(tuple(nM(x))for x in(5,0,0)),"magic":
  ex if rar4 else fr,"namesize":len(member_name)
  ,"mode":32,"header_name_padded":first["block_bytes"],"trailer_padded":8
  ,"member_name":member_name,"end_magic":(5,0,0),"fields":first["widths"]
  ,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
fj=tuple(b"MSCF")
def qd(value):
 return int(value).to_bytes(2,"little")
def qe(value):
 return int(value).to_bytes(4,"little")
def qy(seq,hk=0,reserved_area=False,pe=False,
 set_id=0,oD=0,o4="primary",container_mode="primary",
 data_mode="wlit",l9=None,ke=None,block_size=32768):
 seq=list(seq);n=len(seq);distinct=hL(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nX(v))if v else 0
 size=l9 or ke
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if o4=="short":
  member_name="x"
 elif o4=="long":
  member_name="a"*101
 elif o4=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 directory=o4=="directory";files=len(chunks)
 folders=files if ke else 1
 j7=12 if reserved_area else 24 if pe else 0
 extra_n=1 if reserved_area else 2 if pe else 0
 flags=0x0004 if reserved_area else 0x0003 if pe else 0
 coff_files=36+j7+8*folders;ig=16+len(member_name)+1
 data_start=coff_files+ig*files;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();pb=[];lQ=[];eZ=0
 gH=0;lY=0;decoded=[];ok=True;rM=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pA=(data_bits+7)//8;data_bytes=dict_bytes+pA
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
  lQ.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"blocks":blocks,"byte_pad":byte_pad,"payload":payload}
   )
  eZ+=data_bits;gH+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  pb.append((ei,m,"cab",data_mode,m,8*ig,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lY+=charge
   elements.append((len(elements)+1,ei,"literal",rM+t+1,1,(x,index[
    x]),charge,lY))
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
  rM+=m
 total_blocks=sum(r["blocks"]for r in lQ)
 i8=sum(r["stored"]for r in lQ)
 total_bytes=data_start+i8+8*total_blocks;folder_starts=[]
 cursor=data_start
 if ke:
  for row in lQ:
   folder_starts.append(cursor);cursor+=8*row["blocks"]+row["stored"]
 else:
  folder_starts=[data_start]
 cL=[r["blocks"]for r in lQ]if ke else[
  total_blocks]
 split={"cfheader_signature":32,"cfheader_reserved1":32,
  "cfheader_cb_cabinet":32,"cfheader_reserved2":32,"cfheader_coff_files":
  32,"cfheader_reserved3":32,"cfheader_version_minor":8,
  "cfheader_version_major":8,"cfheader_c_folders":16,"cfheader_c_files":
  16,"cfheader_flags":16,"cfheader_set_id":16,"cfheader_i_cabinet":16,
  "reserved_area":8*12 if reserved_area else 0,"prev_next_strings":8*24
  if pe else 0,"cffolder_coff_cab_start":32*folders,
  "cffolder_c_cf_data":16*folders,"cffolder_type_compress":16*folders,
  "cffile_cb_file":32*files,"cffile_uoff_folder_start":32*files,
  "cffile_i_folder":16*files,"cffile_date":16*files,"cffile_time":16*
  files,"cffile_attribs":16*files,"cffile_name":8*len(member_name)*files,
  "cffile_nul":8*files,"extra_entry":0,"cfdata_headers":64*total_blocks,
  "data_bits":0 if directory else eZ,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":gH}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());iX=0 if directory else eZ
 if container_mode=="data_only":
  total=iX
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
 header=total-iX
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lQ[0]
 kc=min(block_size,first["stored"])
 archive_blocks=1+folders+files+total_blocks
 header_vals=(0,total_bytes,0,coff_files,0,3,1,folders,files,flags,set_id
  ,oD,folder_starts[0],total_blocks,hk,first["stored"],
  0,0,0x0021,0,0x20)
 header_hex=(tuple(b"MSCF"),tuple(qe(total_bytes)),tuple(qe(
  coff_files)),tuple(qe(folder_starts[0])),tuple(qd(
  total_blocks)),tuple(qd(hk)),tuple(qe(first[
  "stored"])),tuple(member_name.encode()),(0,))
 fields=(("cfheader",36),("cffolder",8),("cffile_fixed",16),("name",len(
  member_name)),("nul",1),("cfdata_header",8))
 return{"total":total,"header":header,"preamble":header,"payload":
  iX,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":block_size,"per_chunk":tuple(pb)
  ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*i8,"packed_bytes":i8,"metadata":{
  "bytes":total_bytes,"pack":folders,"unpack":total_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":eZ,"rep_bits":
  gH,"exp_bits":split["reserved_area"]+split[
  "prev_next_strings"],"uncomp_bits":split["dictionary"],"files":files,
  "extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(qe(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  i8,"total_bytes":total//8,"trailer":8,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0,kc,kc,first["blocks"]),
  "trailer_hex":(tuple(qe(0)),tuple(qd(kc)),tuple(
  qd(kc))),"magic":fj,"namesize":len(
  member_name),"mode":0x20,"header_name_padded":ig,
  "trailer_padded":8,"member_name":member_name,"end_magic":(hk
  ,flags,coff_files),"fields":fields,"decode_ok":ok,"covered":len(decoded
  ),"consumed":total if ok else 0,"trailing":0,"folders":folders,
  "folder_starts":tuple(folder_starts),"folder_blocks":tuple(
  cL),"data_start":data_start,"coff_files":coff_files,
  "total_blocks":total_blocks}
sv=(0x60,0xEA)
def qb(value):
 return int(value).to_bytes(2,"little")
def qc(value):
 return int(value).to_bytes(4,"little")
def qa(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def qr(seq,method=0,ot=None,extended=False,eV=0
 ,file_comment=0,o4="primary",container_mode="primary",data_mode=
 "wlit",l9=None):
 seq=list(seq);n=len(seq);distinct=hL(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nX(v))if v else 0
 size=l9
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if o4=="short":
  member_name="x"
 elif o4=="long":
  member_name="a"*101
 elif o4=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 hX="identifiers.arj";directory=o4=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);mW={"volume":0x04,"chapter":0x08}.get(ot,0)
 file_flags=0x01 if ot=="garble"else 0
 extra_n=((1 if extended else 0)+(1 if eV else 0)+(1 if
  file_comment else 0))
 main_block=(34+len(hX)+1+eV+1+4+2+(16 if extended
  else 0))
 file_block=(34+len(member_name)+1+file_comment+1+4+2);elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();pb=[];lQ=[];eZ=0
 gH=0;lY=0;decoded=[];ok=True;rM=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pA=(data_bits+7)//8;data_bytes=dict_bytes+pA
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
  lQ.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  eZ+=data_bits;gH+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  pb.append((ei,m,"arj",data_mode,m,8*file_block,8*stored,byte_pad
   if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lY+=charge
   elements.append((len(elements)+1,ei,"literal",rM+t+1,1,(x,index[
    x]),charge,lY))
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
  rM+=m
 i8=sum(r["stored"]for r in lQ)
 total_bytes=main_block+files*file_block+i8+4
 split={"main_header_id":16,"main_basic_size":16,"main_first_size":8,
  "main_archiver_version":8,"main_min_version":8,"main_host_os":8,
  "main_arj_flags":8,"main_security_version":8,"main_file_type":8,
  "main_reserved":8,"main_time_created":32,"main_time_modified":32,
  "main_archive_size":32,"main_security_offset":32,"main_filespec_pos":16
  ,"main_security_length":16,"main_encryption_version":8,
  "main_last_chapter":8,"main_name":8*len(hX),"main_name_nul":8
  ,"main_comment":8*eV,"main_comment_nul":8,"main_crc":32,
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
  directory else eZ,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":gH,
  "end_marker_id":16,"end_marker_size":16}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());iX=0 if directory else eZ
 if container_mode=="data_only":
  total=iX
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
 header=total-iX
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lQ[0];archive_blocks=files+2
 mU=(qb(0xEA60)+qb(30)+bytes([30,11,1,2,mW,0,
  2,0])+qc(0)+qc(0)+qc(total_bytes)+qc(0)+
  qb(0)+qb(0)+bytes([0,0]))
 assert len(mU)==34
 main_crc=qa(mU+hX.encode()+b"\x00"+b"c"*
  eV+b"\x00")
 mg=(qb(0xEA60)+qb(30)+bytes([30,11,1,2,file_flags,
  method,1 if directory else 0,0])+qc(0)+qc(first["stored"])+
  qc(first["stored"])+qc(qa(first["payload"]))+qb
  (0)+qb(0x20)+qb(0))
 assert len(mg)==34
 file_crc=qa(mg+member_name.encode()+b"\x00"+b"c"*
  file_comment+b"\x00")
 header_vals=(0xEA60,30,30,11,1,2,mW,0,2,0,0,0,total_bytes,0,0,0,
  0,0,main_crc,16 if extended else 0,0xEA60,30,30,11,1,2,file_flags,
  method,1 if directory else 0,0,0,first["stored"],first["stored"],
  qa(first["payload"]),0,0x20,0,file_crc,0)
 header_hex=(tuple(mU),tuple(hX.encode()),(0,),tuple(
  qc(main_crc)),tuple(mg),tuple(member_name.encode()),(0,),
  tuple(qc(file_crc)),tuple(qb(0xEA60)+qb(0)))
 fields=(("main_header",main_block),("file_header",file_block),(
  "end_marker",4))
 return{"total":total,"header":header,"preamble":header,"payload":
  iX,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":114,"per_chunk":tuple(pb),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*i8,"packed_bytes":i8,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":eZ,"rep_bits":
  gH,"exp_bits":split["main_comment"]+split["file_comment"]+
  split["main_extended_data"],"uncomp_bits":split["dictionary"],"files":
  files,"extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(qc(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  i8,"total_bytes":total//8,"trailer":4,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0xEA60,0,method,mW,file_flags),"trailer_hex":(
  tuple(qb(0xEA60)),tuple(qb(0)),tuple(qc(main_crc))),
  "magic":sv,"namesize":len(member_name),"mode":0x20,
  "header_name_padded":file_block,"trailer_padded":4,"member_name":
  member_name,"end_magic":(method,mW,file_flags),"fields":fields,
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0,"main_block":main_block,"file_block":file_block,"main_crc"
  :main_crc,"file_crc":file_crc}
jk="-lh0-"
def qi(value):
 return int(value).to_bytes(2,"little")
def qj(value):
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
def gu(mode):
 if mode=="extended16":
  return bytes(16)
 if mode=="directory":
  return b"\x02identifiers/\x00"
 if mode=="comment16":
  return b"\x3f"+b"c"*16+b"\x00"
 return b""
def rc(seq,method="-lh0-",level=1,gN=None,o4=
 "primary",container_mode="primary",data_mode="wlit",l9=None):
 seq=list(seq);n=len(seq);distinct=hL(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nX(v))if v else 0
 size=l9
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if o4=="short":
  member_name="x"
 elif o4=="long":
  member_name="a"*101
 elif o4=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 directory=o4=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extended_data=gu(gN)
 extra_n=1 if gN else 0
 if level==0:
  header_block=22+len(member_name)
 elif level==2:
  header_block=28+len(member_name)
 else:
  header_block=27+len(member_name)
 header_block+=len(extended_data)
 dC=(20+len(member_name)if level==0 else 25+len(
  member_name))
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pb=[]
 lQ=[];eZ=0;gH=0;lY=0;decoded=[];ok=True
 rM=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pA=(data_bits+7)//8;data_bytes=dict_bytes+pA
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
  lQ.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  eZ+=data_bits;gH+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  pb.append((ei,m,"lha",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lY+=charge
   elements.append((len(elements)+1,ei,"literal",rM+t+1,1,(x,index[
    x]),charge,lY))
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
  rM+=m
 i8=sum(r["stored"]for r in lQ)
 total_bytes=files*header_block+i8+1;s6=0 if level==0 else 1
 split={"header_size":(16 if level==2 else 8)*files,"header_checksum":8*
  files,"method_id":40*files,"compressed_size":32*files,"original_size":
  32*files,"timestamp":32*files,"file_attribute":8*files,"level":8*files,
  "filename_length":8*files,"filename":8*len(member_name)*files,"crc16":
  16*s6*files,"os_id":8*s6*files,"extended_size":16*s6*
  files,"extended_data":8*len(extended_data)*files,"extra_entry":0,
  "data_bits":0 if directory else eZ,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":gH,"end_marker":8}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());iX=0 if directory else eZ
 if container_mode=="data_only":
  total=iX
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
 header=total-iX
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lQ[0];archive_blocks=files+1
 crc16=lv(first["payload"])
 body=(method.encode()+qj(first["stored"])+qj(first["stored"]
  )+qj(0)+bytes([0x20,level,len(member_name)])+member_name.encode()
  )
 if level:
  body+=(qi(crc16)+b"U"+qi(len(extended_data)))
 assert len(body)==dC;checksum=sum(body)%256
 nl=(qi(dC)if level==2 else bytes([
  dC]))
 header_bytes=(nl+bytes([checksum])+body+extended_data)
 assert len(header_bytes)==header_block
 header_vals=(dC,checksum,method,first["stored"],first[
  "stored"],0,0x20,level,len(member_name),crc16 if level else 0,0x55 if
  level else 0,len(extended_data)if level else 0,total_bytes,files,
  header_block,1)
 header_hex=(tuple(nl),(checksum,),tuple(method.encode()),tuple(
  qj(first["stored"])),tuple(member_name.encode()),tuple(qi(
  crc16)),(0x55,)if level else(),tuple(qi(len(extended_data))),(0,)
  )
 fields=(("header",header_block),("end_marker",1))
 return{"total":total,"header":header,"preamble":header,"payload":
  iX,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":39,"per_chunk":tuple(pb),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*i8,"packed_bytes":i8,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":eZ,"rep_bits":
  gH,"exp_bits":split["extended_data"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(method.encode()),"data_bytes":first["data_bytes"],
  "data_padded_bytes":i8,"total_bytes":total//8,"trailer":1,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,level,len(
  extended_data),files),"trailer_hex":((0,),tuple(method.encode()),tuple(
  qi(crc16))),"magic":tuple(method.encode()),"namesize":len(
  member_name),"mode":0x20,"header_name_padded":header_block,
  "trailer_padded":1,"member_name":member_name,"end_magic":(method,level,
  len(extended_data)),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "header_checksum":checksum,"crc16":crc16,"header_bytes":header_bytes}
jg=2
jf=0x1A
def p8(value):
 return int(value).to_bytes(2,"little")
def p9(value):
 return int(value).to_bytes(4,"little")
def lg(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def qp(seq,method=2,o4="primary",container_mode="primary",
 data_mode="wlit",l9=None):
 seq=list(seq);n=len(seq);distinct=hL(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nX(v))if v else 0
 size=l9
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if o4=="short":
  member_name="x"
 elif o4=="long13":
  member_name="a"*13
 elif o4=="truncated":
  member_name=("a"*101)[:13]
 elif o4=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 mf=member_name[:13];tu=13-len(mf)
 directory=o4=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=29;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();pb=[];lQ=[];eZ=0
 gH=0;lY=0;decoded=[];ok=True;rM=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pA=(data_bits+7)//8;data_bytes=dict_bytes+pA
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
  lQ.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  eZ+=data_bits;gH+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  pb.append((ei,m,"arc",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lY+=charge
   elements.append((len(elements)+1,ei,"literal",rM+t+1,1,(x,index[
    x]),charge,lY))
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
  rM+=m
 i8=sum(r["stored"]for r in lQ)
 total_bytes=files*header_block+i8+2
 split={"marker":8*files,"method":8*files,"filename":8*len(mf)*
  files,"nul_padding":8*tu*files,"compressed_size":32*files,
  "dos_date":16*files,"dos_time":16*files,"crc16":16*files,
  "original_size":32*files,"extra_entry":0,"data_bits":0 if directory
  else eZ,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":gH,
  "end_marker":16}
 total=sum(split.values());iX=0 if directory else eZ
 if container_mode=="data_only":
  total=iX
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
 header=total-iX
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lQ[0];archive_blocks=files+1
 crc16=lg(first["payload"]);field=mf.encode()+bytes(tu)
 assert len(field)==13
 header_bytes=(bytes([0x1A,method])+field+p9(first["stored"])+
  p8(0x0021)+p8(0)+p8(crc16)+p9(first["stored"]))
 assert len(header_bytes)==header_block;checksum=crc16
 header_vals=(0x1A,method,mf,first["stored"],0x0021,0,crc16,first
  ["stored"],total_bytes,files,header_block,2,len(mf),tu,13,
  method)
 header_hex=((0x1A,),(method,),tuple(field),tuple(p9(first["stored"
  ])),tuple(p8(0x0021)),tuple(p8(crc16)),tuple(p9(first
  ["stored"])),(0x1A,0),(13,))
 fields=(("header",header_block),("end_marker",2))
 return{"total":total,"header":header,"preamble":header,"payload":
  iX,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":31,"per_chunk":tuple(pb),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*i8,"packed_bytes":i8,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":eZ,"rep_bits":
  gH,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":i8,"total_bytes":total//8,"trailer":2,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0x1A,0,method,tu,files),
  "trailer_hex":((0x1A,0),tuple(field),tuple(p8(crc16))),"magic":(
  0x1A,method),"namesize":len(mf),"mode":method,
  "header_name_padded":header_block,"trailer_padded":2,"member_name":
  member_name,"end_magic":(method,len(mf),tu),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc16":
  crc16,"header_bytes":header_bytes}
jm=0
p5=0xFDC4A7DC
def qm(value):
 return int(value).to_bytes(2,"little")
def qn(value):
 return int(value).to_bytes(4,"little")
def lD(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def lE(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def ss(seq,method=0,o4="primary",container_mode="primary",
 data_mode="wlit",l9=None,eV=0,gL=0,
 t6=0,deleted=0):
 seq=list(seq);n=len(seq);distinct=hL(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nX(v))if v else 0
 size=l9
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if o4=="short":
  member_name="x"
 elif o4=="long13":
  member_name="a"*13
 elif o4=="truncated":
  member_name=("a"*101)[:13]
 else:
  member_name="identifiers"
 mf=member_name[:13];tu=13-len(mf);directory=False;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks)
 extra_n=((1 if eV else 0)+(1 if gL else 0)+(1 if
  t6 else 0))
 header_block=56;archive_block_bytes=34;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();pb=[];lQ=[];eZ=0
 gH=0;lY=0;decoded=[];ok=True;rM=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pA=(data_bits+7)//8;data_bytes=dict_bytes+pA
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
  lQ.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  eZ+=data_bits;gH+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  pb.append((ei,m,"zoo",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lY+=charge
   elements.append((len(elements)+1,ei,"literal",rM+t+1,1,(x,index[
    x]),charge,lY))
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
  rM+=m
 i8=sum(r["stored"]for r in lQ)
 j7=eV+files*(gL+t6)
 total_bytes=archive_block_bytes+eV+files*header_block+j7\
  -eV+i8
 split={"archive_tag":32,"first_offset":32,"zero":32,"major_version":8,
  "minor_version":8,"archive_comment_offset":32,"archive_comment_length":
  16,"reserved":96,"archive_padding":16,"entry_tag":32*files,
  "next_offset":32*files,"entry_offset":32*files,"dos_date":16*files,
  "dos_time":16*files,"crc16":16*files,"original_size":32*files,
  "compressed_size":32*files,"entry_major":8*files,"entry_minor":8*files,
  "deleted":8*files,"structure":8*files,"entry_comment_offset":32*files,
  "entry_comment_length":16*files,"filename":8*len(mf)*files,
  "nul_padding":8*tu*files,"variable_dir_length":8*files,"timezone":
  8*files,"crc32":32*files,"entry_padding":8*files,"extra_entry":8*
  j7,"data_bits":0 if directory else eZ,
  "dictionary":8*dict_bytes if data_mode=="dictionary"and not directory
  else 0,"byte_padding":gH}
 total=sum(split.values());iX=0 if directory else eZ
 hW=tuple(k for k in split if k in("archive_tag","first_offset"
  ,"zero","major_version","minor_version","archive_comment_offset",
  "archive_comment_length","reserved","archive_padding"))
 l8=tuple(k for k in split if k not in hW and k not in(
  "extra_entry","data_bits","dictionary","byte_padding"))
 if container_mode=="data_only":
  total=iX
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in hW)
  for k in hW:
   split[k]=0
 elif container_mode=="no_entry_header":
  total-=sum(split[k]for k in l8)
  for k in l8:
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
 header=total-iX
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lQ[0];archive_blocks=files+1
 crc16=lD(first["payload"]);field=mf.encode()+bytes(tu)
 assert len(field)==13;first_offset=archive_block_bytes+eV;offsets=[]
 pos=first_offset
 for r in lQ:
  offsets.append(pos);pos+=header_block+t6+gL+r["stored"]
 assert pos==total_bytes,(pos,total_bytes);crc16=lD(first["payload"])
 crc32=lE(first["payload"])
 cH=archive_block_bytes if eV else 0
 dx=(offsets[0]+header_block+t6 if gL else
  0)
 next_offset=offsets[1]if files>1 else 0
 gG=(qn(p5)+qn(first_offset)+qn(0)+
  bytes([2,10])+qn(cH)+qm(eV)+
  bytes(12)+bytes(2))
 assert len(gG)==34
 j3=(qn(p5)+qn(next_offset)+qn(offsets[0
  ])+qm(0x0021)+qm(0)+qm(crc16)+qn(first["stored"
  ])+qn(first["stored"])+bytes([2,10,deleted,0])+qn(
  dx)+qm(gL)+field+bytes([t6,0])+
  qn(crc32)+bytes(1))
 assert len(j3)==header_block;header_bytes=gG+j3
 checksum=crc16
 header_vals=(p5,first_offset,0,2,10,cH,
  eV,12,p5,next_offset,offsets[0],0x0021,0,crc16,first
  ["stored"],first["stored"],2,10,deleted,0,dx,
  gL,mf,t6,0,crc32,total_bytes,files,
  archive_block_bytes,header_block,len(mf),tu,13,method)
 header_hex=(tuple(qn(p5)),tuple(qn(first_offset)),
  tuple(qn(0)),(2,),(10,),tuple(qn(cH)),
  tuple(qm(eV)),tuple(bytes(12)),tuple(bytes(2)),tuple
  (qn(p5)),tuple(qn(next_offset)),tuple(qn(
  offsets[0])),tuple(qm(0x0021)),tuple(qm(0)),tuple(qm(
  crc16)),tuple(qn(first["stored"])),tuple(qn(first["stored"]
  )),(2,),(10,),(deleted,),(0,),tuple(qn(dx)),tuple(
  qm(gL)),tuple(field),(t6,),(0,),tuple(qn(
  crc32)),tuple(bytes(1)))
 fields=(("archive_header",archive_block_bytes),("entry_header",
  header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  iX,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":90,"per_chunk":tuple(pb),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*i8,"packed_bytes":i8,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":eZ,"rep_bits":
  gH,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":i8,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,deleted,tu,files)
  ,"trailer_hex":((0,),tuple(field),tuple(qm(crc16))),"magic":(
  p5,),"namesize":len(mf),"mode":method,
  "header_name_padded":header_block,"trailer_padded":0,"member_name":
  member_name,"end_magic":(method,len(mf),tu),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc32":
  crc32,"archive_block_bytes":archive_block_bytes,"first_offset":
  first_offset,"offsets":tuple(offsets),"crc16":crc16,"header_bytes":
  header_bytes}
k8=b"PACK"
def qk(value):
 return int(value).to_bytes(4,"little")
def rK(seq,o4="primary",container_mode="primary",data_mode=
 "wlit",l9=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=hL(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nX(v))if v else 0
 size=l9
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if o4=="short":
  member_name="x"
 elif o4=="long56":
  member_name="a"*56
 elif o4=="truncated":
  member_name=("a"*101)[:56]
 else:
  member_name="identifiers"
 mf=member_name[:56];tu=56-len(mf);dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=64;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pb=[]
 lQ=[];eZ=0;gH=0;lY=0;decoded=[];ok=True
 rM=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pA=(data_bits+7)//8;data_bytes=dict_bytes+pA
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
  lQ.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  eZ+=data_bits;gH+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  pb.append((ei,m,"pak",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lY+=charge
   elements.append((len(elements)+1,ei,"literal",rM+t+1,1,(x,index[
    x]),charge,lY))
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
  rM+=m
 i8=sum(r["stored"]for r in lQ);j7=0
 total_bytes=archive_block_bytes+i8+files*header_block
 split={"magic":32,"directory_offset":32,"directory_length":32,"filename"
  :8*len(mf)*files,"nul_padding":8*tu*files,"file_offset":32
  *files,"file_length":32*files,"extra_entry":0,"data_bits":
  eZ,"dictionary":8*dict_bytes if data_mode=="dictionary"
  else 0,"byte_padding":gH}
 total=sum(split.values());iX=eZ
 hW=("magic","directory_offset","directory_length")
 l8=("filename","nul_padding","file_offset","file_length")
 if container_mode=="data_only":
  total=iX
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in hW)
  for k in hW:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in l8)
  for k in l8:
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
 header=total-iX
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lQ[0];archive_blocks=files+1
 field=mf.encode()+bytes(tu);assert len(field)==56
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in lQ:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in lQ:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 gG=(k8+qk(dir_offset)+qk(dir_length))
 assert len(gG)==12
 j3=(field+qk(offsets[0])+qk(first["stored"]))
 assert len(j3)==header_block;header_bytes=gG+j3
 header_vals=("PACK",dir_offset,dir_length,mf,offsets[0],first[
  "stored"],total_bytes,files,archive_block_bytes,header_block,len(
  mf),tu,56,0,layout,data_mode)
 header_hex=(tuple(k8),tuple(qk(dir_offset)),tuple(qk
  (dir_length)),tuple(field),tuple(qk(offsets[0])),tuple(qk(
  first["stored"])))
 fields=(("archive_header",archive_block_bytes),("directory",header_block
  ))
 return{"total":total,"header":header,"preamble":header,"payload":
  iX,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":76,"per_chunk":tuple(pb),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*i8,"packed_bytes":i8,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":eZ,"rep_bits":
  gH,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":i8,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,tu,files),
  "trailer_hex":((0,),tuple(field)),"magic":("PACK",),"namesize":len(
  mf),"mode":0,"header_name_padded":header_block,"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(mf),tu),
  "fields":fields,"decode_ok":ok,"covered":len(decoded),"consumed":total
  if ok else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"crc32":0,"archive_block_bytes":
  archive_block_bytes,"dir_offset":dir_offset,"dir_length":dir_length,
  "offsets":tuple(offsets),"header_bytes":header_bytes}
la=b"PWAD"
def ql(value):
 return int(value).to_bytes(4,"little")
def sm(seq,o4="primary",mT="primary",container_mode=
 "primary",data_mode="wlit",l9=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=hL(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nX(v))if v else 0
 size=l9
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if o4=="short":
  member_name="X"
 elif o4=="lower":
  member_name="identifi"
 elif o4=="truncated":
  member_name="identifiers".upper()[:8]
 else:
  member_name="IDENTIFI"
 mf=member_name[:8];tu=8-len(mf)
 magic=b"IWAD"if mT=="iwad"else la;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pb=[]
 lQ=[];eZ=0;gH=0;lY=0;decoded=[];ok=True
 rM=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pA=(data_bits+7)//8;data_bytes=dict_bytes+pA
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
  lQ.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  eZ+=data_bits;gH+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  pb.append((ei,m,"wad",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lY+=charge
   elements.append((len(elements)+1,ei,"literal",rM+t+1,1,(x,index[
    x]),charge,lY))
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
  rM+=m
 i8=sum(r["stored"]for r in lQ);j7=0
 total_bytes=archive_block_bytes+i8+files*header_block
 split={"magic":32,"numlumps":32,"infotableofs":32,"filepos":32*files,
  "size":32*files,"name_field":8*len(mf)*files,"nul_padding":8*
  tu*files,"extra_entry":0,"data_bits":eZ,"dictionary":
  8*dict_bytes if data_mode=="dictionary"else 0,"byte_padding":
  gH}
 total=sum(split.values());iX=eZ
 hW=("magic","numlumps","infotableofs")
 l8=("filepos","size","name_field","nul_padding")
 if container_mode=="data_only":
  total=iX
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in hW)
  for k in hW:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in l8)
  for k in l8:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_filepos_size":
  drop=("filepos","size");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-iX
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lQ[0];archive_blocks=files+1
 field=mf.encode()+bytes(tu);assert len(field)==8
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in lQ:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in lQ:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 gG=(magic+ql(files)+ql(dir_offset))
 assert len(gG)==12
 j3=(ql(offsets[0])+ql(first["stored"])+field)
 assert len(j3)==header_block;header_bytes=gG+j3
 header_vals=(magic.decode(),files,dir_offset,mf,offsets[0],first
  ["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  mf),tu,8,0,layout,data_mode)
 header_hex=(tuple(magic),tuple(ql(files)),tuple(ql(
  dir_offset)),tuple(ql(offsets[0])),tuple(ql(first["stored"]
  )),tuple(field))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  iX,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":28,"per_chunk":tuple(pb),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*i8,"packed_bytes":i8,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":eZ,"rep_bits":
  gH,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":i8,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,tu,files),
  "trailer_hex":((0,),tuple(field)),"magic":(magic.decode(),),"namesize":
  len(mf),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  mf),tu),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
fm=b"KenSilverman"
def qf(value):
 return int(value).to_bytes(4,"little")
def qZ(seq,o4="primary",r8="primary",container_mode=
 "primary",data_mode="wlit",l9=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=hL(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nX(v))if v else 0
 size=l9
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if o4=="short":
  member_name="X.DAT"
 elif o4=="lower":
  member_name="identifi.dat"
 elif o4=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFI.DAT"
 mf=member_name[:12];tu=12-len(mf)
 signature=b"kensilverman"if r8=="lower_sig"else fm;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=16;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pb=[]
 lQ=[];eZ=0;gH=0;lY=0;decoded=[];ok=True
 rM=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pA=(data_bits+7)//8;data_bytes=dict_bytes+pA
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
  lQ.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  eZ+=data_bits;gH+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  pb.append((ei,m,"grp",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lY+=charge
   elements.append((len(elements)+1,ei,"literal",rM+t+1,1,(x,index[
    x]),charge,lY))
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
  rM+=m
 i8=sum(r["stored"]for r in lQ);j7=0
 total_bytes=archive_block_bytes+i8+files*header_block
 split={"signature":96,"numfiles":32,"name_field":8*len(mf)*files
  ,"nul_padding":8*tu*files,"size":32*files,"extra_entry":0,
  "data_bits":eZ,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":gH}
 total=sum(split.values());iX=eZ
 hW=("signature","numfiles");l8=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=iX
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in hW)
  for k in hW:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in l8)
  for k in l8:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-iX
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lQ[0];archive_blocks=files+1
 field=mf.encode()+bytes(tu);assert len(field)==12
 if layout=="dir_after":
  offsets=[];pos=16
  for r in lQ:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=16;offsets=[];pos=16+files*header_block
  for r in lQ:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 gG=(signature+qf(files));assert len(gG)==16
 j3=(field+qf(first["stored"]));assert len(j3)==header_block
 header_bytes=gG+j3
 header_vals=(signature.decode(),files,dir_offset,mf,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  mf),tu,12,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(qf(files)),tuple(qf(
  dir_offset)),tuple(field),tuple(qf(first["stored"])),tuple(
  qf(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  iX,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":32,"per_chunk":tuple(pb),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*i8,"packed_bytes":i8,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":eZ,"rep_bits":
  gH,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":i8,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,tu,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(mf),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  mf),tu),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
fo=b"DHF"
def qg(value):
 return int(value).to_bytes(4,"little")
def q2(seq,o4="primary",r8="primary",container_mode=
 "primary",data_mode="wlit",l9=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=hL(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nX(v))if v else 0
 size=l9
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if o4=="short":
  member_name="X.DAT"
 elif o4=="lower":
  member_name="identifiers.d"
 elif o4=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFIERS.D"
 mf=member_name[:13];tu=13-len(mf)
 signature=b"dhf"if r8=="lower_sig"else fo;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=17;archive_block_bytes=7;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pb=[]
 lQ=[];eZ=0;gH=0;lY=0;decoded=[];ok=True
 rM=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pA=(data_bits+7)//8;data_bytes=dict_bytes+pA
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
  lQ.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  eZ+=data_bits;gH+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  pb.append((ei,m,"hog",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lY+=charge
   elements.append((len(elements)+1,ei,"literal",rM+t+1,1,(x,index[
    x]),charge,lY))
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
  rM+=m
 i8=sum(r["stored"]for r in lQ);j7=0
 total_bytes=archive_block_bytes+i8+files*header_block
 split={"signature":24,"numfiles":32,"name_field":8*len(mf)*files
  ,"nul_padding":8*tu*files,"size":32*files,"extra_entry":0,
  "data_bits":eZ,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":gH}
 total=sum(split.values());iX=eZ
 hW=("signature","numfiles");l8=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=iX
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in hW)
  for k in hW:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in l8)
  for k in l8:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-iX
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lQ[0];archive_blocks=files+1
 field=mf.encode()+bytes(tu);assert len(field)==13
 if layout=="dir_after":
  offsets=[];pos=7
  for r in lQ:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=7;offsets=[];pos=7+files*header_block
  for r in lQ:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 gG=(signature+qg(files));assert len(gG)==7
 j3=(field+qg(first["stored"]));assert len(j3)==header_block
 header_bytes=gG+j3
 header_vals=(signature.decode(),files,dir_offset,mf,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  mf),tu,13,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(qg(files)),tuple(qg(
  dir_offset)),tuple(field),tuple(qg(first["stored"])),tuple(
  qg(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  iX,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":24,"per_chunk":tuple(pb),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*i8,"packed_bytes":i8,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":eZ,"rep_bits":
  gH,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":i8,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,tu,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(mf),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  mf),tu),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
jj=b"(This file must be converted with BinHex 4.0)"
gk=("!\"#$%&'()*+,-012345689@ABCDEFGHIJKLMN"
 "PQRSTUVXYZ[`abcdefhijklmpqr")
assert len(gk)==64
assert len(jj)==45
def lq(data):
 crc=0
 for byte in data:
  crc^=byte<<8
  for _ in range(8):
   crc=((crc<<1)^0x1021)&0xFFFF if crc&0x8000 else(crc<<1)&0xFFFF
 return crc
def eF(data):
 out=bytearray();escaped=0
 for byte in data:
  out.append(byte)
  if byte==0x90:
   out.append(0);escaped+=1
 return bytes(out),escaped
def hC(data):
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
def lr(data,r3):
 out=bytearray();i=0
 while i<len(data):
  byte=data[i]
  if byte==0x90:
   if i+1>=len(data):
    return None
   nxt=data[i+1]
   if nxt==0:
    out.append(0x90);i+=2
   elif r3 and out:
    out.extend([out[-1]]*nxt);i+=2
   else:
    return None
  else:
   out.append(byte);i+=1
 return bytes(out)
def q3(seq,jD="primary",line_mode="lf",wrap=64,o4=
 "primary",pG="primary",ha="empty",r1="escape",
 container_mode="primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hL(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nX(v))if v else 0
 if o4=="short":
  member_name="X.DAT"
 elif o4=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 pF="BINA"if pG=="bina_muse"else"TEXT"
 sM="MUSE"if pG=="bina_muse"else"????";dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pA=(data_bits+7)//8;data_bytes=dict_bytes+pA
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pA*8-data_bits)).to_bytes(pA,"big")if pA else b""
  else:
   sym=bytes(pA)
  payload=dictionary+sym;byte_pad=pA*8-data_bits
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
 rV=payload if ha=="copy"else b"";name_bytes=member_name.encode()
 mz=(bytes([len(name_bytes)])+name_bytes+bytes([0])+pF.
  encode()+sM.encode()+(0).to_bytes(2,"big")+data_bytes.to_bytes(4,
  "big")+len(rV).to_bytes(4,"big"))
 ms=lq(mz);qJ=lq(payload)
 i1=lq(rV);header=mz+ms.to_bytes(2,"big")
 assert len(header)==22+len(name_bytes)
 if container_mode=="no_header":
  binary=(payload+qJ.to_bytes(2,"big")+rV+i1.
   to_bytes(2,"big"))
 elif container_mode=="no_crcs":
  binary=mz+payload+rV
 else:
  binary=(header+payload+qJ.to_bytes(2,"big")+rV+i1
   .to_bytes(2,"big"))
 h9=len(binary)
 if r1=="run":
  rle,escaped=hC(binary)
 else:
  rle,escaped=eF(binary)
 pp=len(rle);encoded_chars=(8*pp+5)//6
 rJ=encoded_chars*6-8*pp
 acc=int.from_bytes(rle,"big")<<rJ if pp else 0;chars=[]
 for pos in range(encoded_chars):
  shift=6*(encoded_chars-1-pos);chars.append(gk[(acc>>shift)&63])
 sW="".join(chars).encode();assert len(sW)==encoded_chars
 width=wrap if wrap else max(1,encoded_chars)
 lines=[sW[i:i+width]for i in range(0,encoded_chars,width)]or[b""]
 mH=len(lines)if encoded_chars else 0
 if not encoded_chars:
  lines=[]
 eol=b"\r\n"if line_mode=="crlf"else b"\n";banner=jj
 if jD in("no_banner","banner_excluded"):
  jE=b"";jC=0;fT=0
 elif jD=="banner_no_lf":
  jE=banner;jC=8*len(banner);fT=0
 else:
  jE=banner+eol;jC=8*len(banner);fT=8*len(eol)
 if jD=="colons_lfs_excluded":
  text=banner+sW
  split={"banner":jC,"banner_lf":0,"opening_colon":0,
   "encoded_chars":8*encoded_chars,"line_lfs":0,"closing_colon":0,
   "final_lf":0}
 else:
  body=eol.join(lines)
  if lines:
   body+=eol
  text=(jE+b":"+body+b":"+eol)
  split={"banner":jC,"banner_lf":fT,"opening_colon":
   8,"encoded_chars":8*encoded_chars,"line_lfs":8*len(eol)*mH,
   "closing_colon":8,"final_lf":8*len(eol)}
 total=sum(split.values());assert total==8*len(text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split};split["encoded_chars"]=0
 iX=data_bits;km=total-iX;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if jD not in("no_banner","banner_excluded",
   "colons_lfs_excluded"):
   if jD=="banner_no_lf":
    assert raw.startswith(banner);raw=raw[len(banner):]
   else:
    assert raw.startswith(banner+eol);raw=raw[len(banner)+len(eol):]
  elif jD=="colons_lfs_excluded":
   assert raw.startswith(banner);raw=raw[len(banner):]
  if jD!="colons_lfs_excluded":
   assert raw.startswith(b":");assert raw.endswith(b":"+eol);raw=raw[1:-1-len(eol)]
   raw=raw.replace(eol,b"")
  if raw!=sW:
   ok=False
  rev={c:i for i,c in enumerate(gk)};value=0
  for byte in raw:
   value=(value<<6)|rev[chr(byte)]
  if rJ and value&((1<<rJ)-1):
   ok=False
  r0=(value>>rJ).to_bytes(pp,"big")if pp else b""
  if r0!=rle:
   ok=False
  jO=lr(r0,r1=="run")
  if jO!=binary:
   ok=False
  if container_mode=="no_header":
   fork=jO[:data_bytes]if jO else b""
   rest=jO[data_bytes:]if jO else b""
   if len(rest)!=4+len(rV):
    ok=False
   elif int.from_bytes(rest[:2],"big")!=qJ:
    ok=False
   elif rest[2:2+len(rV)]!=rV:
    ok=False
   elif int.from_bytes(rest[2+len(rV):],"big")!=i1:
    ok=False
  elif container_mode=="no_crcs":
   fork=jO[len(mz):len(mz)+data_bytes]if jO else b""
   if jO[:len(mz)]!=mz:
    ok=False
  else:
   if jO[:len(header)]!=header:
    ok=False
   fork=jO[len(header):len(header)+data_bytes]if jO else b""
   tail=jO[len(header)+data_bytes:]if jO else b""
   if len(tail)!=4+len(rV):
    ok=False
   elif int.from_bytes(tail[:2],"big")!=qJ:
    ok=False
   elif tail[2:2+len(rV)]!=rV:
    ok=False
   elif int.from_bytes(tail[2+len(rV):],"big")!=i1:
    ok=False
   if lq(mz)!=ms:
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
    packed=int.from_bytes(sym,"big");gc=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gc-wlit*(t+1)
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
 elements=[];element_bases=[];lY=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lY+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lY))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+km/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+km\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pb=((0,n,"hqx",data_mode,n,8*len(header),8*data_bytes,byte_pad,
  data_bytes),)
 header_vals=(jj.decode(),member_name,0,pF,sM,0,
  data_bytes,len(rV),ms,qJ,i1,h9,
  pp,escaped,encoded_chars,mH,rJ,len(text),wrap,
  data_mode,len(header),byte_pad)
 header_hex=(tuple(name_bytes),tuple(pF.encode()),tuple(sM.
  encode()),tuple(ms.to_bytes(2,"big")),tuple(qJ.to_bytes(2
  ,"big")),tuple(i1.to_bytes(2,"big")))
 fields=(("banner",45),("header",len(header)),("data_fork",data_bytes),(
  "resource_fork",len(rV)),("encoded_chars",encoded_chars),("lines"
  ,mH))
 return{"total":total,"header":km,"preamble":km,
  "payload":iX,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":0,"window":wrap,"per_chunk":pb,
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*pp,"packed_bytes":pp,"metadata":{"bytes":
  len(text),"pack":1,"unpack":2,"files":1,"name_bytes":len(member_name)},
  "lit_bits":data_bits,"rep_bits":byte_pad,"exp_bits":8*escaped,
  "uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,"archive_blocks":2,
  "fixed":km,"covering_counts":Counter(seq),"covered_counts":
  Counter(),"distinct":distinct,"check":h9,"check_hex":tuple(
  name_bytes),"data_bytes":data_bytes,"data_padded_bytes":data_bytes,
  "total_bytes":total//8 if container_mode!="data_only"else data_bytes,
  "trailer":0,"subtotal_bytes":h9,"archive_pad_bytes":rJ,
  "archive_block":2,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(ms,qJ,
  i1,escaped),"trailer_hex":(tuple(ms.to_bytes(2,"big")
  ),tuple(name_bytes)),"magic":(jj.decode(),),"namesize":len(
  member_name),"mode":0,"header_name_padded":len(header),"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(member_name),0),
  "fields":fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,
  "consumed":total if ok else 0,"trailing":0,"header_block":len(header),
  "main_block":len(header),"file_block":len(header),"crc32":0,
  "archive_block_bytes":41,"dir_offset":len(header),"dir_length":
  mH,"offsets":(len(header),),"header_bytes":header,"hqx_text":
  text,"hqx_binary":binary,"hqx_rle":rle,"hqx_encoded":sW}
def dq(data,pR):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];spaces=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    spaces+=1;out.append(96 if pR=="backtick"else 32)
   else:
    out.append(32+group)
 return bytes(out),pad,spaces
def dp(chars,pR):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if byte==32 or byte==96:
    group=0;want=96 if pR=="backtick"else 32
    if byte!=want:
     return None
   else:
    group=byte-32
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def sl(seq,pd="644",o4="primary",line_mode="lf",
 pR="space",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=hL(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nX(v))if v else 0
 if o4=="short":
  member_name="X.DAT"
 elif o4=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=pd;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pA=(data_bits+7)//8;data_bytes=dict_bytes+pA
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pA*8-data_bits)).to_bytes(pA,"big")if pA else b""
  else:
   sym=bytes(pA)
  payload=dictionary+sym;byte_pad=pA*8-data_bits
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
 ko=f"begin {perm} {member_name}";kn=ko.encode()+eol
 pQ=b"`"if pR=="backtick"else b" ";zero_line=pQ+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 m5=len(chunks);gK=[];ov=0;space_count=0;l0=[]
 for chunk in chunks:
  enc,pad,spaces=dq(chunk,pR);ov+=pad
  space_count+=spaces;gK.append(enc)
  if container_mode=="length_excluded":
   l0.append(enc)
  else:
   l0.append(bytes([32+len(chunk)])+enc)
 sW=b"".join(gK);encoded_chars=len(sW)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 rz=container_mode in("no_header_end","header_end_excluded")
 mo=b""if rz else kn;mp=b""if rz else end_line
 body=b"".join(line+eol for line in l0)
 text=mo+body+zero_line+mp
 split={"header":0 if rz else 8*len(ko),"header_lf":0 if
  rz else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*m5,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*m5,"zero_line":8*len(zero_line),
  "end_line":0 if rz else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iX=data_bits;km=total-iX;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rz:
   if not raw.startswith(kn):
    ok=False
   raw=raw[len(kn):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  iW=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=pQ:
    length=raw[0]-32;sV=4*((length+2)//3)
    lO=dp(raw[1:1+sV],pR)
    if lO is None or length<1:
     ok=False
     break
    parts.append(lO[:length]);raw=raw[1+sV:]
   if raw!=pQ:
    ok=False
   iW=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=pQ:
    ok=False;eY=lines
   else:
    eY=lines[:-1]
   if len(eY)!=m5:
    ok=False
   parts=[]
   for line in eY:
    if container_mode=="length_excluded":
     lO=dp(line,pR)
     if lO is None:
      ok=False;lO=b""
     parts.append(lO)
    else:
     if not line:
      ok=False
      continue
     length=line[0]-32
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     lO=dp(line[1:],pR)
     if lO is None:
      ok=False;lO=b""
     parts.append(lO[:length])
   iW=b"".join(parts)
   if container_mode=="length_excluded":
    iW=iW[:data_bytes]
  if iW!=payload:
   ok=False
  fork=iW
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gc=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gc-wlit*(t+1)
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
 elements=[];element_bases=[];lY=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lY+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lY))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+km/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+km\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pb=((0,n,"uue",data_mode,n,8*len(kn),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(ko,member_name,int(perm),pR,chunk_size,
  data_bytes,m5,len(kn),encoded_chars,ov,byte_pad
  ,len(text),m5,m5,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(kn),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(ko.encode()),tuple(pQ),tuple(b"end"))
 fields=(("header",len(kn)),("data_bytes",data_bytes),("chunks",
  m5),("encoded_chars",encoded_chars),("length_chars",m5)
  ,("text_bytes",len(text)))
 return{"total":total,"header":km,"preamble":km,
  "payload":iX,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":pb,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ov,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":km,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ov,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ov,"archive_pad_bytes":ov,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(m5,encoded_chars,ov,
  space_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode()
  )),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(kn),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kn),"main_block":len
  (kn),"file_block":len(kn),"crc32":0,
  "archive_block_bytes":len(kn)+len(zero_line)+len(end_line),
  "dir_offset":len(kn),"dir_length":m5,"offsets":(len(
  kn),),"header_bytes":kn,"uue_text":text,"uue_data":
  payload,"uue_encoded":sW}
hp=(b"+-0123456789ABCDEFGHIJKLMNOPQR"
 b"STUVWXYZabcdefghijklmnopqrstuv"b"wxyz")
def dt(data,alphabet_mode):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];k2=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    k2+=1
   if alphabet_mode=="uue":
    out.append(32+group)
   else:
    out.append(hp[group])
 return bytes(out),pad,k2
def dr(chars,alphabet_mode):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if alphabet_mode=="uue":
    group=byte-32
   elif byte in hp:
    group=hp.index(byte)
   else:
    return None
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def so(seq,pd="644",o4="primary",line_mode="lf",
 alphabet_mode="xxe",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=hL(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nX(v))if v else 0
 if o4=="short":
  member_name="X.DAT"
 elif o4=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=pd;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pA=(data_bits+7)//8;data_bytes=dict_bytes+pA
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pA*8-data_bits)).to_bytes(pA,"big")if pA else b""
  else:
   sym=bytes(pA)
  payload=dictionary+sym;byte_pad=pA*8-data_bits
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
 ko=f"begin {perm} {member_name}";kn=ko.encode()+eol
 pQ=b" "if alphabet_mode=="uue"else b"+";zero_line=pQ+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 m5=len(chunks);gK=[];ov=0;zero_count=0;l0=[]
 for chunk in chunks:
  enc,pad,zeros=dt(chunk,alphabet_mode);ov+=pad
  zero_count+=zeros;gK.append(enc)
  if container_mode=="length_excluded":
   l0.append(enc)
  else:
   if alphabet_mode=="uue":
    kt=bytes([32+len(chunk)])
   else:
    kt=hp[len(chunk):len(chunk)+1]
   l0.append(kt+enc)
 sW=b"".join(gK);encoded_chars=len(sW)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 rz=container_mode in("no_header_end","header_end_excluded")
 mo=b""if rz else kn;mp=b""if rz else end_line
 body=b"".join(line+eol for line in l0)
 text=mo+body+zero_line+mp
 split={"header":0 if rz else 8*len(ko),"header_lf":0 if
  rz else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*m5,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*m5,"zero_line":8*len(zero_line),
  "end_line":0 if rz else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iX=data_bits;km=total-iX;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rz:
   if not raw.startswith(kn):
    ok=False
   raw=raw[len(kn):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  iW=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=pQ:
    if alphabet_mode=="uue":
     length=raw[0]-32
    elif raw[0]in hp:
     length=hp.index(raw[0])
    else:
     length= -1
    sV=4*((length+2)//3)
    lO=dr(raw[1:1+sV],alphabet_mode)
    if lO is None or length<1:
     ok=False
     break
    parts.append(lO[:length]);raw=raw[1+sV:]
   if raw!=pQ:
    ok=False
   iW=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=pQ:
    ok=False;eY=lines
   else:
    eY=lines[:-1]
   if len(eY)!=m5:
    ok=False
   parts=[]
   for line in eY:
    if container_mode=="length_excluded":
     lO=dr(line,alphabet_mode)
     if lO is None:
      ok=False;lO=b""
     parts.append(lO)
    else:
     if not line:
      ok=False
      continue
     if alphabet_mode=="uue":
      length=line[0]-32
     elif line[0]in hp:
      length=hp.index(line[0])
     else:
      length= -1
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     lO=dr(line[1:],alphabet_mode)
     if lO is None:
      ok=False;lO=b""
     parts.append(lO[:length])
   iW=b"".join(parts)
   if container_mode=="length_excluded":
    iW=iW[:data_bytes]
  if iW!=payload:
   ok=False
  fork=iW
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gc=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gc-wlit*(t+1)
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
 elements=[];element_bases=[];lY=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lY+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lY))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+km/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+km\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pb=((0,n,"xxe",data_mode,n,8*len(kn),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(ko,member_name,int(perm),alphabet_mode,chunk_size,
  data_bytes,m5,len(kn),encoded_chars,ov,byte_pad
  ,len(text),m5,m5,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(kn),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(ko.encode()),tuple(pQ),tuple(b"end"))
 fields=(("header",len(kn)),("data_bytes",data_bytes),("chunks",
  m5),("encoded_chars",encoded_chars),("length_chars",m5)
  ,("text_bytes",len(text)))
 return{"total":total,"header":km,"preamble":km,
  "payload":iX,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":pb,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ov,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":km,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ov,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ov,"archive_pad_bytes":ov,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(m5,encoded_chars,ov,
  zero_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode())
  ),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(kn),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kn),"main_block":len
  (kn),"file_block":len(kn),"crc32":0,
  "archive_block_bytes":len(kn)+len(zero_line)+len(end_line),
  "dir_offset":len(kn),"dir_length":m5,"offsets":(len(
  kn),),"header_bytes":kn,"xxe_text":text,"xxe_data":
  payload,"xxe_encoded":sW,"xxe_alphabet":hp}
def hV(payload,line_size,j5,container_mode):
 qF={0,10,13,61}
 if j5=="tab":
  qF=qF|{9}
 emitted=bytearray();pI=0;s0=0;line_start_escapes=0
 for byte in payload:
  c=(byte+42)%256;qt=len(emitted)%line_size==0
  mI=(qt and c in(32,46)and j5!="no_line_start")
  if container_mode=="escapes_excluded":
   emitted.append(c);pI+=1
  elif c in qF or mI:
   emitted.append(61);emitted.append((c+64)%256);s0+=1
   if mI and c not in qF:
    line_start_escapes+=1
  else:
   emitted.append(c);pI+=1
 return(bytes(emitted),pI,s0,line_start_escapes)
def cr(emitted,container_mode):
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
def pO(seq,line_size=128,o4="primary",line_mode="crlf",
 j5="primary",header_mode="primary",container_mode="primary",
 data_mode="wlit"):
 import binascii;seq=list(seq);n=len(seq);distinct=hL(set(seq))
 v=len(distinct);index={x:i for i,x in enumerate(distinct)}
 wlit=max(1,nX(v))if v else 0
 if o4=="short":
  member_name="X.DAT"
 elif o4=="lower":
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
  pA=(data_bits+7)//8;data_bytes=dict_bytes+pA
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pA*8-data_bits)).to_bytes(pA,"big")if pA else b""
  else:
   sym=bytes(pA)
  payload=dictionary+sym;byte_pad=pA*8-data_bits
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
  ko=(f"=ybegin part=1 total=1 "f"line={line_size} size={
   data_bytes} "f"name={member_name}")
 else:
  ko=(f"=ybegin line={line_size} "f"size={data_bytes} "f"name={
   member_name}")
 kg=(f"=yend size={data_bytes} "f"crc32={crc32:08x}")
 if header_mode=="pcrc32":
  kg+=f" pcrc32={crc32:08x}"
 kn=ko.encode()+eol;kf=kg.encode()+eol
 emitted,pI,s0,line_start_escapes=hV(payload,
  line_size,j5,container_mode)
 lines=[emitted[i:i+line_size]for i in range(0,len(emitted),line_size)]
 o6=len(lines)
 rz=container_mode in("no_header_footer","header_footer_excluded")
 mo=b""if rz else kn
 mp=b""if rz else kf;body=b"".join(line+eol for line in lines)
 text=mo+body+mp
 split={"header":0 if rz else 8*len(ko),"header_crlf":0 if
  rz else 8*len(eol),"unescaped_bytes":8*pI,
  "escape_introducers":8*(s0-line_start_escapes),"escaped_bytes":8*(
  s0-line_start_escapes),"line_start_escapes":16*line_start_escapes,
  "encoded_line_crlfs":8*len(eol)*o6,"footer":0 if rz else 8
  *len(kg),"footer_crlf":0 if rz else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iX=data_bits;km=total-iX;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rz:
   if not raw.startswith(kn):
    ok=False
   if f"size={data_bytes}"not in ko:
    ok=False
   raw=raw[len(kn):]
   if not raw.endswith(kf):
    ok=False
   if f"crc32={crc32:08x}"not in kg:
    ok=False
   raw=raw[:len(raw)-len(kf)]if kf else raw
  if container_mode=="escapes_excluded":
   parts=[];pos=0;pm=len(emitted)
   while pm>0:
    take=min(line_size,pm);parts.append(raw[pos:pos+take]);pos+=take
    if raw[pos:pos+len(eol)]!=eol:
     ok=False
    pos+=len(eol);pm-=take
   if pos!=len(raw):
    ok=False
   iw=b"".join(parts)
  elif not eol:
   iw=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=o6:
    ok=False
   iw=b"".join(rows)
  if iw!=emitted:
   ok=False
  iW=cr(iw,container_mode)
  if iW is None:
   ok=False;iW=b""
  if iW!=payload:
   ok=False
  if binascii.crc32(iW)&0xFFFFFFFF!=crc32:
   ok=False
  fork=iW
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gc=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gc-wlit*(t+1)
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
 elements=[];element_bases=[];lY=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lY+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lY))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+km/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+km\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pb=((0,n,"yenc",data_mode,n,8*len(kn),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(ko,member_name,line_size,j5,line_size,
  data_bytes,o6,len(kn),len(emitted),s0,byte_pad,len
  (text),pI,o6,len(emitted),len(kf),len(
  kf),len(text),line_size,data_mode,len(kn),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"=ybegin"),tuple(str(
  line_size).encode()),tuple(ko.encode()),tuple(kg.
  encode()),tuple(b"=yend"))
 fields=(("header",len(kn)),("data_bytes",data_bytes),("lines",
  o6),("emitted_bytes",len(emitted)),("escape_count",s0),(
  "text_bytes",len(text)))
 return{"total":total,"header":km,"preamble":km,
  "payload":iX,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pb,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*s0,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,
  "archive_blocks":2,"fixed":km,"covering_counts":Counter(seq),
  "covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+s0,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+s0,"archive_pad_bytes":s0,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(o6,len(emitted),s0,
  line_start_escapes),"trailer_hex":(tuple(kf),tuple(member_name
  .encode())),"magic":("=ybegin",),"namesize":len(member_name),"mode":
  line_size,"header_name_padded":len(kn),"trailer_padded":0,
  "member_name":member_name,"end_magic":(0,len(member_name),0),"fields":
  fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":
  total if ok else 0,"trailing":0,"header_block":len(kn),
  "main_block":len(kn),"file_block":len(kn),"crc32":
  crc32,"archive_block_bytes":len(kn)+len(kf),
  "dir_offset":len(kn),"dir_length":o6,"offsets":(len(
  kn),),"header_bytes":kn,"yenc_text":text,"yenc_data":
  payload,"yenc_emitted":emitted,"yenc_crc32":crc32}
p2=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789+/")
p3=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789-_")
def fz(payload,alphabet_mode,iV,container_mode):
 alphabet=p3 if alphabet_mode=="urlsafe"else p2;chars=[]
 for i in range(0,len(payload),3):
  group=payload[i:i+3];value=int.from_bytes(group.ljust(3,b"\x00"),"big")
  take=len(group)+1
  for shift in(18,12,6,0)[:take]:
   chars.append(alphabet[(value>>shift)&63])
 lZ=len(chars);na=(-lZ)%4
 if iV=="none"or container_mode=="padding_excluded":
  o8=0
 else:
  o8=na
 sW=("".join(chars)+"="*o8).encode()
 return sW,lZ,o8
def bT(sW,alphabet_mode):
 alphabet=p3 if alphabet_mode=="urlsafe"else p2
 try:
  text=sW.decode("ascii")
 except Exception:
  return None
 sb=text.rstrip("=");o8=len(text)-len(sb)
 if o8>2 or"="in sb:
  return None
 if o8 and len(text)%4:
  return None
 if len(sb)%4==1:
  return None
 if any(c not in alphabet for c in sb):
  return None
 padded=sb+"="*((-len(sb))%4);out=bytearray()
 for i in range(0,len(padded),4):
  group=padded[i:i+4];value=0
  for c in group:
   value=(value<<6)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(3,"big");take=3-group.count("=");out+=raw[:take]
 return bytes(out)
def jK(seq,line_size=64,alphabet_mode="primary",iV=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hL(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nX(v))if v else 0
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
  pA=(data_bits+7)//8;data_bytes=dict_bytes+pA
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pA*8-data_bits)).to_bytes(pA,"big")if pA else b""
  else:
   sym=bytes(pA)
  payload=dictionary+sym;byte_pad=pA*8-data_bits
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
  ko=(f"-----begin {member_name}-----")
  kg=(f"-----end {member_name}-----")
 else:
  ko=(f"-----BEGIN {member_name}-----")
  kg=(f"-----END {member_name}-----")
 kn=ko.encode()+eol;kf=kg.encode()+eol
 sW,lZ,o8=fz(payload,alphabet_mode,
  iV,container_mode)
 if line_size:
  lines=[sW[i:i+line_size]for i in range(0,len(sW),line_size)]
 else:
  lines=[sW]if sW else[]
 o6=len(lines)
 rz=container_mode in("no_header_footer","header_footer_excluded")
 mo=b""if rz else kn
 mp=b""if rz else kf;body=b"".join(line+eol for line in lines)
 text=mo+body+mp
 split={"header":0 if rz else 8*len(ko),"header_crlf":0 if
  rz else 8*len(eol),"encoded_data_chars":8*lZ,
  "padding_chars":8*o8,"encoded_line_crlfs":8*len(eol)*o6,
  "footer":0 if rz else 8*len(kg),"footer_crlf":0 if
  rz else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iX=data_bits;km=total-iX;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rz:
   if not raw.startswith(kn):
    ok=False
   raw=raw[len(kn):]
   if not raw.endswith(kf):
    ok=False
   raw=raw[:len(raw)-len(kf)]if kf else raw
  if not eol:
   ix=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=o6:
    ok=False
   ix=b"".join(rows)
  if ix!=sW:
   ok=False
  iW=bT(ix,alphabet_mode)
  if iW is None:
   ok=False;iW=b""
  if iW!=payload:
   ok=False
  if len(iW)!=data_bytes:
   ok=False
  fork=iW
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gc=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gc-wlit*(t+1)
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
 elements=[];element_bases=[];lY=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lY+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lY))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+km/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+km\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pb=((0,n,"base64",data_mode,n,8*len(kn),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(ko,member_name,line_size,alphabet_mode,line_size,
  data_bytes,o6,len(kn),len(sW),o8,byte_pad,
  len(text),lZ,o6,len(sW),len(kf),len(
  kf),len(text),line_size,data_mode,len(kn),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(ko.encode()),tuple(kg.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kn)),("data_bytes",data_bytes),("lines",
  o6),("encoded_chars",len(sW)),("padding_count",o8),(
  "text_bytes",len(text)))
 return{"total":total,"header":km,"preamble":km,
  "payload":iX,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pb,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o8,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":km,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o8,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o8,"archive_pad_bytes":o8,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(o6,len(sW),o8,lZ)
  ,"trailer_hex":(tuple(kf),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kn),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kn),"main_block":len
  (kn),"file_block":len(kn),"archive_block_bytes":len(
  kn)+len(kf),"dir_offset":len(kn),
  "dir_length":o6,"offsets":(len(kn),),"header_bytes":
  kn,"base64_text":text,"base64_data":payload,"base64_encoded":
  sW}
pZ=("ABCDEFGHIJKLMNOPQRSTUVWXYZ234567")
pX=("0123456789ABCDEFGHIJKLMNOPQRSTUV")
nF={0:0,1:2,2:4,3:5,4:7,5:8}
pY={0:0,2:6,4:4,5:3,7:1}
def fv(payload,alphabet_mode,iV,container_mode):
 alphabet=pX if alphabet_mode=="hex"else pZ;chars=[]
 for i in range(0,len(payload),5):
  group=payload[i:i+5];value=int.from_bytes(group.ljust(5,b"\x00"),"big")
  take=nF[len(group)]
  for shift in(35,30,25,20,15,10,5,0)[:take]:
   chars.append(alphabet[(value>>shift)&31])
 lZ=len(chars);na=(-lZ)%8
 if iV=="none"or container_mode=="padding_excluded":
  o8=0
 else:
  o8=na
 sW=("".join(chars)+"="*o8).encode()
 return sW,lZ,o8
def bP(sW,alphabet_mode):
 alphabet=pX if alphabet_mode=="hex"else pZ
 try:
  text=sW.decode("ascii").upper()
 except Exception:
  return None
 sb=text.rstrip("=");o8=len(text)-len(sb)
 if"="in sb:
  return None
 rem=len(sb)%8
 if rem not in pY:
  return None
 if o8 and(len(text)%8 or o8!=pY[rem]):
  return None
 if any(c not in alphabet for c in sb):
  return None
 padded=sb+"="*((-len(sb))%8);out=bytearray()
 for i in range(0,len(padded),8):
  group=padded[i:i+8];value=0
  for c in group:
   value=(value<<5)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(5,"big");take=(8-group.count("="))*5//8;out+=raw[:take]
 return bytes(out)
def jG(seq,line_size=64,alphabet_mode="primary",iV=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hL(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nX(v))if v else 0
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
  pA=(data_bits+7)//8;data_bytes=dict_bytes+pA
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pA*8-data_bits)).to_bytes(pA,"big")if pA else b""
  else:
   sym=bytes(pA)
  payload=dictionary+sym;byte_pad=pA*8-data_bits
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
  ko=(f"-----begin {member_name}-----")
  kg=(f"-----end {member_name}-----")
 else:
  ko=(f"-----BEGIN {member_name}-----")
  kg=(f"-----END {member_name}-----")
 kn=ko.encode()+eol;kf=kg.encode()+eol
 sW,lZ,o8=fv(payload,alphabet_mode,
  iV,container_mode)
 if label_mode=="lower_encoded":
  sW=sW.lower()
 if line_size:
  lines=[sW[i:i+line_size]for i in range(0,len(sW),line_size)]
 else:
  lines=[sW]if sW else[]
 o6=len(lines)
 rz=container_mode in("no_header_footer","header_footer_excluded")
 mo=b""if rz else kn
 mp=b""if rz else kf;body=b"".join(line+eol for line in lines)
 text=mo+body+mp
 split={"header":0 if rz else 8*len(ko),"header_crlf":0 if
  rz else 8*len(eol),"encoded_data_chars":8*lZ,
  "padding_chars":8*o8,"encoded_line_crlfs":8*len(eol)*o6,
  "footer":0 if rz else 8*len(kg),"footer_crlf":0 if
  rz else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iX=data_bits;km=total-iX;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rz:
   if not raw.startswith(kn):
    ok=False
   raw=raw[len(kn):]
   if not raw.endswith(kf):
    ok=False
   raw=raw[:len(raw)-len(kf)]if kf else raw
  if not eol:
   ix=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=o6:
    ok=False
   ix=b"".join(rows)
  if ix!=sW:
   ok=False
  iW=bP(ix,alphabet_mode)
  if iW is None:
   ok=False;iW=b""
  if iW!=payload:
   ok=False
  if len(iW)!=data_bytes:
   ok=False
  fork=iW
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gc=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gc-wlit*(t+1)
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
 elements=[];element_bases=[];lY=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lY+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lY))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+km/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+km\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pb=((0,n,"base32",data_mode,n,8*len(kn),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(ko,member_name,line_size,alphabet_mode,line_size,
  data_bytes,o6,len(kn),len(sW),o8,byte_pad,
  len(text),lZ,o6,len(sW),len(kf),len(
  kf),len(text),line_size,data_mode,len(kn),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(ko.encode()),tuple(kg.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kn)),("data_bytes",data_bytes),("lines",
  o6),("encoded_chars",len(sW)),("padding_count",o8),(
  "text_bytes",len(text)))
 return{"total":total,"header":km,"preamble":km,
  "payload":iX,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pb,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o8,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":km,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o8,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o8,"archive_pad_bytes":o8,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(o6,len(sW),o8,lZ)
  ,"trailer_hex":(tuple(kf),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kn),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kn),"main_block":len
  (kn),"file_block":len(kn),"archive_block_bytes":len(
  kn)+len(kf),"dir_offset":len(kn),
  "dir_length":o6,"offsets":(len(kn),),"header_bytes":
  kn,"base32_text":text,"base32_data":payload,"base32_encoded":
  sW}
_B16="0123456789ABCDEF"
k4="0123456789abcdef"
def fu(payload,alphabet_mode,iV,container_mode):
 pairs=[_B16[b>>4]+_B16[b&15]for b in payload]
 if alphabet_mode=="lower":
  sW="".join(p.lower()for p in pairs)
 elif alphabet_mode=="space":
  sW=" ".join(pairs)
 elif alphabet_mode=="colon":
  sW=":".join(pairs)
 elif alphabet_mode=="0x":
  sW="".join("0x"+p for p in pairs)
 else:
  sW="".join(pairs)
 raw=sW.encode()
 return raw,len(raw),0
def bO(sW,alphabet_mode):
 try:
  text=sW.decode("ascii")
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
 alphabet=k4 if alphabet_mode=="lower"else _B16
 if len(text)%2:
  return None
 if any(c not in alphabet for c in text):
  return None
 return bytes(int(text[i:i+2],16)for i in range(0,len(text),2))
def jF(seq,line_size=64,alphabet_mode="primary",iV=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hL(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nX(v))if v else 0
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
  pA=(data_bits+7)//8;data_bytes=dict_bytes+pA
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pA*8-data_bits)).to_bytes(pA,"big")if pA else b""
  else:
   sym=bytes(pA)
  payload=dictionary+sym;byte_pad=pA*8-data_bits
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
  ko=(f"-----begin {member_name}-----")
  kg=(f"-----end {member_name}-----")
 else:
  ko=(f"-----BEGIN {member_name}-----")
  kg=(f"-----END {member_name}-----")
 kn=ko.encode()+eol;kf=kg.encode()+eol
 sW,lZ,o8=fu(payload,alphabet_mode,
  iV,container_mode)
 if line_size:
  lines=[sW[i:i+line_size]for i in range(0,len(sW),line_size)]
 else:
  lines=[sW]if sW else[]
 o6=len(lines)
 rz=container_mode in("no_header_footer","header_footer_excluded")
 mo=b""if rz else kn
 mp=b""if rz else kf;body=b"".join(line+eol for line in lines)
 text=mo+body+mp
 split={"header":0 if rz else 8*len(ko),"header_crlf":0 if
  rz else 8*len(eol),"encoded_data_chars":8*lZ,
  "padding_chars":8*o8,"encoded_line_crlfs":8*len(eol)*o6,
  "footer":0 if rz else 8*len(kg),"footer_crlf":0 if
  rz else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iX=data_bits;km=total-iX;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rz:
   if not raw.startswith(kn):
    ok=False
   raw=raw[len(kn):]
   if not raw.endswith(kf):
    ok=False
   raw=raw[:len(raw)-len(kf)]if kf else raw
  if not eol:
   ix=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=o6:
    ok=False
   ix=b"".join(rows)
  if ix!=sW:
   ok=False
  iW=bO(ix,alphabet_mode)
  if iW is None:
   ok=False;iW=b""
  if iW!=payload:
   ok=False
  if len(iW)!=data_bytes:
   ok=False
  fork=iW
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gc=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gc-wlit*(t+1)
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
 elements=[];element_bases=[];lY=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lY+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lY))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+km/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+km\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pb=((0,n,"base16",data_mode,n,8*len(kn),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(ko,member_name,line_size,alphabet_mode,line_size,
  data_bytes,o6,len(kn),len(sW),o8,byte_pad,
  len(text),lZ,o6,len(sW),len(kf),len(
  kf),len(text),line_size,data_mode,len(kn),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(ko.encode()),tuple(kg.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kn)),("data_bytes",data_bytes),("lines",
  o6),("encoded_chars",len(sW)),("padding_count",o8),(
  "text_bytes",len(text)))
 return{"total":total,"header":km,"preamble":km,
  "payload":iX,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pb,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o8,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":km,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o8,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o8,"archive_pad_bytes":o8,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(o6,len(sW),o8,lZ)
  ,"trailer_hex":(tuple(kf),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kn),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kn),"main_block":len
  (kn),"file_block":len(kn),"archive_block_bytes":len(
  kn)+len(kf),"dir_offset":len(kn),
  "dir_length":o6,"offsets":(len(kn),),"header_bytes":
  kn,"base16_text":text,"base16_data":payload,"base16_encoded":
  sW}
def fB(payload,alphabet_mode):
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
def fA(payload,alphabet_mode,iV,container_mode):
 groups=fB(payload,alphabet_mode)
 if alphabet_mode=="space":
  sW=b" ".join(groups)
 else:
  sW=b"".join(groups)
 return sW,len(sW),0
def bU(sW,alphabet_mode):
 try:
  text=sW.decode("ascii")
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
   if fB(raw,"primary")[0].decode()!=group:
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
def jL(seq,line_size=64,alphabet_mode="primary",iV=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hL(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nX(v))if v else 0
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
  pA=(data_bits+7)//8;data_bytes=dict_bytes+pA
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pA*8-data_bits)).to_bytes(pA,"big")if pA else b""
  else:
   sym=bytes(pA)
  payload=dictionary+sym;byte_pad=pA*8-data_bits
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
  ko=(f"-----begin {member_name}-----")
  kg=(f"-----end {member_name}-----")
 else:
  ko=(f"-----BEGIN {member_name}-----")
  kg=(f"-----END {member_name}-----")
 if alphabet_mode=="adobe":
  ko="<~";kg="~>"
 kn=ko.encode()+eol;kf=kg.encode()+eol
 sW,lZ,o8=fA(payload,alphabet_mode,
  iV,container_mode)
 if line_size:
  lines=[sW[i:i+line_size]for i in range(0,len(sW),line_size)]
 else:
  lines=[sW]if sW else[]
 o6=len(lines)
 rz=container_mode in("no_header_footer","header_footer_excluded")
 mo=b""if rz else kn
 mp=b""if rz else kf;body=b"".join(line+eol for line in lines)
 text=mo+body+mp
 split={"header":0 if rz else 8*len(ko),"header_crlf":0 if
  rz else 8*len(eol),"encoded_data_chars":8*lZ,
  "padding_chars":8*o8,"encoded_line_crlfs":8*len(eol)*o6,
  "footer":0 if rz else 8*len(kg),"footer_crlf":0 if
  rz else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iX=data_bits;km=total-iX;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rz:
   if not raw.startswith(kn):
    ok=False
   raw=raw[len(kn):]
   if not raw.endswith(kf):
    ok=False
   raw=raw[:len(raw)-len(kf)]if kf else raw
  if not eol:
   ix=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=o6:
    ok=False
   ix=b"".join(rows)
  if ix!=sW:
   ok=False
  iW=bU(ix,alphabet_mode)
  if iW is None:
   ok=False;iW=b""
  if iW!=payload:
   ok=False
  if len(iW)!=data_bytes:
   ok=False
  fork=iW
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gc=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gc-wlit*(t+1)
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
 elements=[];element_bases=[];lY=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lY+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lY))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+km/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+km\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pb=((0,n,"base85",data_mode,n,8*len(kn),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(ko,member_name,line_size,alphabet_mode,line_size,
  data_bytes,o6,len(kn),len(sW),o8,byte_pad,
  len(text),lZ,o6,len(sW),len(kf),len(
  kf),len(text),line_size,data_mode,len(kn),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(ko.encode()),tuple(kg.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kn)),("data_bytes",data_bytes),("lines",
  o6),("encoded_chars",len(sW)),("padding_count",o8),(
  "text_bytes",len(text)))
 return{"total":total,"header":km,"preamble":km,
  "payload":iX,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pb,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o8,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":km,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o8,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o8,"archive_pad_bytes":o8,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(o6,len(sW),o8,lZ)
  ,"trailer_hex":(tuple(kf),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kn),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kn),"main_block":len
  (kn),"file_block":len(kn),"archive_block_bytes":len(
  kn)+len(kf),"dir_offset":len(kn),
  "dir_length":o6,"offsets":(len(kn),),"header_bytes":
  kn,"base85_text":text,"base85_data":payload,"base85_encoded":
  sW}
p1=("123456789ABCDEFGHJKLMNPQRSTUVWXYZ""abcdefghijkmnopqrstuvwxyz")
jh=("123456789abcdefghijkmnopqrstuvwxyz"
 "ABCDEFGHJKLMNPQRSTUVWXYZ")
ji=("rpshnaf39wBUDNEGHJKLM4PQRST7VWXYZ2bcde"
 "Cg65jkm8oFqi1tuvAxyz")
def dS(alphabet_mode):
 if alphabet_mode=="flickr":
  return jh
 if alphabet_mode=="ripple":
  return ji
 return p1
def fx(payload,alphabet_mode,iV,container_mode):
 alpha=dS(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,58);digits.append(alpha[rem])
 kU="".join(reversed(digits));sW=alpha[0]*zeros+kU
 if alphabet_mode=="space":
  groups=[sW[i:i+8]for i in range(0,len(sW),8)];sW=" ".join(groups)
 raw=sW.encode()
 return raw,len(raw)-zeros,zeros
def bR(sW,alphabet_mode):
 try:
  text=sW.decode("ascii")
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
 alpha=dS(alphabet_mode)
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
def jI(seq,line_size=64,alphabet_mode="primary",iV=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hL(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nX(v))if v else 0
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
  pA=(data_bits+7)//8;data_bytes=dict_bytes+pA
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pA*8-data_bits)).to_bytes(pA,"big")if pA else b""
  else:
   sym=bytes(pA)
  payload=dictionary+sym;byte_pad=pA*8-data_bits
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
  ko=(f"-----begin {member_name}-----")
  kg=(f"-----end {member_name}-----")
 else:
  ko=(f"-----BEGIN {member_name}-----")
  kg=(f"-----END {member_name}-----")
 kn=ko.encode()+eol;kf=kg.encode()+eol
 sW,lZ,o8=fx(payload,alphabet_mode,
  iV,container_mode)
 if line_size:
  lines=[sW[i:i+line_size]for i in range(0,len(sW),line_size)]
 else:
  lines=[sW]if sW else[]
 o6=len(lines)
 rz=container_mode in("no_header_footer","header_footer_excluded")
 mo=b""if rz else kn
 mp=b""if rz else kf;body=b"".join(line+eol for line in lines)
 text=mo+body+mp
 split={"header":0 if rz else 8*len(ko),"header_crlf":0 if
  rz else 8*len(eol),"encoded_data_chars":8*lZ,
  "padding_chars":8*o8,"encoded_line_crlfs":8*len(eol)*o6,
  "footer":0 if rz else 8*len(kg),"footer_crlf":0 if
  rz else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iX=data_bits;km=total-iX;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rz:
   if not raw.startswith(kn):
    ok=False
   raw=raw[len(kn):]
   if not raw.endswith(kf):
    ok=False
   raw=raw[:len(raw)-len(kf)]if kf else raw
  if not eol:
   ix=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=o6:
    ok=False
   ix=b"".join(rows)
  if ix!=sW:
   ok=False
  iW=bR(ix,alphabet_mode)
  if iW is None:
   ok=False;iW=b""
  if iW!=payload:
   ok=False
  if len(iW)!=data_bytes:
   ok=False
  fork=iW
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gc=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gc-wlit*(t+1)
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
 elements=[];element_bases=[];lY=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lY+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lY))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+km/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+km\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pb=((0,n,"base58",data_mode,n,8*len(kn),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(ko,member_name,line_size,alphabet_mode,line_size,
  data_bytes,o6,len(kn),len(sW),o8,byte_pad,
  len(text),lZ,o6,len(sW),len(kf),len(
  kf),len(text),line_size,data_mode,len(kn),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(ko.encode()),tuple(kg.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kn)),("data_bytes",data_bytes),("lines",
  o6),("encoded_chars",len(sW)),("padding_count",o8),(
  "text_bytes",len(text)))
 return{"total":total,"header":km,"preamble":km,
  "payload":iX,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pb,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o8,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":km,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o8,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o8,"archive_pad_bytes":o8,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(o6,len(sW),o8,lZ)
  ,"trailer_hex":(tuple(kf),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kn),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kn),"main_block":len
  (kn),"file_block":len(kn),"archive_block_bytes":len(
  kn)+len(kf),"dir_offset":len(kn),
  "dir_length":o6,"offsets":(len(kn),),"header_bytes":
  kn,"base58_text":text,"base58_data":payload,"base58_encoded":
  sW}
hs=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz")
k7=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789")
k6=("abcdefghijklmnopqrstuvwxyz"
 "ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789")
def dT(alphabet_mode):
 if alphabet_mode=="upper":
  return k7
 if alphabet_mode=="lower":
  return k6
 return hs
def fy(payload,alphabet_mode,iV,container_mode):
 alpha=dT(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,62);digits.append(alpha[rem])
 kU="".join(reversed(digits));sW=alpha[0]*zeros+kU
 if alphabet_mode=="space":
  groups=[sW[i:i+8]for i in range(0,len(sW),8)];sW=" ".join(groups)
 raw=sW.encode()
 return raw,len(raw)-zeros,zeros
def bS(sW,alphabet_mode):
 try:
  text=sW.decode("ascii")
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
 alpha=dT(alphabet_mode)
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
def jJ(seq,line_size=64,alphabet_mode="primary",iV=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hL(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nX(v))if v else 0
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
  pA=(data_bits+7)//8;data_bytes=dict_bytes+pA
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pA*8-data_bits)).to_bytes(pA,"big")if pA else b""
  else:
   sym=bytes(pA)
  payload=dictionary+sym;byte_pad=pA*8-data_bits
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
  ko=(f"-----begin {member_name}-----")
  kg=(f"-----end {member_name}-----")
 else:
  ko=(f"-----BEGIN {member_name}-----")
  kg=(f"-----END {member_name}-----")
 kn=ko.encode()+eol;kf=kg.encode()+eol
 sW,lZ,o8=fy(payload,alphabet_mode,
  iV,container_mode)
 if line_size:
  lines=[sW[i:i+line_size]for i in range(0,len(sW),line_size)]
 else:
  lines=[sW]if sW else[]
 o6=len(lines)
 rz=container_mode in("no_header_footer","header_footer_excluded")
 mo=b""if rz else kn
 mp=b""if rz else kf;body=b"".join(line+eol for line in lines)
 text=mo+body+mp
 split={"header":0 if rz else 8*len(ko),"header_crlf":0 if
  rz else 8*len(eol),"encoded_data_chars":8*lZ,
  "padding_chars":8*o8,"encoded_line_crlfs":8*len(eol)*o6,
  "footer":0 if rz else 8*len(kg),"footer_crlf":0 if
  rz else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iX=data_bits;km=total-iX;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rz:
   if not raw.startswith(kn):
    ok=False
   raw=raw[len(kn):]
   if not raw.endswith(kf):
    ok=False
   raw=raw[:len(raw)-len(kf)]if kf else raw
  if not eol:
   ix=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=o6:
    ok=False
   ix=b"".join(rows)
  if ix!=sW:
   ok=False
  iW=bS(ix,alphabet_mode)
  if iW is None:
   ok=False;iW=b""
  if iW!=payload:
   ok=False
  if len(iW)!=data_bytes:
   ok=False
  fork=iW
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gc=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gc-wlit*(t+1)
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
 elements=[];element_bases=[];lY=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lY+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lY))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+km/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+km\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pb=((0,n,"base62",data_mode,n,8*len(kn),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(ko,member_name,line_size,alphabet_mode,line_size,
  data_bytes,o6,len(kn),len(sW),o8,byte_pad,
  len(text),lZ,o6,len(sW),len(kf),len(
  kf),len(text),line_size,data_mode,len(kn),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(ko.encode()),tuple(kg.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kn)),("data_bytes",data_bytes),("lines",
  o6),("encoded_chars",len(sW)),("padding_count",o8),(
  "text_bytes",len(text)))
 return{"total":total,"header":km,"preamble":km,
  "payload":iX,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pb,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o8,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":km,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o8,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o8,"archive_pad_bytes":o8,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(o6,len(sW),o8,lZ)
  ,"trailer_hex":(tuple(kf),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kn),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kn),"main_block":len
  (kn),"file_block":len(kn),"archive_block_bytes":len(
  kn)+len(kf),"dir_offset":len(kn),
  "dir_length":o6,"offsets":(len(kn),),"header_bytes":
  kn,"base62_text":text,"base62_data":payload,"base62_encoded":
  sW}
k5=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"" $%*+-./:")
def fw(payload,alphabet_mode,iV,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 chars=[];i=0
 while i+1<len(data):
  value=data[i]*256+data[i+1];digits=[value%45,(value//45)%45,value//2025]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(k5[d]for d in digits);i+=2
 mq=len(chars);i5=0
 if i<len(data):
  digits=[data[i]%45,data[i]//45]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(k5[d]for d in digits);i5=2
 sW="".join(chars)
 if alphabet_mode=="space":
  groups=[sW[j:j+8]for j in range(0,len(sW),8)];sW=" ".join(groups)
  if groups:
   mq+=len(groups)-1
 raw=sW.encode()
 return raw,mq,i5
def bQ(sW,alphabet_mode):
 try:
  text=sW.decode("ascii")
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
 if any(c not in k5 for c in text):
  return None
 if len(text)%3==1:
  return None
 idx=[k5.index(c)for c in text];raw=bytearray()
 qY=len(idx)-(2 if len(idx)%3==2 else 0)
 for j in range(0,qY,3):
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
def jH(seq,line_size=64,alphabet_mode="primary",iV=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hL(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nX(v))if v else 0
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
  pA=(data_bits+7)//8;data_bytes=dict_bytes+pA
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pA*8-data_bits)).to_bytes(pA,"big")if pA else b""
  else:
   sym=bytes(pA)
  payload=dictionary+sym;byte_pad=pA*8-data_bits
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
  ko=(f"-----begin {member_name}-----")
  kg=(f"-----end {member_name}-----")
 else:
  ko=(f"-----BEGIN {member_name}-----")
  kg=(f"-----END {member_name}-----")
 kn=ko.encode()+eol;kf=kg.encode()+eol
 sW,lZ,o8=fw(payload,alphabet_mode,
  iV,container_mode)
 if line_size:
  lines=[sW[i:i+line_size]for i in range(0,len(sW),line_size)]
 else:
  lines=[sW]if sW else[]
 o6=len(lines)
 rz=container_mode in("no_header_footer","header_footer_excluded")
 mo=b""if rz else kn
 mp=b""if rz else kf;body=b"".join(line+eol for line in lines)
 text=mo+body+mp
 split={"header":0 if rz else 8*len(ko),"header_crlf":0 if
  rz else 8*len(eol),"full_pair_chars":8*lZ,
  "final_single_byte_chars":8*o8,"encoded_line_crlfs":8*len(eol)*
  o6,"footer":0 if rz else 8*len(kg),"footer_crlf":
  0 if rz else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iX=data_bits;km=total-iX;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rz:
   if not raw.startswith(kn):
    ok=False
   raw=raw[len(kn):]
   if not raw.endswith(kf):
    ok=False
   raw=raw[:len(raw)-len(kf)]if kf else raw
  if not eol:
   ix=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=o6:
    ok=False
   ix=b"".join(rows)
  if ix!=sW:
   ok=False
  iW=bQ(ix,alphabet_mode)
  if iW is None:
   ok=False;iW=b""
  if iW!=payload:
   ok=False
  if len(iW)!=data_bytes:
   ok=False
  fork=iW
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gc=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gc-wlit*(t+1)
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
 elements=[];element_bases=[];lY=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lY+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lY))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+km/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+km\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pb=((0,n,"base45",data_mode,n,8*len(kn),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(ko,member_name,line_size,alphabet_mode,line_size,
  data_bytes,o6,len(kn),len(sW),o8,byte_pad,
  len(text),lZ,o6,sW.count(b" "),len(kf),len
  (kf),len(text),line_size,data_mode,len(kn),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(ko.encode()),tuple(kg.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kn)),("data_bytes",data_bytes),("lines",
  o6),("encoded_chars",len(sW)),("final_single_byte_chars",
  o8),("space_chars",sW.count(b" ")),("text_bytes",len(text))
  )
 return{"total":total,"header":km,"preamble":km,
  "payload":iX,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pb,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o8,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":km,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o8,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o8,"archive_pad_bytes":o8,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(o6,len(sW),o8,lZ)
  ,"trailer_hex":(tuple(kf),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kn),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kn),"main_block":len
  (kn),"file_block":len(kn),"archive_block_bytes":len(
  kn)+len(kf),"dir_offset":len(kn),
  "dir_length":o6,"offsets":(len(kn),),"header_bytes":
  kn,"base45_text":text,"space_chars":sW.count(b" "),
  "base45_data":payload,"base45_encoded":sW}
lc=("0123456789abcdefghijklmnopqrstu"
 "vwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ"".-:+=^!/*?&<>()[]{}@%$#")
def jz(payload,alphabet_mode,iV,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 o8=(-len(data))%4;padded=data+bytes(o8);chars=[]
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
  chars.extend(lc[d]for d in digits)
 sW="".join(chars)
 if alphabet_mode=="space":
  groups=[sW[j:j+8]for j in range(0,len(sW),8)];sW=" ".join(groups)
 raw=sW.encode()
 return raw,len(raw),o8
def cG(sW,alphabet_mode):
 try:
  text=sW.decode("ascii")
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
 if any(c not in lc for c in text):
  return None
 if len(text)%5!=0:
  return None
 idx=[lc.index(c)for c in text];raw=bytearray()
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
def sq(seq,line_size=64,alphabet_mode="primary",iV=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hL(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nX(v))if v else 0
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
  pA=(data_bits+7)//8;data_bytes=dict_bytes+pA
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pA*8-data_bits)).to_bytes(pA,"big")if pA else b""
  else:
   sym=bytes(pA)
  payload=dictionary+sym;byte_pad=pA*8-data_bits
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
  ko=(f"-----begin {member_name}-----")
  kg=(f"-----end {member_name}-----")
 else:
  ko=(f"-----BEGIN {member_name}-----")
  kg=(f"-----END {member_name}-----")
 kn=ko.encode()+eol;kf=kg.encode()+eol
 sW,lZ,o8=jz(payload,alphabet_mode,
  iV,container_mode)
 if line_size:
  lines=[sW[i:i+line_size]for i in range(0,len(sW),line_size)]
 else:
  lines=[sW]if sW else[]
 o6=len(lines)
 rz=container_mode in("no_header_footer","header_footer_excluded")
 mo=b""if rz else kn
 mp=b""if rz else kf;body=b"".join(line+eol for line in lines)
 text=mo+body+mp
 split={"header":0 if rz else 8*len(ko),"header_crlf":0 if
  rz else 8*len(eol),"encoded_chars":8*lZ,
  "encoded_line_crlfs":8*len(eol)*o6,"footer":0 if rz else 8
  *len(kg),"footer_crlf":0 if rz else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iX=data_bits;km=total-iX;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rz:
   if not raw.startswith(kn):
    ok=False
   raw=raw[len(kn):]
   if not raw.endswith(kf):
    ok=False
   raw=raw[:len(raw)-len(kf)]if kf else raw
  if not eol:
   ix=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=o6:
    ok=False
   ix=b"".join(rows)
  if ix!=sW:
   ok=False
  iW=cG(ix,alphabet_mode)
  if iW is None:
   ok=False;iW=b""
  ma=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iW)<ma:
   ok=False
  if any(iW[ma:]):
   ok=False
  iW=iW[:ma]
  if alphabet_mode=="check":
   if len(iW)<4:
    ok=False;iW=b""
   else:
    body,chk=(iW[:-4],iW[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iW=body
  if iW!=payload:
   ok=False
  if len(iW)!=data_bytes:
   ok=False
  fork=iW
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gc=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gc-wlit*(t+1)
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
 elements=[];element_bases=[];lY=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lY+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lY))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+km/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+km\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pb=((0,n,"z85",data_mode,n,8*len(kn),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(ko,member_name,line_size,alphabet_mode,line_size,
  data_bytes,o6,len(kn),len(sW),o8,byte_pad,
  len(text),lZ,o6,sW.count(b" "),len(kf),len
  (kf),len(text),line_size,data_mode,len(kn),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(ko.encode()),tuple(kg.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kn)),("data_bytes",data_bytes),("lines",
  o6),("encoded_chars",len(sW)),("zero_pad_bytes",o8),
  ("space_chars",sW.count(b" ")),("text_bytes",len(text)))
 return{"total":total,"header":km,"preamble":km,
  "payload":iX,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pb,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o8,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":km,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o8,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o8,"archive_pad_bytes":o8,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(o6,len(sW),o8,lZ)
  ,"trailer_hex":(tuple(kf),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kn),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kn),"main_block":len
  (kn),"file_block":len(kn),"archive_block_bytes":len(
  kn)+len(kf),"dir_offset":len(kn),
  "dir_length":o6,"offsets":(len(kn),),"header_bytes":
  kn,"z85_text":text,"space_chars":sW.count(b" "),
  "z85_data":payload,"z85_encoded":sW}
gi=("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789!#$%&()*+,./:;<=>?""@[]^_`{|}~\"")
def gl(mode):
 if mode=="rev_alpha":
  return gi[::-1]
 return gi
def cP(data,mode):
 alpha=gl(mode);b=0;n=0;c13=0;c14=0;pairs=0;chars=[]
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
def fC(payload,alphabet_mode,iV,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 sW,stats=cP(data,alphabet_mode)
 if alphabet_mode=="space":
  groups=[sW[j:j+8]for j in range(0,len(sW),8)];sW=" ".join(groups)
 raw=sW.encode()
 return raw,len(raw),stats
def bV(sW,alphabet_mode):
 try:
  text=sW.decode("ascii")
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
 alpha=gl(alphabet_mode)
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
def jM(seq,line_size=64,alphabet_mode="primary",iV=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hL(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nX(v))if v else 0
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
  pA=(data_bits+7)//8;data_bytes=dict_bytes+pA
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pA*8-data_bits)).to_bytes(pA,"big")if pA else b""
  else:
   sym=bytes(pA)
  payload=dictionary+sym;byte_pad=pA*8-data_bits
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
  ko=(f"-----begin {member_name}-----")
  kg=(f"-----end {member_name}-----")
 else:
  ko=(f"-----BEGIN {member_name}-----")
  kg=(f"-----END {member_name}-----")
 kn=ko.encode()+eol;kf=kg.encode()+eol
 sW,lZ,stats=fC(payload,alphabet_mode,
  iV,container_mode)
 (sF,sG,pair_count,final_n,final_b,o8)=stats
 if line_size:
  lines=[sW[i:i+line_size]for i in range(0,len(sW),line_size)]
 else:
  lines=[sW]if sW else[]
 o6=len(lines)
 rz=container_mode in("no_header_footer","header_footer_excluded")
 mo=b""if rz else kn
 mp=b""if rz else kf;body=b"".join(line+eol for line in lines)
 text=mo+body+mp
 split={"header":0 if rz else 8*len(ko),"header_crlf":0 if
  rz else 8*len(eol),"encoded_chars":8*lZ,
  "encoded_line_crlfs":8*len(eol)*o6,"footer":0 if rz else 8
  *len(kg),"footer_crlf":0 if rz else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iX=data_bits;km=total-iX;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rz:
   if not raw.startswith(kn):
    ok=False
   raw=raw[len(kn):]
   if not raw.endswith(kf):
    ok=False
   raw=raw[:len(raw)-len(kf)]if kf else raw
  if not eol:
   ix=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=o6:
    ok=False
   ix=b"".join(rows)
  if ix!=sW:
   ok=False
  iW=bV(ix,alphabet_mode)
  if iW is None:
   ok=False;iW=b""
  ma=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iW)!=ma:
   ok=False
  if alphabet_mode=="check":
   if len(iW)<4:
    ok=False;iW=b""
   else:
    body,chk=(iW[:-4],iW[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iW=body
  if iW!=payload:
   ok=False
  if len(iW)!=data_bytes:
   ok=False
  fork=iW
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gc=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gc-wlit*(t+1)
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
 elements=[];element_bases=[];lY=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lY+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lY))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+km/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+km\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pb=((0,n,"base91",data_mode,n,8*len(kn),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(ko,member_name,line_size,alphabet_mode,line_size,
  data_bytes,o6,len(kn),len(sW),o8,byte_pad,
  len(text),lZ,o6,sW.count(b" "),len(kf),len
  (kf),len(text),line_size,data_mode,len(kn),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(ko.encode()),tuple(kg.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kn)),("data_bytes",data_bytes),("lines",
  o6),("encoded_chars",len(sW)),("final_flush_chars",
  o8),("space_chars",sW.count(b" ")),("text_bytes",len(text))
  ,("chunk13_count",sF),("chunk14_count",sG),("pair_count",
  pair_count),("final_n",final_n),("final_b",final_b))
 return{"total":total,"header":km,"preamble":km,
  "payload":iX,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pb,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o8,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":km,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o8,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o8,"archive_pad_bytes":o8,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(o6,len(sW),o8,lZ)
  ,"trailer_hex":(tuple(kf),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kn),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kn),"main_block":len
  (kn),"file_block":len(kn),"archive_block_bytes":len(
  kn)+len(kf),"dir_offset":len(kn),
  "dir_length":o6,"offsets":(len(kn),),"header_bytes":
  kn,"base91_text":text,"space_chars":sW.count(b" "),
  "base91_data":payload,"base91_encoded":sW}
def jv(data,i,cur,limit,mode):
 b=data[i]
 if b in(32,9):
  if mode=="escape_ws"or i==len(data)-1:
   return 3
  nxt=jv(data,i+1,cur+1,limit,mode)
  return 3 if cur+1+nxt>limit else 1
 if(33<=b<=60 or 62<=b<=126)and not(mode=="escape_dot_dash"and b in(46,45
  )):
  return 1
 return 3
def nL(data,i,cur,limit,mode):
 b=data[i];ln=jv(data,i,cur,limit,mode)
 if ln==1:
  kind="litws"if b in(32,9)else"literal"
  return bytes([b]),kind
 fmt="=%02x"if mode=="lower_hex"else"=%02X";kind="escws"if b in(32,9)else"escaped"
 return(fmt%b).encode(),kind
def fL(data,mode,line_size,eol):
 limit=line_size-1 if line_size else 10**9;lines=[];cur=bytearray()
 counts={"literal":0,"escaped":0,"litws":0,"escws":0}
 for i in range(len(data)):
  while True:
   tok,kind=nL(data,i,len(cur),limit,mode)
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
def ly(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return fL(data,alphabet_mode,line_size,eol)
def eJ(body,mode,line_size,eol,oJ):
 if not body:
  return b""if not oJ else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(oJ):
   return None
  qC=[]
  for j,row in enumerate(rows):
   if line_size and len(row)>line_size:
    return None
   if j<len(rows)-1:
    if not row.endswith(b"="):
     return None
    sK=row[:-1]
   else:
    sK=row
   if sK[-1:]in(b" ",b"\t"):
    return None
   qC.append(sK)
 else:
  qC=[];pos=0
  for j,ln in enumerate(oJ):
   sK=body[pos:pos+ln]
   if len(sK)!=ln:
    return None
   pos+=ln
   if j<len(oJ)-1:
    if body[pos:pos+1]!=b"=":
     return None
    pos+=1
   if sK[-1:]in(b" ",b"\t"):
    return None
   qC.append(sK)
  if pos!=len(body):
   return None
 if[len(c)for c in qC]!=oJ:
  return None
 text=b"".join(qC)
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
 back=bytes(out);again,_c,_s,_l=fL(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def tE(seq,line_size=76,alphabet_mode="primary",iV=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hL(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nX(v))if v else 0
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
  pA=(data_bits+7)//8;data_bytes=dict_bytes+pA
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pA*8-data_bits)).to_bytes(pA,"big")if pA else b""
  else:
   sym=bytes(pA)
  payload=dictionary+sym;byte_pad=pA*8-data_bits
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
  ko=(f"-----begin {member_name}-----")
  kg=(f"-----end {member_name}-----")
 else:
  ko=(f"-----BEGIN {member_name}-----")
  kg=(f"-----END {member_name}-----")
 kn=ko.encode()+eol;kf=kg.encode()+eol
 sW,lZ,stats,lines=ly(payload,alphabet_mode,
  line_size,eol)
 (oL,oo,kx,j6,o8,lj,
  max_line_len,mean_line_len)=stats
 o6=len(lines)
 rz=container_mode in("no_header_footer","header_footer_excluded")
 mo=b""if rz else kn
 mp=b""if rz else kf;body=sW+(eol if lines else b"")
 text=mo+body+mp
 split={"header":0 if rz else 8*len(ko),"header_crlf":0 if
  rz else 8*len(eol),"literal_chars":8*oL,"escaped_triplets"
  :24*oo,"literal_space_tab":8*kx,"escaped_space_tab":24*
  j6,"soft_breaks":8*o8,"soft_break_crlfs":8*len(eol)*
  o8,"final_crlf":8*len(eol)if lines else 0,"footer":0 if rz
  else 8*len(kg),"footer_crlf":0 if rz else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iX=data_bits;km=total-iX;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rz:
   if not raw.startswith(kn):
    ok=False
   raw=raw[len(kn):]
   if not raw.endswith(kf):
    ok=False
   raw=raw[:len(raw)-len(kf)]if kf else raw
  ix=raw
  if ix!=body:
   ok=False
  iW=eJ(ix,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if iW is None:
   ok=False;iW=b""
  ma=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iW)!=ma:
   ok=False
  if alphabet_mode=="check":
   if len(iW)<4:
    ok=False;iW=b""
   else:
    body,chk=(iW[:-4],iW[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iW=body
  if iW!=payload:
   ok=False
  if len(iW)!=data_bytes:
   ok=False
  fork=iW
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gc=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gc-wlit*(t+1)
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
 elements=[];element_bases=[];lY=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lY+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lY))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+km/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+km\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pb=((0,n,"qp",data_mode,n,8*len(kn),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(ko,member_name,line_size,alphabet_mode,line_size,
  data_bytes,o6,len(kn),lZ,o8,byte_pad,len
  (text),lZ,o6,kx,len(kf),len(
  kf),len(text),line_size,data_mode,len(kn),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(ko.encode()),tuple(kg.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kn)),("data_bytes",data_bytes),("lines",
  o6),("encoded_chars",lZ),("soft_breaks",o8),(
  "literal_space_tab",kx),("text_bytes",len(text)),(
  "literal_count",oL),("escaped_count",oo),(
  "escaped_space_tab",j6),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":km,"preamble":km,
  "payload":iX,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pb,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o8,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":km,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o8,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o8,"archive_pad_bytes":o8,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(o6,lZ,o8,lZ),
  "trailer_hex":(tuple(kf),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kn),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kn),"main_block":len
  (kn),"file_block":len(kn),"archive_block_bytes":len(
  kn)+len(kf),"dir_offset":len(kn),
  "dir_length":o6,"offsets":(len(kn),),"header_bytes":
  kn,"qp_text":text,"space_chars":kx,"qp_data":payload,
  "qp_encoded":sW}
k9=set(b"ABCDEFGHIJKLMNOPQRSTUVWXYZ"b"abcdefghijklmnopqrstuvwxyz"
 b"0123456789-._~")
p4=set(b"!$&'()*+,;=")
def hG(byte,mode):
 if mode=="escape_tilde"and byte==126:
  return False
 if byte in k9:
  return True
 if mode=="subdelims"and byte in p4:
  return True
 if mode=="path"and byte in(47,58):
  return True
 return False
def lx(byte,mode):
 if mode=="form_plus"and byte==32:
  return b"+","plus"
 if hG(byte,mode):
  return bytes([byte]),"literal"
 fmt="%%%02x"if mode=="lower_hex"else"%%%02X"
 return(fmt%byte).encode(),"escaped"
def eI(data,mode,line_size,eol):
 lines=[];cur=bytearray();counts={"literal":0,"escaped":0,"space":0,"plus":0}
 for byte in data:
  tok,kind=lx(byte,mode)
  if line_size and cur and len(cur)+len(tok)>line_size:
   lines.append(bytes(cur));cur=bytearray()
  cur+=tok;counts[kind]+=1
  if kind=="plus":
   counts["literal"]+=1
  if byte==32:
   counts["space"]+=1
 if cur:
  lines.append(bytes(cur))
 o8=len(lines)-1 if lines else 0;body=eol.join(lines)
 encoded_chars=sum(len(r)for r in lines);phys=[len(r)for r in lines]
 stats=(counts["literal"],counts["escaped"],counts["space"],counts["plus"
  ],o8,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def ju(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return eI(data,alphabet_mode,line_size,eol)
def d0(body,mode,line_size,eol,oJ):
 if not body:
  return b""if not oJ else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(oJ):
   return None
  qC=rows
 else:
  qC=[];pos=0
  for ln in oJ:
   sK=body[pos:pos+ln]
   if len(sK)!=ln:
    return None
   pos+=ln;qC.append(sK)
  if pos!=len(body):
   return None
 if[len(c)for c in qC]!=oJ:
  return None
 for row in qC:
  if line_size and len(row)>line_size:
   return None
  if row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qC)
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
  elif hG(c,mode):
   out.append(c);i+=1
  else:
   return None
 back=bytes(out);again,_c,_s,_l=eI(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def rL(seq,line_size=64,alphabet_mode="primary",iV=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hL(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nX(v))if v else 0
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
  pA=(data_bits+7)//8;data_bytes=dict_bytes+pA
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pA*8-data_bits)).to_bytes(pA,"big")if pA else b""
  else:
   sym=bytes(pA)
  payload=dictionary+sym;byte_pad=pA*8-data_bits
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
  ko=(f"-----begin {member_name}-----")
  kg=(f"-----end {member_name}-----")
 else:
  ko=(f"-----BEGIN {member_name}-----")
  kg=(f"-----END {member_name}-----")
 kn=ko.encode()+eol;kf=kg.encode()+eol
 sW,lZ,stats,lines=ju(payload,alphabet_mode,
  line_size,eol)
 (oL,oo,kx,j6,o8,lj,
  max_line_len,mean_line_len)=stats
 o6=len(lines)
 rz=container_mode in("no_header_footer","header_footer_excluded")
 mo=b""if rz else kn
 mp=b""if rz else kf;body=sW+(eol if lines else b"")
 text=mo+body+mp
 split={"header":0 if rz else 8*len(ko),"header_crlf":0 if
  rz else 8*len(eol),"literal_chars":8*oL,"percent_triplets"
  :24*oo,"line_crlfs":8*len(eol)*o8,"final_crlf":8*len(eol)
  if lines else 0,"footer":0 if rz else 8*len(kg),
  "footer_crlf":0 if rz else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iX=data_bits;km=total-iX;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rz:
   if not raw.startswith(kn):
    ok=False
   raw=raw[len(kn):]
   if not raw.endswith(kf):
    ok=False
   raw=raw[:len(raw)-len(kf)]if kf else raw
  ix=raw
  if ix!=body:
   ok=False
  iW=d0(ix,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if iW is None:
   ok=False;iW=b""
  ma=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iW)!=ma:
   ok=False
  if alphabet_mode=="check":
   if len(iW)<4:
    ok=False;iW=b""
   else:
    body,chk=(iW[:-4],iW[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iW=body
  if iW!=payload:
   ok=False
  if len(iW)!=data_bytes:
   ok=False
  fork=iW
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gc=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gc-wlit*(t+1)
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
 elements=[];element_bases=[];lY=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lY+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lY))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+km/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+km\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pb=((0,n,"pct",data_mode,n,8*len(kn),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(ko,member_name,line_size,alphabet_mode,line_size,
  data_bytes,o6,len(kn),lZ,o8,byte_pad,len
  (text),lZ,o6,kx,len(kf),len(
  kf),len(text),line_size,data_mode,len(kn),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(ko.encode()),tuple(kg.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kn)),("data_bytes",data_bytes),("lines",
  o6),("encoded_chars",lZ),("line_breaks",o8),(
  "space_count",kx),("text_bytes",len(text)),("literal_count",
  oL),("escaped_count",oo),("plus_count",j6),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len))
 return{"total":total,"header":km,"preamble":km,
  "payload":iX,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pb,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o8,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":km,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o8,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o8,"archive_pad_bytes":o8,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(o6,lZ,o8,lZ),
  "trailer_hex":(tuple(kf),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kn),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kn),"main_block":len
  (kn),"file_block":len(kn),"archive_block_bytes":len(
  kn)+len(kf),"dir_offset":len(kn),
  "dir_length":o6,"offsets":(len(kn),),"header_bytes":
  kn,"pct_text":text,"space_chars":kx,"pct_data":
  payload,"pct_encoded":sW}
def hJ(mode):
 if mode=="offset0200":
  return 0x200
 if mode=="basic":
  return 0
 return 0x100
def hI(data,mode):
 offset=hJ(mode)
 return"".join(chr(offset+byte)for byte in data)
def fK(data,mode):
 mapped=hI(data,mode)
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
def d4(data,mode,line_size,eol):
 raw=fK(data,mode);mapped=hI(data,mode)
 basic=sum(1 for ch in mapped if ord(ch)<128);rB=len(mapped)-basic
 s8=raw.count(b"-");iz=raw.find(b"-")
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 o8=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(basic,rB,s8,iz,o8,encoded_chars,max(
  phys)if phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def hH(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return d4(data,alphabet_mode,line_size,eol)
def di(body,mode,line_size,eol,oJ):
 if not body:
  return b""if not oJ else None
 qC=[];pos=0
 for idx,ln in enumerate(oJ):
  sK=body[pos:pos+ln]
  if len(sK)!=ln:
   return None
  pos+=ln;qC.append(sK)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qC:
  if line_size and len(row)>line_size:
   return None
  if mode!="basic"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qC)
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
 offset=hJ(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=d4(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def pf(seq,line_size=64,alphabet_mode="primary",iV=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hL(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nX(v))if v else 0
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
  pA=(data_bits+7)//8;data_bytes=dict_bytes+pA
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pA*8-data_bits)).to_bytes(pA,"big")if pA else b""
  else:
   sym=bytes(pA)
  payload=dictionary+sym;byte_pad=pA*8-data_bits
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
  ko=(f"-----begin {member_name}-----")
  kg=(f"-----end {member_name}-----")
 else:
  ko=(f"-----BEGIN {member_name}-----")
  kg=(f"-----END {member_name}-----")
 kn=ko.encode()+eol;kf=kg.encode()+eol
 sW,lZ,stats,lines=hH(payload,alphabet_mode,
  line_size,eol)
 (oL,oo,kx,j6,o8,lj,
  max_line_len,mean_line_len)=stats
 o6=len(lines)
 rz=container_mode in("no_header_footer","header_footer_excluded")
 mo=b""if rz else kn
 mp=b""if rz else kf;body=sW+(eol if lines else b"")
 text=mo+body+mp
 split={"header":0 if rz else 8*len(ko),"header_crlf":0 if
  rz else 8*len(eol),"punycode_body_chars":8*(lZ-
  kx),"delimiter_hyphens":8*kx,"line_crlfs":8*len(eol)*
  o8,"final_crlf":8*len(eol)if lines else 0,"footer":0 if rz
  else 8*len(kg),"footer_crlf":0 if rz else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iX=data_bits;km=total-iX;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rz:
   if not raw.startswith(kn):
    ok=False
   raw=raw[len(kn):]
   if not raw.endswith(kf):
    ok=False
   raw=raw[:len(raw)-len(kf)]if kf else raw
  ix=raw
  if ix!=body:
   ok=False
  iW=di(ix,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if iW is None:
   ok=False;iW=b""
  ma=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iW)!=ma:
   ok=False
  if alphabet_mode=="check":
   if len(iW)<4:
    ok=False;iW=b""
   else:
    body,chk=(iW[:-4],iW[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iW=body
  if iW!=payload:
   ok=False
  if len(iW)!=data_bytes:
   ok=False
  fork=iW
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gc=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gc-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lY=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lY+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lY))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+km/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+km\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pb=((0,n,"puny",data_mode,n,8*len(kn),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(ko,member_name,line_size,alphabet_mode,line_size,
  data_bytes,o6,len(kn),lZ,o8,byte_pad,len
  (text),lZ,o6,kx,len(kf),len(
  kf),len(text),line_size,data_mode,len(kn),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(ko.encode()),tuple(kg.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kn)),("data_bytes",data_bytes),("lines",
  o6),("encoded_chars",lZ),("line_breaks",o8),(
  "delimiter_hyphens",kx),("text_bytes",len(text)),(
  "basic_count",oL),("nonbasic_count",oo),(
  "first_hyphen_pos",j6),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":km,"preamble":km,
  "payload":iX,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pb,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o8,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":km,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o8,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o8,"archive_pad_bytes":o8,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(o6,lZ,o8,lZ),
  "trailer_hex":(tuple(kf),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kn),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kn),"main_block":len
  (kn),"file_block":len(kn),"archive_block_bytes":len(
  kn)+len(kf),"dir_offset":len(kn),
  "dir_length":o6,"offsets":(len(kn),),"header_bytes":
  kn,"puny_text":text,"hyphen_chars":kx,"puny_data":
  payload,"puny_encoded":sW}
def hU(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("basic","optional"):
  return 0
 return 0x100
def hT(data,mode):
 offset=hU(mode)
 return"".join(chr(offset+byte)for byte in data)
sx=set("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789'(),-./:? \t\r\n")
def hQ(ch,mode):
 if mode=="optional":
  return ch in sx
 return ch.encode("utf-7")==ch.encode("ascii","ignore")and ord(ch)<128
def hS(mapped):
 import base64 as _b64;out=bytearray();i=0
 while i<len(mapped):
  ch=mapped[i]
  if ch=="+":
   out+=b"+-";i+=1
  elif ch in sx:
   out+=ch.encode();i+=1
  else:
   j=i
   while j<len(mapped)and mapped[j]not in sx and mapped[j]!="+":
    j+=1
   raw=mapped[i:j].encode("utf-16-be")
   out+=b"+"+_b64.b64encode(raw).rstrip(b"=")+b"-";i=j
 return bytes(out)
def fQ(data,mode):
 mapped=hT(data,mode)
 if mode=="optional":
  return hS(mapped)
 raw=mapped.encode("utf-7")
 if mode=="imap":
  raw=raw.replace(b"/",b",")
 return raw
def lC(raw,mode):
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
def eb(data,mode,line_size,eol):
 raw=fQ(data,mode);mapped=hT(data,mode)
 direct=sum(1 for ch in mapped if hQ(ch,mode));tT=len(mapped)-direct
 starts,terms=lC(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 o8=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(direct,tT,len(starts),starts[0]if starts else-1,o8,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,len(terms),tuple(starts),tuple(terms))
 return body,encoded_chars,stats,lines
def hR(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return eb(data,alphabet_mode,line_size,eol)
def do(body,mode,line_size,eol,oJ):
 if not body:
  return b""if not oJ else None
 qC=[];pos=0
 for idx,ln in enumerate(oJ):
  sK=body[pos:pos+ln]
  if len(sK)!=ln:
   return None
  pos+=ln;qC.append(sK)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qC:
  if line_size and len(row)>line_size:
   return None
  if mode not in("basic","optional")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qC)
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
 offset=hU(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=eb(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def pJ(seq,line_size=64,alphabet_mode="primary",iV=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hL(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nX(v))if v else 0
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
  pA=(data_bits+7)//8;data_bytes=dict_bytes+pA
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pA*8-data_bits)).to_bytes(pA,"big")if pA else b""
  else:
   sym=bytes(pA)
  payload=dictionary+sym;byte_pad=pA*8-data_bits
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
  ko=(f"-----begin {member_name}-----")
  kg=(f"-----end {member_name}-----")
 else:
  ko=(f"-----BEGIN {member_name}-----")
  kg=(f"-----END {member_name}-----")
 kn=ko.encode()+eol;kf=kg.encode()+eol
 sW,lZ,stats,lines=hR(payload,alphabet_mode,
  line_size,eol)
 (oL,oo,kx,j6,o8,lj,
  max_line_len,mean_line_len,np,px,sg)=stats
 o6=len(lines)
 rz=container_mode in("no_header_footer","header_footer_excluded")
 mo=b""if rz else kn
 mp=b""if rz else kf;body=sW+(eol if lines else b"")
 text=mo+body+mp
 split={"header":0 if rz else 8*len(ko),"header_crlf":0 if
  rz else 8*len(eol),"utf7_body_chars":8*(lZ-kx-
  np),"shift_starts":8*kx,"shift_terminators":8*
  np,"line_crlfs":8*len(eol)*o8,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if rz else 8*len(kg),
  "footer_crlf":0 if rz else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iX=data_bits;km=total-iX;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rz:
   if not raw.startswith(kn):
    ok=False
   raw=raw[len(kn):]
   if not raw.endswith(kf):
    ok=False
   raw=raw[:len(raw)-len(kf)]if kf else raw
  ix=raw
  if ix!=body:
   ok=False
  iW=do(ix,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if iW is None:
   ok=False;iW=b""
  ma=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iW)!=ma:
   ok=False
  if alphabet_mode=="check":
   if len(iW)<4:
    ok=False;iW=b""
   else:
    body,chk=(iW[:-4],iW[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iW=body
  if iW!=payload:
   ok=False
  if len(iW)!=data_bytes:
   ok=False
  fork=iW
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gc=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gc-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lY=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lY+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lY))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+km/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+km\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pb=((0,n,"utf7",data_mode,n,8*len(kn),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(ko,member_name,line_size,alphabet_mode,line_size,
  data_bytes,o6,len(kn),lZ,o8,byte_pad,len
  (text),lZ,o6,kx,len(kf),len(
  kf),len(text),line_size,data_mode,len(kn),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(ko.encode()),tuple(kg.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kn)),("data_bytes",data_bytes),("lines",
  o6),("encoded_chars",lZ),("line_breaks",o8),(
  "shift_starts",kx),("text_bytes",len(text)),("direct_count",
  oL),("shifted_count",oo),("first_shift_pos",j6),
  ("max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "shift_terminators",np),("shift_start_positions",px),(
  "shift_terminator_positions",sg))
 return{"total":total,"header":km,"preamble":km,
  "payload":iX,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pb,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o8,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":km,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o8,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o8,"archive_pad_bytes":o8,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(o6,lZ,o8,lZ),
  "trailer_hex":(tuple(kf),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kn),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kn),"main_block":len
  (kn),"file_block":len(kn),"archive_block_bytes":len(
  kn)+len(kf),"dir_offset":len(kn),
  "dir_length":o6,"offsets":(len(kn),),"header_bytes":
  kn,"utf7_text":text,"shift_chars":kx,"utf7_data":
  payload,"utf7_encoded":sW}
def hP(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("xesc","chrprint"):
  return 0
 return 0x100
def hO(byte,mode):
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
def fP(data,mode):
 return"".join(hO(byte,mode)for byte in data).encode("ascii")
def lB(raw,mode):
 hexset=set(b"0123456789ABCDEFabcdef");dist=[0]*16;esc=0;first= -1;oz=0;i=0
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
    oz+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 nR=raw.count(92);u_count=raw.count(117)+raw.count(85)
 if mode=="chrprint":
  u_count=esc
 elif mode in("xesc","html"):
  u_count=0
 other=len(raw)-nR-u_count-oz
 return(nR,u_count,esc,first,oz,tuple(dist),other)
def ea(data,mode,line_size,eol):
 raw=fP(data,mode)
 (nR,u_count,esc,first,oz,dist,other)=lB(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 o8=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(nR,u_count,esc,first,o8,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oz,
  dist,other)
 return body,encoded_chars,stats,lines
def hN(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return ea(data,alphabet_mode,line_size,eol)
def dn(body,mode,line_size,eol,oJ):
 if not body:
  return b""if not oJ else None
 qC=[];pos=0
 for idx,ln in enumerate(oJ):
  sK=body[pos:pos+ln]
  if len(sK)!=ln:
   return None
  pos+=ln;qC.append(sK)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qC:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qC)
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
 back=bytes(out);again,_c,_s,_l=ea(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def pH(seq,line_size=64,alphabet_mode="primary",iV=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hL(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nX(v))if v else 0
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
  pA=(data_bits+7)//8;data_bytes=dict_bytes+pA
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pA*8-data_bits)).to_bytes(pA,"big")if pA else b""
  else:
   sym=bytes(pA)
  payload=dictionary+sym;byte_pad=pA*8-data_bits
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
  ko=(f"-----begin {member_name}-----")
  kg=(f"-----end {member_name}-----")
 else:
  ko=(f"-----BEGIN {member_name}-----")
  kg=(f"-----END {member_name}-----")
 kn=ko.encode()+eol;kf=kg.encode()+eol
 sW,lZ,stats,lines=hN(payload,alphabet_mode,
  line_size,eol)
 (oL,oo,kx,j6,o8,lj,
  max_line_len,mean_line_len,np,px,sg)=stats
 o6=len(lines)
 rz=container_mode in("no_header_footer","header_footer_excluded")
 mo=b""if rz else kn
 mp=b""if rz else kf;body=sW+(eol if lines else b"")
 text=mo+body+mp
 split={"header":0 if rz else 8*len(ko),"header_crlf":0 if
  rz else 8*len(eol),"backslash_chars":8*oL,"u_chars":8*
  oo,"hex_digit_chars":8*np,"other_body_chars":8*sg,
  "line_crlfs":8*len(eol)*o8,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if rz else 8*len(kg),"footer_crlf":0 if
  rz else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iX=data_bits;km=total-iX;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rz:
   if not raw.startswith(kn):
    ok=False
   raw=raw[len(kn):]
   if not raw.endswith(kf):
    ok=False
   raw=raw[:len(raw)-len(kf)]if kf else raw
  ix=raw
  if ix!=body:
   ok=False
  iW=dn(ix,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if iW is None:
   ok=False;iW=b""
  ma=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iW)!=ma:
   ok=False
  if alphabet_mode=="check":
   if len(iW)<4:
    ok=False;iW=b""
   else:
    body,chk=(iW[:-4],iW[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iW=body
  if iW!=payload:
   ok=False
  if len(iW)!=data_bytes:
   ok=False
  fork=iW
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gc=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gc-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lY=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lY+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lY))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+km/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+km\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pb=((0,n,"uesc",data_mode,n,8*len(kn),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(ko,member_name,line_size,alphabet_mode,line_size,
  data_bytes,o6,len(kn),lZ,o8,byte_pad,len
  (text),lZ,o6,kx,len(kf),len(
  kf),len(text),line_size,data_mode,len(kn),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(ko.encode()),tuple(kg.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kn)),("data_bytes",data_bytes),("lines",
  o6),("encoded_chars",lZ),("line_breaks",o8),(
  "escape_count",kx),("text_bytes",len(text)),("backslash_count"
  ,oL),("u_count",oo),("first_escape_pos",j6),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",np),("hex_digit_distribution",px),(
  "other_body_chars",sg))
 return{"total":total,"header":km,"preamble":km,
  "payload":iX,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pb,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o8,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":km,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o8,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o8,"archive_pad_bytes":o8,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(o6,lZ,o8,lZ),
  "trailer_hex":(tuple(kf),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kn),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kn),"main_block":len
  (kn),"file_block":len(kn),"archive_block_bytes":len(
  kn)+len(kf),"dir_offset":len(kn),
  "dir_length":o6,"offsets":(len(kn),),"header_bytes":
  kn,"uesc_text":text,"escape_chars":kx,"uesc_data":
  payload,"uesc_encoded":sW}
def hA(byte,mode):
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
def fH(data,mode):
 return"".join(hA(byte,mode)for byte in data).encode("ascii")
def gr(mode):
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
def lm(raw,mode):
 dist=[0]*16;ent=0;first= -1;oz=0;amp=0;hash_count=0;x_count=0;semi=0
 pat=gr(mode);i=0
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
     oz+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-amp-hash_count-x_count-oz-semi
 return(amp,hash_count,ent,first,oz,tuple(dist),other,x_count,semi
  )
def dY(data,mode,line_size,eol):
 raw=fH(data,mode)
 (amp,hash_count,ent,first,oz,dist,other,x_count,semi)=lm(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 o8=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(amp,hash_count,ent,first,o8,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oz,dist,
  other,x_count,semi)
 return body,encoded_chars,stats,lines
def hz(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dY(data,alphabet_mode,line_size,eol)
def dg(body,mode,line_size,eol,oJ):
 if not body:
  return b""if not oJ else None
 qC=[];pos=0
 for idx,ln in enumerate(oJ):
  sK=body[pos:pos+ln]
  if len(sK)!=ln:
   return None
  pos+=ln;qC.append(sK)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qC:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","css")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qC)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=gr(mode)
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
 back=bytes(out);again,_c,_s,_l=dY(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def oy(seq,line_size=64,alphabet_mode="primary",iV=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hL(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nX(v))if v else 0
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
  pA=(data_bits+7)//8;data_bytes=dict_bytes+pA
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pA*8-data_bits)).to_bytes(pA,"big")if pA else b""
  else:
   sym=bytes(pA)
  payload=dictionary+sym;byte_pad=pA*8-data_bits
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
  ko=(f"-----begin {member_name}-----")
  kg=(f"-----end {member_name}-----")
 else:
  ko=(f"-----BEGIN {member_name}-----")
  kg=(f"-----END {member_name}-----")
 kn=ko.encode()+eol;kf=kg.encode()+eol
 sW,lZ,stats,lines=hz(payload,alphabet_mode,
  line_size,eol)
 (oL,oo,kx,j6,o8,lj,
  max_line_len,mean_line_len,np,px,sg,x_count,
  ni)=stats
 o6=len(lines)
 rz=container_mode in("no_header_footer","header_footer_excluded")
 mo=b""if rz else kn
 mp=b""if rz else kf;body=sW+(eol if lines else b"")
 text=mo+body+mp
 split={"header":0 if rz else 8*len(ko),"header_crlf":0 if
  rz else 8*len(eol),"ampersand_chars":8*oL,"hash_chars":8*
  oo,"x_chars":8*x_count,"hex_digit_chars":8*np,
  "semicolon_chars":8*ni,"other_body_chars":8*sg,
  "line_crlfs":8*len(eol)*o8,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if rz else 8*len(kg),"footer_crlf":0 if
  rz else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iX=data_bits;km=total-iX;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rz:
   if not raw.startswith(kn):
    ok=False
   raw=raw[len(kn):]
   if not raw.endswith(kf):
    ok=False
   raw=raw[:len(raw)-len(kf)]if kf else raw
  ix=raw
  if ix!=body:
   ok=False
  iW=dg(ix,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if iW is None:
   ok=False;iW=b""
  ma=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iW)!=ma:
   ok=False
  if alphabet_mode=="check":
   if len(iW)<4:
    ok=False;iW=b""
   else:
    body,chk=(iW[:-4],iW[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iW=body
  if iW!=payload:
   ok=False
  if len(iW)!=data_bytes:
   ok=False
  fork=iW
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gc=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gc-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lY=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lY+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lY))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+km/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+km\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pb=((0,n,"hent",data_mode,n,8*len(kn),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(ko,member_name,line_size,alphabet_mode,line_size,
  data_bytes,o6,len(kn),lZ,o8,byte_pad,len
  (text),lZ,o6,kx,len(kf),len(
  kf),len(text),line_size,data_mode,len(kn),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(ko.encode()),tuple(kg.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kn)),("data_bytes",data_bytes),("lines",
  o6),("encoded_chars",lZ),("line_breaks",o8),(
  "entity_count",kx),("text_bytes",len(text)),("ampersand_count"
  ,oL),("hash_count",oo),("first_entity_pos",j6),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",np),("hex_digit_distribution",px),(
  "other_body_chars",sg),("x_count",x_count),("semicolon_count",
  ni),("body_chars",lZ))
 return{"total":total,"header":km,"preamble":km,
  "payload":iX,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pb,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o8,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":km,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o8,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o8,"archive_pad_bytes":o8,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(o6,lZ,o8,lZ),
  "trailer_hex":(tuple(kf),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kn),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kn),"main_block":len
  (kn),"file_block":len(kn),"archive_block_bytes":len(
  kn)+len(kf),"dir_offset":len(kn),
  "dir_length":o6,"offsets":(len(kn),),"header_bytes":
  kn,"hent_text":text,"entity_chars":kx,"hent_data":
  payload,"hent_encoded":sW}
def jo(byte,mode):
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
def gm(data,mode):
 return"".join(jo(byte,mode)for byte in data).encode("ascii")
def hy(mode):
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
def nH(raw,mode):
 dist=[0]*16;ent=0;first= -1;oz=0;nR=0;td=0;space=0
 pat=hy(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);nR+=token.count(92);space+=token.count(32)
   digits=m.group(1);lead=len(digits)-len(digits.lstrip(b"0"));td+=lead
   for c in digits:
    oz+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-nR-oz-space
 return(nR,td,ent,first,oz,tuple(dist),other,space,
  oz-td)
def eA(data,mode,line_size,eol):
 raw=gm(data,mode)
 (nR,td,ent,first,oz,dist,other,space,rW)=nH(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 o8=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(nR,td,ent,first,o8,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oz,
  dist,other,space,rW)
 return body,encoded_chars,stats,lines
def jn(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return eA(data,alphabet_mode,line_size,eol)
def dV(body,mode,line_size,eol,oJ):
 if not body:
  return b""if not oJ else None
 qC=[];pos=0
 for idx,ln in enumerate(oJ):
  sK=body[pos:pos+ln]
  if len(sK)!=ln:
   return None
  pos+=ln;qC.append(sK)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qC:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","minimal","hex4","hex5","hex6space")and row[-
   1:]in(b" ",b"\t"):
   return None
 text=b"".join(qC)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=hy(mode)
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
 back=bytes(out);again,_c,_s,_l=eA(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def qG(seq,line_size=64,alphabet_mode="primary",iV=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hL(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nX(v))if v else 0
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
  pA=(data_bits+7)//8;data_bytes=dict_bytes+pA
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pA*8-data_bits)).to_bytes(pA,"big")if pA else b""
  else:
   sym=bytes(pA)
  payload=dictionary+sym;byte_pad=pA*8-data_bits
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
  ko=(f"-----begin {member_name}-----")
  kg=(f"-----end {member_name}-----")
 else:
  ko=(f"-----BEGIN {member_name}-----")
  kg=(f"-----END {member_name}-----")
 kn=ko.encode()+eol;kf=kg.encode()+eol
 sW,lZ,stats,lines=jn(payload,alphabet_mode,
  line_size,eol)
 (oL,oo,kx,j6,o8,lj,
  max_line_len,mean_line_len,np,px,sg,x_count,
  ni)=stats
 o6=len(lines)
 rz=container_mode in("no_header_footer","header_footer_excluded")
 mo=b""if rz else kn
 mp=b""if rz else kf;body=sW+(eol if lines else b"")
 text=mo+body+mp
 split={"header":0 if rz else 8*len(ko),"header_crlf":0 if
  rz else 8*len(eol),"backslash_chars":8*oL,
  "leading_zero_hex_digit_chars":8*oo,"other_hex_digit_chars":8*
  ni,"space_chars":8*x_count,"other_body_chars":8*sg,
  "line_crlfs":8*len(eol)*o8,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if rz else 8*len(kg),"footer_crlf":0 if
  rz else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iX=data_bits;km=total-iX;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rz:
   if not raw.startswith(kn):
    ok=False
   raw=raw[len(kn):]
   if not raw.endswith(kf):
    ok=False
   raw=raw[:len(raw)-len(kf)]if kf else raw
  ix=raw
  if ix!=body:
   ok=False
  iW=dV(ix,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if iW is None:
   ok=False;iW=b""
  ma=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iW)!=ma:
   ok=False
  if alphabet_mode=="check":
   if len(iW)<4:
    ok=False;iW=b""
   else:
    body,chk=(iW[:-4],iW[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iW=body
  if iW!=payload:
   ok=False
  if len(iW)!=data_bytes:
   ok=False
  fork=iW
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gc=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gc-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lY=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lY+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lY))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+km/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+km\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pb=((0,n,"css",data_mode,n,8*len(kn),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(ko,member_name,line_size,alphabet_mode,line_size,
  data_bytes,o6,len(kn),lZ,o8,byte_pad,len
  (text),lZ,o6,kx,len(kf),len(
  kf),len(text),line_size,data_mode,len(kn),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(ko.encode()),tuple(kg.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kn)),("data_bytes",data_bytes),("lines",
  o6),("encoded_chars",lZ),("line_breaks",o8),(
  "escape_count",kx),("text_bytes",len(text)),("backslash_count"
  ,oL),("leading_zero_hex_digit_count",oo),(
  "first_escape_pos",j6),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",np),(
  "hex_digit_distribution",px),("other_body_chars",sg),(
  "space_count",x_count),("other_hex_digit_count",ni),(
  "body_chars",lZ))
 return{"total":total,"header":km,"preamble":km,
  "payload":iX,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pb,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o8,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":km,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o8,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o8,"archive_pad_bytes":o8,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(o6,lZ,o8,lZ),
  "trailer_hex":(tuple(kf),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kn),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kn),"main_block":len
  (kn),"file_block":len(kn),"archive_block_bytes":len(
  kn)+len(kf),"dir_offset":len(kn),
  "dir_length":o6,"offsets":(len(kn),),"header_bytes":
  kn,"css_text":text,"escape_chars":kx,"css_data":
  payload,"css_encoded":sW}
def lu(byte,mode):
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
def hD(data,mode):
 return"".join(lu(byte,mode)for byte in data).encode("ascii")
def jr(mode):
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
def qh(raw,mode):
 dist=[0]*16;ent=0;first= -1;oz=0;nR=0;u_count=0;brace=0;oq=0
 pat=jr(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);nR+=token.count(92);u_count+=token.count(117)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    oq+=1
   for c in digits:
    oz+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-nR-u_count-brace-oz
 return(nR,u_count,ent,first,oz,tuple(dist),other,brace,
  oq)
def fI(data,mode,line_size,eol):
 raw=hD(data,mode)
 (nR,u_count,ent,first,oz,dist,other,brace,oq)=qh(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 o8=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(nR,u_count,ent,first,o8,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oz,
  dist,other,brace,oq)
 return body,encoded_chars,stats,lines
def lt(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return fI(data,alphabet_mode,line_size,eol)
def eG(body,mode,line_size,eol,oJ):
 if not body:
  return b""if not oJ else None
 qC=[];pos=0
 for idx,ln in enumerate(oJ):
  sK=body[pos:pos+ln]
  if len(sK)!=ln:
   return None
  pos+=ln;qC.append(sK)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qC:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qC)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=jr(mode)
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
 back=bytes(out);again,_c,_s,_l=fI(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def tb(seq,line_size=64,alphabet_mode="primary",iV=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hL(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nX(v))if v else 0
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
  pA=(data_bits+7)//8;data_bytes=dict_bytes+pA
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pA*8-data_bits)).to_bytes(pA,"big")if pA else b""
  else:
   sym=bytes(pA)
  payload=dictionary+sym;byte_pad=pA*8-data_bits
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
  ko=(f"-----begin {member_name}-----")
  kg=(f"-----end {member_name}-----")
 else:
  ko=(f"-----BEGIN {member_name}-----")
  kg=(f"-----END {member_name}-----")
 kn=ko.encode()+eol;kf=kg.encode()+eol
 sW,lZ,stats,lines=lt(payload,alphabet_mode,
  line_size,eol)
 (oL,oo,kx,j6,o8,lj,
  max_line_len,mean_line_len,np,px,sg,x_count,
  ni)=stats
 o6=len(lines)
 rz=container_mode in("no_header_footer","header_footer_excluded")
 mo=b""if rz else kn
 mp=b""if rz else kf;body=sW+(eol if lines else b"")
 text=mo+body+mp
 split={"header":0 if rz else 8*len(ko),"header_crlf":0 if
  rz else 8*len(eol),"backslash_chars":8*oL,"u_chars":8*
  oo,"brace_chars":8*x_count,"hex_digit_chars":8*np,
  "other_body_chars":8*sg,"line_crlfs":8*len(eol)*o8,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if rz else 8*
  len(kg),"footer_crlf":0 if rz else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iX=data_bits;km=total-iX;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rz:
   if not raw.startswith(kn):
    ok=False
   raw=raw[len(kn):]
   if not raw.endswith(kf):
    ok=False
   raw=raw[:len(raw)-len(kf)]if kf else raw
  ix=raw
  if ix!=body:
   ok=False
  iW=eG(ix,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if iW is None:
   ok=False;iW=b""
  ma=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iW)!=ma:
   ok=False
  if alphabet_mode=="check":
   if len(iW)<4:
    ok=False;iW=b""
   else:
    body,chk=(iW[:-4],iW[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iW=body
  if iW!=payload:
   ok=False
  if len(iW)!=data_bytes:
   ok=False
  fork=iW
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gc=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gc-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lY=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lY+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lY))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+km/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+km\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pb=((0,n,"js",data_mode,n,8*len(kn),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(ko,member_name,line_size,alphabet_mode,line_size,
  data_bytes,o6,len(kn),lZ,o8,byte_pad,len
  (text),lZ,o6,kx,len(kf),len(
  kf),len(text),line_size,data_mode,len(kn),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(ko.encode()),tuple(kg.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kn)),("data_bytes",data_bytes),("lines",
  o6),("encoded_chars",lZ),("line_breaks",o8),(
  "escape_count",kx),("text_bytes",len(text)),("backslash_count"
  ,oL),("u_count",oo),("first_escape_pos",j6),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",np),("hex_digit_distribution",px),(
  "other_body_chars",sg),("brace_count",x_count),(
  "first_hex_digit_one_count",ni),("body_chars",lZ))
 return{"total":total,"header":km,"preamble":km,
  "payload":iX,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pb,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o8,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":km,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o8,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o8,"archive_pad_bytes":o8,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(o6,lZ,o8,lZ),
  "trailer_hex":(tuple(kf),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kn),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kn),"main_block":len
  (kn),"file_block":len(kn),"archive_block_bytes":len(
  kn)+len(kf),"dir_offset":len(kn),
  "dir_length":o6,"offsets":(len(kn),),"header_bytes":
  kn,"js_text":text,"escape_chars":kx,"js_data":payload
  ,"js_encoded":sW}
def gz(byte,mode):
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
def eP(data,mode):
 return"".join(gz(byte,mode)for byte in data).encode("ascii")
def fN(mode):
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
def jw(raw,mode):
 dist=[0]*16;ent=0;first= -1;oz=0;nR=0;x_count=0;brace=0;oq=0
 pat=fN(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);nR+=token.count(92);x_count+=token.count(120)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    oq+=1
   for c in digits:
    oz+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-nR-x_count-brace-oz
 return(nR,x_count,ent,first,oz,tuple(dist),other,brace,
  oq)
def dk(data,mode,line_size,eol):
 raw=eP(data,mode)
 (nR,x_count,ent,first,oz,dist,other,brace,oq)=jw(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 o8=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(nR,x_count,ent,first,o8,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oz,
  dist,other,brace,oq)
 return body,encoded_chars,stats,lines
def gy(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dk(data,alphabet_mode,line_size,eol)
def cY(body,mode,line_size,eol,oJ):
 if not body:
  return b""if not oJ else None
 qC=[];pos=0
 for idx,ln in enumerate(oJ):
  sK=body[pos:pos+ln]
  if len(sK)!=ln:
   return None
  pos+=ln;qC.append(sK)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qC:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qC)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=fN(mode)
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
 back=bytes(out);again,_c,_s,_l=dk(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def nf(seq,line_size=64,alphabet_mode="primary",iV=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hL(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nX(v))if v else 0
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
  pA=(data_bits+7)//8;data_bytes=dict_bytes+pA
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pA*8-data_bits)).to_bytes(pA,"big")if pA else b""
  else:
   sym=bytes(pA)
  payload=dictionary+sym;byte_pad=pA*8-data_bits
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
  ko=(f"-----begin {member_name}-----")
  kg=(f"-----end {member_name}-----")
 else:
  ko=(f"-----BEGIN {member_name}-----")
  kg=(f"-----END {member_name}-----")
 kn=ko.encode()+eol;kf=kg.encode()+eol
 sW,lZ,stats,lines=gy(payload,alphabet_mode,
  line_size,eol)
 (oL,oo,kx,j6,o8,lj,
  max_line_len,mean_line_len,np,px,sg,x_count,
  ni)=stats
 o6=len(lines)
 rz=container_mode in("no_header_footer","header_footer_excluded")
 mo=b""if rz else kn
 mp=b""if rz else kf;body=sW+(eol if lines else b"")
 text=mo+body+mp
 split={"header":0 if rz else 8*len(ko),"header_crlf":0 if
  rz else 8*len(eol),"backslash_chars":8*oL,"x_chars":8*
  oo,"brace_chars":8*x_count,"hex_digit_chars":8*np,
  "other_body_chars":8*sg,"line_crlfs":8*len(eol)*o8,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if rz else 8*
  len(kg),"footer_crlf":0 if rz else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iX=data_bits;km=total-iX;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rz:
   if not raw.startswith(kn):
    ok=False
   raw=raw[len(kn):]
   if not raw.endswith(kf):
    ok=False
   raw=raw[:len(raw)-len(kf)]if kf else raw
  ix=raw
  if ix!=body:
   ok=False
  iW=cY(ix,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if iW is None:
   ok=False;iW=b""
  ma=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iW)!=ma:
   ok=False
  if alphabet_mode=="check":
   if len(iW)<4:
    ok=False;iW=b""
   else:
    body,chk=(iW[:-4],iW[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iW=body
  if iW!=payload:
   ok=False
  if len(iW)!=data_bytes:
   ok=False
  fork=iW
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gc=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gc-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lY=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lY+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lY))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+km/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+km\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pb=((0,n,"regex",data_mode,n,8*len(kn),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(ko,member_name,line_size,alphabet_mode,line_size,
  data_bytes,o6,len(kn),lZ,o8,byte_pad,len
  (text),lZ,o6,kx,len(kf),len(
  kf),len(text),line_size,data_mode,len(kn),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(ko.encode()),tuple(kg.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kn)),("data_bytes",data_bytes),("lines",
  o6),("encoded_chars",lZ),("line_breaks",o8),(
  "escape_count",kx),("text_bytes",len(text)),("backslash_count"
  ,oL),("x_count",oo),("first_escape_pos",j6),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",np),("hex_digit_distribution",px),(
  "other_body_chars",sg),("brace_count",x_count),(
  "first_hex_digit_one_count",ni),("body_chars",lZ))
 return{"total":total,"header":km,"preamble":km,
  "payload":iX,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pb,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o8,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":km,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o8,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o8,"archive_pad_bytes":o8,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(o6,lZ,o8,lZ),
  "trailer_hex":(tuple(kf),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kn),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kn),"main_block":len
  (kn),"file_block":len(kn),"archive_block_bytes":len(
  kn)+len(kf),"dir_offset":len(kn),
  "dir_length":o6,"offsets":(len(kn),),"header_bytes":
  kn,"regex_text":text,"escape_chars":kx,"regex_data":
  payload,"regex_encoded":sW}
fp={}
def su(n):
 if n<0x80:
  return 1
 if n<0x4000:
  return 2
 if n<0x200000:
  return 3
 if n<0x10000000:
  return 4
 return min(9,5+(max(0,n.bit_length()-28)+7)//8)
def hr(packed_bytes,n,coder="lzma2",o4="identifiers",bcj
 =False,j8=False,files=1,folders=None,gT=None,
 iA=None):
 if folders is None:
  folders=1;gT=[packed_bytes];iA=[n]
 pack=(1+su(0)+su(folders)+1+sum(su(x)for x in
  gT)+1+1+4*folders+1)
 if coder=="lzma1":
  ij=1+3+su(5)+5
 elif coder=="copy":
  ij=1+1
 else:
  ij=1+1+su(1)+1
 if bcj:
  ij+=1+4
 unpack=(1+1+su(folders)+1+folders*(su(2 if bcj else 1)+
  ij)+1+sum(su(x)for x in iA)+(su(n)if bcj
  else 0)+1+1+4*folders+1)
 if o4=="none":
  name_prop=0;name_bytes=0
 elif o4=="x":
  name_bytes=4;name_prop=1+su(1+4*files)+1+4*files
 else:
  name_bytes=24;name_prop=1+su(1+24*files)+1+24*files
 mh=(1+su(files)+name_prop+(32 if j8 else 0)+1)
 total=1+1+pack+unpack+1+mh+1
 return{"bytes":total,"pack":pack,"unpack":unpack,"files":mh,
  "name_bytes":name_bytes,"name_prop":name_prop}
def kR(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,kY=False,rT=4,coder="lzma2",
 container_mode="primary",o4="identifiers",solid=None,bcj=False,
 j8=False):
 seq=list(seq);n=len(seq);distinct=hL(set(seq));v=len(distinct)
 wlit=max(1,nX(v))if v else 0
 og=chunk_size if coder=="lzma2"else max(1,n)
 lR=[seq[i:i+og]for i in range(0,n,og)]if n else[];elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;et=0
 lit_bits=rep_bits=exp_bits=0;uncomp_bits=0;e6=0;iU=0
 packed_bits=0;lY=0;decoded=[];ok=True;gT=[]
 for ci,chunk in enumerate(lR):
  base=ci*og;m=len(chunk)
  if coder=="copy":
   payload=m*wlit;pad=(-payload)%8;km=0;counts["uncompressed_chunk"]+=1
   lY+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    lY))
   element_bases.append(payload)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   uncomp_bits+=payload;iU+=pad;packed_bits+=payload+pad
   gT.append((payload+pad)//8)
   per_chunk.append((ci,m,"copy","copy",0,km,payload,pad,0))
   decoded.extend(chunk)
   continue
  raw=[];i=0
  while i<m:
   ell,d=lw(chunk,i,window,max_len,overlap,kY)
   iv=ell<min_match
   if lazy and not iv and i+1<m:
    qQ,_dn=lw(chunk,i+1,window,max_len,overlap,kY)
    if qQ>=ell+1:
     iv=True
   if iv:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[1,1,1,1]if rT>0 else[];tokens=[];nq=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=2+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    ra=nX(ell)
    if rT>0 and arg in ring:
     slot=ring.index(arg);charge=4+ra;tkind="rep_match"
    else:
     slot= -1;charge=20+ra;tkind="explicit_match"
    if rT>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[rT:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   nq+=charge
  if coder=="lzma1":
   choice="lzma";km=0;payload=nq+32;pad=(-payload)%8;tQ=0
   reset="lzma1"
  else:
   iM=nq+32;ro=(-iM)%8;gg=m*wlit
   nt=(-gg)%8
   if 48+iM+ro<=24+gg+nt:
    choice="lzma"
   else:
    choice="uncompressed"
   tQ=(24+gg+nt-(48+iM+ro))
   if choice=="lzma":
    km=48;payload=iM;pad=ro;reset="dict+state+props"
   else:
    km=24;payload=gg;pad=nt;reset="uncompressed"
    tQ= -tQ
  chunk_headers+=km;iU+=pad;packed_bits+=km+payload+pad
  gT.append((km+payload+pad+8)//8 if solid==
   "nonsolid"else 0)
  counts[choice+"_chunk"]+=1
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   km,payload,pad,tQ))
  if choice=="lzma":
   et+=nq;e6+=32
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1
    if tkind=="literal":
     lit_bits+=charge
    elif tkind=="rep_match":
     rep_bits+=charge
    else:
     exp_bits+=charge
    lY+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,lY))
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
   uncomp_bits+=payload;lY+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    lY))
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
 if solid=="nonsolid"and len(lR)>1:
  end_control=8*len(lR)
 packed_bits+=end_control;packed_bytes=packed_bits//8;files=1
 if solid in("solid","nonsolid"):
  files=max(1,-(-n//4096))if n else 1
 if solid=="nonsolid":
  meta=hr(packed_bytes,n,coder=coder,o4=o4,bcj=
   bcj,j8=j8,files=files,folders=len(lR)or 1,
   gT=gT or[0],iA=[len(c)for c in
   lR]or[0])
 else:
  meta=hr(packed_bytes,n,coder=coder,o4=o4,bcj=
   bcj,j8=j8,files=files)
 signature=256;g3=8*meta["bytes"]
 if container_mode=="encoded_header":
  s5=meta["bytes"];gW=24+8*s5+8
  enc=hr(gW//8,s5);oj=1+enc["pack"]+enc["unpack"]+1
  g3=8*oj+gW
  meta=dict(meta,bytes=oj,encoded_header_packed=gW)
 elif container_mode=="no_signature":
  signature=0
 elif container_mode=="no_metadata":
  g3=0
 elif container_mode=="no_container":
  signature=0;g3=0
 hj=et+uncomp_bits
 split={"signature":signature,"metadata":g3,"chunk_headers":
  chunk_headers,"tokens":hj,"end_marker":e6,
  "padding":iU,"end_control":end_control}
 total=sum(split.values());payload=hj+e6;header=total-payload
 fixed=total-hj
 if n:
  per=fixed/n
  for t in range(n):
   allocated[t]+=per
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(lR),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"packed_bits":packed_bits,"packed_bytes":
  packed_bytes,"metadata":meta,"lit_bits":lit_bits,"rep_bits":rep_bits,
  "exp_bits":exp_bits,"uncomp_bits":uncomp_bits,"files":files,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
fp={}
def gB(byte,mode):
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
def eQ(data,mode):
 return"".join(gB(byte,mode)for byte in data).encode("ascii")
def fO(mode):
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
def jx(raw,mode):
 dist=[0]*16;ent=0;first= -1;oz=0;dollar=0;quote=0;nR=0;u_count=0
 zero=0;one=0;pat=fO(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);nR+=token.count(92);u_count+=token.count(117)
   rest=token.replace(digits,b"",1);zero+=rest.count(48);one+=rest.count(49)
   for c in digits:
    oz+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-nR-u_count-zero-one-oz
 return(dollar,quote,nR,u_count,zero,one,ent,first,oz,tuple
  (dist),other)
def dl(data,mode,line_size,eol):
 raw=eQ(data,mode)
 (dollar,quote,nR,u_count,zero,one,ent,first,oz,dist,other)\
  =jx(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 o8=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,nR,u_count,zero,one,ent,first,o8,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,oz,dist,other)
 return body,encoded_chars,stats,lines
def gA(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dl(data,alphabet_mode,line_size,eol)
def cZ(body,mode,line_size,eol,oJ):
 if not body:
  return b""if not oJ else None
 qC=[];pos=0
 for idx,ln in enumerate(oJ):
  sK=body[pos:pos+ln]
  if len(sK)!=ln:
   return None
  pos+=ln;qC.append(sK)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qC:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qC)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=fO(mode)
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
 back=bytes(out);again,_c,_s,_l=dl(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def nk(seq,line_size=64,alphabet_mode="primary",iV=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hL(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nX(v))if v else 0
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
  pA=(data_bits+7)//8;data_bytes=dict_bytes+pA
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pA*8-data_bits)).to_bytes(pA,"big")if pA else b""
  else:
   sym=bytes(pA)
  payload=dictionary+sym;byte_pad=pA*8-data_bits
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
  ko=(f"-----begin {member_name}-----")
  kg=(f"-----end {member_name}-----")
 else:
  ko=(f"-----BEGIN {member_name}-----")
  kg=(f"-----END {member_name}-----")
 kn=ko.encode()+eol;kf=kg.encode()+eol
 sW,lZ,stats,lines=gA(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,oL,u_count,zero_count,one_count,
  kx,j6,o8,lj,max_line_len,mean_line_len
  ,np,px,sg)=stats
 o6=len(lines)
 rz=container_mode in("no_header_footer","header_footer_excluded")
 mo=b""if rz else kn
 mp=b""if rz else kf;body=sW+(eol if lines else b"")
 text=mo+body+mp
 split={"header":0 if rz else 8*len(ko),"header_crlf":0 if
  rz else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*oL,"u_chars":8*u_count,
  "zero_chars":8*zero_count,"one_chars":8*one_count,"hex_digit_chars":8*
  np,"other_body_chars":8*sg,"line_crlfs":8*len(eol)*
  o8,"final_crlf":8*len(eol)if lines else 0,"footer":0 if rz
  else 8*len(kg),"footer_crlf":0 if rz else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iX=data_bits;km=total-iX;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rz:
   if not raw.startswith(kn):
    ok=False
   raw=raw[len(kn):]
   if not raw.endswith(kf):
    ok=False
   raw=raw[:len(raw)-len(kf)]if kf else raw
  ix=raw
  if ix!=body:
   ok=False
  iW=cZ(ix,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if iW is None:
   ok=False;iW=b""
  ma=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iW)!=ma:
   ok=False
  if alphabet_mode=="check":
   if len(iW)<4:
    ok=False;iW=b""
   else:
    body,chk=(iW[:-4],iW[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iW=body
  if iW!=payload:
   ok=False
  if len(iW)!=data_bytes:
   ok=False
  fork=iW
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gc=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gc-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lY=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lY+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lY))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+km/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+km\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pb=((0,n,"shell",data_mode,n,8*len(kn),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(ko,member_name,line_size,alphabet_mode,line_size,
  data_bytes,o6,len(kn),lZ,o8,byte_pad,len
  (text),lZ,o6,kx,len(kf),len(
  kf),len(text),line_size,data_mode,len(kn),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(ko.encode()),tuple(kg.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kn)),("data_bytes",data_bytes),("lines",
  o6),("encoded_chars",lZ),("line_breaks",o8),(
  "escape_count",kx),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",oL)
  ,("u_count",u_count),("zero_count",zero_count),("one_count",one_count),
  ("first_escape_pos",j6),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",np),(
  "hex_digit_distribution",px),("other_body_chars",sg),(
  "body_chars",lZ))
 return{"total":total,"header":km,"preamble":km,
  "payload":iX,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pb,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o8,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":km,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o8,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o8,"archive_pad_bytes":o8,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(o6,lZ,o8,lZ),
  "trailer_hex":(tuple(kf),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kn),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kn),"main_block":len
  (kn),"file_block":len(kn),"archive_block_bytes":len(
  kn)+len(kf),"dir_offset":len(kn),
  "dir_length":o6,"offsets":(len(kn),),"header_bytes":
  kn,"shell_text":text,"escape_chars":kx,"shell_data":
  payload,"shell_encoded":sW}
hu=("primary","boundary","check","minimal","twodigit",
 "chrprint")
def gw(byte,mode):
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
def eH(data,mode):
 return"".join(gw(byte,mode)for byte in data).encode("ascii")
def fJ(mode):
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
def jt(raw,mode):
 m8=mode in hu;dist=[0]*(8 if m8 else 16);ent=0;first= -1
 dollar=0;quote=0;nR=0;u_count=0;x_count=0;kC=0;oz=0
 pat=fJ(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);nR+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if m8:
    kC+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oz+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-nR-u_count-x_count-kC-oz
 return(dollar,quote,nR,u_count,x_count,kC,ent,first,
  oz,tuple(dist),other)
def dh(data,mode,line_size,eol):
 raw=eH(data,mode)
 (dollar,quote,nR,u_count,x_count,kC,ent,first,oz,
  dist,other)=jt(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=gw(byte,mode).encode("ascii")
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
 o8=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,nR,u_count,x_count,kC,ent,first,
  o8,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,oz,dist,other)
 return body,encoded_chars,stats,lines
def gv(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dh(data,alphabet_mode,line_size,eol)
def cT(body,mode,line_size,eol,oJ):
 if not body:
  return b""if not oJ else None
 qC=[];pos=0
 for idx,ln in enumerate(oJ):
  sK=body[pos:pos+ln]
  if len(sK)!=ln:
   return None
  pos+=ln;qC.append(sK)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qC:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qC)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=fJ(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in hu:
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
 back=bytes(out);again,_c,_s,_l=dh(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def m7(seq,line_size=64,alphabet_mode="primary",iV=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hL(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nX(v))if v else 0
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
  pA=(data_bits+7)//8;data_bytes=dict_bytes+pA
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pA*8-data_bits)).to_bytes(pA,"big")if pA else b""
  else:
   sym=bytes(pA)
  payload=dictionary+sym;byte_pad=pA*8-data_bits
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
  ko=(f"-----begin {member_name}-----")
  kg=(f"-----end {member_name}-----")
 else:
  ko=(f"-----BEGIN {member_name}-----")
  kg=(f"-----END {member_name}-----")
 kn=ko.encode()+eol;kf=kg.encode()+eol
 sW,lZ,stats,lines=gv(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,oL,u_count,x_count,octal_digit_count,
  kx,j6,o8,lj,max_line_len,mean_line_len
  ,np,px,sg)=stats
 o6=len(lines)
 rz=container_mode in("no_header_footer","header_footer_excluded")
 mo=b""if rz else kn
 mp=b""if rz else kf;body=sW+(eol if lines else b"")
 text=mo+body+mp
 split={"header":0 if rz else 8*len(ko),"header_crlf":0 if
  rz else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*oL,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  np,"other_body_chars":8*sg,"line_crlfs":8*len(eol)*
  o8,"final_crlf":8*len(eol)if lines else 0,"footer":0 if rz
  else 8*len(kg),"footer_crlf":0 if rz else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iX=data_bits;km=total-iX;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rz:
   if not raw.startswith(kn):
    ok=False
   raw=raw[len(kn):]
   if not raw.endswith(kf):
    ok=False
   raw=raw[:len(raw)-len(kf)]if kf else raw
  ix=raw
  if ix!=body:
   ok=False
  iW=cT(ix,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if iW is None:
   ok=False;iW=b""
  ma=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iW)!=ma:
   ok=False
  if alphabet_mode=="check":
   if len(iW)<4:
    ok=False;iW=b""
   else:
    body,chk=(iW[:-4],iW[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iW=body
  if iW!=payload:
   ok=False
  if len(iW)!=data_bytes:
   ok=False
  fork=iW
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gc=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gc-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lY=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lY+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lY))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+km/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+km\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pb=((0,n,"octal",data_mode,n,8*len(kn),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(ko,member_name,line_size,alphabet_mode,line_size,
  data_bytes,o6,len(kn),lZ,o8,byte_pad,len
  (text),lZ,o6,kx,len(kf),len(
  kf),len(text),line_size,data_mode,len(kn),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(ko.encode()),tuple(kg.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kn)),("data_bytes",data_bytes),("lines",
  o6),("encoded_chars",lZ),("line_breaks",o8),(
  "escape_count",kx),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",oL)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",j6),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  np),("digit_distribution",px),("other_body_chars",
  sg),("body_chars",lZ))
 return{"total":total,"header":km,"preamble":km,
  "payload":iX,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pb,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o8,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":km,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o8,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o8,"archive_pad_bytes":o8,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(o6,lZ,o8,lZ),
  "trailer_hex":(tuple(kf),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kn),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kn),"main_block":len
  (kn),"file_block":len(kn),"archive_block_bytes":len(
  kn)+len(kf),"dir_offset":len(kn),
  "dir_length":o6,"offsets":(len(kn),),"header_bytes":
  kn,"octal_text":text,"escape_chars":kx,"octal_data":
  payload,"octal_encoded":sW}
dR=("octalesc",)
def jq(byte,mode):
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
def gs(data,mode):
 return"".join(jq(byte,mode)for byte in data).encode("ascii")
def hB(mode):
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
def nJ(raw,mode):
 m8=mode in dR;dist=[0]*(8 if m8 else 16);ent=0
 first= -1;dollar=0;quote=0;nR=0;u_count=0;x_count=0;kC=0;oz=0
 pat=hB(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);nR+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if m8:
    kC+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oz+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-nR-u_count-x_count-kC-oz
 return(dollar,quote,nR,u_count,x_count,kC,ent,first,
  oz,tuple(dist),other)
def eE(data,mode,line_size,eol):
 raw=gs(data,mode)
 (dollar,quote,nR,u_count,x_count,kC,ent,first,oz,
  dist,other)=nJ(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=jq(byte,mode).encode("ascii")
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
 o8=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,nR,u_count,x_count,kC,ent,first,
  o8,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,oz,dist,other)
 return body,encoded_chars,stats,lines
def jp(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return eE(data,alphabet_mode,line_size,eol)
def dZ(body,mode,line_size,eol,oJ):
 if not body:
  return b""if not oJ else None
 qC=[];pos=0
 for idx,ln in enumerate(oJ):
  sK=body[pos:pos+ln]
  if len(sK)!=ln:
   return None
  pos+=ln;qC.append(sK)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qC:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qC)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=hB(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in dR:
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
 back=bytes(out);again,_c,_s,_l=eE(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def q1(seq,line_size=64,alphabet_mode="primary",iV=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hL(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nX(v))if v else 0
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
  pA=(data_bits+7)//8;data_bytes=dict_bytes+pA
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pA*8-data_bits)).to_bytes(pA,"big")if pA else b""
  else:
   sym=bytes(pA)
  payload=dictionary+sym;byte_pad=pA*8-data_bits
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
  ko=(f"-----begin {member_name}-----")
  kg=(f"-----end {member_name}-----")
 else:
  ko=(f"-----BEGIN {member_name}-----")
  kg=(f"-----END {member_name}-----")
 kn=ko.encode()+eol;kf=kg.encode()+eol
 sW,lZ,stats,lines=jp(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,oL,u_count,x_count,octal_digit_count,
  kx,j6,o8,lj,max_line_len,mean_line_len
  ,np,px,sg)=stats
 o6=len(lines)
 rz=container_mode in("no_header_footer","header_footer_excluded")
 mo=b""if rz else kn
 mp=b""if rz else kf;body=sW+(eol if lines else b"")
 text=mo+body+mp
 split={"header":0 if rz else 8*len(ko),"header_crlf":0 if
  rz else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*oL,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  np,"other_body_chars":8*sg,"line_crlfs":8*len(eol)*
  o8,"final_crlf":8*len(eol)if lines else 0,"footer":0 if rz
  else 8*len(kg),"footer_crlf":0 if rz else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iX=data_bits;km=total-iX;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rz:
   if not raw.startswith(kn):
    ok=False
   raw=raw[len(kn):]
   if not raw.endswith(kf):
    ok=False
   raw=raw[:len(raw)-len(kf)]if kf else raw
  ix=raw
  if ix!=body:
   ok=False
  iW=dZ(ix,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if iW is None:
   ok=False;iW=b""
  ma=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iW)!=ma:
   ok=False
  if alphabet_mode=="check":
   if len(iW)<4:
    ok=False;iW=b""
   else:
    body,chk=(iW[:-4],iW[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iW=body
  if iW!=payload:
   ok=False
  if len(iW)!=data_bytes:
   ok=False
  fork=iW
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gc=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gc-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lY=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lY+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lY))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+km/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+km\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pb=((0,n,"hex",data_mode,n,8*len(kn),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(ko,member_name,line_size,alphabet_mode,line_size,
  data_bytes,o6,len(kn),lZ,o8,byte_pad,len
  (text),lZ,o6,kx,len(kf),len(
  kf),len(text),line_size,data_mode,len(kn),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(ko.encode()),tuple(kg.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kn)),("data_bytes",data_bytes),("lines",
  o6),("encoded_chars",lZ),("line_breaks",o8),(
  "escape_count",kx),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",oL)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",j6),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  np),("digit_distribution",px),("other_body_chars",
  sg),("body_chars",lZ))
 return{"total":total,"header":km,"preamble":km,
  "payload":iX,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pb,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o8,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":km,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o8,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o8,"archive_pad_bytes":o8,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(o6,lZ,o8,lZ),
  "trailer_hex":(tuple(kf),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kn),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kn),"main_block":len
  (kn),"file_block":len(kn),"archive_block_bytes":len(
  kn)+len(kf),"dir_offset":len(kn),
  "dir_length":o6,"offsets":(len(kn),),"header_bytes":
  kn,"hex_text":text,"escape_chars":kx,"hex_data":
  payload,"hex_encoded":sW}
gj=("primary","boundary","check","minimal","prefix0b",
 "grouped","chrprint")
cy=("octalesc",)
def fF(byte,mode):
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
def dU(data,mode):
 return"".join(fF(byte,mode)for byte in data).encode("ascii")
def ey(mode):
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
def fD(m,mode):
 if mode=="grouped":
  return m.group(1)+m.group(2)
 return m.group(1)
def hw(raw,mode):
 jQ=mode in gj;m8=mode in cy
 if jQ:
  dist=[0]*2
 elif m8:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;b_count=0;one_count=0;nR=0;zero_count=0;x_count=0
 kC=0;oz=0;ia=0;pat=ey(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=fD(m,mode);b_count+=token.count(98)
   nR+=token.count(92);x_count+=token.count(120)
   if jQ:
    ia+=len(digits);zero_count+=digits.count(48)
    one_count+=digits.count(49);dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif m8:
    kC+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oz+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-b_count-one_count-nR-zero_count-x_count-kC\
  -oz
 return(b_count,one_count,nR,zero_count,x_count,kC,ent,
  first,oz,tuple(dist),other,ia)
def cQ(data,mode,line_size,eol):
 raw=dU(data,mode)
 (b_count,one_count,nR,zero_count,x_count,kC,ent,first,
  oz,dist,other,ia)=hw(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=fF(byte,mode).encode("ascii")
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
 o8=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(b_count,one_count,nR,zero_count,x_count,kC,ent,
  first,o8,encoded_chars,max(phys)if phys else 0,round(sum(phys)/
  len(phys),12)if phys else 0.0,oz,dist,other,ia)
 return body,encoded_chars,stats,lines
def fE(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cQ(data,alphabet_mode,line_size,eol)
def cz(body,mode,line_size,eol,oJ):
 if not body:
  return b""if not oJ else None
 qC=[];pos=0
 for idx,ln in enumerate(oJ):
  sK=body[pos:pos+ln]
  if len(sK)!=ln:
   return None
  pos+=ln;qC.append(sK)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qC:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qC)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=ey(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=fD(m,mode)
   if mode in gj:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in cy:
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
def jP(seq,line_size=64,alphabet_mode="primary",iV=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hL(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nX(v))if v else 0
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
  pA=(data_bits+7)//8;data_bytes=dict_bytes+pA
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pA*8-data_bits)).to_bytes(pA,"big")if pA else b""
  else:
   sym=bytes(pA)
  payload=dictionary+sym;byte_pad=pA*8-data_bits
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
  ko=(f"-----begin {member_name}-----")
  kg=(f"-----end {member_name}-----")
 else:
  ko=(f"-----BEGIN {member_name}-----")
  kg=(f"-----END {member_name}-----")
 kn=ko.encode()+eol;kf=kg.encode()+eol
 sW,lZ,stats,lines=fE(payload,alphabet_mode,
  line_size,eol)
 (b_count,one_count,oL,zero_count,x_count,octal_digit_count,
  kx,j6,o8,lj,max_line_len,mean_line_len
  ,np,px,sg,binary_digit_count)=stats
 o6=len(lines)
 rz=container_mode in("no_header_footer","header_footer_excluded")
 mo=b""if rz else kn
 mp=b""if rz else kf;body=sW+(eol if lines else b"")
 text=mo+body+mp
 split={"header":0 if rz else 8*len(ko),"header_crlf":0 if
  rz else 8*len(eol),"b_chars":8*b_count,"one_bit_chars":8*
  one_count,"backslash_chars":8*oL,"zero_bit_chars":8*zero_count,
  "x_chars":8*x_count,"octal_digit_chars":8*octal_digit_count,
  "hex_digit_chars":8*np,"other_body_chars":8*sg,
  "line_crlfs":8*len(eol)*o8,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if rz else 8*len(kg),"footer_crlf":0 if
  rz else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iX=data_bits;km=total-iX;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rz:
   if not raw.startswith(kn):
    ok=False
   raw=raw[len(kn):]
   if not raw.endswith(kf):
    ok=False
   raw=raw[:len(raw)-len(kf)]if kf else raw
  ix=raw
  if ix!=body:
   ok=False
  iW=cz(ix,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if iW is None:
   ok=False;iW=b""
  ma=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iW)!=ma:
   ok=False
  if alphabet_mode=="check":
   if len(iW)<4:
    ok=False;iW=b""
   else:
    body,chk=(iW[:-4],iW[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iW=body
  if iW!=payload:
   ok=False
  if len(iW)!=data_bytes:
   ok=False
  fork=iW
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gc=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gc-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lY=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lY+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lY))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+km/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+km\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pb=((0,n,"binary",data_mode,n,8*len(kn),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(ko,member_name,line_size,alphabet_mode,line_size,
  data_bytes,o6,len(kn),lZ,o8,byte_pad,len
  (text),lZ,o6,kx,len(kf),len(
  kf),len(text),line_size,data_mode,len(kn),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(ko.encode()),tuple(kg.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kn)),("data_bytes",data_bytes),("lines",
  o6),("encoded_chars",lZ),("line_breaks",o8),(
  "escape_count",kx),("text_bytes",len(text)),("b_count",b_count
  ),("one_count",one_count),("backslash_count",oL),("zero_count",
  zero_count),("x_count",x_count),("octal_digit_count",octal_digit_count)
  ,("first_escape_pos",j6),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",np),(
  "digit_distribution",px),("other_body_chars",sg),(
  "body_chars",lZ),("binary_digit_count",binary_digit_count))
 return{"total":total,"header":km,"preamble":km,
  "payload":iX,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pb,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o8,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":km,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o8,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o8,"archive_pad_bytes":o8,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(o6,lZ,o8,lZ),
  "trailer_hex":(tuple(kf),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kn),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kn),"main_block":len
  (kn),"file_block":len(kn),"archive_block_bytes":len(
  kn)+len(kf),"dir_offset":len(kn),
  "dir_length":o6,"offsets":(len(kn),),"header_bytes":
  kn,"binary_text":text,"escape_chars":kx,"binary_data"
  :payload,"binary_encoded":sW}
fk=("primary","boundary","check","minimal","chrprint")
ce=("primary","boundary","check","minimal","chrprint",
 "dent")
b2=("binesc",)
cf=("octalesc",)
def eD(byte,mode):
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
def de(data,mode):
 return"".join(eD(byte,mode)for byte in data).encode("ascii"
  )
def dW(mode):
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
def eB(m,mode):
 return m.group(1)
def gn(raw,mode):
 iq=mode in ce;jQ=mode in b2
 m8=mode in cf
 if iq:
  dist=[0]*10
 elif jQ:
  dist=[0]*2
 elif m8:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;d_count=0;decimal_digit_count=0;nR=0;binary_digit_count=0
 x_count=0;kC=0;oz=0;pat=dW(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=eB(m,mode);d_count+=token.count(100)
   nR+=token.count(92);x_count+=token.count(120)
   if iq:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif jQ:
    binary_digit_count+=len(digits);dist[0]+=digits.count(48)
    dist[1]+=digits.count(49)
   elif m8:
    kC+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oz+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-d_count-decimal_digit_count-nR-binary_digit_count-x_count\
  -kC-oz
 total_digit_count=decimal_digit_count+binary_digit_count+kC+oz
 return(d_count,decimal_digit_count,nR,binary_digit_count,x_count,
  kC,ent,first,oz,tuple(dist),other,total_digit_count)
def cA(data,mode,line_size,eol):
 raw=de(data,mode)
 (d_count,decimal_digit_count,nR,binary_digit_count,x_count,
  kC,ent,first,oz,dist,other,total_digit_count)=gn(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=eD(byte,mode).encode("ascii")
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
 o8=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(d_count,decimal_digit_count,nR,binary_digit_count,x_count,
  kC,ent,first,o8,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,oz,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def eC(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cA(data,alphabet_mode,line_size,eol)
def cm(body,mode,line_size,eol,oJ):
 if not body:
  return b""if not oJ else None
 qC=[];pos=0
 for idx,ln in enumerate(oJ):
  sK=body[pos:pos+ln]
  if len(sK)!=ln:
   return None
  pos+=ln;qC.append(sK)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qC:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qC)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=dW(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=eB(m,mode)
   if mode in fk:
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in b2:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in cf:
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
def ip(seq,line_size=64,alphabet_mode="primary",iV=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hL(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nX(v))if v else 0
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
  pA=(data_bits+7)//8;data_bytes=dict_bytes+pA
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pA*8-data_bits)).to_bytes(pA,"big")if pA else b""
  else:
   sym=bytes(pA)
  payload=dictionary+sym;byte_pad=pA*8-data_bits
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
  ko=(f"-----begin {member_name}-----")
  kg=(f"-----end {member_name}-----")
 else:
  ko=(f"-----BEGIN {member_name}-----")
  kg=(f"-----END {member_name}-----")
 kn=ko.encode()+eol;kf=kg.encode()+eol
 sW,lZ,stats,lines=eC(payload,alphabet_mode,
  line_size,eol)
 (d_count,decimal_digit_count,oL,binary_digit_count,x_count,
  octal_digit_count,kx,j6,o8,lj,
  max_line_len,mean_line_len,np,px,sg,
  total_digit_count)=stats
 o6=len(lines)
 rz=container_mode in("no_header_footer","header_footer_excluded")
 mo=b""if rz else kn
 mp=b""if rz else kf;body=sW+(eol if lines else b"")
 text=mo+body+mp
 split={"header":0 if rz else 8*len(ko),"header_crlf":0 if
  rz else 8*len(eol),"d_chars":8*d_count,"decimal_digit_chars":8*
  decimal_digit_count,"backslash_chars":8*oL,"binary_digit_chars":
  8*binary_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*np,"other_body_chars":8*
  sg,"line_crlfs":8*len(eol)*o8,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if rz else 8*len(kg),
  "footer_crlf":0 if rz else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iX=data_bits;km=total-iX;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rz:
   if not raw.startswith(kn):
    ok=False
   raw=raw[len(kn):]
   if not raw.endswith(kf):
    ok=False
   raw=raw[:len(raw)-len(kf)]if kf else raw
  ix=raw
  if ix!=body:
   ok=False
  iW=cm(ix,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if iW is None:
   ok=False;iW=b""
  ma=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iW)!=ma:
   ok=False
  if alphabet_mode=="check":
   if len(iW)<4:
    ok=False;iW=b""
   else:
    body,chk=(iW[:-4],iW[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iW=body
  if iW!=payload:
   ok=False
  if len(iW)!=data_bytes:
   ok=False
  fork=iW
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gc=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gc-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lY=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lY+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lY))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+km/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+km\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pb=((0,n,"decimal",data_mode,n,8*len(kn),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(ko,member_name,line_size,alphabet_mode,line_size,
  data_bytes,o6,len(kn),lZ,o8,byte_pad,len
  (text),lZ,o6,kx,len(kf),len(
  kf),len(text),line_size,data_mode,len(kn),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(ko.encode()),tuple(kg.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kn)),("data_bytes",data_bytes),("lines",
  o6),("encoded_chars",lZ),("line_breaks",o8),(
  "escape_count",kx),("text_bytes",len(text)),("d_count",d_count
  ),("decimal_digit_count",decimal_digit_count),("backslash_count",
  oL),("binary_digit_count",binary_digit_count),("x_count",x_count
  ),("octal_digit_count",octal_digit_count),("first_escape_pos",
  j6),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",np),("digit_distribution",
  px),("other_body_chars",sg),("body_chars",lZ),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":km,"preamble":km,
  "payload":iX,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pb,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o8,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":km,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o8,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o8,"archive_pad_bytes":o8,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(o6,lZ,o8,lZ),
  "trailer_hex":(tuple(kf),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kn),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kn),"main_block":len
  (kn),"file_block":len(kn),"archive_block_bytes":len(
  kn)+len(kf),"dir_offset":len(kn),
  "dir_length":o6,"offsets":(len(kn),),"header_bytes":
  kn,"decimal_text":text,"escape_chars":kx,
  "decimal_data":payload,"decimal_encoded":sW}
ft=("primary","boundary","check","minimal","chrprint")
ck=("primary","boundary","check","minimal","chrprint")
bN=("descesc","dent")
b4=("binesc",)
cl=("octalesc",)
def eR(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def d8(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def eT(byte,mode):
 if mode=="minimal":
  return"\\t"+d8(byte)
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
  return"\\t"+eR(byte)
 return"\\t"+eR(byte)
def dm(data,mode):
 return"".join(eT(byte,mode)for byte in data).encode("ascii"
  )
def d9(mode):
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
def c4(m,mode):
 return m.group(1)
def gD(raw,mode):
 jb=mode in ck
 iq=mode in bN
 jQ=mode in b4;m8=mode in cl
 if jb:
  dist=[0]*3
 elif iq:
  dist=[0]*10
 elif jQ:
  dist=[0]*2
 elif m8:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;t_count=0;ternary_digit_count=0;nR=0;decimal_digit_count=0
 x_count=0;kC=0;oz=0;pat=d9(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=c4(m,mode)
   t_count+=token.count(116);nR+=token.count(92);x_count+=token.count(120)
   if jb:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif iq:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif jQ:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif m8:
    kC+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oz+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-t_count-ternary_digit_count-nR-decimal_digit_count\
  -x_count-kC-oz
 total_digit_count=ternary_digit_count+decimal_digit_count+kC+oz
 return(t_count,ternary_digit_count,nR,decimal_digit_count,x_count
  ,kC,ent,first,oz,tuple(dist),other,total_digit_count)
def cF(data,mode,line_size,eol):
 raw=dm(data,mode)
 (t_count,ternary_digit_count,nR,decimal_digit_count,x_count,
  kC,ent,first,oz,dist,other,total_digit_count)=gD(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=eT(byte,mode).encode("ascii")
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
 o8=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(t_count,ternary_digit_count,nR,decimal_digit_count,x_count
  ,kC,ent,first,o8,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,oz,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def eS(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cF(data,alphabet_mode,line_size,eol)
def cq(body,mode,line_size,eol,oJ):
 if not body:
  return b""if not oJ else None
 qC=[];pos=0
 for idx,ln in enumerate(oJ):
  sK=body[pos:pos+ln]
  if len(sK)!=ln:
   return None
  pos+=ln;qC.append(sK)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qC:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qC)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=d9(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=c4(m,mode)
   if mode in ft:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in b4:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in cl:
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
def ja(seq,line_size=64,alphabet_mode="primary",iV=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hL(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nX(v))if v else 0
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
  pA=(data_bits+7)//8;data_bytes=dict_bytes+pA
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pA*8-data_bits)).to_bytes(pA,"big")if pA else b""
  else:
   sym=bytes(pA)
  payload=dictionary+sym;byte_pad=pA*8-data_bits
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
  ko=(f"-----begin {member_name}-----")
  kg=(f"-----end {member_name}-----")
 else:
  ko=(f"-----BEGIN {member_name}-----")
  kg=(f"-----END {member_name}-----")
 kn=ko.encode()+eol;kf=kg.encode()+eol
 sW,lZ,stats,lines=eS(payload,alphabet_mode,
  line_size,eol)
 (t_count,ternary_digit_count,oL,decimal_digit_count,x_count,
  octal_digit_count,kx,j6,o8,lj,
  max_line_len,mean_line_len,np,px,sg,
  total_digit_count)=stats
 o6=len(lines)
 rz=container_mode in("no_header_footer","header_footer_excluded")
 mo=b""if rz else kn
 mp=b""if rz else kf;body=sW+(eol if lines else b"")
 text=mo+body+mp
 split={"header":0 if rz else 8*len(ko),"header_crlf":0 if
  rz else 8*len(eol),"t_chars":8*t_count,"ternary_digit_chars":8*
  ternary_digit_count,"backslash_chars":8*oL,"decimal_digit_chars"
  :8*decimal_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*np,"other_body_chars":8*
  sg,"line_crlfs":8*len(eol)*o8,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if rz else 8*len(kg),
  "footer_crlf":0 if rz else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iX=data_bits;km=total-iX;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rz:
   if not raw.startswith(kn):
    ok=False
   raw=raw[len(kn):]
   if not raw.endswith(kf):
    ok=False
   raw=raw[:len(raw)-len(kf)]if kf else raw
  ix=raw
  if ix!=body:
   ok=False
  iW=cq(ix,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if iW is None:
   ok=False;iW=b""
  ma=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iW)!=ma:
   ok=False
  if alphabet_mode=="check":
   if len(iW)<4:
    ok=False;iW=b""
   else:
    body,chk=(iW[:-4],iW[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iW=body
  if iW!=payload:
   ok=False
  if len(iW)!=data_bytes:
   ok=False
  fork=iW
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gc=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gc-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lY=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lY+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lY))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+km/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+km\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pb=((0,n,"ternary",data_mode,n,8*len(kn),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(ko,member_name,line_size,alphabet_mode,line_size,
  data_bytes,o6,len(kn),lZ,o8,byte_pad,len
  (text),lZ,o6,kx,len(kf),len(
  kf),len(text),line_size,data_mode,len(kn),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(ko.encode()),tuple(kg.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kn)),("data_bytes",data_bytes),("lines",
  o6),("encoded_chars",lZ),("line_breaks",o8),(
  "escape_count",kx),("text_bytes",len(text)),("t_count",t_count
  ),("ternary_digit_count",ternary_digit_count),("backslash_count",
  oL),("decimal_digit_count",decimal_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  j6),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",np),("digit_distribution",
  px),("other_body_chars",sg),("body_chars",lZ),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":km,"preamble":km,
  "payload":iX,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pb,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o8,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":km,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o8,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o8,"archive_pad_bytes":o8,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(o6,lZ,o8,lZ),
  "trailer_hex":(tuple(kf),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kn),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kn),"main_block":len
  (kn),"file_block":len(kn),"archive_block_bytes":len(
  kn)+len(kf),"dir_offset":len(kn),
  "dir_length":o6,"offsets":(len(kn),),"header_bytes":
  kn,"ternary_text":text,"escape_chars":kx,
  "ternary_data":payload,"ternary_encoded":sW}
dd=("primary","boundary","check","minimal","chrprint")
bH=("primary","boundary","check","minimal",
 "chrprint")
bx=("ternesc",)
bw=("descesc","dent")
bB=("binesc",)
bI=("octalesc",)
def cU(byte):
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
def bu(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def cW(byte,mode):
 if mode=="minimal":
  return"\\q"+cC(byte)
 if mode=="ternesc":
  return"\\t"+bu(byte)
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
  return"\\q"+cU(byte)
 return"\\q"+cU(byte)
def cn(data,mode):
 return"".join(cW(byte,mode)for byte in data).encode(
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
def b5(m,mode):
 return m.group(1)
def d5(raw,mode):
 fe=mode in bH
 jb=mode in bx
 iq=mode in bw
 jQ=mode in bB
 m8=mode in bI
 if fe:
  dist=[0]*4
 elif jb:
  dist=[0]*3
 elif iq:
  dist=[0]*10
 elif jQ:
  dist=[0]*2
 elif m8:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;q_count=0;quaternary_digit_count=0;nR=0;ternary_digit_count=0
 x_count=0;kC=0;oz=0;pat=cD(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=b5(m,mode)
   q_count+=token.count(113);nR+=token.count(92);x_count+=token.count(120)
   if fe:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif jb:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif iq:
    for c in digits:
     dist[c-48]+=1
   elif jQ:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif m8:
    kC+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oz+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-q_count-quaternary_digit_count-nR-ternary_digit_count\
  -x_count-kC-oz
 total_digit_count=quaternary_digit_count+ternary_digit_count+kC\
  +oz
 return(q_count,quaternary_digit_count,nR,ternary_digit_count,
  x_count,kC,ent,first,oz,tuple(dist),other,
  total_digit_count)
def bX(data,mode,line_size,eol):
 raw=cn(data,mode)
 (q_count,quaternary_digit_count,nR,ternary_digit_count,x_count,
  kC,ent,first,oz,dist,other,total_digit_count)=d5(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=cW(byte,mode).encode("ascii")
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
 o8=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(q_count,quaternary_digit_count,nR,ternary_digit_count,
  x_count,kC,ent,first,o8,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oz,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def cV(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bX(data,alphabet_mode,line_size,eol)
def bJ(body,mode,line_size,eol,oJ):
 if not body:
  return b""if not oJ else None
 qC=[];pos=0
 for idx,ln in enumerate(oJ):
  sK=body[pos:pos+ln]
  if len(sK)!=ln:
   return None
  pos+=ln;qC.append(sK)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qC:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qC)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=cD(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=b5(m,mode)
   if mode in dd:
    value=int(digits,4)
   elif mode in bx:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in bB:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in bI:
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
 back=bytes(out);again,_c,_s,_l=bX(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def fd(seq,line_size=64,alphabet_mode="primary",iV
 ="primary",line_mode="crlf",label_mode="primary",container_mode=
 "primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hL(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nX(v))if v else 0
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
  pA=(data_bits+7)//8;data_bytes=dict_bytes+pA
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pA*8-data_bits)).to_bytes(pA,"big")if pA else b""
  else:
   sym=bytes(pA)
  payload=dictionary+sym;byte_pad=pA*8-data_bits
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
  ko=(f"-----begin {member_name}-----")
  kg=(f"-----end {member_name}-----")
 else:
  ko=(f"-----BEGIN {member_name}-----")
  kg=(f"-----END {member_name}-----")
 kn=ko.encode()+eol;kf=kg.encode()+eol
 sW,lZ,stats,lines=cV(payload,alphabet_mode,
  line_size,eol)
 (q_count,quaternary_digit_count,oL,ternary_digit_count,x_count,
  octal_digit_count,kx,j6,o8,lj,
  max_line_len,mean_line_len,np,px,sg,
  total_digit_count)=stats
 o6=len(lines)
 rz=container_mode in("no_header_footer","header_footer_excluded")
 mo=b""if rz else kn
 mp=b""if rz else kf;body=sW+(eol if lines else b"")
 text=mo+body+mp
 split={"header":0 if rz else 8*len(ko),"header_crlf":0 if
  rz else 8*len(eol),"q_chars":8*q_count,"quaternary_digit_chars":8
  *quaternary_digit_count,"backslash_chars":8*oL,
  "ternary_digit_chars":8*ternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*np,
  "other_body_chars":8*sg,"line_crlfs":8*len(eol)*o8,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if rz else 8*
  len(kg),"footer_crlf":0 if rz else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iX=data_bits;km=total-iX;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rz:
   if not raw.startswith(kn):
    ok=False
   raw=raw[len(kn):]
   if not raw.endswith(kf):
    ok=False
   raw=raw[:len(raw)-len(kf)]if kf else raw
  ix=raw
  if ix!=body:
   ok=False
  iW=bJ(ix,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if iW is None:
   ok=False;iW=b""
  ma=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iW)!=ma:
   ok=False
  if alphabet_mode=="check":
   if len(iW)<4:
    ok=False;iW=b""
   else:
    body,chk=(iW[:-4],iW[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iW=body
  if iW!=payload:
   ok=False
  if len(iW)!=data_bytes:
   ok=False
  fork=iW
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gc=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gc-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lY=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lY+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lY))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+km/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+km\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pb=((0,n,"quaternary",data_mode,n,8*len(kn),8*data_bytes
  ,byte_pad,data_bytes),)
 header_vals=(ko,member_name,line_size,alphabet_mode,line_size,
  data_bytes,o6,len(kn),lZ,o8,byte_pad,len
  (text),lZ,o6,kx,len(kf),len(
  kf),len(text),line_size,data_mode,len(kn),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(ko.encode()),tuple(kg.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kn)),("data_bytes",data_bytes),("lines",
  o6),("encoded_chars",lZ),("line_breaks",o8),(
  "escape_count",kx),("text_bytes",len(text)),("q_count",q_count
  ),("quaternary_digit_count",quaternary_digit_count),("backslash_count",
  oL),("ternary_digit_count",ternary_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  j6),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",np),("digit_distribution",
  px),("other_body_chars",sg),("body_chars",lZ),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":km,"preamble":km,
  "payload":iX,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pb,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o8,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":km,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o8,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o8,"archive_pad_bytes":o8,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(o6,lZ,o8,lZ),
  "trailer_hex":(tuple(kf),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kn),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kn),"main_block":len
  (kn),"file_block":len(kn),"archive_block_bytes":len(
  kn)+len(kf),"dir_offset":len(kn),
  "dir_length":o6,"offsets":(len(kn),),"header_bytes":
  kn,"quaternary_text":text,"escape_chars":kx,
  "quaternary_data":payload,"quaternary_encoded":sW}
fq=("primary","boundary","check","minimal","chrprint")
cg=("primary","boundary","check","minimal","chrprint")
by=("quatesc",)
bM=("ternesc",)
bL=("descesc","dent")
b3=("binesc",)
cj=("octalesc",)
def eK(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def d6(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def bv(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def bK(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def eM(byte,mode):
 if mode=="minimal":
  return"\\5"+d6(byte)
 if mode=="quatesc":
  return"\\q"+bv(byte)
 if mode=="ternesc":
  return"\\t"+bK(byte)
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
  return"\\5"+eK(byte)
 return"\\5"+eK(byte)
def dj(data,mode):
 return"".join(eM(byte,mode)for byte in data).encode("ascii"
  )
def d7(mode):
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
def cX(m,mode):
 return m.group(1)
def gx(raw,mode):
 i0=mode in cg
 fe=mode in by
 jb=mode in bM
 iq=mode in bL
 jQ=mode in b3;m8=mode in cj
 if i0:
  dist=[0]*5
 elif fe:
  dist=[0]*4
 elif jb:
  dist=[0]*3
 elif iq:
  dist=[0]*10
 elif jQ:
  dist=[0]*2
 elif m8:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;five_count=0;senary_digit_count=0;nR=0
 quaternary_digit_count=0;x_count=0;kC=0;oz=0
 pat=d7(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=cX(m,mode)
   if i0:
    five_count+=token.count(53)
   nR+=token.count(92);x_count+=token.count(120)
   if i0:
    senary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif fe:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif jb:
    for c in digits:
     dist[c-48]+=1
   elif iq:
    for c in digits:
     dist[c-48]+=1
   elif jQ:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif m8:
    kC+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oz+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-five_count-senary_digit_count-nR-quaternary_digit_count\
  -x_count-kC-oz
 total_digit_count=senary_digit_count+quaternary_digit_count+kC+oz
 return(five_count,senary_digit_count,nR,quaternary_digit_count,
  x_count,kC,ent,first,oz,tuple(dist),other,
  total_digit_count)
def cE(data,mode,line_size,eol):
 raw=dj(data,mode)
 (five_count,senary_digit_count,nR,quaternary_digit_count,x_count,
  kC,ent,first,oz,dist,other,total_digit_count)=gx(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=eM(byte,mode).encode("ascii")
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
 o8=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(five_count,senary_digit_count,nR,quaternary_digit_count,
  x_count,kC,ent,first,o8,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oz,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def eL(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cE(data,alphabet_mode,line_size,eol)
def co(body,mode,line_size,eol,oJ):
 if not body:
  return b""if not oJ else None
 qC=[];pos=0
 for idx,ln in enumerate(oJ):
  sK=body[pos:pos+ln]
  if len(sK)!=ln:
   return None
  pos+=ln;qC.append(sK)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qC:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qC)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=d7(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=cX(m,mode)
   if mode in fq:
    value=int(digits,5)
   elif mode in by:
    value=int(digits,4)
   elif mode in bM:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in b3:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in cj:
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
def iZ(seq,line_size=64,alphabet_mode="primary",iV=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hL(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nX(v))if v else 0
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
  pA=(data_bits+7)//8;data_bytes=dict_bytes+pA
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pA*8-data_bits)).to_bytes(pA,"big")if pA else b""
  else:
   sym=bytes(pA)
  payload=dictionary+sym;byte_pad=pA*8-data_bits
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
  ko=(f"-----begin {member_name}-----")
  kg=(f"-----end {member_name}-----")
 else:
  ko=(f"-----BEGIN {member_name}-----")
  kg=(f"-----END {member_name}-----")
 kn=ko.encode()+eol;kf=kg.encode()+eol
 sW,lZ,stats,lines=eL(payload,alphabet_mode,
  line_size,eol)
 (five_count,senary_digit_count,oL,quaternary_digit_count,x_count,
  octal_digit_count,kx,j6,o8,lj,
  max_line_len,mean_line_len,np,px,sg,
  total_digit_count)=stats
 o6=len(lines)
 rz=container_mode in("no_header_footer","header_footer_excluded")
 mo=b""if rz else kn
 mp=b""if rz else kf;body=sW+(eol if lines else b"")
 text=mo+body+mp
 split={"header":0 if rz else 8*len(ko),"header_crlf":0 if
  rz else 8*len(eol),"five_chars":8*five_count,"senary_digit_chars"
  :8*senary_digit_count,"backslash_chars":8*oL,
  "quaternary_digit_chars":8*quaternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*np,
  "other_body_chars":8*sg,"line_crlfs":8*len(eol)*o8,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if rz else 8*
  len(kg),"footer_crlf":0 if rz else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iX=data_bits;km=total-iX;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rz:
   if not raw.startswith(kn):
    ok=False
   raw=raw[len(kn):]
   if not raw.endswith(kf):
    ok=False
   raw=raw[:len(raw)-len(kf)]if kf else raw
  ix=raw
  if ix!=body:
   ok=False
  iW=co(ix,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if iW is None:
   ok=False;iW=b""
  ma=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iW)!=ma:
   ok=False
  if alphabet_mode=="check":
   if len(iW)<4:
    ok=False;iW=b""
   else:
    body,chk=(iW[:-4],iW[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iW=body
  if iW!=payload:
   ok=False
  if len(iW)!=data_bytes:
   ok=False
  fork=iW
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gc=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gc-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lY=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lY+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lY))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+km/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+km\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pb=((0,n,"quinary",data_mode,n,8*len(kn),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(ko,member_name,line_size,alphabet_mode,line_size,
  data_bytes,o6,len(kn),lZ,o8,byte_pad,len
  (text),lZ,o6,kx,len(kf),len(
  kf),len(text),line_size,data_mode,len(kn),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(ko.encode()),tuple(kg.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kn)),("data_bytes",data_bytes),("lines",
  o6),("encoded_chars",lZ),("line_breaks",o8),(
  "escape_count",kx),("text_bytes",len(text)),("five_count",
  five_count),("senary_digit_count",senary_digit_count),(
  "backslash_count",oL),("quaternary_digit_count",
  quaternary_digit_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",j6),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  np),("digit_distribution",px),("other_body_chars",
  sg),("body_chars",lZ),("total_digit_count",
  total_digit_count))
 return{"total":total,"header":km,"preamble":km,
  "payload":iX,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pb,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o8,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":km,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o8,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o8,"archive_pad_bytes":o8,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(o6,lZ,o8,lZ),
  "trailer_hex":(tuple(kf),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kn),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kn),"main_block":len
  (kn),"file_block":len(kn),"archive_block_bytes":len(
  kn)+len(kf),"dir_offset":len(kn),
  "dir_length":o6,"offsets":(len(kn),),"header_bytes":
  kn,"quinary_text":text,"escape_chars":kx,
  "quinary_data":payload,"quinary_encoded":sW}
def b6(seq,line_size=64,alphabet_mode="primary",
 iV="primary",line_mode="crlf",label_mode="primary",
 container_mode="primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hL(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nX(v))if v else 0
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
  pA=(data_bits+7)//8;data_bytes=dict_bytes+pA
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pA*8-data_bits)).to_bytes(pA,"big")if pA else b""
  else:
   sym=bytes(pA)
  payload=dictionary+sym;byte_pad=pA*8-data_bits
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
  ko=(f"-----begin {member_name}-----")
  kg=(f"-----end {member_name}-----")
 else:
  ko=(f"-----BEGIN {member_name}-----")
  kg=(f"-----END {member_name}-----")
 kn=ko.encode()+eol;kf=kg.encode()+eol
 sW,lZ,stats,lines=bD(payload,
  alphabet_mode,line_size,eol)
 (x_marker_count,enneatriacontary_digit_count,oL,
  octatriacontary_digit_count,x_count,octal_digit_count,kx,
  j6,o8,lj,max_line_len,mean_line_len,np,
  px,sg,total_digit_count)=stats
 o6=len(lines)
 rz=container_mode in("no_header_footer","header_footer_excluded")
 mo=b""if rz else kn
 mp=b""if rz else kf;body=sW+(eol if lines else b"")
 text=mo+body+mp
 split={"header":0 if rz else 8*len(ko),"header_crlf":0 if
  rz else 8*len(eol),"x_marker_chars":8*x_marker_count,
  "enneatriacontary_digit_chars":8*enneatriacontary_digit_count,
  "backslash_chars":8*oL,"octatriacontary_digit_chars":8*
  octatriacontary_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*np,"other_body_chars":8*
  sg,"line_crlfs":8*len(eol)*o8,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if rz else 8*len(kg),
  "footer_crlf":0 if rz else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iX=data_bits;km=total-iX;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rz:
   if not raw.startswith(kn):
    ok=False
   raw=raw[len(kn):]
   if not raw.endswith(kf):
    ok=False
   raw=raw[:len(raw)-len(kf)]if kf else raw
  ix=raw
  if ix!=body:
   ok=False
  iW=bq(ix,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if iW is None:
   ok=False;iW=b""
  ma=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iW)!=ma:
   ok=False
  if alphabet_mode=="check":
   if len(iW)<4:
    ok=False;iW=b""
   else:
    body,chk=(iW[:-4],iW[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iW=body
  if iW!=payload:
   ok=False
  if len(iW)!=data_bytes:
   ok=False
  fork=iW
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gc=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gc-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lY=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lY+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lY))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+km/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+km\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pb=((0,n,"icosididary",data_mode,n,8*len(kn),8*
  data_bytes,byte_pad,data_bytes),)
 header_vals=(ko,member_name,line_size,alphabet_mode,line_size,
  data_bytes,o6,len(kn),lZ,o8,byte_pad,len
  (text),lZ,o6,kx,len(kf),len(
  kf),len(text),line_size,data_mode,len(kn),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(ko.encode()),tuple(kg.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kn)),("data_bytes",data_bytes),("lines",
  o6),("encoded_chars",lZ),("line_breaks",o8),(
  "escape_count",kx),("text_bytes",len(text)),("x_marker_count",
  x_marker_count),("enneatriacontary_digit_count",
  enneatriacontary_digit_count),("backslase_count",oL),(
  "octatriacontary_digit_count",octatriacontary_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  j6),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",np),("digit_distribution",
  px),("other_body_chars",sg),("body_chars",lZ),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":km,"preamble":km,
  "payload":iX,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pb,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o8,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":km,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o8,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o8,"archive_pad_bytes":o8,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(o6,lZ,o8,lZ),
  "trailer_hex":(tuple(kf),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kn),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kn),"main_block":len
  (kn),"file_block":len(kn),"archive_block_bytes":len(
  kn)+len(kf),"dir_offset":len(kn),
  "dir_length":o6,"offsets":(len(kn),),"header_bytes":
  kn,"enneatriacontary_text":text,"escape_chars":kx,
  "enneatriacontary_data":payload,"enneatriacontary_encoded":sW}
def bF(ids):
 key=tuple(ids)
 if key in fp:
  return fp[key]
 result=a0(list(ids));fp[key]=result
 return result
def a0(ids):
 freq=kh(ids);n,v=len(ids),len(freq);vk=vk_of(freq)
 freqs=list(freq.values());v1,v2=vk.get(1,0),vk.get(2,0)
 h=eq(freq)if n else 0.0;h_bits=h/math.log(2)
 ln_v=math.log(v)if v>1 else 0.0;even=ratio(h,ln_v)
 plugin=(r12(h),r12(h_bits),r12(h/math.log(10)),r12(math.exp(h))if n else
  0.0,r12(even),r12(1-even)if ln_v>0 else 0.0,r12(ln_v-h)if v else 0.0)
 core=b6(ids)
 ca=float(b6(ids,alphabet_mode=
  "octatriacontesc")["total"])
 bZ=float(b6(ids,alphabet_mode=
  "heptatriacontesc")["total"])
 b9=float(b6(ids,alphabet_mode=
  "hexatriacontesc")["total"])
 b0=float(b6(ids,alphabet_mode=
  "pentatriacontesc")["total"])
 b1=float(b6(ids,alphabet_mode=
  "tetratriacontesc")["total"])
 cx=float(b6(ids,alphabet_mode=
  "tritriacontesc")["total"])
 cJ=float(b6(ids,alphabet_mode=
  "dotriacontesc")["total"])
 ct=float(b6(ids,alphabet_mode=
  "hentriacontesc")["total"])
 dP=float(b6(ids,alphabet_mode=
  "triacontesc")["total"])
 c8=float(b6(ids,alphabet_mode=
  "enneaicosesc")["total"])
 dK=float(b6(ids,alphabet_mode=
  "octaicosesc")["total"])
 da=float(b6(ids,alphabet_mode=
  "heptaicosesc")["total"])
 dF=float(b6(ids,alphabet_mode=
  "hexaicosesc")["total"])
 dc=float(b6(ids,alphabet_mode=
  "pentaicosesc")["total"])
 cv=float(b6(ids,alphabet_mode=
  "icositetresc")["total"])
 db=float(b6(ids,alphabet_mode=
  "icositriesc")["total"])
 dG=float(b6(ids,alphabet_mode=
  "icosididesc")["total"])
 dH=float(b6(ids,alphabet_mode=
  "icosihenesc")["total"])
 gX=float(b6(ids,alphabet_mode="icosaesc")[
  "total"])
 dv=float(b6(ids,alphabet_mode=
  "enneaesc")["total"])
 eo=float(b6(ids,alphabet_mode="octaesc"
  )["total"])
 dD=float(b6(ids,alphabet_mode=
  "heptaesc")["total"])
 eg=float(b6(ids,alphabet_mode="hexaesc"
  )["total"])
 dL=float(b6(ids,alphabet_mode=
  "pentaesc")["total"])
 dO=float(b6(ids,alphabet_mode=
  "tetraesc")["total"])
 fg=float(b6(ids,alphabet_mode="triesc")[
  "total"])
 e2=float(b6(ids,alphabet_mode="duoesc")[
  "total"])
 gh=float(b6(ids,alphabet_mode="unesc")[
  "total"])
 iR=float(b6(ids,alphabet_mode="nonesc")[
  "total"])
 f4=float(b6(ids,alphabet_mode="octesc")[
  "total"])
 ff=float(b6(ids,alphabet_mode="septesc")
  ["total"])
 i2=float(b6(ids,alphabet_mode="senesc")[
  "total"])
 g8=float(iZ(ids)["total"])
 er=float(fd(ids)["total"])
 hh=float(ja(ids)["total"])
 gI=float(ip(ids)["total"])
 ib=float(jP(ids)["total"])
 oA=float(q1(ids)["total"]);kD=float(m7(ids)["total"])
 kT=float(nk(ids)["total"])
 kH=float(nf(ids)["total"]);q6=float(tb(ids)["total"])
 n7=float(qG(ids)["total"]);mA=float(oy(ids)["total"])
 ns=float(pH(ids)["total"]);nx=float(pJ(ids)["total"])
 nd=float(pf(ids)["total"]);pa=float(rL(ids)["total"])
 rP=float(tE(ids)["total"]);h8=float(jM(ids)["total"])
 pP=float(sq(ids)["total"])
 h3=float(jH(ids)["total"])
 h5=float(jJ(ids)["total"])
 h4=float(jI(ids)["total"])
 h7=float(jL(ids)["total"])
 hZ=float(jF(ids)["total"])
 h0=float(jG(ids)["total"])
 h6=float(jK(ids)["total"])
 nB=float(pO(ids)["total"]);pN=float(so(ids)["total"])
 pK=float(sl(ids)["total"]);oC=float(q3(ids)["total"])
 oB=float(q2(ids)["total"]);ow=float(qZ(ids)["total"])
 pL=float(sm(ids)["total"]);o9=float(rK(ids)["total"])
 pU=float(ss(ids)["total"]);nP=float(qp(ids)["total"])
 oI=float(rc(ids)["total"]);nQ=float(qr(ids)["total"])
 nW=float(qy(ids)["total"]);pl=float(rQ(ids)["total"])
 qo=float(sC(ids)["total"]);lX=float(n6(ids)["total"])
 pD=float(sf(ids)["total"])
 i3=float(kR(ids)["total"])
 pS=float(sr(ids)["total"]);nC=float(pT(ids)["total"])
 mr=float(ox(ids)["total"]);sp=float(ua(ids)["total"])
 jV=float(lK(ids)["total"]);oX=float(rr(ids)["total"])
 fR=float(gE(ids,0.5)[0])if n else 0.0
 kz=float(mP(ids)["total"])
 mQ=float(oV(ids)["total"]);mN=float(oS(ids)["total"])
 oR=float(rn(ids)["total"]);mO=float(oT(ids)["total"])
 oU=float(rp(ids)["total"])
 i6=float(kW(ids)["total"])
 oQ=float(rk(ids)["total"]);nD=float(pV(ids)["total"])
 ie=float(jU(ids)["total"])
 gJ=float(ir(ids)["total"]);b_lz=float(core["total"])
 per_token=ratio(b_lz,n);occ_lengths=core["allocated"];sU=l4(ids)
 pm_c=tz(ids);gol=kj(ids);rans_c=pk(ids);tans_c=pC(ids)
 oH,_,_=iD(freq)
 mB=float(sum(f*oH[x]for x,f in freq.items()))
 he=float(sum(f*(0 if f==n else math.ceil(-math.log2(f/n)))for
  f in freq.values()))if n else 0.0
 tc=n*h_bits;_,rm=tg(ids);bwt=qx(ids);ppm=rN(ids)
 ctw=qH(ids);rep=f8(ids);dmc=qN(ids)
 mR=float(oW(ids)["total"])
 iT=[("enneatriacontary",b_lz),("octatriacontary",
  ca),("heptatriacontary",bZ),(
  "hexatriacontary",b9),("pentatriacontary",
  b0),("tetratriacontary",b1),(
  "tritriacontary",cx),("dotriacontary",
  cJ),("hentriacontary",ct),(
  "triacontary",dP),("enneaicosary",c8),(
  "octaicosary",dK),("heptaicosary",da),(
  "hexaicosary",dF),("pentaicosary",dc),(
  "icositetradary",cv),("icositridary",
  db),("icosididary",dG),("icosihenary",
  dH),("icosary",gX),("enneadecary",
  dv),("octodecary",eo),("heptadecary",
  dD),("hexadecary",eg),("pentadecary",
  dL),("tetradecary",dO),("tridecary",
  fg),("duodecary",e2),("undecary",
  gh),("nonary",iR),("octonary",f4),(
  "septenary",ff),("senary",i2),("quinary",
  g8),("quaternary",er),("ternary",hh
  ),("decimal",gI),("binary",ib),("hex",oA),(
  "octal",kD),("shell",kT),("regex",kH),("js",
  q6),("css",n7),("hent",mA),("uesc",ns),(
  "utf7",nx),("puny",nd),("pct",pa),("qp",rP
  ),("base91",h8),("z85",pP),("base45",h3),(
  "base62",h5),("base58",h4),("base85",h7),
  ("base16",hZ),("base32",h0),("base64",h6)
  ,("yenc",nB),("xxe",pN),("uue",pK),("hqx",
  oC),("hog",oB),("grp",ow),("wad",pL),("pak"
  ,o9),("zoo",pU),("arc",nP),("lha",oI),(
  "arj",nQ),("cab",nW),("rar",pl),("ar",qo),(
  "cpio",lX),("tar",pD),("7z",i3),("zip",
  pS),("zlib",nC),("gzip",mr),("xz",sp),(
  "bzip2",jV),("lzx",oX),("lznt1",kz),("lzrw",
  mQ),("lzjb",mN),("lzf",oR),("lzma",mO),(
  "lzo",oU),("snappy",i6),("lz4",oQ),("zstd",
  nD),("brotli",ie),("deflate",gJ),("lzss",
  mR),("lzw",float(rq(ids)["total"])),("lz77",mR),(
  "adaptive_huffman",float(gF(ids))),("elias_delta",float(
  sU["totals"]["delta"])),("elias_gamma",float(sU["totals"][
  "gamma"])),("elias_omega",float(sU["totals"]["omega"])),(
  "package_merge",float(pm_c["total"])),("golomb",float(gol["total"])),(
  "huffman",mB),("shannon_length",he),("fixed_length",
  float(n*nX(v))if v>1 else 0.0),("byte_8n",float(8*n)),(
  "arithmetic_ideal",tc),("arithmetic_terminated",tc+2 if n
  else 0.0),("adaptive_arithmetic",fR),("tans",tans_c[
  "total_bits"]),("rans",rans_c["total_bits"]),("dmc",dmc["total_bits"]),
  ("repair",rep["b_fixed"]),("ctw",ctw["total_bits"]),("ppm",ppm[
  "total_bits"]),("bwt_mtf",bwt["b_mtf"]),("lz78",rm)]
 jY=tuple((label,r12(other),r12(b_lz-other),r12(ratio(b_lz,other
  )),r12(other-b_lz),r12(ratio(other,b_lz)))for label,other in
  iT)
 elems=core["elements"];counts=core["counts"];oN=counts.get("literal",0)
 rep_n=0;mb=0;tX=oN;iL=core["archive_blocks"]
 gf=core["extra_n"];sH=core["chunks"]
 def pz(vals):
  return(r12(to(vals)),r12(o2(vals)),min(vals)if vals else 0,
   max(vals)if vals else 0,r12(tA(vals)))
 def ob(vals):
  cnts=Counter(vals)
  return tuple((x,cnts[x],r12(ratio(cnts[x],len(vals))))for x in sorted(
   cnts))
 def lS(pairs):
  tot=sum(c for _lab,c in pairs)
  return tuple((lab,c,r12(ratio(c,tot)))for lab,c in pairs)
 lit_freq=core["lit_freq"];rg=[(x,lit_freq.get(x,0))for x in core["distinct"]]
 te=sorted(rg,key=lambda r:(-r[1],repr(r[0])))[:10]
 mJ=sorted(rg,key=lambda r:(r[1],repr(r[0])))[:10]
 width_v=nX(v)if v>1 else 0;header=core["header"];payload=core["payload"]
 split=core["split"]
 nm=tuple((label,bits,r12(ratio(bits,b_lz)))for label,bits in((
  "header",split["header"]),("header_crlf",split["header_crlf"]),(
  "x_marker_chars",split["x_marker_chars"]),(
  "enneatriacontary_digit_chars",split["enneatriacontary_digit_chars"]),(
  "backslash_chars",split["backslash_chars"]),(
  "octatriacontary_digit_chars",split["octatriacontary_digit_chars"]),(
  "x_chars",split["x_chars"]),("octal_digit_chars",split[
  "octal_digit_chars"]),("hex_digit_chars",split["hex_digit_chars"]),(
  "other_body_chars",split["other_body_chars"]),("line_crlfs",split[
  "line_crlfs"]),("final_crlf",split["final_crlf"]),("footer",split[
  "footer"]),("footer_crlf",split["footer_crlf"]),))
 tQ=tuple((label,r12(other),r12(other-b_lz),r12(ratio(other,b_lz)))
  for label,other in(("fixed_length",float(n*width_v)),("stored",float(8+
  8*n)),("byte_8n",float(8*n))))
 ml_vals=core["ml_vals"];of_vals=core["of_vals"];jW=[e[6]for e in elems]
 g7=(core["total"],r12(per_token),r12(ratio(payload,n)),r12(
  per_token-h_bits),r12(ratio(per_token,h_bits)),r12(ratio(h_bits,
  per_token)),r12(b_lz-tc),header,payload,r12(ratio(header,b_lz)),
  r12(ratio(payload,b_lz)),tX,oN,rep_n,mb,sH,
  iL,gf,n,r12(ratio(tX,n)),r12(ratio(n,n)),r12
  (ratio(rep_n+mb,tX)),pz(ml_vals),pz(of_vals)
  ,pz(jW),ob(ml_vals),ob(of_vals),ob
  (core["rep_slots"]),ob([e[2]for e in elems]),nm,(core[
  "wlit"],core["chunk_size"],core["window"]),(sH,iL,
  gf),(tX,sH,n),tuple(te),tuple(mJ),(
  core["decode_ok"],core["covered"],core["consumed"],core["trailing"]),
  tQ,lS((("ml_2",sum(1 for x in ml_vals if x==2)),("ml_3",
  sum(1 for x in ml_vals if x==3)),("ml_4_6",sum(1 for x in ml_vals if 4
  <=x<=6)),("ml_7_12",sum(1 for x in ml_vals if 7<=x<=12)),("ml_13_32",
  sum(1 for x in ml_vals if 13<=x<=32)),("ml_33_plus",sum(1 for x in
  ml_vals if x>=33)))),lS((("of_1",sum(1 for x in of_vals if x==1
  )),("of_2",sum(1 for x in of_vals if x==2)),("of_3_4",sum(1 for x in
  of_vals if 3<=x<=4)),("of_5_8",sum(1 for x in of_vals if 5<=x<=8)),(
  "of_9_32",sum(1 for x in of_vals if 9<=x<=32)),("of_33_plus",sum(1 for
  x in of_vals if x>=33)))),tuple((lab,c,r12(ratio(c,tot)))for lab,c,tot
  in(("entry",sH,sH),("header_block",iL,sH),(
  "extra_block",gf,sH),("token",tX,tX),(
  "literal",oN,tX),("rep_match",rep_n,tX),(
  "explicit_match",mb,tX),("match",rep_n+mb,tX)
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
 kZ=(list(elems[:10]),list(elems[max(0,len(elems)-10):]))
 ks=sorted({k for k in(1,2,4,8,16,32,64,128,256)if k<=n}|({n}if n else
  set()))
 kF,prev=[],None
 for k in ks:
  pc=b6(ids[:k]);pay_k=pc["total"];elem_k=len(pc["elements"])
  vals=(float(pay_k),ratio(pay_k,k),ratio(pay_k,k))
  if prev is None:
   sQ=(0.0,)*6
  else:
   sQ=(r12(vals[0]-prev[0]),r12(ratio(vals[0],prev[0])),r12(vals[1]-
    prev[1]),r12(ratio(vals[1],prev[1])),r12(vals[2]-prev[2]),r12(ratio(
    vals[2],prev[2])))
  kF.append((k,elem_k,pay_k,r12(vals[1]),r12(vals[2]))+sQ);prev=vals
 bY=(g7,jY,kZ,tuple(
  kF))
 primary=per_token
 def k0(label,seq=None,**kw):
  if seq is None:
   seq=ids
  seq=list(seq);c=b6(seq,**kw);bpt=ratio(c["total"],len(seq))
  return(label,c["total"],r12(bpt),c["header"],c["payload"],len(c[
   "elements"]),c["counts"].get("rep_match",0)+c["counts"].get(
   "explicit_match",0),c["counts"].get("uncompressed_chunk",0),r12(bpt-
   per_token),r12(ratio(bpt,per_token)),c["decode_ok"])
 hapax={x for x,f in freq.items()if f==1};dis={x for x,f in freq.items()if f<2}
 def lL(cap_k):
  seen=Counter();out=[]
  for x in ids:
   seen[x]+=1;out.append(x if seen[x]<=cap_k else"__overflow__")
  return out
 jc=[k0("line_76",line_size=76),k0("line_72",
  line_size=72),k0("no_wrapping",line_size=0),k0(
  "escape_boundary_60",alphabet_mode="boundary",line_size=60),k0
  ("minimal_enneatriacontary",alphabet_mode="minimal"),k0(
  "octatriacontary_escape",alphabet_mode="octatriacontesc"),k0(
  "heptatriacontary_escape",alphabet_mode="heptatriacontesc"),k0
  ("hexatriacontary_escape",alphabet_mode="hexatriacontesc"),k0(
  "pentatriacontary_escape",alphabet_mode="pentatriacontesc"),k0
  ("tetratriacontary_escape",alphabet_mode="tetratriacontesc"),
  k0("tritriacontary_escape",alphabet_mode="tritriacontesc"),
  k0("dotriacontary_escape",alphabet_mode="dotriacontesc"),
  k0("hentriacontary_escape",alphabet_mode="hentriacontesc"),
  k0("triacontary_escape",alphabet_mode="triacontesc"),
  k0("enneaicosary_escape",alphabet_mode="enneaicosesc"),
  k0("octaicosary_escape",alphabet_mode="octaicosesc"),
  k0("heptaicosary_escape",alphabet_mode="heptaicosesc"),
  k0("hexaicosary_escape",alphabet_mode="hexaicosesc"),
  k0("pentaicosary_escape",alphabet_mode="pentaicosesc"),
  k0("icositetradary_escape",alphabet_mode="icositetresc"),
  k0("icositridary_escape",alphabet_mode="icositriesc"),
  k0("icosididary_escape",alphabet_mode="icosididesc"),
  k0("icosihenary_escape",alphabet_mode="icosihenesc"),
  k0("icosary_escape",alphabet_mode="icosaesc"),k0(
  "enneadecary_escape",alphabet_mode="enneaesc"),k0(
  "octodecary_escape",alphabet_mode="octaesc"),k0(
  "heptadecary_escape",alphabet_mode="heptaesc"),k0(
  "hexadecary_escape",alphabet_mode="hexaesc"),k0(
  "pentadecary_escape",alphabet_mode="pentaesc"),k0(
  "tetradecary_escape",alphabet_mode="tetraesc"),k0(
  "tridecary_escape",alphabet_mode="triesc"),k0(
  "duodecary_escape",alphabet_mode="duoesc"),k0(
  "undecary_escape",alphabet_mode="unesc"),k0("nonary_escape",
  alphabet_mode="nonesc"),k0("octonary_escape",alphabet_mode=
  "octesc"),k0("septenary_escape",alphabet_mode="septesc"),
  k0("senary_escape",alphabet_mode="senesc"),k0(
  "quinary_escape",alphabet_mode="quinesc"),k0(
  "quaternary_escape",alphabet_mode="quatesc"),k0(
  "ternary_escape",alphabet_mode="ternesc"),k0("decimal_escape",
  alphabet_mode="descesc"),k0("decimal_entity",alphabet_mode=
  "dent"),k0("binary_escape",alphabet_mode="binesc"),k0
  ("hex_escape",alphabet_mode="hexesc"),k0("octal_escape",
  alphabet_mode="octalesc"),k0("shell_escape",alphabet_mode=
  "shellesc"),k0("regex_escape",alphabet_mode="regexesc"),
  k0("js_escape",alphabet_mode="jsesc"),k0("css_escape"
  ,alphabet_mode="cssesc"),k0("html_entity",alphabet_mode="hent"
  ),k0("chr_printable",alphabet_mode="chrprint"),k0(
  "checksum_double_sha256",alphabet_mode="check"),k0("lf",
  line_mode="lf"),k0("longer_label",label_mode="longer"),
  k0("no_header_footer",container_mode="no_header_footer"),
  k0("header_footer_excluded",container_mode=
  "header_footer_excluded"),k0("crlfs_excluded",container_mode=
  "crlfs_excluded"),k0("container_excluded",container_mode=
  "data_only"),k0("data_8bit",data_mode="byte8"),k0(
  "data_utf8_newline",data_mode="utf8"),k0("data_dictionary",
  data_mode="dictionary"),k0("reversed",list(reversed(ids))),
  k0("hapax_merged",["__hapax__"if x in hapax else x for x in
  ids]),k0("hapax_removed",[x for x in ids if x not in hapax]),
  k0("dis_merged",["__dis__"if x in dis else x for x in ids])]
 for cap_k in(2,3,5):
  jc.append(k0(f"cap_{cap_k}_overflow",lL(
   cap_k)))
 half=n//2
 tv=[k0("first_half",ids[:half]),k0("second_half",
  ids[half:]),k0("even_positions",ids[1::2]),k0(
  "odd_positions",ids[0::2])]
 if hapax:
  oe=hL(hapax)[0];qO=[x for x in ids if x!=oe]
 else:
  qO=list(ids)
 sS=[]
 for x in ids:
  sS.append(x)
  if x in hapax:
   sS.append(x)
 kP=[k0("drop_one_hapax_type",qO),k0(
  "duplicate_hapax",sS)]
 variants=(tuple(jc),tuple(tv),tuple(kP))
 sgt=tS(freq)if n else{"h":0.0,"p0":0.0}
 r7=(sgt["h"]-sgt["p0"]*math.log(sgt["p0"]/v1)if sgt["p0"]>0 and v1
  >0 else sgt["h"])
 sb_h=nh(freq)[0];katz_h=iF(freq)[0];jm_h=l7(jm_qs(freqs))
 kn_h,mkn_h,_=mG(freq);wb_h,pM,_=nz(freq)
 sY,rY,sd_b=eX(ids);huff_l=ratio(mB,n)
 pu=ratio(he,n);s1=float(nX(v))if v>1 else 0.0
 jA=(gE(ids,0.5)[0]/n if n else 0.0);lz_pt=ratio(rm,n)
 lz_c=len(mM(ids)["phrases"]);ti=lz_c*math.log2(n)/n if n>1 else 0.0
 ln2=math.log(2);ppm_pt=ratio(ppm["total_bits"],n)
 tB=ratio(sum(ppm["escape_counts"].values()),n)
 sY=[("enneatriacontary",ratio(b_lz,n)*ln2),("octatriacontary",ratio
  (ca,n)*ln2),("heptatriacontary",ratio(
  bZ,n)*ln2),("hexatriacontary",ratio(
  b9,n)*ln2),("pentatriacontary",ratio(
  b0,n)*ln2),("tetratriacontary",ratio(
  b1,n)*ln2),("tritriacontary",ratio(
  cx,n)*ln2),("dotriacontary",ratio(cJ
  ,n)*ln2),("hentriacontary",ratio(ct,n)*ln2),(
  "triacontary",ratio(dP,n)*ln2),("enneaicosary",ratio(
  c8,n)*ln2),("octaicosary",ratio(dK,n)*
  ln2),("heptaicosary",ratio(da,n)*ln2),("hexaicosary",
  ratio(dF,n)*ln2),("pentaicosary",ratio(
  dc,n)*ln2),("icositetradary",ratio(cv
  ,n)*ln2),("icositridary",ratio(db,n)*ln2),(
  "icosididary",ratio(dG,n)*ln2),("icosihenary",ratio(
  dH,n)*ln2),("icosary",ratio(gX,n)*ln2),(
  "enneadecary",ratio(dv,n)*ln2),("octodecary",ratio(
  eo,n)*ln2),("heptadecary",ratio(dD,n)*ln2)
  ,("hexadecary",ratio(eg,n)*ln2),("pentadecary",ratio(
  dL,n)*ln2),("tetradecary",ratio(dO,n)*ln2
  ),("tridecary",ratio(fg,n)*ln2),("duodecary",ratio(
  e2,n)*ln2),("undecary",ratio(gh,n)*ln2),(
  "nonary",ratio(iR,n)*ln2),("octonary",ratio(f4,n)
  *ln2),("septenary",ratio(ff,n)*ln2),("senary",ratio(
  i2,n)*ln2),("quinary",ratio(g8,n)*ln2),(
  "quaternary",ratio(er,n)*ln2),("ternary",ratio(
  hh,n)*ln2),("decimal",ratio(gI,n)*ln2),("binary",
  ratio(ib,n)*ln2),("hex",ratio(oA,n)*ln2),("octal",
  ratio(kD,n)*ln2),("shell",ratio(kT,n)*ln2),("regex",
  ratio(kH,n)*ln2),("js",ratio(q6,n)*ln2),("css",ratio(
  n7,n)*ln2),("hent",ratio(mA,n)*ln2),("uesc",ratio(
  ns,n)*ln2),("utf7",ratio(nx,n)*ln2),("puny",ratio(
  nd,n)*ln2),("pct",ratio(pa,n)*ln2),("qp",ratio(rP,
  n)*ln2),("base91",ratio(h8,n)*ln2),("z85",ratio(pP,n)*
  ln2),("base45",ratio(h3,n)*ln2),("base62",ratio(h5,
  n)*ln2),("base58",ratio(h4,n)*ln2),("base85",ratio(
  h7,n)*ln2),("base16",ratio(hZ,n)*ln2),("base32",
  ratio(h0,n)*ln2),("base64",ratio(h6,n)*ln2),("yenc"
  ,ratio(nB,n)*ln2),("xxe",ratio(pN,n)*ln2),("uue",ratio(
  pK,n)*ln2),("hqx",ratio(oC,n)*ln2),("hog",ratio(oB
  ,n)*ln2),("grp",ratio(ow,n)*ln2),("wad",ratio(pL,n)*ln2),
  ("pak",ratio(o9,n)*ln2),("zoo",ratio(pU,n)*ln2),("arc",
  ratio(nP,n)*ln2),("lha",ratio(oI,n)*ln2),("arj",ratio(
  nQ,n)*ln2),("cab",ratio(nW,n)*ln2),("rar",ratio(pl
  ,n)*ln2),("ar",ratio(qo,n)*ln2),("cpio",ratio(lX,n)*ln2),
  ("tar",ratio(pD,n)*ln2),("7z",ratio(i3,n)*ln2),("zip",
  ratio(pS,n)*ln2),("zlib",ratio(nC,n)*ln2),("gzip",ratio(
  mr,n)*ln2),("xz",ratio(sp,n)*ln2),("bzip2",ratio(
  jV,n)*ln2),("lzx",ratio(oX,n)*ln2),("lznt1",ratio(
  kz,n)*ln2),("lzrw",ratio(mQ,n)*ln2),("lzjb",ratio(
  mN,n)*ln2),("lzf",ratio(oR,n)*ln2),("lzma",ratio(
  mO,n)*ln2),("lzo",ratio(oU,n)*ln2),("snappy",ratio(
  i6,n)*ln2),("lz4",ratio(oQ,n)*ln2),("zstd",ratio(
  nD,n)*ln2),("brotli",ratio(ie,n)*ln2),("deflate",
  ratio(gJ,n)*ln2),("lzss",ratio(mR,n)*ln2),("lzw",
  ratio(rq(ids)["total"],n)*ln2),("lz77",ratio(mR,n)*ln2),(
  "adaptive_huffman",ratio(gF(ids),n)*ln2),("elias_delta",
  ratio(sU["totals"]["delta"],n)*ln2),("elias_gamma",ratio(sU[
  "totals"]["gamma"],n)*ln2),("elias_omega",ratio(sU["totals"][
  "omega"],n)*ln2),("package_merge",ratio(pm_c["total"],n)*ln2),(
  "package_merge_l",10.0 if n else 0.0),("golomb",ratio(gol["total"],n)*
  ln2),("golomb_m",float(gol["m"])if n else 0.0),("tans",ratio(tans_c[
  "total_bits"],n)*ln2),("tans_e",float(tans_c["e"])if n else 0.0),(
  "rans",ratio(rans_c["total_bits"],n)*ln2),("rans_e",float(rans_c["e"])
  if n else 0.0),("dmc",ratio(dmc["total_bits"],n)*ln2),("dmc_states",
  float(len(dmc["states"]))if n else 0.0),("repair",rep["per_token"]*ln2)
  ,("repair_g_over_n",rep["g_over_n"]),("ctw",ratio(ctw["total_bits"],n)*
  ln2),("ppm",ppm_pt*ln2),("ppm_escapes_per_token",tB),("bwt_mtf",
  bwt["per_token"]*ln2),("bwt_run_count_share",ratio(bwt["run_count"],bwt
  ["m"])),("lz78",lz_pt*ln2),("lz78_normalized_complexity",ti),(
  "huffman",huff_l*ln2),("shannon_length",pu*ln2),("fixed_length",
  s1*ln2),("arithmetic_ideal",h_bits*ln2),("arithmetic_terminated",
  ratio(tc+2,n)*ln2 if n else 0.0),("adaptive_arithmetic_alpha_0p5",
  jA*ln2),("simple_good_turing",sgt["h"]),(
  "simple_good_turing_full",r7),("stupid_backoff",sb_h),(
  "katz_backoff",katz_h),("jelinek_mercer",jm_h),("kneser_ney",kn_h),(
  "modified_kneser_ney",mkn_h),("witten_bell",wb_h),("witten_bell_full",
  pM),("perks",it(freqs,ratio(1,v))[0]),("laplace",
  it(freqs,1.0)[0]),("jeffreys",it(freqs,0.5)[0]),(
  "wolpert_wolf",it(freqs,1/math.sqrt(n)if n else 0.0)[0]),(
  "nsb",tt(freqs)["primary"])]+sY
 ne={"package_merge_l","golomb_m","tans_e","rans_e","simpson",
  "gini_simpson","berger_parker","lz78_normalized_complexity",
  "bwt_run_count_share","ppm_escapes_per_token","repair_g_over_n",
  "dmc_states"}
 tR=sd_b/ln2;entropy_comp=[]
 for label,val in sY:
  val_b=val if label in ne else val/ln2
  entropy_comp.append((label,r12(val_b),r12(val_b-h_bits),r12(ratio(val_b
   ,h_bits)),r12(val_b-per_token),r12(ratio(val_b,per_token)),r12(ratio(
   val_b-h_bits,tR)),r12(ratio(val_b-per_token,tR))))
 exp_h=math.exp(h)if n else 0.0;two_lz=2.0**min(per_token,1000.0)if n else 0.0
 richness_comp=[(label,r12(val),r12(val-exp_h),r12(ratio(val,exp_h)),r12(
  val-two_lz),r12(ratio(val,two_lz)))for label,val in rY]
 shares=(r12(ratio(v1,v)),r12(ratio(v2,v)),r12(ratio(v-v1,v)),r12(ratio(
  v1,n)),r12(ratio(2*v2,n)))
 first_pos={}
 for _i,_x in enumerate(ids,1):
  first_pos.setdefault(_x,_i)
 spectrum=[];qI=n8=sN=cum_lz=0.0
 for k in range(1,11):
  group=[x for x in freq if freq[x]==k];count=len(group);qI+=ratio(count,v)
  n8+=ratio(k*count,n)
  ou=(count*(k/n)*(-math.log(k/n))/h if n and h>0 else 0.0);sN+=ou
  idx=[i for i,x in enumerate(ids)if freq[x]==k]
  rl=ratio(sum(occ_lengths[i]for i in idx),b_lz);cum_lz+=rl
  spectrum.append((k,count,r12(ratio(count,v)),r12(ratio(k*count,n)),r12(
   qI),r12(n8),r12(ou),r12(sN),r12(rl),r12
   (cum_lz),r12(to([occ_lengths[i]for i in idx])),r12(to([
   first_pos[x]for x in group]))))
 gt=[x for x in freq if freq[x]>10]
 gt_ent=sum((freq[x]/n)*(-math.log(freq[x]/n))/h for x in gt)if n and h>0 else 0.0
 gt_idx=[i for i,x in enumerate(ids)if freq[x]>10]
 gt_lz=ratio(sum(occ_lengths[i]for i in gt_idx),b_lz)
 spectrum.append(("gt10",len(gt),r12(ratio(len(gt),v)),r12(ratio(sum(freq
  [x]for x in gt),n)),r12(ratio(v,v)),r12(ratio(n,n)),r12(gt_ent),r12(
  sN+gt_ent),r12(gt_lz),r12(cum_lz+gt_lz),r12(to([occ_lengths[i
  ]for i in gt_idx])),r12(to([first_pos[x]for x in gt]))))
 n5=(h_bits,per_token)
 iu=hL(x for x,f in freq.items()if f>=3);per_id=[]
 tG,tF={},{}
 for ident in iu:
  f=freq[ident];p=ratio(f,n);pr= -math.log2(p)if p>0 else 0.0
  term= -p*math.log(p)if p>0 else 0.0;tw=list(ids);tw.remove(ident)
  sj=[x for x in ids if x!=ident]
  def leave(seq):
   r5=kh(seq)
   hb=(eq(r5)/math.log(2)if seq else 0.0)
   vals=(hb,ratio(b6(seq)["total"],len(seq)))
   out=[r12(x)for x in vals]
   for val,base in zip(vals,n5):
    out.append(r12(val-base));out.append(r12(ratio(val,base)))
   return tuple(out),vals
  occ,rE=leave(tw);typ,si=leave(sj)
  tG[ident]=si[1]-n5[1];tF[ident]=rE[1]-n5[1]
  lF=sum(occ_lengths[i]for i,x in enumerate(ids)if x==ident)
  per_id.append((ident,f,r12(p),r12(pr),r12(term),r12(ratio(term,h
   )),core["covering_counts"].get(ident,0),core["covered_counts"].get(
   ident,0),r12(lF),r12(ratio(lF,b_lz)))+occ+typ)
 if iu:
  nS=[lambda d:d< -0.1,lambda d:-0.1<=d< -0.01,lambda d:-0.01<=d<0
   ,lambda d:0<=d<0.01,lambda d:0.01<=d<0.1,lambda d:d>=0.1]
  sD=[hL(x for x in iu if test(tG[x]))for
   test in nS]
  oi=sorted(iu,key=lambda x:(-freq[x],repr(x)))
  qP=sorted(iu,key=lambda x:(freq[x],repr(x)))
  def entry(x):
   p=ratio(freq[x],n)
   return(x,freq[x],r12(-math.log2(p))if p>0 else 0.0,r12(sum(occ_lengths
    [i]for i,y in enumerate(ids)if y==x)),r12(tG[x]),r12(tF[x])
    )
  eligible=(len(iu),stats4([tG[x]for x in iu]),
   stats4([tF[x]for x in iu]),[(len(bd),bd)for bd in
   sD],[entry(x)for x in oi[:10]],[entry(x)for x in qP[
   :10]],per_id)
 else:
  eligible=(0,(0.0,)*4,(0.0,)*4,[(0,[])]*6,[],[],[])
 if n and v:
  vals=list(freq.values())
  summary=[r12(v/n),r12(n/v),r12(o2(vals)),r12(tA(vals))]
  bands={"above_mean":hL(x for x,f in freq.items()if f*v>n),
   "at_mean":hL(x for x,f in freq.items()if f*v==n),
   "below_mean":hL(x for x,f in freq.items()if f*v<n)}
 else:
  summary=[0.0,0.0,0.0,0.0];bands={"above_mean":[],"at_mean":[],"below_mean":[]}
 return{"plugin":plugin,"enneatriacontary":bY,
  "primary":r12(primary),"variants":variants,"entropy_comp":entropy_comp,
  "richness_comp":richness_comp,"shares":shares,"spectrum":spectrum,
  "eligible":eligible,"summary":summary,"bands":bands}
def nr(ids):
 freq=kh(ids);n=len(ids)
 if not n:
  return[0.0,0.0,0.0]
 desc=sorted(freq.values(),reverse=True)
 return[r12(sum(desc[:min(k,len(desc))])/n)for k in(1,5,10)]
def oc():
 return[p.read_text(errors="replace")for p in sorted(REPO.rglob("*.md"))]
def j2():
 out=[]
 for text in oc():
  out+=re.findall(r"analyze_results identifier-enneatriacontary-escape",
   text,flags=re.IGNORECASE)
 return out
def e1():
 return sum(len(re.findall(r"identifier-enneatriacontary-escape",t,flags=
  re.IGNORECASE))for t in oc())
def test_analyze_results_identifier_enneatriacontary_escape_total():
 ids=dJ();assert len(ids)==EXPECTED_TOTAL
 assert len(set(ids))==EXPECTED_DISTINCT
def test_analyze_results_identifier_enneatriacontary_escape_maximum():
 ids=dJ()
 assert max(kh(ids).values())==EXPECTED_MAX_FREQUENCY
 assert hY(ids,EXPECTED_MAX_FREQUENCY)==EXPECTED_MAX_SORTED
def test_analyze_results_identifier_enneatriacontary_escape_minimum():
 ids=dJ()
 assert min(kh(ids).values())==EXPECTED_MIN_FREQUENCY
 assert hY(ids,EXPECTED_MIN_FREQUENCY)==EXPECTED_MIN_SORTED
def test_analyze_results_identifier_enneatriacontary_escape_plugin():
 tD=bF(dJ())
 assert tD["plugin"]==EXPECTED_PLUGIN;h=EXPECTED_PLUGIN[0]
 assert abs(EXPECTED_PLUGIN[1]-h/math.log(2))<1e-9
 assert abs(EXPECTED_PLUGIN[3]-math.exp(h))<1e-9
def test_analyze_results_identifier_enneatriacontary_escape_primary():
 tD=bF(dJ())
 assert tD["enneatriacontary"]==EXPECTED_ENNEATRIACONTARY
 assert tD["primary"]==EXPECTED_PRIMARY;prim=EXPECTED_ENNEATRIACONTARY[0]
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
  "enneatriacontary_digit_chars","backslash_chars",
  "octatriacontary_digit_chars","x_chars","octal_digit_chars",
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
 assert sum(prim[42][22][17][1])==2*prim[42][23];assert len(prim[42][22][17][1])==39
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
 assert prim[42][39]==(0,11,0);assert len(EXPECTED_ENNEATRIACONTARY[1])==118
 assert EXPECTED_ENNEATRIACONTARY[1][0][0]=="enneatriacontary"
 assert EXPECTED_ENNEATRIACONTARY[1][1][0]=="octatriacontary"
 assert EXPECTED_ENNEATRIACONTARY[1][2][0]=="heptatriacontary"
 assert EXPECTED_ENNEATRIACONTARY[1][3][0]=="hexatriacontary"
 assert EXPECTED_ENNEATRIACONTARY[1][4][0]=="pentatriacontary"
 assert EXPECTED_ENNEATRIACONTARY[1][5][0]=="tetratriacontary"
 assert EXPECTED_ENNEATRIACONTARY[1][6][0]=="tritriacontary"
 assert EXPECTED_ENNEATRIACONTARY[1][7][0]=="dotriacontary"
 assert EXPECTED_ENNEATRIACONTARY[1][8][0]=="hentriacontary"
 assert EXPECTED_ENNEATRIACONTARY[1][9][0]=="triacontary"
 assert EXPECTED_ENNEATRIACONTARY[1][10][0]=="enneaicosary"
 assert EXPECTED_ENNEATRIACONTARY[1][11][0]=="octaicosary"
 assert EXPECTED_ENNEATRIACONTARY[1][12][0]=="heptaicosary"
 assert EXPECTED_ENNEATRIACONTARY[1][13][0]=="hexaicosary"
 assert EXPECTED_ENNEATRIACONTARY[1][14][0]=="pentaicosary"
 assert EXPECTED_ENNEATRIACONTARY[1][15][0]=="icositetradary"
 assert EXPECTED_ENNEATRIACONTARY[1][16][0]=="icositridary"
 assert EXPECTED_ENNEATRIACONTARY[1][17][0]=="icosididary"
 assert EXPECTED_ENNEATRIACONTARY[1][18][0]=="icosihenary"
 assert EXPECTED_ENNEATRIACONTARY[1][19][0]=="icosary"
 assert EXPECTED_ENNEATRIACONTARY[1][20][0]=="enneadecary"
 assert EXPECTED_ENNEATRIACONTARY[1][21][0]=="octodecary"
 assert EXPECTED_ENNEATRIACONTARY[1][22][0]=="heptadecary"
 assert EXPECTED_ENNEATRIACONTARY[1][23][0]=="hexadecary"
 assert EXPECTED_ENNEATRIACONTARY[1][24][0]=="pentadecary"
 assert EXPECTED_ENNEATRIACONTARY[1][25][0]=="tetradecary"
 assert EXPECTED_ENNEATRIACONTARY[1][26][0]=="tridecary"
 assert EXPECTED_ENNEATRIACONTARY[1][27][0]=="duodecary"
 assert EXPECTED_ENNEATRIACONTARY[1][28][0]=="undecary"
 assert EXPECTED_ENNEATRIACONTARY[1][29][0]=="nonary"
 assert EXPECTED_ENNEATRIACONTARY[1][30][0]=="octonary"
 assert EXPECTED_ENNEATRIACONTARY[1][31][0]=="septenary"
 assert EXPECTED_ENNEATRIACONTARY[1][32][0]=="senary"
 assert EXPECTED_ENNEATRIACONTARY[1][33][0]=="quinary"
 assert EXPECTED_ENNEATRIACONTARY[1][34][0]=="quaternary"
 assert EXPECTED_ENNEATRIACONTARY[1][35][0]=="ternary"
 assert EXPECTED_ENNEATRIACONTARY[1][36][0]=="decimal"
 assert EXPECTED_ENNEATRIACONTARY[1][37][0]=="binary"
 assert EXPECTED_ENNEATRIACONTARY[1][38][0]=="hex"
 assert EXPECTED_ENNEATRIACONTARY[1][39][0]=="octal"
 assert EXPECTED_ENNEATRIACONTARY[1][40][0]=="shell"
 assert EXPECTED_ENNEATRIACONTARY[1][41][0]=="regex"
 assert EXPECTED_ENNEATRIACONTARY[1][42][0]=="js"
 assert EXPECTED_ENNEATRIACONTARY[1][43][0]=="css"
 assert EXPECTED_ENNEATRIACONTARY[1][44][0]=="hent"
 assert EXPECTED_ENNEATRIACONTARY[1][45][0]=="uesc"
 assert EXPECTED_ENNEATRIACONTARY[1][46][0]=="utf7"
 assert EXPECTED_ENNEATRIACONTARY[1][47][0]=="puny"
 assert EXPECTED_ENNEATRIACONTARY[1][48][0]=="pct"
 assert EXPECTED_ENNEATRIACONTARY[1][49][0]=="qp"
 assert EXPECTED_ENNEATRIACONTARY[1][50][0]=="base91"
 assert EXPECTED_ENNEATRIACONTARY[1][51][0]=="z85"
 assert EXPECTED_ENNEATRIACONTARY[1][52][0]=="base45"
 assert EXPECTED_ENNEATRIACONTARY[1][53][0]=="base62"
 assert EXPECTED_ENNEATRIACONTARY[1][54][0]=="base58"
 assert EXPECTED_ENNEATRIACONTARY[1][55][0]=="base85"
 assert EXPECTED_ENNEATRIACONTARY[1][56][0]=="base16"
 assert EXPECTED_ENNEATRIACONTARY[1][57][0]=="base32"
 assert EXPECTED_ENNEATRIACONTARY[1][58][0]=="base64"
 assert EXPECTED_ENNEATRIACONTARY[1][59][0]=="yenc"
 assert EXPECTED_ENNEATRIACONTARY[1][60][0]=="xxe"
 assert EXPECTED_ENNEATRIACONTARY[1][61][0]=="uue"
 assert EXPECTED_ENNEATRIACONTARY[1][62][0]=="hqx"
 assert EXPECTED_ENNEATRIACONTARY[1][63][0]=="hog"
 assert EXPECTED_ENNEATRIACONTARY[1][64][0]=="grp"
 assert EXPECTED_ENNEATRIACONTARY[1][65][0]=="wad"
 assert EXPECTED_ENNEATRIACONTARY[1][66][0]=="pak"
 assert EXPECTED_ENNEATRIACONTARY[1][67][0]=="zoo"
 assert EXPECTED_ENNEATRIACONTARY[1][68][0]=="arc"
 assert EXPECTED_ENNEATRIACONTARY[1][69][0]=="lha"
 assert EXPECTED_ENNEATRIACONTARY[1][70][0]=="arj"
 assert EXPECTED_ENNEATRIACONTARY[1][71][0]=="cab"
 assert EXPECTED_ENNEATRIACONTARY[1][72][0]=="rar"
 assert EXPECTED_ENNEATRIACONTARY[1][73][0]=="ar"
 assert EXPECTED_ENNEATRIACONTARY[1][74][0]=="cpio"
 assert EXPECTED_ENNEATRIACONTARY[1][75][0]=="tar"
 assert EXPECTED_ENNEATRIACONTARY[1][76][0]=="7z"
 assert EXPECTED_ENNEATRIACONTARY[1][77][0]=="zip"
 assert EXPECTED_ENNEATRIACONTARY[1][78][0]=="zlib"
 assert EXPECTED_ENNEATRIACONTARY[1][79][0]=="gzip"
 assert prim[42][22][7][0]=="x_marker_count"
 assert prim[42][22][8][0]=="enneatriacontary_digit_count"
 assert prim[42][22][9][0]=="backslase_count"
 assert prim[42][22][10][0]=="octatriacontary_digit_count"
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
 assert EXPECTED_ENNEATRIACONTARY[1][80][0]=="xz"
 for row in EXPECTED_ENNEATRIACONTARY[1]:
  assert abs(row[2]-(prim[0]-row[1]))<1e-9;assert abs(row[4]-(row[1]-prim[0]))<1e-9
 token=EXPECTED_ENNEATRIACONTARY[2];assert len(token[0])==min(10,prim[11]+prim[17])
 assert len(token[1])==min(10,prim[11]+prim[17])
 for elem in token[0]+token[1]:
  assert elem[2]in("literal","rep_match","explicit_match","uncompressed")
  assert elem[6]>0
  if elem[2]=="literal":
   assert elem[4]==1
  elif elem[2]in("rep_match","explicit_match"):
   assert elem[4]>=2;assert elem[5]>=1
def test_analyze_results_identifier_enneatriacontary_escape_prefix():
 rows=EXPECTED_ENNEATRIACONTARY[3];prim=EXPECTED_ENNEATRIACONTARY[0]
 assert rows[-1][0]==EXPECTED_TOTAL;assert rows[-1][2]==prim[0]
 for row in rows:
  assert abs(row[3]-row[2]/row[0])<1e-9;assert abs(row[4]-row[2]/row[0])<1e-9
def test_analyze_results_identifier_enneatriacontary_escape_variants():
 tD=bF(dJ())
 assert tD["variants"]==EXPECTED_VARIANTS;rows=EXPECTED_VARIANTS[0]
 assert len(rows)==68
 for row in rows:
  assert row[3]+row[4]==row[1];assert row[5]>=row[7]
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
  assert row[10]is True or(row[0]=="data_8bit"and EXPECTED_DISTINCT>256),row[
   0]
def test_analyze_results_identifier_enneatriacontary_escape_nv_sens():
 nv=EXPECTED_VARIANTS[1]
 assert[r[0]for r in nv]==["first_half","second_half","even_positions",
  "odd_positions"]
 for row in nv:
  assert row[3]+row[4]==row[1];assert row[10]is True
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
 sens=EXPECTED_VARIANTS[2];assert len(sens)==2
 for row in sens:
  assert row[10]is True;assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_enneatriacontary_escape_comp():
 tD=bF(dJ())
 assert tD["entropy_comp"]==EXPECTED_ENTROPY_COMP
 assert len(EXPECTED_ENTROPY_COMP)==151
 assert[r[0]for r in EXPECTED_ENTROPY_COMP[:6]]==["enneatriacontary",
  "octatriacontary","heptatriacontary","hexatriacontary",
  "pentatriacontary","tetratriacontary"]
 for row in EXPECTED_ENTROPY_COMP:
  assert abs(row[2]-(row[1]-EXPECTED_PLUGIN[1]))<1e-9
  assert abs(row[4]-(row[1]-EXPECTED_PRIMARY))<1e-9
 assert tD["richness_comp"]==EXPECTED_RICHNESS_COMP
 assert len(EXPECTED_RICHNESS_COMP)==14;assert tD["shares"]==EXPECTED_SHARES
 assert abs(EXPECTED_RICHNESS_COMP[-1][1]-EXPECTED_DISTINCT/
  EXPECTED_TOTAL)<1e-9
def test_analyze_results_identifier_enneatriacontary_escape_spectrum():
 tD=bF(dJ())
 assert tD["spectrum"]==EXPECTED_SPECTRUM
 assert[r[0]for r in EXPECTED_SPECTRUM]==list(range(1,11))+["gt10"]
 assert sum(r[1]for r in EXPECTED_SPECTRUM)==EXPECTED_DISTINCT
 assert EXPECTED_SPECTRUM[-1][4]==1.0;assert EXPECTED_SPECTRUM[-1][5]==1.0
 assert EXPECTED_SPECTRUM[-1][9]==1.0
def test_analyze_results_identifier_enneatriacontary_escape_eligible():
 tD=bF(dJ())
 assert tD["eligible"]==EXPECTED_ELIGIBLE
def test_analyze_results_identifier_enneatriacontary_escape_elig_ids():
 qu=[]
 for count,band in EXPECTED_ELIGIBLE[3]:
  assert count==len(band);assert band==sorted(band);qu+=band
 assert len(EXPECTED_ELIGIBLE[3])==6;assert len(qu)==EXPECTED_ELIGIBLE[0]
 assert len(set(qu))==len(qu);per_id=EXPECTED_ELIGIBLE[6]
 assert[e[0]for e in per_id]==sorted(qu);assert all(e[1]>=3 for e in per_id)
 for entry in per_id:
  assert len(entry)==22;assert abs(entry[2]-entry[1]/EXPECTED_TOTAL)<1e-9
  assert abs(entry[3]+math.log2(entry[2]))<1e-9;assert entry[6]>=1
  assert entry[7]<=entry[1];assert entry[8]>=0.0;assert 0.0<=entry[9]<=1.0
  assert abs(entry[14]-(entry[11]-EXPECTED_PRIMARY))<1e-9
  assert abs(entry[20]-(entry[17]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_enneatriacontary_escape_elig_order():
 top_f=[e[1]for e in EXPECTED_ELIGIBLE[4]]
 qw=[e[1]for e in EXPECTED_ELIGIBLE[5]]
 assert top_f==sorted(top_f,reverse=True);assert qw==sorted(qw)
 for stats in EXPECTED_ELIGIBLE[1:3]:
  assert stats[2]<=stats[1]<=stats[3];assert stats[2]<=stats[0]<=stats[3]
def test_analyze_results_identifier_enneatriacontary_escape_summary():
 tD=bF(dJ())
 assert tD["summary"]==EXPECTED_SUMMARY
 assert abs(EXPECTED_SUMMARY[0]-EXPECTED_DISTINCT/EXPECTED_TOTAL)<1e-9
 assert abs(EXPECTED_SUMMARY[1]-EXPECTED_TOTAL/EXPECTED_DISTINCT)<1e-9
def test_analyze_results_identifier_enneatriacontary_escape_bands():
 tD=bF(dJ())
 assert tD["bands"]==EXPECTED_BANDS
 counts={k:len(v)for k,v in EXPECTED_BANDS.items()}
 assert counts==EXPECTED_BAND_COUNTS;assert sum(counts.values())==EXPECTED_DISTINCT
def test_analyze_results_identifier_enneatriacontary_escape_top_shares():
 ids=dJ();assert nr(ids)==EXPECTED_TOP_SHARES
 assert EXPECTED_TOP_SHARES[0]<=EXPECTED_TOP_SHARES[1]
 assert EXPECTED_TOP_SHARES[1]<=EXPECTED_TOP_SHARES[2]
def test_analyze_results_identifier_enneatriacontary_escape_top10():
 freq=kh(dJ())
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_TOP10
def test_analyze_results_identifier_enneatriacontary_escape_bottom10():
 freq=kh(dJ())
 ranked=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_BOTTOM10
def test_analyze_results_identifier_enneatriacontary_escape_dist():
 freq=kh(dJ())
 dist=dict(sorted(Counter(freq.values()).items()));assert dist==EXPECTED_FOF
 assert sum(dist.values())==EXPECTED_DISTINCT
 assert sum(f*c for f,c in dist.items())==EXPECTED_TOTAL
def test_analyze_results_identifier_enneatriacontary_escape_probes():
 gamma=0.5772156649015328606;assert abs(sR(1)+gamma)<1e-9
 assert abs(sh(1)-math.pi**2/6)<1e-9;assert f1(5)=="00101"
 assert fX(5)=="01101";assert f5(4)=="101000"
 assert cS(1)==[0];assert cS(2)==[1]
 assert cS(3)==[0,0];assert cS(4)==[1,0]
 assert eU(0)==8
 assert bD(b"","primary",64,b"\r\n")==(b"",0,(0,0,0
  ,0,0,0,0,-1,0,0,0,0.0,0,(0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
  0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0),0,0),[])
 assert bD(b"\x00","primary",64,b"\r\n")[0]==b"\\x00"
 assert bD(b"Hello","primary",64,b"\r\n")[0]==b"\\x1X\\x2N\\x2U"b"\\x2U\\x2X"
 assert bD(b"\x00\xff","primary",64,b"\r\n")[0]==b"\\x00\\x6L"
 assert bD(b"\x00\x01\x0a\xff","minimal",64,b"\r\n"
  )[0]==b"\\x0\\x1\\xA\\x6L"
 assert bD(b"\x00\xff","heptaicosesc",64,b"\r\n")[0
  ]==b"\\a00\\a9C"
 assert bq(b"\\a00\\a9C\r\n","heptaicosesc",64
  ,b"\r\n",[8])==b"\x00\xff"
 assert bq(b"\\a9D\r\n","heptaicosesc",64,
  b"\r\n",[4])is None
 assert bD(b"\x00\xff","octatriacontesc",64,b"\r\n"
  )[0]==b"\\x00\\x6R"
 assert bq(b"\\x00\\x6R\r\n","octatriacontesc"
  ,64,b"\r\n",[8])==b"\x00\xff"
 assert bq(b"\\x6S\r\n","octatriacontesc",64,
  b"\r\n",[4])is None
 assert bD(b"\x00\xff","heptatriacontesc",64,
  b"\r\n")[0]==b"\\x00\\x6X"
 assert bq(b"\\x00\\x6X\r\n",
  "heptatriacontesc",64,b"\r\n",[8])==b"\x00\xff"
 assert bq(b"\\x6Y\r\n","heptatriacontesc",64,
  b"\r\n",[4])is None
 assert bD(b"\x00\xff","hexatriacontesc",64,b"\r\n"
  )[0]==b"\\x00\\x73"
 assert bq(b"\\x00\\x73\r\n","hexatriacontesc"
  ,64,b"\r\n",[8])==b"\x00\xff"
 assert bq(b"\\x74\r\n","hexatriacontesc",64,
  b"\r\n",[4])is None
 assert bD(b"\x00\xff","pentatriacontesc",64,
  b"\r\n")[0]==b"\\x00\\x7A"
 assert bq(b"\\x00\\x7A\r\n",
  "pentatriacontesc",64,b"\r\n",[8])==b"\x00\xff"
 assert bq(b"\\x7B\r\n","pentatriacontesc",64,
  b"\r\n",[4])is None
 assert bD(b"\x00\xff","tetratriacontesc",64,
  b"\r\n")[0]==b"\\v00\\v7H"
 assert bq(b"\\v00\\v7H\r\n",
  "tetratriacontesc",64,b"\r\n",[8])==b"\x00\xff"
 assert bq(b"\\v7I\r\n","tetratriacontesc",64,
  b"\r\n",[4])is None
 assert bD(b"\x00\xff","tritriacontesc",64,b"\r\n")[
  0]==b"\\b00\\b7O"
 assert bq(b"\\b00\\b7O\r\n","tritriacontesc",
  64,b"\r\n",[8])==b"\x00\xff"
 assert bq(b"\\b7P\r\n","tritriacontesc",64,
  b"\r\n",[4])is None
 assert bD(b"\x00\xff","dotriacontesc",64,b"\r\n")[
  0]==b"\\r00\\r7V"
 assert bq(b"\\r00\\r7V\r\n","dotriacontesc",
  64,b"\r\n",[8])==b"\x00\xff"
 assert bq(b"\\r80\r\n","dotriacontesc",64,
  b"\r\n",[4])is None
 assert bD(b"\x00\xff","hentriacontesc",64,b"\r\n")[
  0]==b"\\f00\\f87"
 assert bq(b"\\f00\\f87\r\n","hentriacontesc",
  64,b"\r\n",[8])==b"\x00\xff"
 assert bq(b"\\f88\r\n","hentriacontesc",64,
  b"\r\n",[4])is None
 assert bD(b"\x00\xff","triacontesc",64,b"\r\n")[0]\
  ==b"\\m00\\m8F"
 assert bq(b"\\m00\\m8F\r\n","triacontesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bq(b"\\m8G\r\n","triacontesc",64,
  b"\r\n",[4])is None
 assert bD(b"\x00\xff","enneaicosesc",64,b"\r\n")[0
  ]==b"\\l00\\l8N"
 assert bq(b"\\l00\\l8N\r\n","enneaicosesc",64
  ,b"\r\n",[8])==b"\x00\xff"
 assert bq(b"\\l8O\r\n","enneaicosesc",64,
  b"\r\n",[4])is None
 assert bD(b"\x00\xff","octaicosesc",64,b"\r\n")[0]\
  ==b"\\j00\\j93"
 assert bq(b"\\j00\\j93\r\n","octaicosesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bq(b"\\j94\r\n","octaicosesc",64,
  b"\r\n",[4])is None
 assert bD(b"\x00\xff","hexaicosesc",64,b"\r\n")[0]\
  ==b"\\z00\\z9L"
 assert bq(b"\\z00\\z9L\r\n","hexaicosesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bq(b"\\z9M\r\n","hexaicosesc",64,
  b"\r\n",[4])is None
 assert bD(b"\x00\xff","pentaicosesc",64,b"\r\n")[0
  ]==b"\\y00\\yA5"
 assert bq(b"\\y00\\yA5\r\n","pentaicosesc",64
  ,b"\r\n",[8])==b"\x00\xff"
 assert bq(b"\\yA6\r\n","pentaicosesc",64,
  b"\r\n",[4])is None
 assert bD(b"\x00\xff","icositetresc",64,b"\r\n")[0
  ]==b"\\k00\\kAF"
 assert bq(b"\\k00\\kAF\r\n","icositetresc",64
  ,b"\r\n",[8])==b"\x00\xff"
 assert bq(b"\\kB0\r\n","icositetresc",64,
  b"\r\n",[4])is None
 assert bD(b"\x00\xff","icositriesc",64,b"\r\n")[0]\
  ==b"\\g00\\gB2"
 assert bq(b"\\g00\\gB2\r\n","icositriesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bq(b"\\gB3\r\n","icositriesc",64,
  b"\r\n",[4])is None
 assert bD(b"\x00\xff","icosididesc",64,b"\r\n")[0]\
  ==b"\\v00\\vBD"
 assert bq(b"\\v00\\vBD\r\n","icosididesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bq(b"\\vBE\r\n","icosididesc",64,
  b"\r\n",[4])is None
 assert bD(b"\x00\xff","icosihenesc",64,b"\r\n")[0]\
  ==b"\\w00\\wC3"
 assert bq(b"\\w00\\wC3\r\n","icosihenesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bq(b"\\wC4\r\n","icosihenesc",64,
  b"\r\n",[4])is None
 assert bD(b"\x00\xff","icosaesc",64,b"\r\n")[0]==b"\\i00\\iCF"
 assert bq(b"\\i00\\iCF\r\n","icosaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bq(b"\\iCG\r\n","icosaesc",64,b"\r\n",
  [4])is None
 assert bD(b"\x00\xff","enneaesc",64,b"\r\n")[0]==b"\\n00\\nD8"
 assert bq(b"\\n00\\nD8\r\n","enneaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bq(b"\\nD9\r\n","enneaesc",64,b"\r\n",
  [4])is None
 assert bD(b"\x00\xff","octaesc",64,b"\r\n")[0]==b"\\o00\\oE3"
 assert bq(b"\\o00\\oE3\r\n","octaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bq(b"\\oE4\r\n","octaesc",64,b"\r\n",[
  4])is None
 assert bD(b"\x00\xff","heptaesc",64,b"\r\n")[0]==b"\\e00\\eF0"
 assert bq(b"\\e00\\eF0\r\n","heptaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bq(b"\\eF1\r\n","heptaesc",64,b"\r\n",
  [4])is None
 assert bD(b"\x00\xff","hexaesc",64,b"\r\n")[0]==b"\\h00\\hFF"
 assert bq(b"\\h00\\hFF\r\n","hexaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bq(b"\\hff\r\n","hexaesc",64,b"\r\n",[
  4])is None
 assert bD(b"\x00\xff","pentaesc",64,b"\r\n")[0]==b"\\p000\\p120"
 assert bq(b"\\p000\\p120\r\n","pentaesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bq(b"\\p121\r\n","pentaesc",64,b"\r\n"
  ,[5])is None
 assert bD(b"\x00\xff","tetraesc",64,b"\r\n")[0]==b"\\q000\\q143"
 assert bq(b"\\q000\\q143\r\n","tetraesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bq(b"\\q144\r\n","tetraesc",64,b"\r\n"
  ,[5])is None
 assert bD(b"\x00\xff","triesc",64,b"\r\n")[0]==b"\\t000\\t168"
 assert bq(b"\\t000\\t168\r\n","triesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bq(b"\\t169\r\n","triesc",64,b"\r\n",[
  5])is None
 assert bD(b"\x00\xff","duoesc",64,b"\r\n")[0]==b"\\d000\\d193"
 assert bD(b"\x00\xff","unesc",64,b"\r\n")[0]==b"\\u000\\u212"
 assert bD(b"\x00\xff","nonesc",64,b"\r\n")[0]==b"\\9000\\9313"
 assert bD(b"\x00\xff","octesc",64,b"\r\n")[0]==b"\\8000\\8377"
 assert bD(b"\x00\xff","septesc",64,b"\r\n")[0]==b"\\7000\\7513"
 assert bD(b"\x00\xff","ternesc",64,b"\r\n")[0]==b"\\t000000\\t100110"
 assert bD(b"Hi&<>$'\\\x00","chrprint",64,b"\r\n")[
  0]==b"Hi&<>$'\\x2E\\x00"
 assert bq(b"\\x00\r\n","primary",64,b"\r\n",[
  4])==b"\x00"
 assert bq(b"\\x1X\\x2N\r\n","primary",64,
  b"\r\n",[8])==b"He"
 assert bq(b"\\x6L\r\n","primary",64,b"\r\n",[
  4])==b"\xff"
 assert bq(b"\\x0a\r\n","primary",64,b"\r\n",[
  4])==b"$"
 assert bq(b"\\x0b\r\n","primary",64,b"\r\n",[
  4])==b"%"
 assert bq(b"\\x0c\r\n","primary",64,b"\r\n",[
  4])==b"&"
 assert bq(b"\\x0d\r\n","primary",64,b"\r\n",[
  4])is None
 assert bq(b"\\x0e\r\n","primary",64,b"\r\n",[
  4])is None
 assert bq(b"\\x0f\r\n","primary",64,b"\r\n",[
  4])is None
 assert bq(b"\\x0g\r\n","primary",64,b"\r\n",[
  4])is None
 assert bq(b"\\x0h\r\n","primary",64,b"\r\n",[
  4])is None
 assert bq(b"\\x0i\r\n","primary",64,b"\r\n",[
  4])is None
 assert bq(b"\\x0j\r\n","primary",64,b"\r\n",[
  4])is None
 assert bq(b"\\x0k\r\n","primary",64,b"\r\n",[
  4])is None
 assert bq(b"\\x0l\r\n","primary",64,b"\r\n",[
  4])is None
 assert bq(b"\\x0m\r\n","primary",64,b"\r\n",[
  4])is None
 assert bq(b"\\x0n\r\n","primary",64,b"\r\n",[
  4])is None
 assert bq(b"\\x0o\r\n","primary",64,b"\r\n",[
  4])is None
 assert bq(b"\\x0p\r\n","primary",64,b"\r\n",[
  4])is None
 assert bq(b"\\x0q\r\n","primary",64,b"\r\n",[
  4])is None
 assert bq(b"\\x0r\r\n","primary",64,b"\r\n",[
  4])is None
 assert bq(b"\\x0s\r\n","primary",64,b"\r\n",[
  4])is None
 assert bq(b"\\x0t\r\n","primary",64,b"\r\n",[
  4])is None
 assert bq(b"\\x0u\r\n","primary",64,b"\r\n",[
  4])is None
 assert bq(b"\\x0v\r\n","primary",64,b"\r\n",[
  4])is None
 assert bq(b"\\x0w\r\n","primary",64,b"\r\n",[
  4])is None
 assert bq(b"\\x0x\r\n","primary",64,b"\r\n",[
  4])is None
 assert bq(b"\\x0y\r\n","primary",64,b"\r\n",[
  4])is None
 assert bq(b"\\x0z\r\n","primary",64,b"\r\n",[
  4])is None
 assert bq(b"\\x6M\r\n","primary",64,b"\r\n",[
  4])is None
 assert bq(b"\\xcc\r\n","primary",64,b"\r\n",[
  4])is None
 assert bq(b"\\x0Z\r\n","primary",64,b"\r\n",[
  4])==b"#"
 assert bq(b"\\v00\r\n","primary",64,b"\r\n",[
  4])is None
 assert bq(b"x00\r\n","primary",64,b"\r\n",[3]
  )is None
 assert bq(b"\\x0\r\n","primary",64,b"\r\n",[3
  ])is None
 assert bq(b"\\x0\\x1\\xA\\x6L\r\n","minimal",
  64,b"\r\n",[13])==b"\x00\x01\x0a\xff"
 assert bq(b"\\x00\r\n","minimal",64,b"\r\n",[
  4])is None
 assert bq(b"\\d000\\d193\r\n","duoesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bq(b"\\d194\r\n","duoesc",64,b"\r\n",[
  5])is None
 assert bq(b"\\u000\\u212\r\n","unesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bq(b"\\u213\r\n","unesc",64,b"\r\n",[5
  ])is None
 assert bq(b"\\9000\\9313\r\n","nonesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bq(b"\\9314\r\n","nonesc",64,b"\r\n",[
  5])is None
 assert bq(b"\\8000\\8377\r\n","octesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bq(b"\\8400\r\n","octesc",64,b"\r\n",[
  5])is None
 assert bq(b"\\7000\\7513\r\n","septesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bq(b"\\7514\r\n","septesc",64,b"\r\n",
  [5])is None
 assert bq(b"\\t000000\\t100110\r\n","ternesc"
  ,64,b"\r\n",[16])==b"\x00\xff"
 assert bq(b"\\t100111\r\n","ternesc",64,
  b"\r\n",[8])is None
 assert bD(b"\x00\xff","quinesc",64,b"\r\n")[0]==b"\\50000\\52010"
 assert bq(b"\\50000\\52010\r\n","quinesc",64,
  b"\r\n",[12])==b"\x00\xff"
 assert bD(b"\x00\xff","quatesc",64,b"\r\n")[0]==b"\\q0000\\q3333"
 assert bq(b"\\q0000\\q3333\r\n","quatesc",64,
  b"\r\n",[12])==b"\x00\xff"
 assert bq(b"Hi&<>$'\\x2E\\x00\r\n","chrprint"
  ,64,b"\r\n",[15])==b"Hi&<>$'\\\x00"
 assert bq(b"\\x00 \r\n","primary",64,b"\r\n",
  [5])is None
 assert bq(b"\\x00\t\r\n","primary",64,b"\r\n"
  ,[5])is None
 assert bq(b"\xff\\n00\r\n","primary",64,
  b"\r\n",[5])is None
 nY=bD(b"foob","check",64,b"\r\n")
 rR=bq(nY[0]+b"\r\n","check",64,
  b"\r\n",[len(r)for r in nY[3]])
 assert rR[:4]==b"foob";assert len(rR)==8
 single=b6(["a","a","a","a","a"])
 assert single["decode_ok"]is True;assert single["chunks"]==1
 assert single["total"]==sum(single["split"].values())
 assert single["header"]+single["payload"]==single["total"]
 assert single["header_vals"][1]=="IDENTIFIERS";assert single["header_vals"][2]==64
 assert single["header_bytes"]==(b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["enneatriacontary_text"].startswith(
  b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["enneatriacontary_text"].endswith(
  b"-----END IDENTIFIERS-----\r\n")
 assert single["fields"][7]==("x_marker_count",single["data_bytes"])
 assert single["fields"][8]==("enneatriacontary_digit_count",2*single[
  "data_bytes"])
 assert single["fields"][9]==("backslase_count",single["data_bytes"])
 assert single["fields"][10]==("octatriacontary_digit_count",0)
 assert single["fields"][11]==("x_count",0)
 assert single["fields"][12]==("octal_digit_count",0)
 assert single["fields"][16]==("hex_digit_count",0)
 assert single["fields"][20]==("total_digit_count",2*single["data_bytes"]
  )
 assert single["fields"][5][1]==single["data_bytes"]
 assert single["fields"][13][1]==0;assert single["fields"][14][1]<=64
 pair=b6(["a","b","a","b","a","b"])
 assert pair["decode_ok"]is True;assert pair["wlit"]==1
 seq=["_a"]*20+["B"]*5+["c","d","e"];core=b6(seq)
 assert core["decode_ok"]is True;assert core["covered"]==len(seq)
 assert core["trailing"]==0;assert core["header"]+core["payload"]==core["total"]
 ri=b6([f"x{i}"for i in range(70)])
 assert ri["chunks"]==1;assert ri["decode_ok"]is True
 for kw in({"line_size":76},{"line_size":72},{"line_size":0},{
  "alphabet_mode":"boundary","line_size":60},{"alphabet_mode":"minimal"},
  {"alphabet_mode":"octatriacontesc"},{"alphabet_mode":"heptatriacontesc"
  },{"alphabet_mode":"hexatriacontesc"},{"alphabet_mode":
  "pentatriacontesc"},{"alphabet_mode":"tetratriacontesc"},{
  "alphabet_mode":"tritriacontesc"},{"alphabet_mode":"dotriacontesc"},{
  "alphabet_mode":"hentriacontesc"},{"alphabet_mode":"triacontesc"},{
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
  assert b6(seq,**kw)["decode_ok"]is True,kw
 assert iZ(seq)["decode_ok"]is True
 assert fd(seq)["decode_ok"]is True
 assert ja(seq)["decode_ok"]is True
 assert nk(seq)["decode_ok"]is True
 assert nf(seq)["decode_ok"]is True;assert tb(seq)["decode_ok"]is True
 assert qG(seq)["decode_ok"]is True;assert oy(seq)["decode_ok"]is True
 assert pf(seq)["decode_ok"]is True;assert rL(seq)["decode_ok"]is True
 assert jM(seq)["decode_ok"]is True;assert sq(seq)["decode_ok"]is True
 assert jH(seq)["decode_ok"]is True
 assert jH(seq)["decode_ok"]is True
 assert jJ(seq)["decode_ok"]is True;assert sm(seq)["decode_ok"]is True
 assert rK(seq)["decode_ok"]is True;assert qp(seq)["decode_ok"]is True
 assert qr(seq)["decode_ok"]is True;assert qy(seq)["decode_ok"]is True
 assert rQ(seq)["decode_ok"]is True;assert sC(seq)["decode_ok"]is True
 assert n6(seq)["decode_ok"]is True
 assert kR(seq)["decode_ok"]is True;assert sr(seq)["decode_ok"]is True
 assert pT(seq)["decode_ok"]is True;assert ox(seq)["decode_ok"]is True
 assert ua(seq)["decode_ok"]is True;assert lK(seq)["decode_ok"]is True
 assert rr(seq)["decode_ok"]is True;assert mP(seq)["decode_ok"]is True
 assert oS(seq)["decode_ok"]is True;assert rn(seq)["decode_ok"]is True
 assert oT(seq)["decode_ok"]is True;assert rp(seq)["decode_ok"]is True
 assert kW(seq)["decode_ok"]is True;assert rk(seq)["decode_ok"]is True
 assert pV(seq)["decode_ok"]is True
 assert jU(seq)["decode_ok"]is True
 assert ir(seq)["decode_ok"]is True
 assert oW(seq)["decode_ok"]is True;assert sB(seq)["decode_ok"]is True
 assert gF(seq)==sB(seq)["total"];empty=bF([])
 assert empty["primary"]==0.0;assert empty["eligible"][0]==0
 assert empty["summary"]==[0.0,0.0,0.0,0.0];assert empty["enneatriacontary"][3]==()
 rU=bF(["a"]*20);assert rU["eligible"][0]==1
 assert rU["plugin"][0]==0.0;assert rU["primary"]>0.0
 o3=["a","b","a","c","a","b"];mixed=bF(o3)
 assert mixed["primary"]>0.0
 h_bits= -(0.5*math.log2(0.5)+(1/3)*math.log2(1/3)+(1/6)*math.log2(1/6))
 assert abs(mixed["plugin"][1]-h_bits)<1e-9;assert tz(seq)["decode_ok"]is True
 assert kj(seq)["decode_ok"]is True
 assert pC(seq)["decode_ok"]is True;assert pk(seq)["decode_ok"]is True
 assert l4(seq)["decode_ok"]is True;assert rq(seq)["decode_ok"]is True
def test_analyze_results_identifier_enneatriacontary_escape_first_last():
 ids=dJ();assert ids[:10]==EXPECTED_FIRST10
 assert ids[-10:]==EXPECTED_LAST10
 digest=hashlib.sha256(repr(ids).encode()).hexdigest();assert digest==EXPECTED_SHA256
 assert j2()==EXPECTED_DOC_ANCHORS
 assert e1()==EXPECTED_DOC_OCCURRENCES
