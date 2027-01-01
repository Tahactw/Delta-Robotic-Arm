"""Static parity contract (#9884): scripts/analyze_results.py identifier-pentaquadragesary-escape
item-sequence codelength profile vs documented
anchors (none invented); assumptions in PR body.
EXPECTED tables and comparator core segment live in
analyze_results_ident_pentaquadragesary_expected.py (split to stay under the 1048576-byte
inventory threshold)."""
import ast
import hashlib
import heapq
import math
import re
from collections import Counter
from pathlib import Path
from analyze_results_ident_pentaquadragesary_expected import (
    EXPECTED_TOTAL,
    EXPECTED_DISTINCT,
    EXPECTED_MAX_FREQUENCY,
    EXPECTED_MAX_SORTED,
    EXPECTED_MIN_FREQUENCY,
    EXPECTED_MIN_SORTED,
    EXPECTED_PLUGIN,
    EXPECTED_PENTAQUADRAGESARY,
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
    bR,
    bA,
    aJ,
    a1,
    aI,
    a4,
    ay,
    aC,
    aA,
    ab,
    au,
    aq,
    ai,
    aM,
    ah,
    at,
    aj,
    ar,
    ak,
    al,
    aY,
    aL,
    az,
    aK,
    aZ,
    a0,
    bs,
    aW,
    a9,
    aX,
    a8,
    a2,
    a3,
    bj,
    bg,
    bn,
    by,
    bm,
    bh,
    bz,
    bt,
    ba,
    bu,
    br,
    bx,
    bB,
    bN,
    bG,
    aa,
    ap,
    am,
    ad,
    aH,
    ac,
    ao,
    ae,
    an,
    af,
    aE,
    aS,
    aD,
    aV,
    av,
    aB,
    ax,
    ag,
    aP,
    aG,
    aw,
    aF,
    aQ,
    aR,
    bo,
    aN,
    a6,
    aO,
    a5,
    aT,
    aU,
    bf,
    bb,
    bl,
    bv,
    bk,
    be,
    bw,
    bp,
    a7,
    bq,
    bP,
    bF,
    bH,
    bE,
    bV,
    bD,
    bO,
    bC,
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
def d9():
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
def kJ(ids):
 return Counter(ids)
def ir(ids,target):
 return sorted(x for x,f in kJ(ids).items()if f==target)
def pu(vals):
 if not vals:
  return 0.0
 vals=sorted(vals);h=(len(vals)-1)*0.5;lo,hi=math.floor(h),math.ceil(h)
 return vals[lo]+(h-lo)*(vals[hi]-vals[lo])
def tM(vals):
 return sum(vals)/len(vals)if vals else 0.0
def tY(vals):
 if not vals:
  return 0.0
 mu=tM(vals)
 return math.sqrt(sum((v-mu)**2 for v in vals)/len(vals))
def stats4(vals):
 if not vals:
  return(0.0,0.0,0.0,0.0)
 return(r12(tM(vals)),r12(pu(vals)),r12(min(vals)),r12(max(
  vals)))
def vk_of(freq):
 return Counter(f for f in freq.values()if f>0)
def eO(freq):
 freq={x:f for x,f in freq.items()if f>0};n=sum(freq.values())
 if not n:
  return 0.0
 return-sum((f/n)*math.log(f/n)for f in freq.values())
def tg(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result-=1.0/x;x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(math.log(x)-0.5*inv-inv2/12.0+inv2**2/120.0-inv2**3/252.0)
 return result
def sH(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result+=1.0/(x*x);x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(inv+0.5*inv2+inv*inv2/6.0-inv2**2*inv/30.0+inv2**3*inv/42.0)
 return result
ALPHAS=[10**(-3+0.25*j)for j in range(17)]
def tR(freqs,n=None,v=None,js=None,pd=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 if js is None:
  js=list(range(17))
 if pd is None:
  pd=[0.0]*len(js)
 rows=[]
 for j,lp in zip(js,pd):
  a=ALPHAS[j];big_a=n+v*a
  if big_a>0 and v>0:
   e_val=tg(big_a+1)-sum(((f+a)/big_a)*tg(f+a+1)for f in freqs)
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
 primary=sum(r["w"]*r["e"]for r in rows);tI=rows[0]if rows else None
 for r in rows:
  if tI is None or r["w"]>tI["w"]:
   tI=r
 return{"rows":rows,"primary":primary,"map":tI,"n":n,"v":v}
jD=0.5772156649015328606
def eD(k):
 rq=sum(1/j for j in range(1,k));psi_k= -jD+rq
 alt=sum(((-1)**(j-1))/j for j in range(1,k))
 rw=(math.log(2)-((-1)**(k-1))*(math.log(2)-alt))
 return-psi_k+((-1)**k)*rw
def eH(freq):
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
def fm(ids):
 freq=kJ(ids);n,v=len(ids),len(freq)
 mz=("miller_madow","panzeri_treves","grassberger",
  "hausser_strimmer","chao_shen","basharin_sd","jackknife_entropy",
  "simpson","gini_simpson","renyi_2","berger_parker")
 k8=("chao1","chao1_bc","zelterman","chao_bunge10","chao_lee",
  "efron_thisted10","good_toulmin10","jackknife1","jackknife2",
  "bootstrap","good_turing_v_over_c","margalef","menhinick","ttr")
 if not n or not v:
  return([(label,0.0)for label in mz],[(label,0.0)for label in
   k8],0.0)
 vk=vk_of(freq);v1,v2=vk.get(1,0),vk.get(2,0);h=eO(freq)
 corr=(v-1)/(2*n);s_val=sum(n/f for f in freq.values())
 tV=h+corr+(s_val-1)/(12*n*n)
 grassberger=sum((f/n)*(math.log(n)+eD(f))for f in freq.
  values())
 q2=1-v1/n;h_cs=0.0
 for f in freq.values():
  ph=q2*f/n;denom=1-(1-ph)**n
  if ph>0 and denom>0:
   h_cs-=ph*math.log(ph)/denom
 m2=sum((f/n)*math.log(f/n)**2 for f in freq.values());q_var=max(m2-h*h,0.0)
 sd_b=math.sqrt(q_var/n+(v-1)/(2*n*n))
 if n>=2:
  rI=0.0
  for ident,f in freq.items():
   t6=dict(freq);t6[ident]-=1;rI+=(f/n)*eO(t6)
  o3=n*h-(n-1)*rI
 else:
  o3=h
 ps=[f/n for f in freq.values()];simpson=sum(p*p for p in ps)
 to=[("miller_madow",h+corr),("panzeri_treves",tV),(
  "grassberger",grassberger),("hausser_strimmer",eH(freq)),
  ("chao_shen",h_cs),("basharin_sd",sd_b),("jackknife_entropy",o3)
  ,("simpson",simpson),("gini_simpson",1-simpson),("renyi_2",-math.log(
  simpson)if simpson>0 else 0.0),("berger_parker",max(ps)),]
 chao1=(v+v1**2/(2*v2)if v2>0 else v+v1*(v1-1)/2);chao1_bc=v+v1*(v1-1)/(2*(v2+1))
 lam_z=2*v2/v1 if v1 else 0.0;q_z=1-math.exp(-lam_z)
 zelterman=v/q_z if q_z>0 else float(v);n_rare=sum(k*vk.get(k,0)for k in range(1,11))
 q_rare=sum(k*k*vk.get(k,0)for k in range(1,11))
 theta=(1-v1*q_rare/n_rare**2 if n_rare else 0.0)
 ud=sum(1 for f in freq.values()if f>10)
 td=sum(1 for f in freq.values()if 2<=f<=10)
 mc=(ud+td/theta if theta>0 else float(v))
 if q2>0 and n>1:
  kk=sum(f*(f-1)for f in freq.values());gamma2=max(v/q2*kk/(n*(n-1))-1.0,0.0)
  chao_lee=v/q2+v1/q2*gamma2
 else:
  chao_lee=float(v)
 s10=v+sum(((-1)**(k+1))*vk.get(k,0)for k in range(1,11));jack1=v+v1*(n-1)/n
 jack2=(v+v1*(2*n-3)/n-v2*(n-2)**2/(n*(n-1))if n>=2 else 0.0)
 bootstrap=v+sum((1-f/n)**n for f in freq.values())
 kM=(v/q2 if q2>0 else float(v))
 sp=[("chao1",chao1),("chao1_bc",chao1_bc),("zelterman",zelterman),
  ("chao_bunge10",mc),("chao_lee",chao_lee),("efron_thisted10",
  float(s10)),("good_toulmin10",float(s10)),("jackknife1",jack1),(
  "jackknife2",jack2),("bootstrap",bootstrap),("good_turing_v_over_c",
  kM),("margalef",(v-1)/math.log(n)if n>1 else 0.0),("menhinick"
  ,v/math.sqrt(n)),("ttr",v/n),]
 return to,sp,sd_b
def iR(freqs,beta,n=None,v=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 big_a=n+v*beta
 if big_a<=0 or not freqs:
  return 0.0,0.0,big_a
 h_val=tg(big_a+1)-sum(((f+beta)/big_a)*tg(f+beta+1)for f in
  freqs)
 hq= -sum(((f+beta)/big_a)*math.log((f+beta)/big_a)for f in freqs if f+
  beta>0)
 return h_val,hq,big_a
def hN(freqs,t7):
 freqs=[f for f in freqs if f>0];n=sum(freqs)
 if not n or t7>=1:
  return 0.0
 return-sum((1-t7)*(f/n)*math.log((1-t7)*(f/n))for f in freqs)
def uw(freqs,t7,split):
 base=hN(freqs,t7)
 if t7>0 and split>0:
  return base+t7*math.log(split/t7)
 return base
def nX(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values());n=sum(freqs)
 if not n:
  return 0.0,0.0,0.0
 v1=sum(1 for f in freqs if f==1);t7=v1/(n+v1)if n+v1>0 else 0.0
 return(hN(freqs,t7),uw(freqs,t7,v1),t7)
def mA(qs):
 return-sum(q*math.log(q)for q in qs if q>0)
def kq(ps,qs):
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
def kn_qs(freqs,q9=0.75,lam=None,lower=None):
 freqs=[f for f in freqs if f>0];n,v=sum(freqs),len(freqs)
 if not n or not v:
  return[],0.0
 if lam is None:
  lam=q9*v/n
 if lower is None:
  lower=[1/v]*v
 qs=[max(f-q9,0.0)/n+lam*u for f,u in zip(freqs,lower)]
 return qs,lam
def hv(freq):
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
 _,_,_,_,c1,c2,c3=hv(freq)
 def disc(f):
  return c1 if f==1 else c2 if f==2 else c3
 lam=sum(disc(f)for f in freqs)/n;qs=[max(f-disc(f),0.0)/n+lam/v for f in freqs]
 return qs,lam
def m6(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0,0.0
 qs,lam=kn_qs(freqs);qms,_=mkn_qs(freq)
 return mA(qs),mA(qms),lam
def i4(freq):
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
def m5(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0
 return(mA(jm_qs(freqs)),i4(freq))
def ry(freq,p3=5,q9=0.75,lower=None,n_q=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"alpha":0.0,"r":0.0,"qs":[],"seen":[],"sum_seen":0.0}
 seen=[f>p3 for f in freqs];te=n if n_q is None else n_q
 qs=[(f-q9)/te if s else 0.0 for f,s in zip(freqs,seen)]
 sum_seen=sum(q for q,s in zip(qs,seen)if s);t7=1.0-sum_seen
 if not any(not s for s in seen):
  alpha=0.0
  if sum_seen>0:
   qs=[q/sum_seen if s else 0.0 for q,s in zip(qs,seen)];sum_seen=sum(qs)
 else:
  if lower is None:
   u_val=1.0/(v if v_u is None else v_u)if(v if v_u is None else v_u)else 0.0
   lower=[u_val]*v
  ui=sum(u for u,s in zip(lower,seen)if not s)
  alpha=t7/ui if ui else 0.0
  qs=[q if s else alpha*u for q,s,u in zip(qs,seen,lower)]
 return{"h":mA(qs),"alpha":alpha,"r":t7,"qs":qs,"seen":seen,
  "sum_seen":sum_seen}
def i3(freq):
 raw=ry(freq)
 return raw["h"],raw["alpha"],raw["r"]
def sb_raw(freq,p3=5,alpha=0.4,lower=None,n_s=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"z":0.0,"qs":[],"rs":[],"seen":[]}
 seen=[f>p3 for f in freqs];te=n if n_s is None else n_s
 if lower is None:
  vv=v if v_u is None else v_u;u_val=1.0/vv if vv else 0.0;lower=[u_val]*v
 rs=[f/te if s and te else alpha*u if not s else 0.0 for f,s,u
  in zip(freqs,seen,lower)]
 z=sum(rs);qs=[r/z if z else 0.0 for r in rs]
 return{"h":mA(qs),"z":z,"qs":qs,"rs":rs,"seen":seen}
def nG(freq):
 raw=sb_raw(freq)
 return raw["h"],raw["z"]
def gA(freq,kmax=10,sN=False,use_z=True,lq=
 None):
 freq={x:f for x,f in freq.items()if f>0};vk=vk_of(freq)
 r1=sorted(k for k,c in vk.items()if c>0);z_of_k={}
 for idx,k in enumerate(r1):
  q=r1[idx-1]if idx else 0;t=(r1[idx+1]if idx+1<len(r1)else 2*k-q)
  z_of_k[k]=ratio(2*vk[k],t-q)
 ks=[k for k in r1 if kmax is None or k<=kmax]
 if not ks:
  return ks,z_of_k,0.0,0.0,0.0,[]
 ys=[math.log(z_of_k[k])if use_z and z_of_k[k]>0 else math.log(vk[k])if
  not use_z else 0.0 for k in ks]
 xs=[math.log(k)for k in ks]
 if lq is not None:
  b=lq;a=tM([y-b*x for x,y in zip(xs,ys)])
 elif len(ks)<2:
  b,a=0.0,ys[0]
 else:
  ws=[vk[k]if sN else 1.0 for k in ks];sw=sum(ws)
  mx=sum(w*x for w,x in zip(ws,xs))/sw;my=sum(w*y for w,y in zip(ws,ys))/sw
  denom=sum(w*(x-mx)**2 for w,x in zip(ws,xs))
  b=(sum(w*(x-mx)*(y-my)for w,x,y in zip(ws,xs,ys))/denom if denom else
   0.0)
  a=my-b*mx
 residuals=[y-(a+b*x)for x,y in zip(xs,ys)];my=tM(ys)
 ss_tot=sum((y-my)**2 for y in ys);ss_res=sum(r*r for r in residuals)
 r2=1-ss_res/ss_tot if ss_tot>0 else 0.0
 return ks,z_of_k,a,b,r2,residuals
def pR(k,b):
 if k<1:
  return 0.0
 return(k+1)*(1+1/k)**b
def ug(freq,kmax=10,sN=False,use_z=True,lq=None,
 t7=None,q9="smoothed"):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 ks,z_of_k,a,b,r2,residuals=gA(freq,kmax=kmax,sN=
  sN,use_z=use_z,lq=lq)
 if not n or not v:
  return{"h":0.0,"p0":0.0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":z_of_k,
   "residuals":residuals,"qs":[],"fstars":[],"sum_fstar":0.0}
 vk=vk_of(freq);v1=vk.get(1,0);p0=ratio(v1,n)if t7 is None else t7
 def rn(k):
  if q9=="none":
   return float(k)
  if q9=="raw_turing"and vk.get(k+1,0)>0 and vk.get(k,0):
   return(k+1)*vk[k+1]/vk[k]
  return pR(k,b)
 fstars=[rn(f)for f in freqs];sum_fstar=sum(fstars)
 qs=[(1-p0)*fs/sum_fstar if sum_fstar else 0.0 for fs in fstars]
 return{"h":mA(qs),"p0":p0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":
  z_of_k,"residuals":residuals,"qs":qs,"fstars":fstars,"sum_fstar":
  sum_fstar}
def lj(freq):
 raw=ug(freq)
 return raw["h"],raw["p0"],raw["a"],raw["b"]
def eK(ids):
 left={x:set()for x in set(ids)};right={x:set()for x in set(ids)}
 for prev,cur in zip(ids,ids[1:]):
  left[cur].add(prev);right[prev].add(cur)
 return({x:len(s)for x,s in left.items()},{x:len(s)for x,s in right.items
  ()})
def i1(ux):
 items=sorted(ux.items())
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
def c8(lengths):
 out={};code,prev=0,0
 for ident,length in sorted(lengths.items(),key=lambda kv:(kv[1],kv[0])):
  code<<=(length-prev);out[ident]=format(code,"b").zfill(length);code+=1;prev=length
 return out
def jt(freq):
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
def fz(freq):
 freq={x:f for x,f in freq.items()if f>0};n,v=sum(freq.values()),len(freq)
 if not n or not v:
  return(0.0,0.0,0.0,0)
 lengths,_,_=i1(freq);h_bits=eO(freq)/math.log(2)
 length=sum(f*lengths[x]for x,f in freq.items())/n
 return(length,h_bits,length-h_bits,max(lengths.values()))
def g2(ids,alpha,ks=()):
 v=len(set(ids));counts={};total=0.0;prefix={};wanted=set(ks)
 for t,ident in enumerate(ids,start=1):
  before=counts.get(ident,0.0)+alpha;denom=(t-1)+alpha*v
  if denom>0 and before>0:
   total-=math.log2(before/denom)
  counts[ident]=counts.get(ident,0.0)+1
  if t in wanted:
   prefix[t]=total
 return total,prefix
def on(x):
 return math.ceil(math.log2(x))if x>1 else 0
def nd(seq):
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
def tE(seq,nW=None):
 parse=nd(seq);v=(len(set(seq))if nW is None else nW)
 literal=on(max(v,1))
 bits=sum(on(max(b,1))+literal for b in parse["bounds"])
 if parse["incomplete"]is not None:
  bits+=on(max(parse["dict_size"],1))
 return parse,float(bits)
def tF(seq):
 n=len(seq);freq=kJ(seq)
 h_bits=(eO(freq)/math.log(2)if n else 0.0);parse,bits=tE(seq)
 c=len(parse["phrases"]);norm=(c*math.log2(n)/n if n>1 else 0.0)
 return(h_bits,c,bits,ratio(bits,n),norm)
def nM(x):
 return(1,x)if isinstance(x,str)else(0,x)
def lg(seq):
 sent="__sentinel__";t0=set(seq)
 while sent in t0:
  sent+="_"
 return sent
def jy(ranks):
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
def dr(ranks):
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
def nt(seq,alphabet):
 lst=list(alphabet);out=[]
 for x in seq:
  idx=lst.index(x);out.append(idx)
  if idx:
   lst.pop(idx);lst.insert(0,x)
 return out
def uc(seq):
 runs=[]
 for x in seq:
  if runs and runs[-1][0]==x:
   runs[-1]=(x,runs[-1][1]+1)
  else:
   runs.append((x,1))
 return runs
def da(counts,total):
 if not total:
  return 0.0
 return-sum((c/total)*math.log2(c/total)for c in counts if c)
def qV(seq,hD="first",rV=None):
 seq=list(seq);n=len(seq);alphabet=sorted(set(seq),key=nM)
 if hD=="none":
  sent=None;ext=seq;rank={x:i for i,x in enumerate(alphabet)}
  order=dr([rank[x]for x in ext])
  last=[ext[i-1]for i in order]if n else[];primary_index=order.index(0)if n else 0
 else:
  sent=lg(seq);ext=seq+[sent]
  if hD=="last":
   rank={x:i for i,x in enumerate(alphabet)};rank[sent]=len(alphabet)
  else:
   rank={sent:0};rank.update({x:i+1 for i,x in enumerate(alphabet)})
  order=jy([rank[x]for x in ext]);last=[ext[i-1]for i in order]
  primary_index=order.index(0)
 m=len(ext);runs=uc(last)
 if rV is not None:
  je=list(rV)
 elif sent is not None:
  je=[sent]+alphabet
 else:
  je=alphabet
 mtf=nt(last,je)
 h_mtf_bits=da(Counter(mtf).values(),m);b_mtf=m*h_mtf_bits
 h_l_bits=da(Counter(last).values(),m);starts={}
 for pos,x in enumerate(sorted(last,key=lambda y:rank[y])):
  starts.setdefault(x,pos)
 seen=Counter();lf=[]
 for x in last:
  lf.append(starts[x]+seen[x]);seen[x]+=1
 ou=[];idx=primary_index
 for _ in range(m):
  ou.append(last[idx]);idx=lf[idx]
 t5=ou[::-1]
 return{"n":n,"m":m,"sentinel":sent,"primary_index":primary_index,"last":
  last,"runs":runs,"run_count":len(runs),"mtf":mtf,"zero_share":ratio(mtf
  .count(0),m),"h_mtf_bits":h_mtf_bits,"b_mtf":b_mtf,"per_token":ratio(
  b_mtf,n),"h_l_bits":h_l_bits,"b_bwt0":m*h_l_bits,"lf":lf,"inverse_ok":
  t5==ext,}
def sd(seq,pt=2,method="C",nT=True,rT=None):
 seq=list(seq);n=len(seq);us=len(set(seq))
 ut=(us if rT is None else rT)
 contexts={o:{}for o in range(pt+1)};bits=[];probs=[];coded=[]
 escape_counts=Counter()
 for t,x in enumerate(seq):
  prob=1.0;k2=None
  for order in range(pt,-1,-1):
   if order>t:
    escape_counts[order]+=1
    continue
   ctx=tuple(seq[t-order:t])if order else();ta=contexts[order].get(ctx)
   if not ta:
    escape_counts[order]+=1
    continue
   total=sum(ta.values());distinct=len(ta);c=ta.get(x,0)
   if c>0:
    if method=="A":
     factor=c/(total+1)
    elif method=="B":
     factor=(c-0.5)/total
    elif method=="D":
     factor=(2*c-1)/(2*total)
    else:
     factor=c/(total+distinct)
    prob*=factor;k2=order
    break
   if method=="A":
    factor=1/(total+1)
   elif method in("B","D"):
    factor=distinct/(2*total)
   else:
    factor=distinct/(total+distinct)
   prob*=factor;escape_counts[order]+=1
  if k2 is None:
   k2= -1;prob*=(1/ut if ut>0 else 1.0)
  probs.append(prob);bits.append(-math.log2(prob)if prob>0 else 0.0)
  coded.append(k2)
  if nT or k2<0:
   top=pt
  else:
   top=k2
  for order in range(min(top,t)+1):
   ctx=tuple(seq[t-order:t])if order else()
   ta=contexts[order].setdefault(ctx,Counter());ta[x]+=1
 return{"bits":bits,"probs":probs,"coded":coded,"escape_counts":
  escape_counts,"contexts":contexts,"total_bits":sum(bits)}
def pe(a,b):
 m=max(a,b)
 return m+math.log(math.exp(a-m)+math.exp(b-m))
def q5(seq,pr=2,alpha=0.5,prior=0.5,l6=None):
 seq=list(seq);n=len(seq);us=len(set(seq))
 ur=(us if l6 is None else l6);nodes={};bits=[];probs=[]
 kt_bits=[[],[],[]]
 def tQ(ctx):
  node=nodes.get(ctx)
  if node is None:
   node={"counts":Counter(),"total":0,"log_pe":0.0,"log_pw":0.0,
    "sum_child":0.0}
   nodes[ctx]=node
  return node
 for t,x in enumerate(seq):
  path=[tuple(seq[t-d:t])if d else()for d in range(min(pr,t)+1)]
  for ctx in path:
   tQ(ctx)
  for d in range(3):
   ctx=(tuple(seq[t-d:t])if d and t>=d else());node=nodes.get(ctx)
   c=node["counts"].get(x,0)if node else 0;total=node["total"]if node else 0
   q=((c+alpha)/(total+alpha*ur)if ur>0 else 1.0)
   kt_bits[d].append(-math.log2(q)if q>0 else 0.0)
  k9=nodes[()]["log_pw"]
  for ctx in path:
   node=nodes[ctx]
   if ur>0:
    node["log_pe"]+=math.log((node["counts"].get(x,0)+alpha)/(node[
     "total"]+alpha*ur))
  oq=None;op=None
  for depth in range(len(path)-1,-1,-1):
   node=nodes[path[depth]];old_pw=node["log_pw"]
   if depth==pr:
    new_pw=node["log_pe"]
   else:
    if oq is not None:
     node["sum_child"]+=(op-oq)
    new_pw=pe(math.log(prior)+node["log_pe"],math.log(1-prior)+
     node["sum_child"])
   node["log_pw"]=new_pw;oq,op=old_pw,new_pw
  delta=nodes[()]["log_pw"]-k9;probs.append(math.exp(delta))
  bits.append(-delta/math.log(2))
  for ctx in path:
   node=nodes[ctx];node["counts"][x]+=1;node["total"]+=1
 return{"bits":bits,"probs":probs,"total_bits":sum(bits),"nodes":nodes,
  "kt_bits":kt_bits}
def rY(node,depth,pr=2,prior=0.5):
 if depth==pr:
  return 1.0
 return math.exp(math.log(prior)+node["log_pe"]-node["log_pw"])
def k6(seq,tie="min_repr",mo="overlap",p3=2,cap=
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
  if mo=="nonoverlap":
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
  if best<p3:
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
def ha(sym,rules):
 if sym[0]=="T":
  return[sym[1]]
 a,b=rules[sym[1]]
 return ha(a,rules)+ha(b,rules)
def gx(seq,**kw):
 seq=list(seq);n=len(seq);v=len(set(seq));core=k6(seq,**kw)
 r_count=len(core["rules"]);m=len(core["final"]);g=m+2*r_count;alphabet=v+r_count
 b_fixed=float(g*on(alphabet))if alphabet>1 else 0.0
 return{"core":core,"n":n,"v":v,"r_count":r_count,"m":m,"g":g,"alphabet":
  alphabet,"b_fixed":b_fixed,"per_token":ratio(b_fixed,n),"g_over_n":
  ratio(g,n)}
def rb(seq,alpha0=0.5,p3=4,beta=0.5,guard=True,reset=True):
 seq=list(seq);v=len(set(seq))
 def px(b,total):
  return{"b":b,"e":{},"C":total,"next":{},"default":0,"tc":{},"visits":0}
 states=[px(alpha0,v*alpha0)];current=0;clones=0;bits=[];probs=[];coded_at=[]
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
  dt=states[dest]["visits"]-(1 if dest==current else 0);cloned=False
  if st["tc"][x]>=p3 and(not guard or dt>st["tc"][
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
def pH(vals,q):
 if not vals:
  return 0.0
 s=sorted(vals)
 if len(s)==1:
  return float(s[0])
 pos=q*(len(s)-1);lo=math.floor(pos);hi=math.ceil(pos)
 if lo==hi:
  return float(s[int(pos)])
 return s[lo]+(s[hi]-s[lo])*(pos-lo)
def ib(syms):
 try:
  return sorted(syms)
 except TypeError:
  return sorted(syms,key=repr)
def qx(freq,m,alloc="primary"):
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
def pJ(seq,m=None,alloc="primary",gg="asc",ts=
 False,lower=1<<23,flush=4):
 seq=list(seq);freq=kJ(seq);n,v=len(seq),len(freq)
 if m is None:
  m=4096 if v<=4096 else 1
  while m<2*v:
   m<<=1
 elif m<v:
  m=1
  while m<2*v:
   m<<=1
 mbits=int(math.log2(m))if m>0 else 0
 if gg=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=ib(freq)
 q=qx(freq,m,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/m)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/m)*math.log2(q[x]/m)for x in alphabet)if v else 0.0)
 pz=(list(range(n))if ts else list(range(n-1,-1,-1)));state=lower
 emitted=[];rows=[]
 for pos in pz:
  x=seq[pos];before=state;qq,cc=q[x],cum[x];x_max=((lower>>mbits)<<8)*qq;cnt=0
  while state>=x_max:
   emitted.append(state&255);state>>=8;cnt+=1
  state=((state//qq)<<mbits)+(state%qq)+cc
  rows.append((pos+1,x,qq,cc,before,cnt,state))
 x_final=state;ti=len(emitted)
 if not n:
  total_bits=0.0
 elif flush is None:
  total_bits=8*ti+math.log2(x_final)
 else:
  total_bits=float(8*(ti+flush))
 stack=list(emitted);dstate=x_final;decoded=[];sA=[None]*m if v else[]
 for x in alphabet:
  for slot in range(cum[x],cum[x]+q[x]):
   sA[slot]=x
 ok=True
 for _ in range(n):
  slot=dstate&(m-1);x=sA[slot]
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
 rj=list(reversed(seq))if ts else list(seq)
 decode_ok=bool(ok and decoded==rj)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"m":m,"mbits":
  mbits,"lower":lower,"ideal":ideal,"cross":cross,"h_q":h_q,"x_final":
  x_final,"emitted":emitted,"e":ti,"total_bits":total_bits,"rows":
  rows,"decode_ok":decode_ok,"decode_final":dstate,"consumed":ti-len
  (stack),"decoded":decoded}
def ic(slot,table_l,r_bits,spread):
 if spread=="bitrev":
  rank=0;x=slot
  for _ in range(r_bits):
   rank=(rank<<1)|(x&1);x>>=1
  return rank
 return(slot*spread)%table_l
def p1(seq,table_l=None,alloc="primary",gg="asc",
 ts=False,end_state=None,jw=None,spread=2654435761):
 seq=list(seq);freq=kJ(seq);n,v=len(seq),len(freq)
 if table_l is None:
  table_l=4096 if v<=4096 else 1
  while table_l<2*v:
   table_l<<=1
 elif table_l<v:
  table_l=1
  while table_l<2*v:
   table_l<<=1
 r_bits=int(math.log2(table_l))if table_l>0 else 0
 if gg=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=ib(freq)
 q=qx(freq,table_l,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/table_l)*math.log2(q[x]/table_l)for x in alphabet)if v
  else 0.0)
 ends=[cum[x]+q[x]for x in alphabet];slot_symbol=[];slot_rank=[]
 for slot in range(table_l):
  rank=ic(slot,table_l,r_bits,spread);slot_rank.append(rank)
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
 pz=(list(range(n))if ts else list(range(n-1,-1,-1)));cur=end_state
 emitted=[];rows=[];nb_by_pos=[0]*n
 for pos in pz:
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
 initial=cur;ti=sum(nb_by_pos)
 if jw is None:
  jw=r_bits
 total_bits=float(jw+ti)if n else 0.0;stack=list(emitted)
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
 rj=list(reversed(seq))if ts else list(seq)
 decode_ok=bool(ok and decoded==rj and dstate==end_state and not
  stack)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"l":table_l,"r":
  r_bits,"ideal":ideal,"cross":cross,"h_q":h_q,"slot_symbol":slot_symbol,
  "slot_rank":slot_rank,"slots_of":slots_of,"slot_j":slot_j,"slot_t":
  slot_t,"slot_nb":slot_nb,"initial":initial,"end_state":end_state,
  "emitted":emitted,"e":ti,"total_bits":total_bits,"rows":rows,
  "nb_by_pos":nb_by_pos,"decode_ok":decode_ok,"decode_final":dstate,
  "consumed":ti if decode_ok else 0,"decoded":decoded,"visits":
  visits,"spread":spread}
def hl(m):
 b=0 if m==1 else(m-1).bit_length()
 return b,(1<<b)-m
def hk(n,m):
 q,rem=divmod(n,m)
 if m==1:
  return q+1
 b,cutoff=hl(m)
 return q+1+(b-1 if rem<cutoff else b)
def fx(n,m,unary="zeros_one"):
 q,rem=divmod(n,m)
 if unary=="ones_zero":
  prefix="1"*q+"0"
 else:
  prefix="0"*q+"1"
 if m==1:
  return prefix
 b,cutoff=hl(m)
 if rem<cutoff:
  return prefix+(format(rem,f"0{b-1}b")if b>1 else"")
 return prefix+format(rem+cutoff,f"0{b}b")
def hA(ids,freq,mode="freq_desc"):
 if mode=="id_asc":
  return ib(freq)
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
def kL(ids,pI="freq_desc",tr=None,unary="zeros_one"):
 ids=list(ids);freq=kJ(ids);order=hA(ids,freq,pI)
 ranks={x:i for i,x in enumerate(order)};occ_ranks=[ranks[x]for x in ids]
 if tr is not None:
  m_star=tr
 elif ids:
  m_star=min(range(1,65),key=lambda m:(sum(hk(r,m)for r in
   occ_ranks),m))
 else:
  m_star=1
 lengths=[hk(r,m_star)for r in occ_ranks]
 codewords={x:fx(ranks[x],m_star,unary)for x in order}
 bits="".join(codewords[x]for x in ids);decoded=[];pos=0
 b,cutoff=hl(m_star);ok=True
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
def fu(v):
 return 2*(v.bit_length()-1)+1
def ft(v):
 fl=v.bit_length()-1
 return fu(fl+1)+fl
def fv(v):
 total=1;k=v
 while k>1:
  bits=k.bit_length();total+=bits;k=bits-1
 return total
def hf(v):
 a,b=1,2;k=2
 while b<=v:
  a,b=b,a+b;k+=1
 return k
def gp(v):
 fl=v.bit_length()-1
 return"0"*fl+format(v,"b")
def gl(v):
 fl=v.bit_length()-1;suffix=(format(v-(1<<fl),f"0{fl}b")if fl else"")
 return gp(fl+1)+suffix
def gu(v):
 groups=[];k=v
 while k>1:
  groups.append(format(k,"b"));k=len(groups[-1])-1
 return"".join(reversed(groups))+"0"
def dw(v):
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
def gD(v):
 return"0"*(v-1)+"1"
jC=(("delta",gl,ft),("gamma",
 gp,fu),("omega",gu,fv)
 ,("fibonacci",dw,hf),("unary",gD,
 lambda v:v))
def gO(bits,pos):
 z=0
 while pos<len(bits)and bits[pos]=="0":
  z+=1;pos+=1
 if pos+z+1>len(bits):
  return None,pos
 return int(bits[pos:pos+z+1],2),pos+z+1
def gN(bits,pos):
 head,pos=gO(bits,pos)
 if head is None:
  return None,pos
 fl=head-1
 if pos+fl>len(bits):
  return None,pos
 suffix=int(bits[pos:pos+fl],2)if fl else 0
 return(1<<fl)+suffix,pos+fl
def gP(bits,pos):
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
fH={"delta":gN,"gamma":gO,"omega":
 gP}
def mv(ids,pI="freq_desc",offset=0):
 ids=list(ids);freq=kJ(ids);order=hA(ids,freq,pI)
 ranks={x:i+1 for i,x in enumerate(order)};coded={x:ranks[x]+offset for x in order}
 totals,codewords,lengths={},{},{}
 for label,cw_fn,len_fn in jC:
  codewords[label]={x:cw_fn(coded[x])for x in order}
  lengths[label]={x:len_fn(coded[x])for x in order}
  totals[label]=sum(lengths[label][x]for x in ids)
 occ_lengths=[lengths["delta"][x]for x in ids];decode={}
 for label in("delta","gamma","omega"):
  bits="".join(codewords[label][x]for x in ids);inv={coded[x]:x for x in order}
  decoded,pos,ok=[],0,True
  for _ in ids:
   value,pos=fH[label](bits,pos)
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
def nB(freq,limit=10,o4=False,sD=False,
 gq=False):
 freq={x:f for x,f in freq.items()if f>0};v=len(freq)
 if not v:
  return{},True,limit
 feasible=v<=(1<<limit);used=limit if feasible else on(v)
 if v==1:
  return{next(iter(freq)):1},feasible,used
 asc=ib(freq);rank={x:i for i,x in enumerate(asc)}
 def uj(x):
  return-rank[x]if sD else rank[x]
 uk=[(freq[x],0,uj(x),x)for x in asc]
 uk.sort(key=lambda t:(t[0],t[1],t[2]))
 if gq:
  queue=sorted(uk,key=lambda t:(-t[0],repr(t[3])))
 else:
  queue=list(uk)
 for _level in range(used,1,-1):
  r7=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];r7.append((a[0]+b[0],1,len(r7),(a,b)))
  merged=uk+r7
  merged.sort(key=lambda t:(t[0],-t[1]if o4 else t[1],t[2]));queue=merged
 lengths={x:0 for x in freq}
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*v-2]:
  count(item)
 return lengths,feasible,used
def tX(ids,limit=10,**kw):
 ids=list(ids);freq=kJ(ids)
 lengths,feasible,used=nB(freq,limit,**kw);codewords={}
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
ql="\uffffNYT"
def qw(counts,distinct,nw,kQ,hp):
 rank={x:i for i,x in enumerate(distinct)};heap=[]
 for x in distinct:
  if x in counts or hp is not None:
   weight=counts.get(x,0)+(hp or 0.0)
   heap.append((weight,0,x,rank[x],("leaf",x)))
 if kQ:
  heap.append((nw,0,ql,len(distinct),("leaf",ql)))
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
def lI(seq,bitstring,distinct,width,m3,nw,
 nF,hp):
 counts={};pos=0;decoded=[];v=len(distinct)
 for _ in range(len(seq)):
  tx=(nF or hp is not None or len(counts)<v)
  root,_paths,sX=qw(counts,distinct,nw,tx,
   hp)
  if root is None:
   return False,pos,len(bitstring)-pos
  node=root
  while node[0]!="leaf":
   if pos>=len(bitstring):
    return False,pos,0
   bit=bitstring[pos];pos+=1;node=node[1]if bit=="0"else node[2]
  if node[1]==ql:
   if width:
    chunk=bitstring[pos:pos+width]
    if len(chunk)<width:
     return False,pos,0
    pos+=width;idx=int(chunk,2)
   else:
    idx=0
   if idx>=len(m3):
    return False,pos,len(bitstring)-pos
   symbol=m3[idx]
  else:
   symbol=node[1]
  decoded.append(symbol);counts[symbol]=counts.get(symbol,0)+1
 ok=decoded==list(seq)and pos==len(bitstring)
 return ok,pos,len(bitstring)-pos
def sZ(seq,nw=1.0,nF=False,kR="id_asc",
 lx=False,hM=False,hp=None):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct)
 if lx:
  width=on(v+1)
 else:
  width=on(v)
 if kR=="first":
  m3=[]
  for x in seq:
   if x not in m3:
    m3.append(x)
 else:
  m3=list(distinct)
 rv={x:i for i,x in enumerate(m3)};counts={};rows=[];oi=[]
 attributed={};first_pos={};first_bits={};split=[0,0,0];new_count=0;repeat_count=0
 cum=0
 for pos,x in enumerate(seq,1):
  la=x in counts;iM=counts.get(x,0)
  if hM:
   counts[x]=iM+1
  tx=(nF or hp is not None or len(counts)<v)
  _root,paths,sX=qw(counts,distinct,nw,tx,
   hp)
  if la:
   repeat_count+=1
  else:
   new_count+=1;first_pos[x]=pos
  if hp is not None or la or hM:
   code=paths[x]
   if la:
    split[2]+=len(code)
   else:
    split[0]+=len(code)
  else:
   r0=paths[ql];fixed=format(rv[x],"b").zfill(width)if width else""
   code=r0+fixed;split[0]+=len(r0);split[1]+=width
  if not la:
   first_bits[x]=len(code)
  cum+=len(code);oi.append(code);attributed[x]=attributed.get(x,0)+len(code)
  rows.append((pos,x,la,iM,code,len(code),cum))
  if not hM:
   counts[x]=iM+1
 bitstring="".join(oi)
 ho=(nF or hp is not None or len(counts)<v)
 _root,final_paths,final_depths=qw(counts,distinct,nw,
  ho,hp)
 if hM:
  decode_ok=False;consumed=0;trailing=len(bitstring)
 elif seq:
  decode_ok,consumed,trailing=lI(seq,bitstring,distinct,width,
   m3,nw,nF,hp)
 else:
  decode_ok,consumed,trailing=True,0,0
 return{"total":cum,"rows":rows,"bitstring":bitstring,"occ_lengths":[r[5]
  for r in rows],"attributed":attributed,"first_pos":first_pos,
  "first_bits":first_bits,"split":tuple(split),"new_count":new_count,
  "repeat_count":repeat_count,"final_paths":final_paths,"final_depths":
  final_depths,"decode_ok":decode_ok,"consumed":consumed,"trailing":
  trailing,"width":width,"distinct":distinct}
def g3(seq):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct);width=on(v)
 rank={x:i for i,x in enumerate(distinct)};counts={};total=0;pop=heapq.heappop
 push=heapq.heappush;tv=heapq.heapify
 for x in seq:
  nyt=x not in counts;leaves=[(c,0,s,rank[s],s==x)for s,c in counts.items()]
  if len(counts)<v:
   leaves.append((1.0,0,ql,v,nyt))
  tv(leaves);seqn=v+1;depth=0
  while len(leaves)>1:
   w1,h1,m1,_a,c1=pop(leaves);w2,h2,m2,_b,c2=pop(leaves);qZ=c1 or c2
   if qZ:
    depth+=1
   push(leaves,(w1+w2,1+(h1 if h1>h2 else h2),m1 if m1<m2 else m2,seqn,
    qZ))
   seqn+=1
  total+=depth+(width if nyt else 0);counts[x]=counts.get(x,0)+1
 return total
def lU(seq,i,window,max_len,overlap,lu):
 n=len(seq);qT,best_d=0,0;tK=min(max_len,n-i)
 for d in range(1,min(window,i)+1):
  ell=0;limit=tK if overlap else min(tK,d)
  while ell<limit and seq[i+ell]==seq[i-d+ell]:
   ell+=1
  if ell>qT or(lu and ell==qT and ell>0):
   qT,best_d=ell,d
   if qT==tK and not lu:
    break
 return qT,best_d
def pn(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,lu=False,i5=True,nq=True,ht=
 "sorted",width_v=None):
 seq=list(seq);n=len(seq);v=len(set(seq))if width_v is None else width_v
 width=on(v)if v>1 else 0;na=(1 if i5 else 0)+width
 oA=on(window)if window>1 else 0
 rA=on(max_len-min_match+1)if max_len>=min_match else 0;tokens=[]
 allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter();cum=0;i=0
 while i<n:
  ell,d=lU(seq,i,window,max_len,overlap,lu)
  iT=ell<min_match
  if lazy and not iT and i+1<n:
   rg,sW=lU(seq,i+1,window,max_len,overlap,lu
    )
   if rg>=ell+1:
    iT=True
  if iT:
   charge=na;cum+=charge
   tokens.append((i+1,"literal",seq[i],1,charge,cum,(seq[i],)));allocated[i]+=charge
   lit_counts[seq[i]]+=1;i+=1
  else:
   charge=((1 if nq else 0)+oA+rA);cum+=charge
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
def h5(seq,order):
 freq=kJ(seq)
 if order=="freq_desc":
  return[x for x,_f in sorted(freq.items(),key=lambda kv:(-kv[1],repr(kv[
   0])))]
 if order=="first":
  seen=[]
  for x in seq:
   if x not in seen:
    seen.append(x)
  return seen
 return ib(freq)
def nj(codes,initial,offset=0,cap=None,qX=None,nr=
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
  out.extend(cur);skip=(nr is not None and len(prev)>=nr)
  if not skip:
   if cap is not None and qX=="freeze"and next_code>=cap:
    pass
   else:
    dictionary[next_code]=prev+(cur[0],);next_code+=1
    if cap is not None and qX=="reset"and next_code>=cap and cap>len(
     initial):
     dictionary={offset+i:(x,)for i,x in enumerate(initial)}
     next_code=offset+len(initial)
  prev=cur
 return{"ok":ok,"out":out,"kwkwk":kwkwk,"final_size":len(dictionary),
  "next_code":next_code}
def rP(seq,order="sorted",offset=0,cap=None,qX=None,
 nr=None,nY="primary",width_v=None):
 seq=list(seq);n=len(seq);initial=h5(seq,order);v=len(initial)
 dictionary={(x,):offset+i for i,x in enumerate(initial)};next_code=offset+v;raw=[]
 additions=[]
 if n:
  w=(seq[0],);start=1
  for i in range(1,n):
   c=seq[i]
   if nr is not None and len(w)>=nr:
    raw.append((start,dictionary[w],w,next_code));w=(c,);start=i+1
   elif w+(c,)in dictionary:
    w=w+(c,)
   else:
    raw.append((start,dictionary[w],w,next_code))
    if cap is not None and qX=="freeze"and next_code>=cap:
     pass
    else:
     phrase=w+(c,);dictionary[phrase]=next_code
     additions.append((next_code,phrase,len(phrase),len(raw)));next_code+=1
     if cap is not None and qX=="reset"and next_code>=cap and cap>v:
      dictionary={(x,):offset+j for j,x in enumerate(initial)};next_code=offset+v
    w=(c,);start=i+1
  raw.append((start,dictionary[w],w,next_code))
 final_size=len(dictionary);widths=[]
 for _start,code,sY,tP in raw:
  if nY=="fixed_final":
   width=on(max(2,final_size))
  elif nY=="fixed_initial":
   vv=v if width_v is None else width_v;width=max(1,on(vv))
  elif nY=="code_value":
   width=max(1,code.bit_length())
  elif v<=1:
   width=1
  elif offset:
   width=max(1,on(tP+1))
  else:
   width=max(1,on(tP))
  widths.append(width)
 emissions=[];allocated=[0.0]*n;contain_counts=Counter();multi_counts=Counter();cum=0
 for idx,((start,code,phrase,tP),width)in enumerate(zip(raw,widths),
  1):
  cum+=width;emissions.append((idx,start,code,phrase,len(phrase),width,cum,tP))
  for j,x in enumerate(phrase):
   allocated[start-1+j]+=width/len(phrase)
   if len(phrase)>1:
    multi_counts[x]+=1
  for x in set(phrase):
   contain_counts[x]+=1
 dec=nj([e[2]for e in emissions],initial,offset=offset,cap=cap,
  qX=qX,nr=nr)
 return{"total":cum,"emissions":emissions,"additions":additions,
  "allocated":allocated,"contain_counts":contain_counts,"multi_counts":
  multi_counts,"final_size":final_size,"final_next_code":next_code,
  "decode_ok":dec["ok"]and dec["out"]==seq,"covered":len(dec["out"]),
  "trailing":0,"kwkwk":dec["kwkwk"],"decoder_final_size":dec["final_size"
  ]}
def cX(freq,alphabet,limit=15):
 used=[x for x in alphabet if freq.get(x,0)>0];lengths={x:0 for x in alphabet}
 m=len(used)
 if not m:
  return lengths
 if m==1:
  lengths[used[0]]=1
  return lengths
 feasible=m<=(1<<limit);nU=limit if feasible else on(m)
 order={x:i for i,x in enumerate(alphabet)}
 uk=sorted([(freq[x],0,order[x],x)for x in used],key=lambda t:(t[0],
  t[1],t[2]))
 queue=list(uk)
 for _level in range(nU,1,-1):
  r7=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];r7.append((a[0]+b[0],1,len(r7),(a,b)))
  queue=sorted(uk+r7,key=lambda t:(t[0],t[1],t[2]))
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*m-2]:
  count(item)
 return lengths
def lL(lengths,alphabet):
 codes={};code,prev=0,0
 for x in sorted((x for x in alphabet if lengths.get(x,0)>0),key=lambda x
  :(lengths[x],alphabet.index(x))):
  ln=lengths[x];code<<=(ln-prev);codes[x]=format(code,"b").zfill(ln);code+=1;prev=ln
 return codes
def iQ(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,lu=False,header_mode="primary",ku=4,rR=15,
 rm=False,mO=False,qY=False,i7=False,
 dY=None):
 seq=list(seq);n=len(seq);distinct=ib(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if i7:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lU(seq,i,window,max_len,overlap,lu)
  iT=ell<min_match
  if lazy and not iT and i+1<n:
   rg,_dn=lU(seq,i+1,window,max_len,overlap,lu)
   if rg>=ell+1:
    iT=True
  if iT:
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
 if qY:
  alphabet=(distinct+len_syms+[("dist",d)for d in dist_alphabet]+[("eob",
   )])
  freq=Counter(ll_freq)
  for d,c in dist_freq.items():
   freq[("dist",d)]+=c
  lengths=cX(freq,alphabet,rR)
  ll_lengths={x:lengths[x]for x in ll_alphabet}
  dist_lengths={d:lengths[("dist",d)]for d in dist_alphabet}
  codes=lL(lengths,alphabet)
  rG={x:codes[x]for x in ll_alphabet if x in codes}
  mt={d:codes[("dist",d)]for d in dist_alphabet if("dist",d)in
   codes}
 else:
  if rm:
   w_ll=on(v+16)if v+16>1 else 1;ll_lengths={x:w_ll for x in ll_alphabet}
  else:
   ll_lengths=cX(ll_freq,ll_alphabet,rR)
  if mO:
   dist_lengths={d:6 for d in dist_alphabet}
  else:
   dist_lengths=cX(dist_freq,dist_alphabet,rR)
  rG=lL(ll_lengths,ll_alphabet)
  mt=lL(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 elif header_mode=="three_only":
  header=3
 elif qY:
  header=3+ku*len(alphabet)
 else:
  nc=(len(ll_alphabet)if dY is None else
   dY)
  header=(3+ku*nc+ku*window)
 tokens=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;l7=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   ll_len=ll_lengths[arg];d_len=0;charge=ll_len;shown=arg
   l7.append(rG[arg]);lit_counts[arg]+=1;covering_counts[arg]+=1
  else:
   ll_len=ll_lengths[("len",ell)];d_len=dist_lengths[arg];charge=ll_len+d_len
   shown=(ell,arg);l7.append(rG[("len",ell)])
   l7.append(mt[arg])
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
 l7.append(rG[("eob",)]);bits="".join(l7)
 rev_ll={c:x for x,c in rG.items()}
 sn={c:x for x,c in mt.items()}
 max_ll=max((len(c)for c in rev_ll),default=0)
 max_d=max((len(c)for c in sn),default=0);decoded=[];pos=0;ok=True;trailing=0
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
    if bits[pos:end]in sn:
     hit_d=bits[pos:end]
     break
   if hit_d is None:
    ok=False
    break
   pos+=len(hit_d);d=sn[hit_d]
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
def eX(seq,pos,hg,mode):
 if mode=="single":
  return 0
 if hg:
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
  if hg:
   return 0
  return 1 if base in(1,2)else 2
 if mode=="eight":
  return 2*base+(pos%2)
 raise ValueError(mode)
def dh(mode):
 return{"primary":4,"single":1,"two":3,"eight":8}[mode]
def ki(seq,window=128,max_len=24,min_match=2,overlap=True,lazy=
 False,lu=False,iL="primary",pN=4,ku=4
 ,header_mode="primary",rR=15,i7=False):
 seq=list(seq);n=len(seq);distinct=ib(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if i7:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lU(seq,i,window,max_len,overlap,lu)
  iT=ell<min_match
  if lazy and not iT and i+1<n:
   rg,_dn=lU(seq,i+1,window,max_len,overlap,lu)
   if rg>=ell+1:
    iT=True
  if iT:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 iK=[];tW=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   tW.append((start,arg))
  else:
   pU=tW[0][0]if tW else start
   iK.append((pU,list(tW),ell,arg));tW=[]
 if tW:
  iK.append((tW[0][0],list(tW),0,0))
 n_ctx=dh(iL);lit_freq=[Counter()for _ in range(n_ctx)]
 lit_contexts={};hg=True
 for _start,lits,_ell,_d in iK:
  for pos1,sym in lits:
   ctx=eX(seq,pos1-1,hg,iL);hg=False
   lit_contexts[pos1]=ctx;lit_freq[ctx][sym]+=1
 lit_lengths=[cX(lit_freq[c],distinct,64 if rR is
  None else rR)for c in range(n_ctx)]
 o8=[lL(lit_lengths[c],distinct)for c in range(n_ctx)]
 ot=sorted({(len(lits),ell)for _s,lits,ell,_d in iK})
 cmd_alphabet=ot+[("eob",)];cmd_freq=Counter()
 for _s,lits,ell,_d in iK:
  cmd_freq[(len(lits),ell)]+=1
 cmd_freq[("eob",)]+=1
 cmd_lengths=cX(cmd_freq,cmd_alphabet,64 if rR is
  None else rR)
 os=lL(cmd_lengths,cmd_alphabet)
 dist_alphabet=([("short",k)for k in range(pN)]+[("dist",d)for d
  in range(1,window+1)])
 dist_freq=Counter();ring=[];ring_hits=[0]*pN;explicit=0;iI=[]
 for _s,_lits,ell,d in iK:
  if not ell:
   iI.append(None)
   continue
  if pN and d in ring:
   slot=ring.index(d);sym=("short",slot);ring_hits[slot]+=1
  else:
   sym=("dist",d);explicit+=1
  dist_freq[sym]+=1;iI.append(sym)
  if pN:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:pN]
 dist_lengths=cX(dist_freq,dist_alphabet,64 if rR
  is None else rR)
 mt=lL(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 else:
  header=(6+2+ku*(n_ctx*v+len(cmd_alphabet)+len(dist_alphabet))+
   10*(len(cmd_alphabet)-1))
 commands=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;l7=[]
 for idx,(start,lits,ell,d)in enumerate(iK,1):
  pair=(len(lits),ell);s8=cmd_lengths[pair];l7.append(os[pair])
  rE=[];contexts=[]
  for pos1,sym in lits:
   ctx=lit_contexts[pos1];contexts.append(ctx);ln=lit_lengths[ctx][sym]
   rE.append(ln);l7.append(o8[ctx][sym]);allocated[pos1-1]+=ln
   lit_counts[sym]+=1
  ra=0
  if ell:
   sym_d=iI[idx-1];ra=dist_lengths[sym_d]
   l7.append(mt[sym_d]);mn=start+len(lits)
   for j in range(ell):
    allocated[mn-1+j]+=(s8+ra)/ell
    covered_counts[seq[mn-1+j]]+=1
  charge=s8+sum(rE)+ra;payload+=charge
  commands.append((idx,start,len(lits),ell,d,tuple(contexts),s8,
   ra,tuple(rE),sum(rE),charge,payload))
  iN=[sym for _p,sym in lits]
  if ell:
   cs=start+len(lits);iN+=seq[cs-1:cs-1+ell]
  for x in set(iN):
   covering_counts[x]+=1
 eob_len=cmd_lengths[("eob",)];payload+=eob_len
 l7.append(os[("eob",)]);bits="".join(l7)
 t8={c:x for x,c in os.items()}
 t9=[{c:x for x,c in codes.items()}for codes in o8]
 sn={c:x for x,c in mt.items()}
 tJ=max((len(c)for c in t8),default=0)
 tL=[max((len(c)for c in rev),default=0)for rev in t9]
 rS=max((len(c)for c in sn),default=0)
 def si(rev,pos,maxlen):
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];pos=0;ok=True;trailing=0;q8=[];dR=True
 while True:
  sym,pos2=si(t8,pos,tJ)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   trailing=len(bits)-pos
   break
  ins,ell=sym
  for _ in range(ins):
   if iL=="single":
    ctx=0
   elif dR:
    base=0;ctx=(2*base+(len(decoded)%2)if iL=="eight"else base)
   else:
    prev=decoded[-1]
    if isinstance(prev,str)and prev.startswith("_"):
     base=1
    elif isinstance(prev,str)and prev[:1].isupper():
     base=2
    else:
     base=3
    if iL=="primary":
     ctx=base
    elif iL=="two":
     ctx=1 if base in(1,2)else 2
    else:
     ctx=2*base+(len(decoded)%2)
   dR=False;lit,pos2=si(t9[ctx],pos,tL[ctx])
   if lit is None:
    ok=False
    break
   pos=pos2;decoded.append(lit)
  if not ok:
   break
  if ell:
   dsym,pos2=si(sn,pos,rS)
   if dsym is None:
    ok=False
    break
   pos=pos2
   if dsym[0]=="short":
    if dsym[1]>=len(q8):
     ok=False
     break
    d=q8[dsym[1]]
   else:
    d=dsym[1]
   if d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
   if pN:
    q8=[d]+[x for x in q8 if x!=d];q8=q8[:pN]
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
def lN(ux,alphabet,table_l):
 v=len(alphabet)
 if not v:
  return{}
 q={x:1 for x in alphabet};rest=table_l-v
 un=sum(ux.get(x,0)for x in alphabet)
 if rest<=0 or un<=0:
  return q
 raw={x:rest*ux.get(x,0)/un for x in alphabet}
 base={x:math.floor(raw[x])for x in alphabet}
 for x in alphabet:
  q[x]+=base[x]
 rem=rest-sum(base.values())
 order=sorted(alphabet,key=lambda x:(-(raw[x]-base[x]),-ux.get(x,0),
  repr(x)))
 for x in order[:rem]:
  q[x]+=1
 return q
def qk(seq,window=128,max_len=24,min_match=3,overlap=True,lazy=
 False,lu=False,pN=3,fse_l=4096,i6="fse",
 ku=4,header_mode="primary",rR=15,i7=False):
 seq=list(seq);n=len(seq);distinct=ib(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if i7:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lU(seq,i,window,max_len,overlap,lu)
  iT=ell<min_match
  if lazy and not iT and i+1<n:
   rg,_dn=lU(seq,i+1,window,max_len,overlap,lu)
   if rg>=ell+1:
    iT=True
  if iT:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 sx=[];tW=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   tW.append((start,arg))
  else:
   pW=tW[0][0]if tW else start
   sx.append((pW,list(tW),ell,arg));tW=[]
 if tW:
  sx.append((tW[0][0],list(tW),0,0))
 hr=[];kU=[]
 for _s,lits,_ell,_d in sx:
  for pos1,sym in lits:
   hr.append(pos1);kU.append(sym)
 lit_n=len(kU);lit_freq=Counter(kU);table_l=fse_l
 while table_l<max(2,v):
  table_l<<=1
 r_bits=int(math.log2(table_l));q=lN(lit_freq,distinct,table_l);cum={};run=0
 for x in distinct:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in distinct};nb_by_pos={}
 if i6=="huffman":
  lit_lengths=cX(lit_freq,distinct,64 if rR is
   None else rR)
  for pos1,sym in zip(hr,kU):
   nb_by_pos[pos1]=lit_lengths[sym]
  renorm_bits=sum(nb_by_pos.values());final_bits=0;lit_bits=renorm_bits
  kK=list(kU);fse_ok=True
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
   x=kU[idx];found=None
   for nb in range(r_bits+1):
    t=cur>>nb
    if q[x]<=t<2*q[x]and nb==r_bits-(t.bit_length()-1):
     found=(t-q[x],nb,t)
     break
   if found is None:
    raise ValueError("FSE encode state")
   j,nb,t=found;emitted.append(cur-(t<<nb));nb_by_pos[hr[idx]]=nb
   cur=table_l+slots_of[x][j]
  initial=cur;renorm_bits=sum(nb_by_pos.values());final_bits=r_bits if lit_n else 0
  lit_bits=renorm_bits+final_bits;stack=list(emitted);dstate=initial;kK=[]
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
   kK.append(x);t=slot_t[slot];nb=slot_nb[slot]
   value=stack.pop()if stack else 0;dstate=(t<<nb)+value
  fse_ok=bool(fse_ok and kK==kU and dstate==table_l and
   not stack)
 ll_values=sorted({len(lits)for _s,lits,_e,_d in sx})
 ll_alphabet=ll_values+[("eob",)]
 ll_freq=Counter(len(lits)for _s,lits,_e,_d in sx);ll_freq[("eob",)]+=1
 ml_alphabet=sorted({ell for _s,_l,ell,_d in sx if ell})
 ml_freq=Counter(ell for _s,_l,ell,_d in sx if ell);ring=[]
 ring_hits=[0]*pN;explicit=0;repeat_n=0;nI=[]
 for _s,_lits,ell,d in sx:
  if not ell:
   nI.append(None)
   continue
  if pN and d in ring:
   slot=ring.index(d);sym=("R",slot+1);ring_hits[slot]+=1;repeat_n+=1
  else:
   sym=("OF",d);explicit+=1
  nI.append(sym)
  if pN:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:pN]
 nz={s for s in nI if s}
 of_alphabet=([("R",k+1)for k in range(pN)if("R",k+1)in nz
  ]+sorted((s for s in nz if s[0]=="OF"),key=lambda s:s[1]))
 of_freq=Counter(s for s in nI if s)
 limit=64 if rR is None else rR
 ll_lengths=cX(ll_freq,ll_alphabet,limit)
 ml_lengths=cX(ml_freq,ml_alphabet,limit)
 of_lengths=cX(of_freq,of_alphabet,limit)
 rG=lL(ll_lengths,ll_alphabet)
 rU=lL(ml_lengths,ml_alphabet)
 r4=lL(of_lengths,of_alphabet)
 dV=sum(1 for s in of_alphabet if s[0]=="OF")
 if header_mode=="excluded":
  header=0
 else:
  header=(8+ku*(v+len(ll_alphabet)+len(ml_alphabet)+len(
   of_alphabet))+6*(len(ll_values)+len(ml_alphabet))+8*dV)
 sequences=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 su=0;mq=0;l7=[];kC=ratio(final_bits,lit_n)
 for idx,(start,lits,ell,d)in enumerate(sx,1):
  ll=len(lits);ll_len=ll_lengths[ll];ml_len=ml_lengths[ell]if ell else 0
  of_sym=nI[idx-1];of_len=of_lengths[of_sym]if ell else 0
  lit_nb=sum(nb_by_pos[pos1]for pos1,_sym in lits)
  for pos1,_sym in lits:
   allocated[pos1-1]+=nb_by_pos[pos1]+kC
  if ell:
   mn=start+ll
   for j in range(ell):
    allocated[mn-1+j]+=(ll_len+ml_len+of_len)/ell
    covered_counts[seq[mn-1+j]]+=1
  charge=lit_nb+ll_len+ml_len+of_len;mq+=charge
  su+=ll_len+ml_len+of_len;l7.append(rG[ll])
  if ell:
   l7.append(rU[ell]);l7.append(r4[of_sym])
  mk=(of_sym[0]+str(of_sym[1])if of_sym and of_sym[0]=="R"else d)
  sequences.append((idx,start,ll,ell,d,mk,lit_nb,ll_len,ml_len,
   of_len,charge,mq))
  iN=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;iN+=seq[cs-1:cs-1+ell]
  for x in set(iN):
   covering_counts[x]+=1
 eob_len=ll_lengths[("eob",)];su+=eob_len;l7.append(rG[("eob",)])
 bits="".join(l7);payload=lit_bits+su
 rev_ll={c:x for x,c in rG.items()};rev_ml={c:x for x,c in rU.items()}
 rev_of={c:x for x,c in r4.items()}
 def si(rev,pos):
  maxlen=max((len(c)for c in rev),default=0)
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];pa=list(kK);pos=0;ok=fse_ok;q8=[]
 while ok:
  sym,pos2=si(rev_ll,pos)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   break
  ll=sym
  if ll>len(pa):
   ok=False
   break
  decoded.extend(pa[:ll]);pa=pa[ll:]
  if len(decoded)==n:
   continue
  if len(decoded)>n:
   ok=False
   break
  ml,pos2=si(rev_ml,pos)
  if ml is None:
   ok=False
   break
  pos=pos2;of_sym,pos2=si(rev_of,pos)
  if of_sym is None:
   ok=False
   break
  pos=pos2
  if of_sym[0]=="R":
   if of_sym[1]-1>=len(q8):
    ok=False
    break
   d=q8[of_sym[1]-1]
  else:
   d=of_sym[1]
  if d>len(decoded)or not d:
   ok=False
   break
  for _ in range(ml):
   decoded.append(decoded[-d])
  if pN:
   q8=[d]+[x for x in q8 if x!=d];q8=q8[:pN]
 trailing=len(bits)-pos;consumed=lit_bits+pos
 ok=bool(ok and decoded==seq and not pa and pos==su==len(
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
def rJ(seq,window=256,max_len=64,min_match=4,overlap=True,lazy=
 False,lu=False,jg=16,i6="fixed",nP=
 8,header_mode="primary",i7=False):
 seq=list(seq);n=len(seq);distinct=ib(set(seq));v=len(distinct)
 width_v=max(1,on(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if i7:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lU(seq,i,window,max_len,overlap,lu)
  iT=ell<min_match
  if lazy and not iT and i+1<n:
   rg,_dn=lU(seq,i+1,window,max_len,overlap,lu)
   if rg>=ell+1:
    iT=True
  if iT:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 sx=[];tW=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   tW.append((start,arg))
  else:
   pW=tW[0][0]if tW else start
   sx.append((pW,list(tW),ell,arg));tW=[]
 if tW:
  sx.append((tW[0][0],list(tW),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in sx for _p,sym in lits)
 if i6=="huffman":
  lit_lengths=cX(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def oO(x):
  return 0 if x<15 else(x-15)//255+1
 header=0 if header_mode=="excluded"else 64;sequences=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();mq=0
 split={"token":0,"ll_ext":0,"ml_ext":0,"offset":0,"literal":0}
 for idx,(start,lits,ell,d)in enumerate(sx,1):
  ll=len(lits);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
  ll_ext=8*oO(ll);ml_ext=8*oO(ell-4)if ell else 0
  r5=jg if ell else 0
  charge=(nP+ll_ext+ml_ext+r5+lit_bits);mq+=charge
  split["token"]+=nP;split["ll_ext"]+=ll_ext;split["ml_ext"]+=ml_ext
  split["offset"]+=r5;split["literal"]+=lit_bits
  for pos1,sym in lits:
   allocated[pos1-1]+=lit_lengths[sym]
  if ell:
   mn=start+ll;per=(nP+ll_ext+ml_ext+r5)/ell
   for j in range(ell):
    allocated[mn-1+j]+=per;covered_counts[seq[mn-1+j]]+=1
  sequences.append((idx,start,ll,ell,d,nP,lit_bits,ll_ext,ml_ext,
   r5,charge,mq))
  iN=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;iN+=seq[cs-1:cs-1+ell]
  for x in set(iN):
   covering_counts[x]+=1
 payload=mq;decoded=[]
 pa=[sym for _s,lits,_e,_d in sx for _p,sym in lits];ok=True
 for _start,lits,ell,d in sx:
  ll=len(lits)
  if ll>len(pa):
   ok=False
   break
  decoded.extend(pa[:ll]);pa=pa[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=header+payload;ok=bool(ok and decoded==seq and not pa)
 return{"total":total,"header":header,"payload":payload,"sequences":
  sequences,"raw":raw,"allocated":allocated,"lit_freq":lit_freq,
  "lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def lr(seq,window=65536,max_len=64,min_match=4,overlap=True,lazy
 =False,lu=False,ov="cheapest",i6="fixed",
 hx="primary",sE="primary",i7=False):
 seq=list(seq);n=len(seq);distinct=ib(set(seq));v=len(distinct)
 width_v=max(1,on(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if i7:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lU(seq,i,window,max_len,overlap,lu)
  iT=ell<min_match
  if lazy and not iT and i+1<n:
   rg,_dn=lU(seq,i+1,window,max_len,overlap,lu)
   if rg>=ell+1:
    iT=True
  if iT:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 oH=[];tW=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   tW.append((start,arg))
  else:
   if tW:
    oH.append((tW[0][0],list(tW),0,0));tW=[]
   oH.append((start,[],ell,arg))
 if tW:
  oH.append((tW[0][0],list(tW),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in oH for _p,sym in lits)
 if i6=="huffman":
  lit_lengths=cX(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def pZ(ll):
  if sE=="extended":
   return 2
  if ll-1<60:
   return 1
  return min(5,1+max(1,(ll-1).bit_length()//8+(1 if(ll-1).bit_length()%8
   else 0)))
 def ko(ell,d):
  if ov=="copy2":
   return 24,"copy_2"
  if ov=="copy4":
   return 40,"copy_4"
  if 4<=ell<=11 and d<2048:
   return 16,"copy_1"
  if d<65536:
   return 24,"copy_2"
  return 40,"copy_4"
 preamble=0
 if hx!="excluded":
  varint=max(1,(n.bit_length()+6)//7 if n else 1);preamble=8*varint
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 mq=0
 split={"preamble":preamble,"literal_tag":0,"literal_payload":0,"copy_1":
  0,"copy_2":0,"copy_4":0}
 for idx,(start,lits,ell,d)in enumerate(oH,1):
  if lits:
   ll=len(lits);tag=8*pZ(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;mq+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    mq))
   iN=[sym for _p,sym in lits]
  else:
   charge,label=ko(ell,d);mq+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,mq))
   iN=seq[start-1:start-1+ell]
  for x in set(iN):
   covering_counts[x]+=1
 payload=mq;decoded=[]
 pa=[sym for _s,lits,_e,_d in oH for _p,sym in lits];ok=True
 for _start,lits,ell,d in oH:
  ll=len(lits)
  if ll>len(pa):
   ok=False
   break
  decoded.extend(pa[:ll]);pa=pa[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=preamble+payload;ok=bool(ok and decoded==seq and not pa)
 return{"total":total,"header":preamble,"preamble":preamble,"payload":
  payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq":
  lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def rO(seq,window=65536,max_len=64,min_match=3,overlap=True,lazy=
 False,lu=False,ov="cheapest",i6="fixed",
 header_mode="primary",sE="primary",i7=False):
 seq=list(seq);n=len(seq);distinct=ib(set(seq));v=len(distinct)
 width_v=max(1,on(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if i7:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lU(seq,i,window,max_len,overlap,lu)
  iT=ell<min_match
  if lazy and not iT and i+1<n:
   rg,_dn=lU(seq,i+1,window,max_len,overlap,lu)
   if rg>=ell+1:
    iT=True
  if iT:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 oH=[];tW=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   tW.append((start,arg))
  else:
   if tW:
    oH.append((tW[0][0],list(tW),0,0));tW=[]
   oH.append((start,[],ell,arg))
 if tW:
  oH.append((tW[0][0],list(tW),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in oH for _p,sym in lits)
 if i6=="huffman":
  lit_lengths=cX(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def pZ(ll):
  if sE=="extended":
   return 2
  if ll<=18:
   return 1
  return 1+(ll-18+254)//255
 def ko(ell,d):
  if ov=="medium":
   return 24,"medium_copy"
  if ov=="long":
   extra=(max(0,ell-33)+254)//255
   return 24+8*extra,"long_copy"
  if ell<=8 and d<=16384:
   return 16,"short_copy"
  if ell<=33 and d<=49151:
   return 24,"medium_copy"
  extra=(max(0,ell-33)+254)//255
  return 24+8*extra,"long_copy"
 mV=0
 if header_mode!="excluded":
  mV=48
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 mq=0
 split={"header":mV//2,"literal_tag":0,"literal_payload":0,
  "short_copy":0,"medium_copy":0,"long_copy":0,"eos":mV//2}
 for idx,(start,lits,ell,d)in enumerate(oH,1):
  if lits:
   ll=len(lits);tag=8*pZ(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;mq+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    mq))
   iN=[sym for _p,sym in lits]
  else:
   charge,label=ko(ell,d);mq+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,mq))
   iN=seq[start-1:start-1+ell]
  for x in set(iN):
   covering_counts[x]+=1
 payload=mq;decoded=[]
 pa=[sym for _s,lits,_e,_d in oH for _p,sym in lits];ok=True
 for _start,lits,ell,d in oH:
  ll=len(lits)
  if ll>len(pa):
   ok=False
   break
  decoded.extend(pa[:ll]);pa=pa[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=mV+payload;ok=bool(ok and decoded==seq and not pa)
 return{"total":total,"header":mV,"preamble":mV,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def pk(seq,window=4096,max_len=273,min_match=2,overlap=True,lazy=
 False,lu=False,sj=4,i6="fixed",header_mode=
 "primary",i7=False):
 seq=list(seq);n=len(seq);distinct=ib(set(seq));v=len(distinct)
 width_v=max(1,on(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if i7:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lU(seq,i,window,max_len,overlap,lu)
  iT=ell<min_match
  if lazy and not iT and i+1<n:
   rg,_dn=lU(seq,i+1,window,max_len,overlap,lu)
   if rg>=ell+1:
    iT=True
  if iT:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 lit_freq=Counter(arg for _s,kind,arg,_e in raw if kind=="literal")
 if i6=="huffman":
  lit_lengths=cX(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 104
 end_marker=0 if header_mode=="excluded"else 32;mU=header+end_marker
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 mq=0
 split={"header":header,"literal":0,"rep_match":0,"explicit_match":0,
  "end_marker":end_marker}
 ring=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   charge=2+lit_lengths[arg];pM= -1;d=0;split["literal"]+=charge
   allocated[start-1]+=charge;iN=[arg]
  else:
   d=arg;rB=on(ell)
   if sj>0 and d in ring:
    pM=ring.index(d);charge=4+rB;split["rep_match"]+=charge
   else:
    pM= -1;charge=20+rB;split["explicit_match"]+=charge
   if sj>0:
    if d in ring:
     ring.remove(d)
    ring.insert(0,d);del ring[sj:]
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   iN=seq[start-1:start-1+ell]
  mq+=charge
  elements.append((idx,kind,start,ell,d,pM,charge,mq))
  for x in set(iN):
   covering_counts[x]+=1
 payload=mq;decoded=[];ok=True
 for _s,kind,arg,ell in raw:
  if kind=="literal":
   decoded.append(arg)
  else:
   if not arg or arg>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-arg])
 total=mU+payload;ok=bool(ok and decoded==seq)
 return{"total":total,"header":mU,"preamble":mU,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "ring":list(ring),"covered_counts":covered_counts,"covering_counts":
  covering_counts,"distinct":distinct,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0}
def rM(seq,window=8192,max_len=262,min_match=3,overlap=True,lazy=
 False,lu=False,ua=32,i6="fixed",header_mode=
 "primary",p3=8,i7=False):
 seq=list(seq);n=len(seq);distinct=ib(set(seq));v=len(distinct)
 width_v=max(1,on(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if i7:
   raw.append(("literal",i));i+=1
   continue
  ell,d=lU(seq,i,window,max_len,overlap,lu)
  iT=ell<min_match
  if lazy and not iT and i+1<n:
   rg,_dn=lU(seq,i+1,window,max_len,overlap,lu)
   if rg>=ell+1:
    iT=True
  if iT:
   raw.append(("literal",i));i+=1
  else:
   raw.append(("match",i,d,ell));i+=ell
 grouped=[];j=0
 while j<len(raw):
  if raw[j][0]=="match":
   grouped.append(raw[j]);j+=1
   continue
  start=raw[j][1];run=0
  while(j<len(raw)and raw[j][0]=="literal"and run<ua):
   run+=1;j+=1
  grouped.append(("literal",start,run))
 lit_freq=Counter()
 for item in grouped:
  if item[0]=="literal":
   for x in seq[item[1]:item[1]+item[2]]:
    lit_freq[x]+=1
 if i6=="huffman":
  lit_lengths=cX(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;elements=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();mq=0
 split={"control":0,"literal_payload":0,"short_match":0,"long_match":0}
 for idx,item in enumerate(grouped,1):
  if item[0]=="literal":
   _k,start,ll=item;jl=sum(lit_lengths[x]for x in seq[start:start+ll])
   charge=8+jl;split["control"]+=8;split["literal_payload"]+=jl
   per=charge/ll
   for t in range(ll):
    allocated[start+t]+=per
   iN=seq[start:start+ll]
   elements.append((idx,"literal",start+1,ll,0,charge,mq+charge))
  else:
   _k,start,d,ell=item
   if ell<=p3:
    charge=16;split["short_match"]+=charge
   else:
    charge=24;split["long_match"]+=charge
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   iN=seq[start:start+ell]
   elements.append((idx,"match",start+1,ell,d,charge,mq+charge))
  mq+=charge
  for x in set(iN):
   covering_counts[x]+=1
 payload=mq;decoded=[];ok=True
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
def pj(seq,window=1024,max_len=10,min_match=3,overlap=True,lazy=
 False,lu=False,block=8,i6="fixed",header_mode=
 "primary",match_charge=16,i7=False):
 seq=list(seq);n=len(seq);distinct=ib(set(seq));v=len(distinct)
 width_v=max(1,on(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if i7:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=lU(seq,i,window,max_len,overlap,lu)
  iT=ell<min_match
  if lazy and not iT and i+1<n:
   rg,_dn=lU(seq,i+1,window,max_len,overlap,lu)
   if rg>=ell+1:
    iT=True
  if iT:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if i6=="huffman":
  lit_lengths=cX(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;ty=len(raw)
 blocks=(ty+block-1)//block if ty else 0;full_blocks=ty//block
 partial_items=ty%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();mq=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  kg=block if idx<=full_blocks*block else partial_items
  np=8.0/kg if kg else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+np
   allocated[start]+=charge;iN=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+np;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   iN=seq[start:start+ell]
  mq+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),mq if mq!=int(mq)else int(
   mq)))
  for x in set(iN):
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
def pm(seq,window=4096,max_len=18,min_match=3,overlap=True,lazy=
 False,lu=False,block=8,i6="fixed",header_mode=
 "primary",match_charge=16,i7=False):
 seq=list(seq);n=len(seq);distinct=ib(set(seq));v=len(distinct)
 width_v=max(1,on(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if i7:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=lU(seq,i,window,max_len,overlap,lu)
  iT=ell<min_match
  if lazy and not iT and i+1<n:
   rg,_dn=lU(seq,i+1,window,max_len,overlap,lu)
   if rg>=ell+1:
    iT=True
  if iT:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if i6=="huffman":
  lit_lengths=cX(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;ty=len(raw)
 blocks=(ty+block-1)//block if ty else 0;full_blocks=ty//block
 partial_items=ty%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();mq=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  kg=block if idx<=full_blocks*block else partial_items
  np=8.0/kg if kg else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+np
   allocated[start]+=charge;iN=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+np;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   iN=seq[start:start+ell]
  mq+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),mq if mq!=int(mq)else int(
   mq)))
  for x in set(iN):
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
def h4(pos):
 for limit,bits in((16,12),(32,11),(64,10),(128,9),(256,8),(512,7),(1024,
  6),(2048,5)):
  if pos<limit:
   return bits
 return 4
def ng(seq,window=4096,chunk_size=4096,min_match=3,overlap=True,
 lazy=False,lu=False,block=8,i6="fixed",header_mode=
 "primary",match_charge=16,i7=False,dW=None):
 seq=list(seq);n=len(seq);distinct=ib(set(seq));v=len(distinct)
 width_v=max(1,on(v))if v>1 else 1
 chunks=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[];raw=[]
 for ci,chunk in enumerate(chunks):
  base=ci*chunk_size;i=0
  while i<len(chunk):
   if i7:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
    continue
   lb=dW if dW else h4(i);cap=(1<<lb)+2
   eff_w=min(window,i,1<<(16-lb))
   ell,d=lU(chunk,i,eff_w,cap,overlap,lu);iT=ell<min_match
   if lazy and not iT and i+1<len(chunk):
    lb2=dW if dW else h4(i+1)
    rg,_dn=lU(chunk,i+1,min(window,i+1,1<<(16-lb2)),(1<<lb2
     )+2,overlap,lu)
    if rg>=ell+1:
     iT=True
   if iT:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
   else:
    raw.append((ci,"match",base+i,i,ell,d,lb));i+=ell
 lit_freq=Counter()
 for _ci,kind,start,_pos,_ell,_d,_lb in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if i6=="huffman":
  lit_lengths=cX(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 16*len(chunks)
 fC=[0]*len(chunks)
 for item in raw:
  fC[item[0]]+=1
 blocks=sum((c+block-1)//block for c in fC)
 full_blocks=sum(c//block for c in fC)
 partial_blocks=sum(1 for c in fC if c%block)
 partial_items=fC[-1]%block if fC else 0;q1=Counter()
 kh=[];m4=[]
 for item in raw:
  ci=item[0];jm=q1[ci];q1[ci]+=1;bi=jm//block
  m4.append((ci,bi))
 kf=Counter(m4);block_starts=[];lc=set()
 for item,key in zip(raw,m4):
  if key not in lc:
   lc.add(key);block_starts.append(item[2]+1)
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 mq=0.0
 split={"chunk_header":header,"flag_mask":8*blocks,"literal":0,"match":0}
 gw=[0]*len(chunks)
 for idx,(ci,kind,start,pos,ell,d,lb)in enumerate(raw,1):
  np=8.0/kf[m4[idx-1]]
  i0=(16.0/fC[ci]if header else 0.0)
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base
   charge=base+np+i0;allocated[start]+=charge
   iN=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+np+i0
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   iN=seq[start:start+ell]
  gw[ci]+=base;mq+=charge
  elements.append((idx,ci,kind,start+1,pos,ell,d,lb,charge if charge!=int
   (charge)else int(charge),mq if mq!=int(mq)else
   int(mq)))
  for x in set(iN):
   covering_counts[x]+=1
 for ci in range(len(chunks)):
  s3=(fC[ci]+block-1)//block
  gw[ci]+=8*s3+(16 if header else 0)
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
 per_chunk=tuple((ci,min(chunk_size,n-ci*chunk_size),fC[ci],
  sum(1 for r in raw if r[0]==ci and r[1]=="literal"),sum(1 for r in raw
  if r[0]==ci and r[1]=="match"),gw[ci])for ci in range(len(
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
def n8(of,ring,k7):
 if k7 and of in ring:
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
 if k7:
  ring[:]=[of,ring[0],ring[1]]
 return slot,extra,value
def rQ(seq,window=32768,block_size=32768,min_match=2,max_len=257,
 overlap=True,lazy=False,lu=False,k7=True,i6=
 "huffman",header_mode="primary",mG=0,i7=False):
 seq=list(seq);n=len(seq);distinct=ib(set(seq));v=len(distinct)
 rv={x:i for i,x in enumerate(distinct)}
 width_v=max(1,on(v))if v>1 else 1
 l9=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 raw=[]
 for bi,block in enumerate(l9):
  base=bi*block_size;ring=[1,1,1];i=0
  while i<len(block):
   if i7:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,rv[block[i]],None
     ))
    i+=1
    continue
   ell,d=lU(block,i,window,max_len,overlap,lu)
   iT=ell<min_match
   if lazy and not iT and i+1<len(block):
    rg,_dn=lU(block,i+1,window,max_len,overlap,lu)
    if rg>=ell+1:
     iT=True
   if iT:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,rv[block[i]],None
     ))
    i+=1
   else:
    slot,extra,value=n8(d,ring,k7);lh=min(ell-2,7)
    ls=ell-10 if ell>=10 else None
    raw.append((bi,"match",base+i,ell,d,slot,lh,extra,value,v+slot*8+lh,
     ls))
    i+=ell
 lit_freq=Counter()
 for item in raw:
  if item[1]=="literal":
   lit_freq[seq[item[2]]]+=1
 fB=[0]*len(l9)
 for item in raw:
  fB[item[0]]+=1
 jb=[];gr=[];block_headers=[]
 for bi in range(len(l9)):
  items=[r for r in raw if r[0]==bi];pq=Counter(r[9]for r in items)
  rC=Counter(r[10]for r in items if r[10]is not None)
  ml,_,_=i1(pq);ll,_,_=i1(rC)
  jb.append(ml);gr.append(ll)
  block_headers.append(0 if header_mode=="excluded"else 24+4*len(
   pq)+4*len(rC))
 header=sum(block_headers);elements=[];element_bases=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();mq=0.0
 split={"block_header":header,"main_tree":0,"length_tree":0,
  "extra_offset":0}
 gv=list(block_headers)
 for idx,(bi,kind,start,ell,d,slot,lh,extra,_value,sym,ls)in enumerate(
  raw,1):
  if kind=="literal"and i6=="fixed":
   pp=width_v
  else:
   pp=jb[bi][sym]
  kS=gr[bi][ls]if ls is not None else 0
  mF=extra+(mG if kind=="match"and slot>=3 else 0)
  split["main_tree"]+=pp;split["length_tree"]+=kS
  split["extra_offset"]+=mF;kb=pp+kS+mF
  element_bases.append(kb)
  i0=(block_headers[bi]/fB[bi]if fB[
   bi]else 0.0)
  charge=kb+i0
  if kind=="literal":
   allocated[start]+=charge;iN=seq[start:start+1]
  else:
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   iN=seq[start:start+ell]
  gv[bi]+=kb;mq+=charge
  elements.append((idx,bi,kind,start+1,ell,d,slot,lh,extra,charge if
   charge!=int(charge)else int(charge),mq if mq!=int(
   mq)else int(mq)))
  for x in set(iN):
   covering_counts[x]+=1
 payload=split["main_tree"]+split["length_tree"]+split["extra_offset"];decoded=[]
 ok=True
 for bi,block in enumerate(l9):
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
     if k7:
      ring[:]=[of,ring[0],ring[1]]
    else:
     e=slot-3;of=(1<<e)+value
     if k7:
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
 per_block=tuple((bi,min(block_size,n-bi*block_size),fB[bi],
  sum(1 for r in raw if r[0]==bi and r[1]=="literal"),sum(1 for r in raw
  if r[0]==bi and r[1]=="match"),gv[bi])for bi in range(len(
  l9)))
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"raw":raw,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"width_v":width_v,"split":
  split,"blocks":len(l9),"block_size":block_size,"window":window,
  "min_match":min_match,"max_len":max_len,"block_headers":block_headers,
  "main_distinct":sum(len(x)for x in jb),"length_distinct":sum(
  len(x)for x in gr),"covered_counts":covered_counts,
  "covering_counts":covering_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "per_block":per_block}
def di(ub):
 bits=bin(ub+1)[3:]
 return[int(ch)for ch in reversed(bits)]
def ma(seq,block_size=4096,uo=True,up=True,uq=True
 ,gy=False,group_size=50,header_mode="primary",kF=
 False):
 seq=list(seq);n=len(seq);distinct=ib(set(seq))
 l9=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 elements=[];element_bases=[];element_ends=[];allocated=[0.0]*n
 covering_counts=Counter();covered_counts=Counter()
 split={"block_header":0,"selector":0,"table_header":0,"coded":0};block_headers=[]
 block_overheads=[];per_block=[];tN=[];zero_runs=[];huff_lengths=[]
 counts=Counter();a_sizes=[];iZ=0;mq=0.0;decoded=[];ok=True
 for bi,block in enumerate(l9):
  base=bi*block_size;gi=ib(set(block));sent=lg(block)
  if gy:
   alphabet=[sent]+gi
  else:
   alphabet=gi+[sent]
  a_size=len(alphabet);a_sizes.append(a_size)
  rank={x:i for i,x in enumerate(alphabet)}
  if uo:
   ext=block+[sent];order=dr([rank[x]for x in ext])
   last=[ext[i-1]for i in order];primary_index=order.index(0)
   kp=[base+i-1 if i else None for i in order]
  else:
   ext=list(block);last=list(block);primary_index=0
   kp=[base+j for j in range(len(block))]
  if up:
   mtf=nt(last,alphabet)
  else:
   mtf=[]
  tN.extend(mtf)
  fk=([ln for val,ln in uc(mtf)if val==0]if up
   else[])
  zero_runs.extend(fk);coded=[]
  if up:
   j=0
   while j<len(mtf):
    if mtf[j]==0 and uq:
     ub=1
     while j+ub<len(mtf)and mtf[j+ub]==0:
      ub+=1
     cover=tuple(range(j,j+ub))
     for sym in di(ub):
      coded.append((sym,"runa"if sym==0 else"runb",cover))
     j+=ub
    elif mtf[j]==0:
     coded.append((0,"zero",(j,)));j+=1
    else:
     coded.append((mtf[j]+1,"nonzero",(j,)));j+=1
   eob=a_size+1;km=a_size+2
  else:
   for j,x in enumerate(last):
    coded.append((rank[x],"bwt",(j,)))
   eob=a_size;km=a_size+1
  coded.append((eob,"eob",()));freq=Counter(sym for sym,_k,_c in coded)
  if kF:
   width=max(1,on(km))if km>1 else 1
   lengths={sym:(width if freq.get(sym)else 0)for sym in range(
    km)}
   nN=0
  else:
   lengths=cX(freq,list(range(km)),20);nN=5
   se=lengths[0]
   for sym in range(km):
    nN+=1+2*abs(lengths[sym]-se);se=lengths[sym]
  huff_lengths.extend(lengths[sym]for sym in range(km))
  groups= -(-len(coded)//group_size);iZ+=groups;hC=3+15+groups
  kN=0 if header_mode=="excluded"else 48+16+16*(-(-a_size//16))
  mm=sum(lengths[sym]for sym,_k,_c in coded)
  r6=(kN+hC+nN);block_headers.append(kN)
  block_overheads.append(r6);split["block_header"]+=kN
  split["selector"]+=hC;split["table_header"]+=nN
  split["coded"]+=mm
  per_block.append((bi,len(block),a_size,primary_index,len(
   fk),len(coded),groups,r6+mm))
  spread=(r6+lengths[eob])/len(block)
  for t in range(len(block)):
   allocated[base+t]+=spread
  for sym,kind,cover in coded:
   counts[kind]+=1;element_bases.append(lengths[sym])
   if kind=="eob":
    element_ends.append(len(block))
   else:
    element_ends.append(max(cover)+1)
   charge=lengths[sym]+r6/len(coded);mq+=charge
   elements.append((len(elements)+1,bi,sym,kind,charge if charge!=int(
    charge)else int(charge),mq if mq!=int(mq)else
    int(mq)))
   if kind=="eob":
    continue
   share=lengths[sym]/len(cover);pP=set()
   for j in cover:
    pos=kp[j]
    if pos is None:
     for t in range(len(block)):
      allocated[base+t]+=share/len(block)
    else:
     allocated[pos]+=share;pP.add(seq[pos])
   for x in pP:
    covering_counts[x]+=1
  if up:
   for j,v in enumerate(mtf):
    if v==0 and kp[j]is not None:
     covered_counts[seq[kp[j]]]+=1
  uk=[sym for sym,_k,_c in coded]
  if kF:
   bitstr="".join(format(sym,"b").zfill(width)for sym in uk)
   got=[int(bitstr[i:i+width],2)for i in range(0,len(bitstr),width)]
   consumed=len(bitstr)
  else:
   codes=lL(lengths,list(range(km)))
   bitstr="".join(codes[sym]for sym in uk)
   rev={c:sym for sym,c in codes.items()};got=[];cur=""
   for ch in bitstr:
    cur+=ch
    if cur in rev:
     got.append(rev[cur]);cur=""
   consumed=len(bitstr)-len(cur)
   if cur:
    ok=False
  if got!=uk or consumed!=mm:
   ok=False
  if up:
   tO=[];tW=[]
   for sym in got:
    if sym==eob:
     break
    if uq and sym in(0,1):
     tW.append(sym)
     continue
    if tW:
     ub=sum((d+1)*(1<<k)for k,d in enumerate(tW))
     tO.extend([0]*ub);tW=[]
    tO.append(0 if sym==0 else sym-1)
   if tW:
    ub=sum((d+1)*(1<<k)for k,d in enumerate(tW))
    tO.extend([0]*ub)
   lst=list(alphabet);rz=[]
   for idx in tO:
    x=lst[idx];rz.append(x)
    if idx:
     lst.pop(idx);lst.insert(0,x)
  else:
   rz=[alphabet[sym]for sym in got if sym!=eob]
  if uo:
   starts={}
   for pos,x in enumerate(sorted(rz,key=lambda y:rank[y])):
    starts.setdefault(x,pos)
   seen=Counter();lf=[]
   for x in rz:
    lf.append(starts[x]+seen[x]);seen[x]+=1
   ou=[];idx=primary_index
   for _ in range(len(rz)):
    ou.append(rz[idx]);idx=lf[idx]
   t5=ou[::-1];oj=t5[:-1]
   if t5!=ext:
    ok=False
  else:
   oj=rz
  if oj!=block:
   ok=False
  decoded.extend(oj)
 header=split["block_header"];total=sum(split.values());payload=total-header
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"element_ends":
  element_ends,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"blocks":len(l9),"block_size":block_size,"group_size":
  group_size,"block_headers":block_headers,"block_overheads":
  block_overheads,"per_block":tuple(per_block),"mtf":tN,"zero_runs":
  zero_runs,"huff_lengths":huff_lengths,"counts":counts,"a_sizes":a_sizes
  ,"groups":iZ,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def fi(value):
 return 8*(-(-max(1,value.bit_length())//7))
def uy(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,lu=False,sj=4,eB=
 False,ee=True,mf="choice",container_mode=
 "primary",hs=2):
 seq=list(seq);n=len(seq);distinct=ib(set(seq));v=len(distinct)
 wlit=max(1,on(v))if v else 0
 mh=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[
  ]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;chunk_payloads=0;mq=0;decoded=[]
 ok=True
 for ci,chunk in enumerate(mh):
  base=ci*chunk_size;m=len(chunk);raw=[];i=0
  while i<m:
   ell,d=lU(chunk,i,window,max_len,overlap,lu)
   iT=ell<min_match
   if lazy and not iT and i+1<m:
    rg,_dn=lU(chunk,i+1,window,max_len,overlap,lu)
    if rg>=ell+1:
     iT=True
   if iT:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[];tokens=[];nP=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=hs+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    rB=on(ell)
    if sj>0 and arg in ring:
     slot=ring.index(arg);charge=4+rB;tkind="rep_match"
    else:
     slot= -1;charge=20+rB;tkind="explicit_match"
    if sj>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[sj:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   nP+=charge
  props=8 if(ee or ci==0)else 0;kW=40+props
  ja=nP+32;hK=24;gF=m*wlit
  if mf=="uncompressed":
   choice="uncompressed"
  elif mf=="lzma":
   choice="lzma"
  else:
   choice=("lzma"if kW+ja<=hK+
    gF else"uncompressed")
  if eB or ci==0:
   reset="dict+state+props"
  elif ee:
   reset="state+props"
  else:
   reset="none"
  if choice=="lzma":
   kN=kW;jl=ja
  else:
   kN=hK;jl=gF;reset="uncompressed"
  chunk_headers+=kN;chunk_payloads+=jl
  ue=(hK+gF-kN-jl)
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   kN,jl,ue))
  counts[choice+"_chunk"]+=1;spread=kN/m
  for t in range(m):
   allocated[base+t]+=spread
  if choice=="lzma":
   mw=32/m
   for t in range(m):
    allocated[base+t]+=mw
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1;mq+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,mq))
    element_bases.append(charge);iN=chunk[start:start+ell];per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    for x in set(iN):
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
   mq+=jl
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,
    jl,mq))
   element_bases.append(jl)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   out=list(chunk)
  if out!=chunk:
   ok=False
  decoded.extend(out)
 end_control=8;block_padding=(-(64+chunk_headers+chunk_payloads+end_control))%32
 md=64
 unpadded= -(-(64+chunk_headers+chunk_payloads+end_control+md)//8
  )
 varints=(fi(1),fi(unpadded),fi(n)
  )
 o2=8+sum(varints);m0=o2+(-o2)%32+32
 split={"stream_header":96,"block_header":64,"chunk_headers":
  chunk_headers,"chunk_payloads":chunk_payloads,"end_control":end_control
  ,"block_padding":block_padding,"check":md,"index":m0,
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
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(mh),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"unpadded":unpadded,"varints":varints,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
fM=(3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,
 83,99,115,131,163,195,227,258)
eU=(0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,
 0)
eT=(1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,
 769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577)
eh=(0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11
 ,12,12,13,13)
def ep(ml):
 if ml<=3:
  return 257,3,0
 if ml>=258:
  return 285,258,0
 for idx in range(len(fM)-1):
  if fM[idx]<=ml<fM[idx+1]:
   return(257+idx,fM[idx],eU[idx])
 return 285,258,0
def dD(of):
 of=min(max(of,1),32768)
 for idx in range(len(eT)-1):
  if eT[idx]<=of<eT[idx+1]:
   return(idx,eT[idx],eh[idx])
 return(29,eT[29],eh[29])
def n6(lengths):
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
def oV(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,lu=False,l8="dynamic",container_mode="primary",
 kY=None,dX=0):
 seq=list(seq);n=len(seq);distinct=ib(set(seq));v=len(distinct)
 wlit=max(1,on(v))if v else 0
 if kY:
  chunks=[seq[i:i+kY]for i in range(0,n,kY)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"gzip_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 mq=0;decoded=[];ok=True;rl=tuple(0 for _ in range(286))
 mL=tuple(0 for _ in range(30));rk=tuple(0 for _ in range(19))
 oQ=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*kY if kY else 0);m=len(chunk)
  gk=ib(set(chunk))
  sym_of={x:i for i,x in enumerate(gk)};raw=[]
  if l8=="stored":
   raw=[]
  elif l8=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=lU(chunk,i,window,max_len,overlap,lu);emit=ell<min_match
    if lazy and not emit and i+1<m:
     rg,_dn=lU(chunk,i+1,window,max_len,overlap,lu
      )
     if rg>=ell+1:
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
    ll_freq[ep(ell)[0]]+=1;dist_freq[dD(arg)[0]]+=1
  if l8!="stored":
   ll_freq[256]+=1
  if l8 in("dynamic","static"):
   i8=cX(ll_freq,list(range(286)),15)
   gm=cX(dist_freq,list(range(30)),15)
  elif l8=="fixed":
   i8={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   gm={x:5 for x in range(30)}
  else:
   i8={x:0 for x in range(286)};gm={x:0 for x in range(30)}
  tD=[i8[x]for x in range(286)]
  oB=[gm[x]for x in range(30)]
  if l8 in("dynamic","static"):
   rle=n6(tD+oB);s7=Counter(sym for sym,_t,_e in rle)
   iH=cX(s7,list(range(19)),7)
   table=sum(iH[sym]+extra for sym,_t,extra in rle);block_header=74
  elif l8=="fixed":
   rle=[];iH={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];iH={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   rl=tuple(tD);mL=tuple(oB)
   rk=tuple(iH[x]for x in range(19));oQ=list(rle)
  nP=0;ns=0;jc=0
  if l8=="stored":
   nP=m*wlit;mq+=nP
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,nP,
    mq))
   element_bases.append(nP)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=i8[sym_of[arg]];ns+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=ep(ell);dsym,_db,dextra=dD(arg)
     charge=(i8[lsym]+lextra+gm[dsym]+dextra);jc+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     iN=chunk[start:start+ell]
     for x in set(iN):
      covering_counts[x]+=1
     for x in iN:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    nP+=charge;mq+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     mq))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  ri=(0 if l8=="stored"else i8[256])
  if l8!="stored":
   mq+=ri
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,ri,
    mq))
   element_bases.append(ri);counts["eob"]+=1
  if l8=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+nP+ri))%8
  gzip_header=80+dX;trailer=64;hG=table
  if container_mode=="no_container":
   gzip_header=0;trailer=0
  elif container_mode=="no_header":
   gzip_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   hG=0
  jd=(gzip_header+block_header+hG+nP+
   ri+padding+trailer)
  split["gzip_header"]+=gzip_header;split["block_header"]+=block_header
  split["table"]+=hG;split["tokens"]+=nP;split["eob"]+=ri
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,ns+jc,ns,jc
   ,gzip_header,block_header,hG,nP,ri,padding,
   trailer,jd))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":rl
  ,"dist_lengths":mL,"cl_lengths":rk,"rle":oQ,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def qi(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,lu=False,l8="dynamic",container_mode="primary",
 kY=None,dX=0,cinfo=7,flevel=2,fdict=False):
 seq=list(seq);n=len(seq);distinct=ib(set(seq));v=len(distinct)
 wlit=max(1,on(v))if v else 0
 if kY:
  chunks=[seq[i:i+kY]for i in range(0,n,kY)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"zlib_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 mq=0;decoded=[];ok=True;rl=tuple(0 for _ in range(286))
 mL=tuple(0 for _ in range(30));rk=tuple(0 for _ in range(19))
 oQ=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*kY if kY else 0);m=len(chunk)
  gk=ib(set(chunk))
  sym_of={x:i for i,x in enumerate(gk)};raw=[]
  if l8=="stored":
   raw=[]
  elif l8=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=lU(chunk,i,window,max_len,overlap,lu);emit=ell<min_match
    if lazy and not emit and i+1<m:
     rg,_dn=lU(chunk,i+1,window,max_len,overlap,lu
      )
     if rg>=ell+1:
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
    ll_freq[ep(ell)[0]]+=1;dist_freq[dD(arg)[0]]+=1
  if l8!="stored":
   ll_freq[256]+=1
  if l8 in("dynamic","static"):
   i8=cX(ll_freq,list(range(286)),15)
   gm=cX(dist_freq,list(range(30)),15)
  elif l8=="fixed":
   i8={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   gm={x:5 for x in range(30)}
  else:
   i8={x:0 for x in range(286)};gm={x:0 for x in range(30)}
  tD=[i8[x]for x in range(286)]
  oB=[gm[x]for x in range(30)]
  if l8 in("dynamic","static"):
   rle=n6(tD+oB);s7=Counter(sym for sym,_t,_e in rle)
   iH=cX(s7,list(range(19)),7)
   table=sum(iH[sym]+extra for sym,_t,extra in rle);block_header=74
  elif l8=="fixed":
   rle=[];iH={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];iH={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   rl=tuple(tD);mL=tuple(oB)
   rk=tuple(iH[x]for x in range(19));oQ=list(rle)
  nP=0;ns=0;jc=0
  if l8=="stored":
   nP=m*wlit;mq+=nP
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,nP,
    mq))
   element_bases.append(nP)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=i8[sym_of[arg]];ns+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=ep(ell);dsym,_db,dextra=dD(arg)
     charge=(i8[lsym]+lextra+gm[dsym]+dextra);jc+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     iN=chunk[start:start+ell]
     for x in set(iN):
      covering_counts[x]+=1
     for x in iN:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    nP+=charge;mq+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     mq))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  ri=(0 if l8=="stored"else i8[256])
  if l8!="stored":
   mq+=ri
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,ri,
    mq))
   element_bases.append(ri);counts["eob"]+=1
  if l8=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+nP+ri))%8
  zlib_header=16+dX;trailer=32;hG=table
  if container_mode=="no_container":
   zlib_header=0;trailer=0
  elif container_mode=="no_header":
   zlib_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   hG=0
  jd=(zlib_header+block_header+hG+nP+
   ri+padding+trailer)
  split["zlib_header"]+=zlib_header;split["block_header"]+=block_header
  split["table"]+=hG;split["tokens"]+=nP;split["eob"]+=ri
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,ns+jc,ns,jc
   ,zlib_header,block_header,hG,nP,ri,padding,
   trailer,jd))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":rl
  ,"dist_lengths":mL,"cl_lengths":rk,"rle":oQ,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,"cmf"
  :(cinfo<<4)|8,"flg":((flevel<<6)|(32 if fdict else 0)|((-(((cinfo<<4)|8
  )*256+(flevel<<6)+(32 if fdict else 0)))%31))}
def sR(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,lu=False,l8="dynamic",container_mode="primary",
 kY=None,dX=0):
 seq=list(seq);n=len(seq);distinct=ib(set(seq));v=len(distinct)
 wlit=max(1,on(v))if v else 0
 if kY:
  chunks=[seq[i:i+kY]for i in range(0,n,kY)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"local_header":0,"central_directory":0,"eocd":0,"extra":0,
  "block_header":0,"table":0,"tokens":0,"eob":0,"padding":0}
 mq=0;decoded=[];ok=True;rl=tuple(0 for _ in range(286))
 mL=tuple(0 for _ in range(30));rk=tuple(0 for _ in range(19))
 oQ=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*kY if kY else 0);m=len(chunk)
  gk=ib(set(chunk))
  sym_of={x:i for i,x in enumerate(gk)};raw=[]
  if l8=="stored":
   raw=[]
  elif l8=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=lU(chunk,i,window,max_len,overlap,lu);emit=ell<min_match
    if lazy and not emit and i+1<m:
     rg,_dn=lU(chunk,i+1,window,max_len,overlap,lu
      )
     if rg>=ell+1:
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
    ll_freq[ep(ell)[0]]+=1;dist_freq[dD(arg)[0]]+=1
  if l8!="stored":
   ll_freq[256]+=1
  if l8 in("dynamic","static"):
   i8=cX(ll_freq,list(range(286)),15)
   gm=cX(dist_freq,list(range(30)),15)
  elif l8=="fixed":
   i8={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   gm={x:5 for x in range(30)}
  else:
   i8={x:0 for x in range(286)};gm={x:0 for x in range(30)}
  tD=[i8[x]for x in range(286)]
  oB=[gm[x]for x in range(30)]
  if l8 in("dynamic","static"):
   rle=n6(tD+oB);s7=Counter(sym for sym,_t,_e in rle)
   iH=cX(s7,list(range(19)),7)
   table=sum(iH[sym]+extra for sym,_t,extra in rle);block_header=74
  elif l8=="fixed":
   rle=[];iH={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];iH={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   rl=tuple(tD);mL=tuple(oB)
   rk=tuple(iH[x]for x in range(19));oQ=list(rle)
  nP=0;ns=0;jc=0
  if l8=="stored":
   nP=m*wlit;mq+=nP
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,nP,
    mq))
   element_bases.append(nP)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=i8[sym_of[arg]];ns+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=ep(ell);dsym,_db,dextra=dD(arg)
     charge=(i8[lsym]+lextra+gm[dsym]+dextra);jc+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     iN=chunk[start:start+ell]
     for x in set(iN):
      covering_counts[x]+=1
     for x in iN:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    nP+=charge;mq+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     mq))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  ri=(0 if l8=="stored"else i8[256])
  if l8!="stored":
   mq+=ri
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,ri,
    mq))
   element_bases.append(ri);counts["eob"]+=1
  if l8=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+nP+ri))%8
  local_header=328;central_directory=456;eocd=176 if mi==0 else 0
  extra=dX if mi==0 else 0;hG=table
  if container_mode=="no_container":
   local_header=0;central_directory=0;eocd=0;extra=0
  elif container_mode=="no_local":
   local_header=0
  elif container_mode=="no_cd":
   central_directory=0
  elif container_mode=="no_eocd":
   eocd=0
  elif container_mode=="no_table":
   hG=0
  jd=(local_header+central_directory+eocd+extra+block_header+
   hG+nP+ri+padding)
  split["local_header"]+=local_header;split["central_directory"]+=central_directory
  split["eocd"]+=eocd;split["extra"]+=extra;split["block_header"]+=block_header
  split["table"]+=hG;split["tokens"]+=nP;split["eob"]+=ri
  split["padding"]+=padding;counts["member"]+=1;counts["rle"]+=len(rle)
  per_member.append((mi,m,ns+jc,ns,jc
   ,local_header,block_header,hG,nP,ri,padding,
   central_directory,eocd,extra,jd))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":rl
  ,"dist_lengths":mL,"cl_lengths":rk,"rle":oQ,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "container":(split["local_header"]+split["central_directory"]+split[
  "eocd"]+split["extra"]),"filename_len":11,"entries":len(chunks),
  "method":(0 if l8=="stored"else 8)}
jK=(("name",100),("mode",8),("uid",8),("gid",8),("size",12),(
 "mtime",12),("chksum",8),("typeflag",1),("linkname",100),("magic",6),(
 "version",2),("uname",32),("gname",32),("devmajor",8),("devminor",8),(
 "prefix",155),("padding",12))
def jW(name,size,fmt="ustar",typeflag=b"0",prefix=b""):
 magic=b"ustar "if fmt=="gnu"else b"ustar\x00"
 version=b" \x00"if fmt=="gnu"else b"00"
 parts=[name,b"0000644\x00",b"0000000\x00",b"0000000\x00",("%011o\x00"%
  size).encode(),b"00000000000\x00",b"        ",typeflag,b"",magic,
  version,b"",b"",b"0000000\x00",b"0000000\x00",prefix,b""]
 out=b""
 for(_label,width),val in zip(jK,parts):
  out+=val[:width].ljust(width,b"\x00")
 assert len(out)==512
 return out
def g0(header):
 return sum(header)
def sF(seq,blocking=20,end_blocks=2,record_padding=True,fmt="ustar"
 ,container_mode="primary",data_mode="wlit",mC=None):
 seq=list(seq);n=len(seq);distinct=ib(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,on(v))if v else 0
 if mC:
  chunks=[seq[i:i+mC]for i in range(0,n,mC)]or[[]]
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
 hd=0;kz=0
 if fmt in("pax","longname"):
  hd=1;kz=1024
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pD=[]
 fo=0;g5=0;gj=0;kN=0;fp=0
 mq=0;decoded=[];ok=True;iW=None;mM=0;sc=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m
  elif data_mode=="utf8":
   data_bytes=sum(len(str(x).encode())+1 for x in chunk);data_bits=8*data_bytes
  elif data_mode=="dictionary":
   sC=m*wlit;data_bytes=dict_bytes+(sC+7)//8;data_bits=sC
  else:
   data_bits=m*wlit;data_bytes=(data_bits+7)//8
  byte_pad=data_bytes*8-data_bits if data_mode in("wlit","dictionary")else 0
  if data_mode=="dictionary":
   byte_pad=(data_bytes-dict_bytes)*8-data_bits
  iE=((data_bytes+511)//512)*512 if data_bytes else 0
  ol=iE-data_bytes
  hdr=jW(name if fmt!="longname"else b"identifiers",data_bytes,
   fmt="gnu"if fmt=="gnu"else"ustar",prefix=prefix)
  if ei==0:
   iW=hdr;mM=data_bytes
  kN+=4096;fp+=8*iE;fo+=data_bits
  g5+=byte_pad;gj+=ol;counts["entry"]+=1
  counts["literal"]+=m;counts["data_block"]+=iE//512
  pD.append((ei,m,fmt,data_mode,m,4096,8*iE,8*ol+
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   mq+=wlit if data_mode in("wlit","dictionary")else 8
   charge=wlit if data_mode in("wlit","dictionary")else 8
   elements.append((len(elements)+1,ei,"literal",sc+t+1,1,(x,index[
    x]),charge,mq))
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
  sc+=m
 rh=8*512*end_blocks
 subtotal_bytes=512*hd+(512 if hd else 0)+sum(512+(
  (r[8]+511)//512)*512 if r[8]else 512 for r in pD)+512*end_blocks
 if record_padding and blocking:
  record_bytes=(-subtotal_bytes)%(512*blocking)
 else:
  record_bytes=0
 k4=8*record_bytes;mF=8*kz;oM=len(chunks)
 split={"header_name":800*oM,"header_rest":3296*oM,
  "extra_entry":mF,"data_bits":fo,"dictionary":8*
  dict_bytes*oM if data_mode=="dictionary"else 0,"byte_padding":
  g5,"block_padding":8*(sum((((r[8]+511)//512)*512-r[8])if r[8
  ]else 0 for r in pD)),"end_blocks":rh,"record_padding":
  k4}
 if data_mode in("byte8","utf8"):
  pass
 total=sum(split.values());payload=fo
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
 checksum=g0(iW)if iW else 0;total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":oM,
  "chunk_size":mC or 0,"window":blocking,"per_chunk":tuple(
  pD),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":fp,"packed_bytes":
  fp//8,"metadata":{"bytes":total_bytes,"pack":oM,
  "unpack":end_blocks,"files":oM+hd,"name_bytes":len(
  name)},"lit_bits":fo,"rep_bits":g5,"exp_bits":
  split["block_padding"],"uncomp_bits":k4,"files":oM+
  hd,"fixed":fixed,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"checksum":checksum
  ,"checksum_octal":"%06o"%checksum,"data_bytes":mM,
  "data_blocks_bytes":((mM+511)//512)*512 if mM else 0,
  "total_bytes":total_bytes,"blocking":blocking,"end_blocks":end_blocks,
  "record_bytes":record_bytes,"subtotal_bytes":subtotal_bytes,
  "dict_bytes":dict_bytes,"decode_ok":ok,"covered":len(decoded),
  "consumed":total if ok else 0,"trailing":0}
hR=(("magic",6),("ino",8),("mode",8),("uid",8),("gid",8),(
 "nlink",8),("mtime",8),("filesize",8),("devMajor",8),("devMinor",8),(
 "rdevMajor",8),("rdevMinor",8),("namesize",8),("check",8))
def hV(name,size,fmt="newc",ino=1,mode=0o100644,nlink=1,check=0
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
def n4(fmt,mW,rW):
 total=mW+rW+1
 if fmt in("newc","newc_crc"):
  return(-total)%4
 if fmt=="binary":
  return total%2
 return 0
def f4(fmt,data_bytes):
 if fmt in("newc","newc_crc"):
  return(-data_bytes)%4
 if fmt=="binary":
  return data_bytes%2
 return 0
def ox(seq,fmt="newc",trailer=True,archive_block=512,pw=
 "primary",extra_entry=None,container_mode="primary",data_mode="wlit",
 mC=None):
 seq=list(seq);n=len(seq);distinct=ib(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,on(v))if v else 0
 if mC:
  chunks=[seq[i:i+mC]for i in range(0,n,mC)]or[[]]
 else:
  chunks=[seq]
 if pw=="short":
  name=b"x"
 elif pw=="long":
  name=b"a"*101
 else:
  name=b"identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pD=[]
 fo=0;g5=0;mq=0;decoded=[];ok=True;sc=0
 split={"header_magic":0,"header_fields":0,"name":0,"name_padding":0,
  "extra_entry":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0,"trailer_header":0,"trailer_name":0,"trailer_padding":
  0,"archive_padding":0}
 mN=();mM=0;kD=0;go=0;subtotal_bytes=0
 def kz(kind):
  if kind=="directory":
   return(b"d",0o040755,b"",2)
  if kind=="symlink":
   return(b"link",0o120777,b"identifiers",2)
  return(name,0o100644,b"",1)
 def ob(kind):
  nonlocal subtotal_bytes;ename,emode,edata,eino=kz(kind)
  hdr,_vals=hV(ename,len(edata),fmt=fmt,ino=eino,mode=emode)
  npad=n4(fmt,len(hdr),len(ename));dpad=f4(fmt,len(edata))
  um=len(hdr)+len(ename)+1+npad+len(edata)+dpad;split["extra_entry"]+=8*um
  subtotal_bytes+=um;counts["extra_entry"]+=1
 if extra_entry in("directory","symlink"):
  ob(extra_entry)
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pY=(data_bits+7)//8;data_bytes=dict_bytes+pY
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
  hdr,vals=hV(name,data_bytes,fmt=fmt,check=check)
  npad=n4(fmt,len(hdr),len(name));dpad=f4(fmt,data_bytes)
  if ei==0:
   mN=vals;mM=data_bytes;kD=check;go=dpad
  tH=6 if fmt!="binary"else 2;split["header_magic"]+=8*tH
  split["header_fields"]+=8*(len(hdr)-tH);split["name"]+=8*(len(name)+1)
  split["name_padding"]+=8*npad;split["data_bits"]+=data_bits
  split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
  split["byte_padding"]+=byte_pad;split["data_padding"]+=8*dpad
  kt=len(hdr)+len(name)+1+npad+data_bytes+dpad;subtotal_bytes+=kt
  fo+=data_bits;g5+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  pD.append((ei,m,fmt,data_mode,m,8*(len(hdr)+len(name)+1+npad),8*
   (data_bytes+dpad),byte_pad+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mq+=charge
   elements.append((len(elements)+1,ei,"literal",sc+t+1,1,(x,index[
    x]),charge,mq))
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
  sc+=m
 if extra_entry=="hardlink":
  ob("hardlink")
 trailer_vals=()
 if trailer:
  thdr,trailer_vals=hV(b"TRAILER!!!",0,fmt=fmt,ino=0,mode=0)
  tpad=n4(fmt,len(thdr),10);split["trailer_header"]=8*len(thdr)
  split["trailer_name"]=8*11;split["trailer_padding"]=8*tpad
  subtotal_bytes+=len(thdr)+11+tpad
 if archive_block:
  jZ=(-subtotal_bytes)%archive_block
 else:
  jZ=0
 split["archive_padding"]=8*jZ;total=sum(split.values())
 jl=fo
 if container_mode=="data_only":
  total=jl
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
 header=total-jl
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);oM=len(chunks)
 extra_n=counts.get("extra_entry",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  jl,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  oM,"chunk_size":mC or 0,"window":archive_block,
  "per_chunk":tuple(pD),"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*(mM+go),
  "packed_bytes":mM+go,"metadata":{"bytes":
  total_bytes,"pack":oM,"unpack":1 if trailer else 0,"files":
  oM+extra_n+(1 if trailer else 0),"name_bytes":len(name)},
  "lit_bits":fo,"rep_bits":g5,"exp_bits":split[
  "data_padding"],"uncomp_bits":split["archive_padding"],"files":
  oM+extra_n,"extra_n":extra_n,"archive_blocks":total_bytes//512
  if archive_block==512 else(total_bytes+511)//512,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":kD,"check_hex":"%08x"%kD,
  "data_bytes":mM,"data_padded_bytes":mM+go,
  "total_bytes":total_bytes,"archive_block":archive_block,"trailer":1 if
  trailer else 0,"archive_pad_bytes":jZ,"subtotal_bytes":
  subtotal_bytes,"dict_bytes":dict_bytes,"header_vals":mN,
  "header_hex":tuple("%08x"%x for x in mN),"trailer_vals":
  trailer_vals,"trailer_hex":tuple("%08x"%x for x in trailer_vals),
  "magic":"070702"if fmt=="newc_crc"else"070707"if fmt in("odc","binary")
  else"070701","namesize":len(name)+1,"mode":0o100644,
  "header_name_padded":pD[0][5]//8 if pD else 0,
  "trailer_padded":(split["trailer_header"]+split["trailer_name"]+split[
  "trailer_padding"])//8,"decode_ok":ok,"covered":len(decoded),"consumed"
  :total if ok else 0,"trailing":0}
lz=(("name",16),("mtime",12),("uid",6),("gid",6),("mode",8),(
 "size",10),("end_magic",2))
n2=b"!<arch>\n"
fI=b"!<thin>\n"
def lJ(name_field,size,mtime=0,uid=0,gid=0,mode="100644"):
 vals=(name_field,mtime,uid,gid,mode,size,"`\n")
 renders=(name_field.ljust(16),str(mtime).ljust(12),str(uid).ljust(6),str
  (gid).ljust(6),mode.ljust(8),str(size).ljust(10),"`\n")
 hdr="".join(renders).encode();assert len(hdr)==60,renders
 return hdr,vals,renders
def hT(data_bytes):
 return data_bytes%2
def s0(seq,fmt="primary",pw="primary",extra_member=None,
 container_mode="primary",data_mode="wlit",mC=None,nonzero=False):
 seq=list(seq);n=len(seq);distinct=ib(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,on(v))if v else 0
 if mC:
  chunks=[seq[i:i+mC]for i in range(0,n,mC)]or[[]]
 else:
  chunks=[seq]
 if pw=="short":
  member_name="x/"
 elif pw=="no_slash":
  member_name="identifiers"
 elif pw=="long":
  member_name="a"*101
 else:
  member_name="identifiers/"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pD=[]
 fo=0;g5=0;mq=0;decoded=[];ok=True;sc=0
 split={"global_magic":64,"header_name":0,"header_mtime":0,"header_uid":0
  ,"header_gid":0,"header_mode":0,"header_size":0,"header_end_magic":0,
  "extra_member":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0}
 mN=();hh=();mM=0;go=0;mH=()
 he=();mtime,uid,gid=(1,1000,1000)if nonzero else(0,0,0)
 def oc(lt):
  nonlocal mH,he
  hdr,vals,renders=lJ("//",len(lt),mtime=mtime,uid=uid,
   gid=gid)
  dpad=hT(len(lt));um=60+len(lt)+dpad
  split["extra_member"]+=8*um;counts["extra_member"]+=1;mH=vals
  he=renders
 if fmt=="gnu"or pw=="long":
  oc((member_name+"\n").encode())
 if extra_member=="symbol_table":
  hdr,vals,renders=lJ("/",4,mtime=mtime,uid=uid,gid=gid)
  split["extra_member"]+=8*(60+4);counts["extra_member"]+=1;mH=vals
  he=renders
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pY=(data_bits+7)//8;data_bytes=dict_bytes+pY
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
   name_field="#1/11";nK=data_bytes+11;split["extra_member"]+=88
   dpad=hT(nK)
  elif fmt=="gnu"or pw=="long":
   name_field="/0";nK=data_bytes;dpad=hT(data_bytes)
  else:
   name_field=member_name;nK=data_bytes;dpad=hT(data_bytes)
  if fmt=="thin":
   dpad=0
  hdr,vals,renders=lJ(name_field,nK,mtime=mtime,uid=uid,
   gid=gid)
  if ei==0:
   mN=vals;hh=renders;mM=data_bytes;go=dpad
  split["header_name"]+=128;split["header_mtime"]+=96;split["header_uid"]+=48
  split["header_gid"]+=48;split["header_mode"]+=64;split["header_size"]+=80
  split["header_end_magic"]+=16
  if fmt=="thin":
   split["data_bits"]+=0;split["byte_padding"]+=0
  else:
   split["data_bits"]+=data_bits
   split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
   split["byte_padding"]+=byte_pad
  split["data_padding"]+=8*dpad;fo+=data_bits
  g5+=byte_pad if fmt!="thin"else 0;counts["entry"]+=1
  counts["literal"]+=m;stored=0 if fmt=="thin"else data_bytes
  pD.append((ei,m,fmt,data_mode,m,480,8*(stored+dpad),(byte_pad if
   fmt!="thin"else 0)+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mq+=charge
   elements.append((len(elements)+1,ei,"literal",sc+t+1,1,(x,index[
    x]),charge,mq))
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
  sc+=m
 total=sum(split.values());jl=0 if fmt=="thin"else fo
 if container_mode=="data_only":
  total=jl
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
 header=total-jl
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);oM=len(chunks)
 extra_n=counts.get("extra_member",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  jl,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  oM,"chunk_size":mC or 0,"window":68,"per_chunk":tuple(
  pD),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*((0 if fmt=="thin"else mM)+
  go),"packed_bytes":(0 if fmt=="thin"else mM)+
  go,"metadata":{"bytes":total_bytes,"pack":oM,
  "unpack":extra_n,"files":oM+extra_n,"name_bytes":len(member_name
  )},"lit_bits":fo,"rep_bits":g5,"exp_bits":split
  ["data_padding"],"uncomp_bits":split["extra_member"],"files":oM+
  extra_n,"extra_n":extra_n,"archive_blocks":oM+extra_n,"fixed":
  header,"covering_counts":covering_counts,"covered_counts":
  covered_counts,"distinct":distinct,"check":mM,"check_hex":str(
  mM).ljust(10),"data_bytes":mM,"data_padded_bytes":
  mM+go,"total_bytes":total_bytes,"archive_block":2,
  "trailer":0,"archive_pad_bytes":go,"subtotal_bytes":
  total_bytes,"dict_bytes":dict_bytes,"header_vals":mN,
  "header_hex":hh,"trailer_vals":mH,"trailer_hex":
  he,"magic":"!<thin>"if fmt=="thin"else"!<arch>","namesize":
  len(member_name),"mode":"100644","header_name_padded":60,
  "trailer_padded":8,"member_name":member_name,"end_magic":(0x60,0x0A),
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
fQ=(0x52,0x61,0x72,0x21,0x1A,0x07,0x01,0x00)
eV=(0x52,0x61,0x72,0x21,0x1A,0x07,0x00)
def oa(value):
 out=[];value=int(value)
 while True:
  byte=value&0x7F;value>>=7
  if value:
   out.append(byte|0x80)
  else:
   out.append(byte)
   return bytes(out)
def ia(value):
 return len(oa(value))
def lY(data):
 crc=0xFFFFFFFF
 for byte in data:
  crc^=byte
  for _ in range(8):
   crc=(crc>>1)^(0xEDB88320 if crc&1 else 0)
 return crc^0xFFFFFFFF
def lX(fields):
 size=len(fields);body=oa(size)+fields;crc=lY(body)
 return crc.to_bytes(4,"little")+body,crc,size
def fc(solid=False):
 fields=(oa(1)+oa(0)+oa(1 if solid else 0))
 return lX(fields)
def ga():
 fields=(oa(5)+oa(0)+oa(0))
 return lX(fields)
def fb(name,data_bytes,sK=None):
 if sK is None:
  sK=data_bytes
 name_b=name.encode();vals=(2,2,data_bytes,0,sK,32,0,2,len(name_b))
 fields=b"".join(oa(x)for x in vals)+name_b;block,crc,size=lX(fields)
 renders=tuple(tuple(oa(x))for x in vals)+(tuple(name_b),)
 widths=(("crc32",4),("header_size",ia(size)),("type",1),(
  "header_flags",1),("data_size",ia(data_bytes)),("file_flags",
  1),("unpacked_size",ia(sK)),("attributes",1),(
  "compression_info",1),("host_os",1),("name_length",ia(len(
  name_b))),("name",len(name_b)))
 return block,crc,size,vals,renders,widths
def sg(seq,rar4=False,solid=False,extra_block=None,pw=
 "primary",container_mode="primary",data_mode="wlit",mC=None,
 hF=False):
 seq=list(seq);n=len(seq);distinct=ib(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,on(v))if v else 0
 if mC or hF:
  size=mC or 4096;chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pw=="short":
  member_name="x"
 elif pw=="long":
  member_name="a"*101
 elif pw=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pD=[]
 fo=0;g5=0;mq=0;decoded=[];ok=True;sc=0
 split={"signature":0,"main_header":0,"file_crc":0,"file_header_size":0,
  "file_type":0,"file_header_flags":0,"file_data_size":0,"file_flags":0,
  "file_unpacked":0,"file_attributes":0,"file_compression":0,"file_host":
  0,"file_name_length":0,"file_name":0,"extra_block":0,"data_bits":0,
  "dictionary":0,"byte_padding":0,"end_header":0}
 kB={"recovery":24,"encryption":32,"comment":16}
 extra_n=1 if extra_block else 0
 if extra_block:
  split["extra_block"]+=8*kB[extra_block];counts["extra_member"]+=1
 first={};uv=len(chunks)if hF else 1;pT=7 if rar4 else 8
 nm=13 if rar4 else 8;split["signature"]+=8*pT*uv
 split["main_header"]+=8*nm*uv;split["end_header"]+=64*uv
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pY=(data_bits+7)//8;data_bytes=dict_bytes+pY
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
  directory=pw=="directory";stored=0 if directory else data_bytes
  sK=0 if directory else data_bytes
  block,crc,hsize,vals,renders,widths=fb(member_name,stored,
   sK)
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
  fo+=data_bits;g5+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  pD.append((ei,m,"rar4"if rar4 else"rar5",data_mode,m,8*len(block
   ),8*stored,byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mq+=charge
   elements.append((len(elements)+1,ei,"literal",sc+t+1,1,(x,index[
    x]),charge,mq))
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
  sc+=m
 total=sum(split.values())
 jl=0 if pw=="directory"else fo
 if container_mode=="data_only":
  total=jl
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_signature":
  total-=split["signature"];split["signature"]=0
 elif container_mode=="no_headers":
  oE=("main_header","file_crc","file_header_size","file_type",
   "file_header_flags","file_data_size","file_flags","file_unpacked",
   "file_attributes","file_compression","file_host","file_name_length",
   "file_name","extra_block","end_header")
  total-=sum(split[k]for k in oE)
  for k in oE:
   split[k]=0
 elif container_mode=="no_end":
  total-=split["end_header"];split["end_header"]=0
 header=total-jl
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);oM=len(chunks);total_bytes=total//8
 main_block,main_crc,no=fc(solid)
 oK,tm,oL=ga()
 return{"total":total,"header":header,"preamble":header,"payload":
  jl,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  oM,"chunk_size":(mC or 4096)if(mC or
  hF)else 0,"window":51,"per_chunk":tuple(pD),"counts":
  counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*first["stored"],"packed_bytes":first["stored"],
  "metadata":{"bytes":total_bytes,"pack":oM,"unpack":extra_n,
  "files":oM+extra_n,"name_bytes":len(member_name)},"lit_bits":
  fo,"rep_bits":g5,"exp_bits":split["extra_block"
  ],"uncomp_bits":split["dictionary"],"files":oM+extra_n,"extra_n"
  :extra_n,"archive_blocks":oM+extra_n,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":first["data_bytes"],"check_hex":tuple(
  oa(first["data_bytes"])),"data_bytes":first["data_bytes"],
  "data_padded_bytes":first["stored"],"total_bytes":total_bytes,
  "archive_block":2+oM+extra_n+(2*(uv-1)if hF else
  0),"trailer":8,"archive_pad_bytes":0,"subtotal_bytes":total_bytes,
  "dict_bytes":dict_bytes,"header_vals":first["vals"]+(first["hsize"],
  first["crc"],1 if solid else 0,main_crc,no,tm,oL),
  "header_hex":first["renders"],"trailer_vals":(5,0,0,oL,tm),
  "trailer_hex":tuple(tuple(oa(x))for x in(5,0,0)),"magic":
  eV if rar4 else fQ,"namesize":len(member_name)
  ,"mode":32,"header_name_padded":first["block_bytes"],"trailer_padded":8
  ,"member_name":member_name,"end_magic":(5,0,0),"fields":first["widths"]
  ,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
fJ=tuple(b"MSCF")
def qD(value):
 return int(value).to_bytes(2,"little")
def qE(value):
 return int(value).to_bytes(4,"little")
def qW(seq,hJ=0,reserved_area=False,pF=False,
 set_id=0,o1=0,pw="primary",container_mode="primary",
 data_mode="wlit",mC=None,kG=None,block_size=32768):
 seq=list(seq);n=len(seq);distinct=ib(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,on(v))if v else 0
 size=mC or kG
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pw=="short":
  member_name="x"
 elif pw=="long":
  member_name="a"*101
 elif pw=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 directory=pw=="directory";files=len(chunks)
 folders=files if kG else 1
 kz=12 if reserved_area else 24 if pF else 0
 extra_n=1 if reserved_area else 2 if pF else 0
 flags=0x0004 if reserved_area else 0x0003 if pF else 0
 coff_files=36+kz+8*folders;iG=16+len(member_name)+1
 data_start=coff_files+iG*files;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();pD=[];mg=[];fo=0
 g5=0;mq=0;decoded=[];ok=True;sc=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pY=(data_bits+7)//8;data_bytes=dict_bytes+pY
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
  mg.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"blocks":blocks,"byte_pad":byte_pad,"payload":payload}
   )
  fo+=data_bits;g5+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  pD.append((ei,m,"cab",data_mode,m,8*iG,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mq+=charge
   elements.append((len(elements)+1,ei,"literal",sc+t+1,1,(x,index[
    x]),charge,mq))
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
  sc+=m
 total_blocks=sum(r["blocks"]for r in mg)
 jx=sum(r["stored"]for r in mg)
 total_bytes=data_start+jx+8*total_blocks;folder_starts=[]
 cursor=data_start
 if kG:
  for row in mg:
   folder_starts.append(cursor);cursor+=8*row["blocks"]+row["stored"]
 else:
  folder_starts=[data_start]
 db=[r["blocks"]for r in mg]if kG else[
  total_blocks]
 split={"cfheader_signature":32,"cfheader_reserved1":32,
  "cfheader_cb_cabinet":32,"cfheader_reserved2":32,"cfheader_coff_files":
  32,"cfheader_reserved3":32,"cfheader_version_minor":8,
  "cfheader_version_major":8,"cfheader_c_folders":16,"cfheader_c_files":
  16,"cfheader_flags":16,"cfheader_set_id":16,"cfheader_i_cabinet":16,
  "reserved_area":8*12 if reserved_area else 0,"prev_next_strings":8*24
  if pF else 0,"cffolder_coff_cab_start":32*folders,
  "cffolder_c_cf_data":16*folders,"cffolder_type_compress":16*folders,
  "cffile_cb_file":32*files,"cffile_uoff_folder_start":32*files,
  "cffile_i_folder":16*files,"cffile_date":16*files,"cffile_time":16*
  files,"cffile_attribs":16*files,"cffile_name":8*len(member_name)*files,
  "cffile_nul":8*files,"extra_entry":0,"cfdata_headers":64*total_blocks,
  "data_bits":0 if directory else fo,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":g5}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());jl=0 if directory else fo
 if container_mode=="data_only":
  total=jl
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
 header=total-jl
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=mg[0]
 kE=min(block_size,first["stored"])
 archive_blocks=1+folders+files+total_blocks
 header_vals=(0,total_bytes,0,coff_files,0,3,1,folders,files,flags,set_id
  ,o1,folder_starts[0],total_blocks,hJ,first["stored"],
  0,0,0x0021,0,0x20)
 header_hex=(tuple(b"MSCF"),tuple(qE(total_bytes)),tuple(qE(
  coff_files)),tuple(qE(folder_starts[0])),tuple(qD(
  total_blocks)),tuple(qD(hJ)),tuple(qE(first[
  "stored"])),tuple(member_name.encode()),(0,))
 fields=(("cfheader",36),("cffolder",8),("cffile_fixed",16),("name",len(
  member_name)),("nul",1),("cfdata_header",8))
 return{"total":total,"header":header,"preamble":header,"payload":
  jl,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":block_size,"per_chunk":tuple(pD)
  ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jx,"packed_bytes":jx,"metadata":{
  "bytes":total_bytes,"pack":folders,"unpack":total_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":fo,"rep_bits":
  g5,"exp_bits":split["reserved_area"]+split[
  "prev_next_strings"],"uncomp_bits":split["dictionary"],"files":files,
  "extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(qE(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  jx,"total_bytes":total//8,"trailer":8,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0,kE,kE,first["blocks"]),
  "trailer_hex":(tuple(qE(0)),tuple(qD(kE)),tuple(
  qD(kE))),"magic":fJ,"namesize":len(
  member_name),"mode":0x20,"header_name_padded":iG,
  "trailer_padded":8,"member_name":member_name,"end_magic":(hJ
  ,flags,coff_files),"fields":fields,"decode_ok":ok,"covered":len(decoded
  ),"consumed":total if ok else 0,"trailing":0,"folders":folders,
  "folder_starts":tuple(folder_starts),"folder_blocks":tuple(
  db),"data_start":data_start,"coff_files":coff_files,
  "total_blocks":total_blocks}
sU=(0x60,0xEA)
def qB(value):
 return int(value).to_bytes(2,"little")
def qC(value):
 return int(value).to_bytes(4,"little")
def qA(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def qQ(seq,method=0,oR=None,extended=False,fj=0
 ,file_comment=0,pw="primary",container_mode="primary",data_mode=
 "wlit",mC=None):
 seq=list(seq);n=len(seq);distinct=ib(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,on(v))if v else 0
 size=mC
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pw=="short":
  member_name="x"
 elif pw=="long":
  member_name="a"*101
 elif pw=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 iq="identifiers.arj";directory=pw=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);nn={"volume":0x04,"chapter":0x08}.get(oR,0)
 file_flags=0x01 if oR=="garble"else 0
 extra_n=((1 if extended else 0)+(1 if fj else 0)+(1 if
  file_comment else 0))
 main_block=(34+len(iq)+1+fj+1+4+2+(16 if extended
  else 0))
 file_block=(34+len(member_name)+1+file_comment+1+4+2);elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();pD=[];mg=[];fo=0
 g5=0;mq=0;decoded=[];ok=True;sc=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pY=(data_bits+7)//8;data_bytes=dict_bytes+pY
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
  mg.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  fo+=data_bits;g5+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  pD.append((ei,m,"arj",data_mode,m,8*file_block,8*stored,byte_pad
   if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mq+=charge
   elements.append((len(elements)+1,ei,"literal",sc+t+1,1,(x,index[
    x]),charge,mq))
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
  sc+=m
 jx=sum(r["stored"]for r in mg)
 total_bytes=main_block+files*file_block+jx+4
 split={"main_header_id":16,"main_basic_size":16,"main_first_size":8,
  "main_archiver_version":8,"main_min_version":8,"main_host_os":8,
  "main_arj_flags":8,"main_security_version":8,"main_file_type":8,
  "main_reserved":8,"main_time_created":32,"main_time_modified":32,
  "main_archive_size":32,"main_security_offset":32,"main_filespec_pos":16
  ,"main_security_length":16,"main_encryption_version":8,
  "main_last_chapter":8,"main_name":8*len(iq),"main_name_nul":8
  ,"main_comment":8*fj,"main_comment_nul":8,"main_crc":32,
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
  directory else fo,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":g5,
  "end_marker_id":16,"end_marker_size":16}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());jl=0 if directory else fo
 if container_mode=="data_only":
  total=jl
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
 header=total-jl
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=mg[0];archive_blocks=files+2
 nl=(qB(0xEA60)+qB(30)+bytes([30,11,1,2,nn,0,
  2,0])+qC(0)+qC(0)+qC(total_bytes)+qC(0)+
  qB(0)+qB(0)+bytes([0,0]))
 assert len(nl)==34
 main_crc=qA(nl+iq.encode()+b"\x00"+b"c"*
  fj+b"\x00")
 mJ=(qB(0xEA60)+qB(30)+bytes([30,11,1,2,file_flags,
  method,1 if directory else 0,0])+qC(0)+qC(first["stored"])+
  qC(first["stored"])+qC(qA(first["payload"]))+qB
  (0)+qB(0x20)+qB(0))
 assert len(mJ)==34
 file_crc=qA(mJ+member_name.encode()+b"\x00"+b"c"*
  file_comment+b"\x00")
 header_vals=(0xEA60,30,30,11,1,2,nn,0,2,0,0,0,total_bytes,0,0,0,
  0,0,main_crc,16 if extended else 0,0xEA60,30,30,11,1,2,file_flags,
  method,1 if directory else 0,0,0,first["stored"],first["stored"],
  qA(first["payload"]),0,0x20,0,file_crc,0)
 header_hex=(tuple(nl),tuple(iq.encode()),(0,),tuple(
  qC(main_crc)),tuple(mJ),tuple(member_name.encode()),(0,),
  tuple(qC(file_crc)),tuple(qB(0xEA60)+qB(0)))
 fields=(("main_header",main_block),("file_header",file_block),(
  "end_marker",4))
 return{"total":total,"header":header,"preamble":header,"payload":
  jl,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":114,"per_chunk":tuple(pD),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jx,"packed_bytes":jx,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":fo,"rep_bits":
  g5,"exp_bits":split["main_comment"]+split["file_comment"]+
  split["main_extended_data"],"uncomp_bits":split["dictionary"],"files":
  files,"extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(qC(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  jx,"total_bytes":total//8,"trailer":4,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0xEA60,0,method,nn,file_flags),"trailer_hex":(
  tuple(qB(0xEA60)),tuple(qB(0)),tuple(qC(main_crc))),
  "magic":sU,"namesize":len(member_name),"mode":0x20,
  "header_name_padded":file_block,"trailer_padded":4,"member_name":
  member_name,"end_magic":(method,nn,file_flags),"fields":fields,
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0,"main_block":main_block,"file_block":file_block,"main_crc"
  :main_crc,"file_crc":file_crc}
jJ="-lh0-"
def qI(value):
 return int(value).to_bytes(2,"little")
def qJ(value):
 return int(value).to_bytes(4,"little")
def lT(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def gS(mode):
 if mode=="extended16":
  return bytes(16)
 if mode=="directory":
  return b"\x02identifiers/\x00"
 if mode=="comment16":
  return b"\x3f"+b"c"*16+b"\x00"
 return b""
def rD(seq,method="-lh0-",level=1,hc=None,pw=
 "primary",container_mode="primary",data_mode="wlit",mC=None):
 seq=list(seq);n=len(seq);distinct=ib(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,on(v))if v else 0
 size=mC
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pw=="short":
  member_name="x"
 elif pw=="long":
  member_name="a"*101
 elif pw=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 directory=pw=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extended_data=gS(hc)
 extra_n=1 if hc else 0
 if level==0:
  header_block=22+len(member_name)
 elif level==2:
  header_block=28+len(member_name)
 else:
  header_block=27+len(member_name)
 header_block+=len(extended_data)
 dZ=(20+len(member_name)if level==0 else 25+len(
  member_name))
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pD=[]
 mg=[];fo=0;g5=0;mq=0;decoded=[];ok=True
 sc=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pY=(data_bits+7)//8;data_bytes=dict_bytes+pY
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
  mg.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  fo+=data_bits;g5+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  pD.append((ei,m,"lha",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mq+=charge
   elements.append((len(elements)+1,ei,"literal",sc+t+1,1,(x,index[
    x]),charge,mq))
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
  sc+=m
 jx=sum(r["stored"]for r in mg)
 total_bytes=files*header_block+jx+1;tu=0 if level==0 else 1
 split={"header_size":(16 if level==2 else 8)*files,"header_checksum":8*
  files,"method_id":40*files,"compressed_size":32*files,"original_size":
  32*files,"timestamp":32*files,"file_attribute":8*files,"level":8*files,
  "filename_length":8*files,"filename":8*len(member_name)*files,"crc16":
  16*tu*files,"os_id":8*tu*files,"extended_size":16*tu*
  files,"extended_data":8*len(extended_data)*files,"extra_entry":0,
  "data_bits":0 if directory else fo,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":g5,"end_marker":8}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());jl=0 if directory else fo
 if container_mode=="data_only":
  total=jl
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
 header=total-jl
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=mg[0];archive_blocks=files+1
 crc16=lT(first["payload"])
 body=(method.encode()+qJ(first["stored"])+qJ(first["stored"]
  )+qJ(0)+bytes([0x20,level,len(member_name)])+member_name.encode()
  )
 if level:
  body+=(qI(crc16)+b"U"+qI(len(extended_data)))
 assert len(body)==dZ;checksum=sum(body)%256
 nK=(qI(dZ)if level==2 else bytes([
  dZ]))
 header_bytes=(nK+bytes([checksum])+body+extended_data)
 assert len(header_bytes)==header_block
 header_vals=(dZ,checksum,method,first["stored"],first[
  "stored"],0,0x20,level,len(member_name),crc16 if level else 0,0x55 if
  level else 0,len(extended_data)if level else 0,total_bytes,files,
  header_block,1)
 header_hex=(tuple(nK),(checksum,),tuple(method.encode()),tuple(
  qJ(first["stored"])),tuple(member_name.encode()),tuple(qI(
  crc16)),(0x55,)if level else(),tuple(qI(len(extended_data))),(0,)
  )
 fields=(("header",header_block),("end_marker",1))
 return{"total":total,"header":header,"preamble":header,"payload":
  jl,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":39,"per_chunk":tuple(pD),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jx,"packed_bytes":jx,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":fo,"rep_bits":
  g5,"exp_bits":split["extended_data"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(method.encode()),"data_bytes":first["data_bytes"],
  "data_padded_bytes":jx,"total_bytes":total//8,"trailer":1,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,level,len(
  extended_data),files),"trailer_hex":((0,),tuple(method.encode()),tuple(
  qI(crc16))),"magic":tuple(method.encode()),"namesize":len(
  member_name),"mode":0x20,"header_name_padded":header_block,
  "trailer_padded":1,"member_name":member_name,"end_magic":(method,level,
  len(extended_data)),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "header_checksum":checksum,"crc16":crc16,"header_bytes":header_bytes}
jF=2
jE=0x1A
def qy(value):
 return int(value).to_bytes(2,"little")
def qz(value):
 return int(value).to_bytes(4,"little")
def lK(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def qP(seq,method=2,pw="primary",container_mode="primary",
 data_mode="wlit",mC=None):
 seq=list(seq);n=len(seq);distinct=ib(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,on(v))if v else 0
 size=mC
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pw=="short":
  member_name="x"
 elif pw=="long13":
  member_name="a"*13
 elif pw=="truncated":
  member_name=("a"*101)[:13]
 elif pw=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 mI=member_name[:13];tS=13-len(mI)
 directory=pw=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=29;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();pD=[];mg=[];fo=0
 g5=0;mq=0;decoded=[];ok=True;sc=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pY=(data_bits+7)//8;data_bytes=dict_bytes+pY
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
  mg.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  fo+=data_bits;g5+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  pD.append((ei,m,"arc",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mq+=charge
   elements.append((len(elements)+1,ei,"literal",sc+t+1,1,(x,index[
    x]),charge,mq))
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
  sc+=m
 jx=sum(r["stored"]for r in mg)
 total_bytes=files*header_block+jx+2
 split={"marker":8*files,"method":8*files,"filename":8*len(mI)*
  files,"nul_padding":8*tS*files,"compressed_size":32*files,
  "dos_date":16*files,"dos_time":16*files,"crc16":16*files,
  "original_size":32*files,"extra_entry":0,"data_bits":0 if directory
  else fo,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":g5,
  "end_marker":16}
 total=sum(split.values());jl=0 if directory else fo
 if container_mode=="data_only":
  total=jl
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
 header=total-jl
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=mg[0];archive_blocks=files+1
 crc16=lK(first["payload"]);field=mI.encode()+bytes(tS)
 assert len(field)==13
 header_bytes=(bytes([0x1A,method])+field+qz(first["stored"])+
  qy(0x0021)+qy(0)+qy(crc16)+qz(first["stored"]))
 assert len(header_bytes)==header_block;checksum=crc16
 header_vals=(0x1A,method,mI,first["stored"],0x0021,0,crc16,first
  ["stored"],total_bytes,files,header_block,2,len(mI),tS,13,
  method)
 header_hex=((0x1A,),(method,),tuple(field),tuple(qz(first["stored"
  ])),tuple(qy(0x0021)),tuple(qy(crc16)),tuple(qz(first
  ["stored"])),(0x1A,0),(13,))
 fields=(("header",header_block),("end_marker",2))
 return{"total":total,"header":header,"preamble":header,"payload":
  jl,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":31,"per_chunk":tuple(pD),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jx,"packed_bytes":jx,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":fo,"rep_bits":
  g5,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":jx,"total_bytes":total//8,"trailer":2,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0x1A,0,method,tS,files),
  "trailer_hex":((0x1A,0),tuple(field),tuple(qy(crc16))),"magic":(
  0x1A,method),"namesize":len(mI),"mode":method,
  "header_name_padded":header_block,"trailer_padded":2,"member_name":
  member_name,"end_magic":(method,len(mI),tS),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc16":
  crc16,"header_bytes":header_bytes}
jL=0
qv=0xFDC4A7DC
def qM(value):
 return int(value).to_bytes(2,"little")
def qN(value):
 return int(value).to_bytes(4,"little")
def l3(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def l4(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def sS(seq,method=0,pw="primary",container_mode="primary",
 data_mode="wlit",mC=None,fj=0,g9=0,
 uu=0,deleted=0):
 seq=list(seq);n=len(seq);distinct=ib(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,on(v))if v else 0
 size=mC
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pw=="short":
  member_name="x"
 elif pw=="long13":
  member_name="a"*13
 elif pw=="truncated":
  member_name=("a"*101)[:13]
 else:
  member_name="identifiers"
 mI=member_name[:13];tS=13-len(mI);directory=False;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks)
 extra_n=((1 if fj else 0)+(1 if g9 else 0)+(1 if
  uu else 0))
 header_block=56;archive_block_bytes=34;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();pD=[];mg=[];fo=0
 g5=0;mq=0;decoded=[];ok=True;sc=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pY=(data_bits+7)//8;data_bytes=dict_bytes+pY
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
  mg.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  fo+=data_bits;g5+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  pD.append((ei,m,"zoo",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mq+=charge
   elements.append((len(elements)+1,ei,"literal",sc+t+1,1,(x,index[
    x]),charge,mq))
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
  sc+=m
 jx=sum(r["stored"]for r in mg)
 kz=fj+files*(g9+uu)
 total_bytes=archive_block_bytes+fj+files*header_block+kz\
  -fj+jx
 split={"archive_tag":32,"first_offset":32,"zero":32,"major_version":8,
  "minor_version":8,"archive_comment_offset":32,"archive_comment_length":
  16,"reserved":96,"archive_padding":16,"entry_tag":32*files,
  "next_offset":32*files,"entry_offset":32*files,"dos_date":16*files,
  "dos_time":16*files,"crc16":16*files,"original_size":32*files,
  "compressed_size":32*files,"entry_major":8*files,"entry_minor":8*files,
  "deleted":8*files,"structure":8*files,"entry_comment_offset":32*files,
  "entry_comment_length":16*files,"filename":8*len(mI)*files,
  "nul_padding":8*tS*files,"variable_dir_length":8*files,"timezone":
  8*files,"crc32":32*files,"entry_padding":8*files,"extra_entry":8*
  kz,"data_bits":0 if directory else fo,
  "dictionary":8*dict_bytes if data_mode=="dictionary"and not directory
  else 0,"byte_padding":g5}
 total=sum(split.values());jl=0 if directory else fo
 ip=tuple(k for k in split if k in("archive_tag","first_offset"
  ,"zero","major_version","minor_version","archive_comment_offset",
  "archive_comment_length","reserved","archive_padding"))
 mB=tuple(k for k in split if k not in ip and k not in(
  "extra_entry","data_bits","dictionary","byte_padding"))
 if container_mode=="data_only":
  total=jl
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in ip)
  for k in ip:
   split[k]=0
 elif container_mode=="no_entry_header":
  total-=sum(split[k]for k in mB)
  for k in mB:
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
 header=total-jl
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=mg[0];archive_blocks=files+1
 crc16=l3(first["payload"]);field=mI.encode()+bytes(tS)
 assert len(field)==13;first_offset=archive_block_bytes+fj;offsets=[]
 pos=first_offset
 for r in mg:
  offsets.append(pos);pos+=header_block+uu+g9+r["stored"]
 assert pos==total_bytes,(pos,total_bytes);crc16=l3(first["payload"])
 crc32=l4(first["payload"])
 c7=archive_block_bytes if fj else 0
 dU=(offsets[0]+header_block+uu if g9 else
  0)
 next_offset=offsets[1]if files>1 else 0
 g4=(qN(qv)+qN(first_offset)+qN(0)+
  bytes([2,10])+qN(c7)+qM(fj)+
  bytes(12)+bytes(2))
 assert len(g4)==34
 kt=(qN(qv)+qN(next_offset)+qN(offsets[0
  ])+qM(0x0021)+qM(0)+qM(crc16)+qN(first["stored"
  ])+qN(first["stored"])+bytes([2,10,deleted,0])+qN(
  dU)+qM(g9)+field+bytes([uu,0])+
  qN(crc32)+bytes(1))
 assert len(kt)==header_block;header_bytes=g4+kt
 checksum=crc16
 header_vals=(qv,first_offset,0,2,10,c7,
  fj,12,qv,next_offset,offsets[0],0x0021,0,crc16,first
  ["stored"],first["stored"],2,10,deleted,0,dU,
  g9,mI,uu,0,crc32,total_bytes,files,
  archive_block_bytes,header_block,len(mI),tS,13,method)
 header_hex=(tuple(qN(qv)),tuple(qN(first_offset)),
  tuple(qN(0)),(2,),(10,),tuple(qN(c7)),
  tuple(qM(fj)),tuple(bytes(12)),tuple(bytes(2)),tuple
  (qN(qv)),tuple(qN(next_offset)),tuple(qN(
  offsets[0])),tuple(qM(0x0021)),tuple(qM(0)),tuple(qM(
  crc16)),tuple(qN(first["stored"])),tuple(qN(first["stored"]
  )),(2,),(10,),(deleted,),(0,),tuple(qN(dU)),tuple(
  qM(g9)),tuple(field),(uu,),(0,),tuple(qN(
  crc32)),tuple(bytes(1)))
 fields=(("archive_header",archive_block_bytes),("entry_header",
  header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  jl,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":90,"per_chunk":tuple(pD),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jx,"packed_bytes":jx,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":fo,"rep_bits":
  g5,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":jx,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,deleted,tS,files)
  ,"trailer_hex":((0,),tuple(field),tuple(qM(crc16))),"magic":(
  qv,),"namesize":len(mI),"mode":method,
  "header_name_padded":header_block,"trailer_padded":0,"member_name":
  member_name,"end_magic":(method,len(mI),tS),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc32":
  crc32,"archive_block_bytes":archive_block_bytes,"first_offset":
  first_offset,"offsets":tuple(offsets),"crc16":crc16,"header_bytes":
  header_bytes}
lE=b"PACK"
def qK(value):
 return int(value).to_bytes(4,"little")
def r9(seq,pw="primary",container_mode="primary",data_mode=
 "wlit",mC=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=ib(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,on(v))if v else 0
 size=mC
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pw=="short":
  member_name="x"
 elif pw=="long56":
  member_name="a"*56
 elif pw=="truncated":
  member_name=("a"*101)[:56]
 else:
  member_name="identifiers"
 mI=member_name[:56];tS=56-len(mI);dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=64;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pD=[]
 mg=[];fo=0;g5=0;mq=0;decoded=[];ok=True
 sc=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pY=(data_bits+7)//8;data_bytes=dict_bytes+pY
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
  mg.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  fo+=data_bits;g5+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  pD.append((ei,m,"pak",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mq+=charge
   elements.append((len(elements)+1,ei,"literal",sc+t+1,1,(x,index[
    x]),charge,mq))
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
  sc+=m
 jx=sum(r["stored"]for r in mg);kz=0
 total_bytes=archive_block_bytes+jx+files*header_block
 split={"magic":32,"directory_offset":32,"directory_length":32,"filename"
  :8*len(mI)*files,"nul_padding":8*tS*files,"file_offset":32
  *files,"file_length":32*files,"extra_entry":0,"data_bits":
  fo,"dictionary":8*dict_bytes if data_mode=="dictionary"
  else 0,"byte_padding":g5}
 total=sum(split.values());jl=fo
 ip=("magic","directory_offset","directory_length")
 mB=("filename","nul_padding","file_offset","file_length")
 if container_mode=="data_only":
  total=jl
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in ip)
  for k in ip:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in mB)
  for k in mB:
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
 header=total-jl
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=mg[0];archive_blocks=files+1
 field=mI.encode()+bytes(tS);assert len(field)==56
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in mg:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in mg:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 g4=(lE+qK(dir_offset)+qK(dir_length))
 assert len(g4)==12
 kt=(field+qK(offsets[0])+qK(first["stored"]))
 assert len(kt)==header_block;header_bytes=g4+kt
 header_vals=("PACK",dir_offset,dir_length,mI,offsets[0],first[
  "stored"],total_bytes,files,archive_block_bytes,header_block,len(
  mI),tS,56,0,layout,data_mode)
 header_hex=(tuple(lE),tuple(qK(dir_offset)),tuple(qK
  (dir_length)),tuple(field),tuple(qK(offsets[0])),tuple(qK(
  first["stored"])))
 fields=(("archive_header",archive_block_bytes),("directory",header_block
  ))
 return{"total":total,"header":header,"preamble":header,"payload":
  jl,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":76,"per_chunk":tuple(pD),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jx,"packed_bytes":jx,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":fo,"rep_bits":
  g5,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":jx,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,tS,files),
  "trailer_hex":((0,),tuple(field)),"magic":("PACK",),"namesize":len(
  mI),"mode":0,"header_name_padded":header_block,"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(mI),tS),
  "fields":fields,"decode_ok":ok,"covered":len(decoded),"consumed":total
  if ok else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"crc32":0,"archive_block_bytes":
  archive_block_bytes,"dir_offset":dir_offset,"dir_length":dir_length,
  "offsets":tuple(offsets),"header_bytes":header_bytes}
lG=b"PWAD"
def qL(value):
 return int(value).to_bytes(4,"little")
def sM(seq,pw="primary",nk="primary",container_mode=
 "primary",data_mode="wlit",mC=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=ib(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,on(v))if v else 0
 size=mC
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pw=="short":
  member_name="X"
 elif pw=="lower":
  member_name="identifi"
 elif pw=="truncated":
  member_name="identifiers".upper()[:8]
 else:
  member_name="IDENTIFI"
 mI=member_name[:8];tS=8-len(mI)
 magic=b"IWAD"if nk=="iwad"else lG;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pD=[]
 mg=[];fo=0;g5=0;mq=0;decoded=[];ok=True
 sc=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pY=(data_bits+7)//8;data_bytes=dict_bytes+pY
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
  mg.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  fo+=data_bits;g5+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  pD.append((ei,m,"wad",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mq+=charge
   elements.append((len(elements)+1,ei,"literal",sc+t+1,1,(x,index[
    x]),charge,mq))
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
  sc+=m
 jx=sum(r["stored"]for r in mg);kz=0
 total_bytes=archive_block_bytes+jx+files*header_block
 split={"magic":32,"numlumps":32,"infotableofs":32,"filepos":32*files,
  "size":32*files,"name_field":8*len(mI)*files,"nul_padding":8*
  tS*files,"extra_entry":0,"data_bits":fo,"dictionary":
  8*dict_bytes if data_mode=="dictionary"else 0,"byte_padding":
  g5}
 total=sum(split.values());jl=fo
 ip=("magic","numlumps","infotableofs")
 mB=("filepos","size","name_field","nul_padding")
 if container_mode=="data_only":
  total=jl
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in ip)
  for k in ip:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in mB)
  for k in mB:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_filepos_size":
  drop=("filepos","size");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-jl
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=mg[0];archive_blocks=files+1
 field=mI.encode()+bytes(tS);assert len(field)==8
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in mg:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in mg:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 g4=(magic+qL(files)+qL(dir_offset))
 assert len(g4)==12
 kt=(qL(offsets[0])+qL(first["stored"])+field)
 assert len(kt)==header_block;header_bytes=g4+kt
 header_vals=(magic.decode(),files,dir_offset,mI,offsets[0],first
  ["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  mI),tS,8,0,layout,data_mode)
 header_hex=(tuple(magic),tuple(qL(files)),tuple(qL(
  dir_offset)),tuple(qL(offsets[0])),tuple(qL(first["stored"]
  )),tuple(field))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  jl,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":28,"per_chunk":tuple(pD),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jx,"packed_bytes":jx,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":fo,"rep_bits":
  g5,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":jx,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,tS,files),
  "trailer_hex":((0,),tuple(field)),"magic":(magic.decode(),),"namesize":
  len(mI),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  mI),tS),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
fL=b"KenSilverman"
def qF(value):
 return int(value).to_bytes(4,"little")
def rp(seq,pw="primary",sz="primary",container_mode=
 "primary",data_mode="wlit",mC=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=ib(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,on(v))if v else 0
 size=mC
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pw=="short":
  member_name="X.DAT"
 elif pw=="lower":
  member_name="identifi.dat"
 elif pw=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFI.DAT"
 mI=member_name[:12];tS=12-len(mI)
 signature=b"kensilverman"if sz=="lower_sig"else fL;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=16;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pD=[]
 mg=[];fo=0;g5=0;mq=0;decoded=[];ok=True
 sc=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pY=(data_bits+7)//8;data_bytes=dict_bytes+pY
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
  mg.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  fo+=data_bits;g5+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  pD.append((ei,m,"grp",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mq+=charge
   elements.append((len(elements)+1,ei,"literal",sc+t+1,1,(x,index[
    x]),charge,mq))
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
  sc+=m
 jx=sum(r["stored"]for r in mg);kz=0
 total_bytes=archive_block_bytes+jx+files*header_block
 split={"signature":96,"numfiles":32,"name_field":8*len(mI)*files
  ,"nul_padding":8*tS*files,"size":32*files,"extra_entry":0,
  "data_bits":fo,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":g5}
 total=sum(split.values());jl=fo
 ip=("signature","numfiles");mB=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=jl
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in ip)
  for k in ip:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in mB)
  for k in mB:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-jl
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=mg[0];archive_blocks=files+1
 field=mI.encode()+bytes(tS);assert len(field)==12
 if layout=="dir_after":
  offsets=[];pos=16
  for r in mg:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=16;offsets=[];pos=16+files*header_block
  for r in mg:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 g4=(signature+qF(files));assert len(g4)==16
 kt=(field+qF(first["stored"]));assert len(kt)==header_block
 header_bytes=g4+kt
 header_vals=(signature.decode(),files,dir_offset,mI,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  mI),tS,12,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(qF(files)),tuple(qF(
  dir_offset)),tuple(field),tuple(qF(first["stored"])),tuple(
  qF(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  jl,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":32,"per_chunk":tuple(pD),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jx,"packed_bytes":jx,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":fo,"rep_bits":
  g5,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":jx,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,tS,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(mI),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  mI),tS),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
fN=b"DHF"
def qG(value):
 return int(value).to_bytes(4,"little")
def rt(seq,pw="primary",sz="primary",container_mode=
 "primary",data_mode="wlit",mC=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=ib(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,on(v))if v else 0
 size=mC
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pw=="short":
  member_name="X.DAT"
 elif pw=="lower":
  member_name="identifiers.d"
 elif pw=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFIERS.D"
 mI=member_name[:13];tS=13-len(mI)
 signature=b"dhf"if sz=="lower_sig"else fN;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=17;archive_block_bytes=7;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pD=[]
 mg=[];fo=0;g5=0;mq=0;decoded=[];ok=True
 sc=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pY=(data_bits+7)//8;data_bytes=dict_bytes+pY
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
  mg.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  fo+=data_bits;g5+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  pD.append((ei,m,"hog",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mq+=charge
   elements.append((len(elements)+1,ei,"literal",sc+t+1,1,(x,index[
    x]),charge,mq))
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
  sc+=m
 jx=sum(r["stored"]for r in mg);kz=0
 total_bytes=archive_block_bytes+jx+files*header_block
 split={"signature":24,"numfiles":32,"name_field":8*len(mI)*files
  ,"nul_padding":8*tS*files,"size":32*files,"extra_entry":0,
  "data_bits":fo,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":g5}
 total=sum(split.values());jl=fo
 ip=("signature","numfiles");mB=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=jl
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in ip)
  for k in ip:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in mB)
  for k in mB:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-jl
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=mg[0];archive_blocks=files+1
 field=mI.encode()+bytes(tS);assert len(field)==13
 if layout=="dir_after":
  offsets=[];pos=7
  for r in mg:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=7;offsets=[];pos=7+files*header_block
  for r in mg:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 g4=(signature+qG(files));assert len(g4)==7
 kt=(field+qG(first["stored"]));assert len(kt)==header_block
 header_bytes=g4+kt
 header_vals=(signature.decode(),files,dir_offset,mI,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  mI),tS,13,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(qG(files)),tuple(qG(
  dir_offset)),tuple(field),tuple(qG(first["stored"])),tuple(
  qG(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  jl,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":24,"per_chunk":tuple(pD),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jx,"packed_bytes":jx,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":fo,"rep_bits":
  g5,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":jx,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,tS,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(mI),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  mI),tS),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
jI=b"(This file must be converted with BinHex 4.0)"
gJ=("!\"#$%&'()*+,-012345689@ABCDEFGHIJKLMN"
 "PQRSTUVXYZ[`abcdefhijklmpqr")
assert len(gJ)==64
assert len(jI)==45
def lP(data):
 crc=0
 for byte in data:
  crc^=byte<<8
  for _ in range(8):
   crc=((crc<<1)^0x1021)&0xFFFF if crc&0x8000 else(crc<<1)&0xFFFF
 return crc
def e3(data):
 out=bytearray();escaped=0
 for byte in data:
  out.append(byte)
  if byte==0x90:
   out.append(0);escaped+=1
 return bytes(out),escaped
def h0(data):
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
def lQ(data,ss):
 out=bytearray();i=0
 while i<len(data):
  byte=data[i]
  if byte==0x90:
   if i+1>=len(data):
    return None
   nxt=data[i+1]
   if nxt==0:
    out.append(0x90);i+=2
   elif ss and out:
    out.extend([out[-1]]*nxt);i+=2
   else:
    return None
  else:
   out.append(byte);i+=1
 return bytes(out)
def ru(seq,j1="primary",line_mode="lf",wrap=64,pw=
 "primary",p5="primary",hB="empty",sr="escape",
 container_mode="primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ib(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,on(v))if v else 0
 if pw=="short":
  member_name="X.DAT"
 elif pw=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 p4="BINA"if p5=="bina_muse"else"TEXT"
 tb="MUSE"if p5=="bina_muse"else"????";dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pY=(data_bits+7)//8;data_bytes=dict_bytes+pY
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pY*8-data_bits)).to_bytes(pY,"big")if pY else b""
  else:
   sym=bytes(pY)
  payload=dictionary+sym;byte_pad=pY*8-data_bits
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
 sl=payload if hB=="copy"else b"";name_bytes=member_name.encode()
 mX=(bytes([len(name_bytes)])+name_bytes+bytes([0])+p4.
  encode()+tb.encode()+(0).to_bytes(2,"big")+data_bytes.to_bytes(4,
  "big")+len(sl).to_bytes(4,"big"))
 mT=lP(mX);q7=lP(payload)
 jp=lP(sl);header=mX+mT.to_bytes(2,"big")
 assert len(header)==22+len(name_bytes)
 if container_mode=="no_header":
  binary=(payload+q7.to_bytes(2,"big")+sl+jp.
   to_bytes(2,"big"))
 elif container_mode=="no_crcs":
  binary=mX+payload+sl
 else:
  binary=(header+payload+q7.to_bytes(2,"big")+sl+jp
   .to_bytes(2,"big"))
 iB=len(binary)
 if sr=="run":
  rle,escaped=h0(binary)
 else:
  rle,escaped=e3(binary)
 pO=len(rle);encoded_chars=(8*pO+5)//6
 r8=encoded_chars*6-8*pO
 acc=int.from_bytes(rle,"big")<<r8 if pO else 0;chars=[]
 for pos in range(encoded_chars):
  shift=6*(encoded_chars-1-pos);chars.append(gJ[(acc>>shift)&63])
 tl="".join(chars).encode();assert len(tl)==encoded_chars
 width=wrap if wrap else max(1,encoded_chars)
 lines=[tl[i:i+width]for i in range(0,encoded_chars,width)]or[b""]
 m7=len(lines)if encoded_chars else 0
 if not encoded_chars:
  lines=[]
 eol=b"\r\n"if line_mode=="crlf"else b"\n";banner=jI
 if j1 in("no_banner","banner_excluded"):
  j2=b"";j0=0;gh=0
 elif j1=="banner_no_lf":
  j2=banner;j0=8*len(banner);gh=0
 else:
  j2=banner+eol;j0=8*len(banner);gh=8*len(eol)
 if j1=="colons_lfs_excluded":
  text=banner+tl
  split={"banner":j0,"banner_lf":0,"opening_colon":0,
   "encoded_chars":8*encoded_chars,"line_lfs":0,"closing_colon":0,
   "final_lf":0}
 else:
  body=eol.join(lines)
  if lines:
   body+=eol
  text=(j2+b":"+body+b":"+eol)
  split={"banner":j0,"banner_lf":gh,"opening_colon":
   8,"encoded_chars":8*encoded_chars,"line_lfs":8*len(eol)*m7,
   "closing_colon":8,"final_lf":8*len(eol)}
 total=sum(split.values());assert total==8*len(text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split};split["encoded_chars"]=0
 jl=data_bits;kN=total-jl;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if j1 not in("no_banner","banner_excluded",
   "colons_lfs_excluded"):
   if j1=="banner_no_lf":
    assert raw.startswith(banner);raw=raw[len(banner):]
   else:
    assert raw.startswith(banner+eol);raw=raw[len(banner)+len(eol):]
  elif j1=="colons_lfs_excluded":
   assert raw.startswith(banner);raw=raw[len(banner):]
  if j1!="colons_lfs_excluded":
   assert raw.startswith(b":");assert raw.endswith(b":"+eol);raw=raw[1:-1-len(eol)]
   raw=raw.replace(eol,b"")
  if raw!=tl:
   ok=False
  rev={c:i for i,c in enumerate(gJ)};value=0
  for byte in raw:
   value=(value<<6)|rev[chr(byte)]
  if r8 and value&((1<<r8)-1):
   ok=False
  sq=(value>>r8).to_bytes(pO,"big")if pO else b""
  if sq!=rle:
   ok=False
  kc=lQ(sq,sr=="run")
  if kc!=binary:
   ok=False
  if container_mode=="no_header":
   fork=kc[:data_bytes]if kc else b""
   rest=kc[data_bytes:]if kc else b""
   if len(rest)!=4+len(sl):
    ok=False
   elif int.from_bytes(rest[:2],"big")!=q7:
    ok=False
   elif rest[2:2+len(sl)]!=sl:
    ok=False
   elif int.from_bytes(rest[2+len(sl):],"big")!=jp:
    ok=False
  elif container_mode=="no_crcs":
   fork=kc[len(mX):len(mX)+data_bytes]if kc else b""
   if kc[:len(mX)]!=mX:
    ok=False
  else:
   if kc[:len(header)]!=header:
    ok=False
   fork=kc[len(header):len(header)+data_bytes]if kc else b""
   tail=kc[len(header)+data_bytes:]if kc else b""
   if len(tail)!=4+len(sl):
    ok=False
   elif int.from_bytes(tail[:2],"big")!=q7:
    ok=False
   elif tail[2:2+len(sl)]!=sl:
    ok=False
   elif int.from_bytes(tail[2+len(sl):],"big")!=jp:
    ok=False
   if lP(mX)!=mT:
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
    packed=int.from_bytes(sym,"big");gB=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gB-wlit*(t+1)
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
 elements=[];element_bases=[];mq=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mq+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mq))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kN/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kN\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pD=((0,n,"hqx",data_mode,n,8*len(header),8*data_bytes,byte_pad,
  data_bytes),)
 header_vals=(jI.decode(),member_name,0,p4,tb,0,
  data_bytes,len(sl),mT,q7,jp,iB,
  pO,escaped,encoded_chars,m7,r8,len(text),wrap,
  data_mode,len(header),byte_pad)
 header_hex=(tuple(name_bytes),tuple(p4.encode()),tuple(tb.
  encode()),tuple(mT.to_bytes(2,"big")),tuple(q7.to_bytes(2
  ,"big")),tuple(jp.to_bytes(2,"big")))
 fields=(("banner",45),("header",len(header)),("data_fork",data_bytes),(
  "resource_fork",len(sl)),("encoded_chars",encoded_chars),("lines"
  ,m7))
 return{"total":total,"header":kN,"preamble":kN,
  "payload":jl,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":0,"window":wrap,"per_chunk":pD,
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*pO,"packed_bytes":pO,"metadata":{"bytes":
  len(text),"pack":1,"unpack":2,"files":1,"name_bytes":len(member_name)},
  "lit_bits":data_bits,"rep_bits":byte_pad,"exp_bits":8*escaped,
  "uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,"archive_blocks":2,
  "fixed":kN,"covering_counts":Counter(seq),"covered_counts":
  Counter(),"distinct":distinct,"check":iB,"check_hex":tuple(
  name_bytes),"data_bytes":data_bytes,"data_padded_bytes":data_bytes,
  "total_bytes":total//8 if container_mode!="data_only"else data_bytes,
  "trailer":0,"subtotal_bytes":iB,"archive_pad_bytes":r8,
  "archive_block":2,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(mT,q7,
  jp,escaped),"trailer_hex":(tuple(mT.to_bytes(2,"big")
  ),tuple(name_bytes)),"magic":(jI.decode(),),"namesize":len(
  member_name),"mode":0,"header_name_padded":len(header),"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(member_name),0),
  "fields":fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,
  "consumed":total if ok else 0,"trailing":0,"header_block":len(header),
  "main_block":len(header),"file_block":len(header),"crc32":0,
  "archive_block_bytes":41,"dir_offset":len(header),"dir_length":
  m7,"offsets":(len(header),),"header_bytes":header,"hqx_text":
  text,"hqx_binary":binary,"hqx_rle":rle,"hqx_encoded":tl}
def dO(data,qg):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];spaces=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    spaces+=1;out.append(96 if qg=="backtick"else 32)
   else:
    out.append(32+group)
 return bytes(out),pad,spaces
def dN(chars,qg):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if byte==32 or byte==96:
    group=0;want=96 if qg=="backtick"else 32
    if byte!=want:
     return None
   else:
    group=byte-32
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def sL(seq,pE="644",pw="primary",line_mode="lf",
 qg="space",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=ib(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,on(v))if v else 0
 if pw=="short":
  member_name="X.DAT"
 elif pw=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=pE;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pY=(data_bits+7)//8;data_bytes=dict_bytes+pY
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pY*8-data_bits)).to_bytes(pY,"big")if pY else b""
  else:
   sym=bytes(pY)
  payload=dictionary+sym;byte_pad=pY*8-data_bits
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
 kP=f"begin {perm} {member_name}";kO=kP.encode()+eol
 qf=b"`"if qg=="backtick"else b" ";zero_line=qf+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 nu=len(chunks);g8=[];oT=0;space_count=0;ms=[]
 for chunk in chunks:
  enc,pad,spaces=dO(chunk,qg);oT+=pad
  space_count+=spaces;g8.append(enc)
  if container_mode=="length_excluded":
   ms.append(enc)
  else:
   ms.append(bytes([32+len(chunk)])+enc)
 tl=b"".join(g8);encoded_chars=len(tl)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 rX=container_mode in("no_header_end","header_end_excluded")
 mP=b""if rX else kO;mQ=b""if rX else end_line
 body=b"".join(line+eol for line in ms)
 text=mP+body+zero_line+mQ
 split={"header":0 if rX else 8*len(kP),"header_lf":0 if
  rX else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*nu,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*nu,"zero_line":8*len(zero_line),
  "end_line":0 if rX else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jl=data_bits;kN=total-jl;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rX:
   if not raw.startswith(kO):
    ok=False
   raw=raw[len(kO):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  jk=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=qf:
    length=raw[0]-32;tk=4*((length+2)//3)
    me=dN(raw[1:1+tk],qg)
    if me is None or length<1:
     ok=False
     break
    parts.append(me[:length]);raw=raw[1+tk:]
   if raw!=qf:
    ok=False
   jk=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=qf:
    ok=False;fn=lines
   else:
    fn=lines[:-1]
   if len(fn)!=nu:
    ok=False
   parts=[]
   for line in fn:
    if container_mode=="length_excluded":
     me=dN(line,qg)
     if me is None:
      ok=False;me=b""
     parts.append(me)
    else:
     if not line:
      ok=False
      continue
     length=line[0]-32
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     me=dN(line[1:],qg)
     if me is None:
      ok=False;me=b""
     parts.append(me[:length])
   jk=b"".join(parts)
   if container_mode=="length_excluded":
    jk=jk[:data_bytes]
  if jk!=payload:
   ok=False
  fork=jk
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gB=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gB-wlit*(t+1)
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
 elements=[];element_bases=[];mq=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mq+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mq))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kN/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kN\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pD=((0,n,"uue",data_mode,n,8*len(kO),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kP,member_name,int(perm),qg,chunk_size,
  data_bytes,nu,len(kO),encoded_chars,oT,byte_pad
  ,len(text),nu,nu,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(kO),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(kP.encode()),tuple(qf),tuple(b"end"))
 fields=(("header",len(kO)),("data_bytes",data_bytes),("chunks",
  nu),("encoded_chars",encoded_chars),("length_chars",nu)
  ,("text_bytes",len(text)))
 return{"total":total,"header":kN,"preamble":kN,
  "payload":jl,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":pD,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oT,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kN,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oT,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oT,"archive_pad_bytes":oT,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nu,encoded_chars,oT,
  space_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode()
  )),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(kO),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kO),"main_block":len
  (kO),"file_block":len(kO),"crc32":0,
  "archive_block_bytes":len(kO)+len(zero_line)+len(end_line),
  "dir_offset":len(kO),"dir_length":nu,"offsets":(len(
  kO),),"header_bytes":kO,"uue_text":text,"uue_data":
  payload,"uue_encoded":tl}
hO=(b"+-0123456789ABCDEFGHIJKLMNOPQR"
 b"STUVWXYZabcdefghijklmnopqrstuv"b"wxyz")
def dQ(data,alphabet_mode):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];ly=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    ly+=1
   if alphabet_mode=="uue":
    out.append(32+group)
   else:
    out.append(hO[group])
 return bytes(out),pad,ly
def dP(chars,alphabet_mode):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if alphabet_mode=="uue":
    group=byte-32
   elif byte in hO:
    group=hO.index(byte)
   else:
    return None
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def sO(seq,pE="644",pw="primary",line_mode="lf",
 alphabet_mode="xxe",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=ib(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,on(v))if v else 0
 if pw=="short":
  member_name="X.DAT"
 elif pw=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=pE;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pY=(data_bits+7)//8;data_bytes=dict_bytes+pY
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pY*8-data_bits)).to_bytes(pY,"big")if pY else b""
  else:
   sym=bytes(pY)
  payload=dictionary+sym;byte_pad=pY*8-data_bits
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
 kP=f"begin {perm} {member_name}";kO=kP.encode()+eol
 qf=b" "if alphabet_mode=="uue"else b"+";zero_line=qf+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 nu=len(chunks);g8=[];oT=0;zero_count=0;ms=[]
 for chunk in chunks:
  enc,pad,zeros=dQ(chunk,alphabet_mode);oT+=pad
  zero_count+=zeros;g8.append(enc)
  if container_mode=="length_excluded":
   ms.append(enc)
  else:
   if alphabet_mode=="uue":
    kT=bytes([32+len(chunk)])
   else:
    kT=hO[len(chunk):len(chunk)+1]
   ms.append(kT+enc)
 tl=b"".join(g8);encoded_chars=len(tl)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 rX=container_mode in("no_header_end","header_end_excluded")
 mP=b""if rX else kO;mQ=b""if rX else end_line
 body=b"".join(line+eol for line in ms)
 text=mP+body+zero_line+mQ
 split={"header":0 if rX else 8*len(kP),"header_lf":0 if
  rX else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*nu,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*nu,"zero_line":8*len(zero_line),
  "end_line":0 if rX else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jl=data_bits;kN=total-jl;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rX:
   if not raw.startswith(kO):
    ok=False
   raw=raw[len(kO):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  jk=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=qf:
    if alphabet_mode=="uue":
     length=raw[0]-32
    elif raw[0]in hO:
     length=hO.index(raw[0])
    else:
     length= -1
    tk=4*((length+2)//3)
    me=dP(raw[1:1+tk],alphabet_mode)
    if me is None or length<1:
     ok=False
     break
    parts.append(me[:length]);raw=raw[1+tk:]
   if raw!=qf:
    ok=False
   jk=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=qf:
    ok=False;fn=lines
   else:
    fn=lines[:-1]
   if len(fn)!=nu:
    ok=False
   parts=[]
   for line in fn:
    if container_mode=="length_excluded":
     me=dP(line,alphabet_mode)
     if me is None:
      ok=False;me=b""
     parts.append(me)
    else:
     if not line:
      ok=False
      continue
     if alphabet_mode=="uue":
      length=line[0]-32
     elif line[0]in hO:
      length=hO.index(line[0])
     else:
      length= -1
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     me=dP(line[1:],alphabet_mode)
     if me is None:
      ok=False;me=b""
     parts.append(me[:length])
   jk=b"".join(parts)
   if container_mode=="length_excluded":
    jk=jk[:data_bytes]
  if jk!=payload:
   ok=False
  fork=jk
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gB=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gB-wlit*(t+1)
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
 elements=[];element_bases=[];mq=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mq+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mq))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kN/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kN\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pD=((0,n,"xxe",data_mode,n,8*len(kO),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kP,member_name,int(perm),alphabet_mode,chunk_size,
  data_bytes,nu,len(kO),encoded_chars,oT,byte_pad
  ,len(text),nu,nu,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(kO),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(kP.encode()),tuple(qf),tuple(b"end"))
 fields=(("header",len(kO)),("data_bytes",data_bytes),("chunks",
  nu),("encoded_chars",encoded_chars),("length_chars",nu)
  ,("text_bytes",len(text)))
 return{"total":total,"header":kN,"preamble":kN,
  "payload":jl,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":pD,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oT,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kN,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oT,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oT,"archive_pad_bytes":oT,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nu,encoded_chars,oT,
  zero_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode())
  ),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(kO),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kO),"main_block":len
  (kO),"file_block":len(kO),"crc32":0,
  "archive_block_bytes":len(kO)+len(zero_line)+len(end_line),
  "dir_offset":len(kO),"dir_length":nu,"offsets":(len(
  kO),),"header_bytes":kO,"xxe_text":text,"xxe_data":
  payload,"xxe_encoded":tl,"xxe_alphabet":hO}
def io(payload,line_size,kx,container_mode):
 q3={0,10,13,61}
 if kx=="tab":
  q3=q3|{9}
 emitted=bytearray();p7=0;tp=0;line_start_escapes=0
 for byte in payload:
  c=(byte+42)%256;qR=len(emitted)%line_size==0
  m8=(qR and c in(32,46)and kx!="no_line_start")
  if container_mode=="escapes_excluded":
   emitted.append(c);p7+=1
  elif c in q3 or m8:
   emitted.append(61);emitted.append((c+64)%256);tp+=1
   if m8 and c not in q3:
    line_start_escapes+=1
  else:
   emitted.append(c);p7+=1
 return(bytes(emitted),p7,tp,line_start_escapes)
def cM(emitted,container_mode):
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
def qd(seq,line_size=128,pw="primary",line_mode="crlf",
 kx="primary",header_mode="primary",container_mode="primary",
 data_mode="wlit"):
 import binascii;seq=list(seq);n=len(seq);distinct=ib(set(seq))
 v=len(distinct);index={x:i for i,x in enumerate(distinct)}
 wlit=max(1,on(v))if v else 0
 if pw=="short":
  member_name="X.DAT"
 elif pw=="lower":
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
  pY=(data_bits+7)//8;data_bytes=dict_bytes+pY
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pY*8-data_bits)).to_bytes(pY,"big")if pY else b""
  else:
   sym=bytes(pY)
  payload=dictionary+sym;byte_pad=pY*8-data_bits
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
  kP=(f"=ybegin part=1 total=1 "f"line={line_size} size={
   data_bytes} "f"name={member_name}")
 else:
  kP=(f"=ybegin line={line_size} "f"size={data_bytes} "f"name={
   member_name}")
 kI=(f"=yend size={data_bytes} "f"crc32={crc32:08x}")
 if header_mode=="pcrc32":
  kI+=f" pcrc32={crc32:08x}"
 kO=kP.encode()+eol;kH=kI.encode()+eol
 emitted,p7,tp,line_start_escapes=io(payload,
  line_size,kx,container_mode)
 lines=[emitted[i:i+line_size]for i in range(0,len(emitted),line_size)]
 py=len(lines)
 rX=container_mode in("no_header_footer","header_footer_excluded")
 mP=b""if rX else kO
 mQ=b""if rX else kH;body=b"".join(line+eol for line in lines)
 text=mP+body+mQ
 split={"header":0 if rX else 8*len(kP),"header_crlf":0 if
  rX else 8*len(eol),"unescaped_bytes":8*p7,
  "escape_introducers":8*(tp-line_start_escapes),"escaped_bytes":8*(
  tp-line_start_escapes),"line_start_escapes":16*line_start_escapes,
  "encoded_line_crlfs":8*len(eol)*py,"footer":0 if rX else 8
  *len(kI),"footer_crlf":0 if rX else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jl=data_bits;kN=total-jl;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rX:
   if not raw.startswith(kO):
    ok=False
   if f"size={data_bytes}"not in kP:
    ok=False
   raw=raw[len(kO):]
   if not raw.endswith(kH):
    ok=False
   if f"crc32={crc32:08x}"not in kI:
    ok=False
   raw=raw[:len(raw)-len(kH)]if kH else raw
  if container_mode=="escapes_excluded":
   parts=[];pos=0;pL=len(emitted)
   while pL>0:
    take=min(line_size,pL);parts.append(raw[pos:pos+take]);pos+=take
    if raw[pos:pos+len(eol)]!=eol:
     ok=False
    pos+=len(eol);pL-=take
   if pos!=len(raw):
    ok=False
   iU=b"".join(parts)
  elif not eol:
   iU=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=py:
    ok=False
   iU=b"".join(rows)
  if iU!=emitted:
   ok=False
  jk=cM(iU,container_mode)
  if jk is None:
   ok=False;jk=b""
  if jk!=payload:
   ok=False
  if binascii.crc32(jk)&0xFFFFFFFF!=crc32:
   ok=False
  fork=jk
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gB=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gB-wlit*(t+1)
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
 elements=[];element_bases=[];mq=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mq+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mq))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kN/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kN\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pD=((0,n,"yenc",data_mode,n,8*len(kO),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kP,member_name,line_size,kx,line_size,
  data_bytes,py,len(kO),len(emitted),tp,byte_pad,len
  (text),p7,py,len(emitted),len(kH),len(
  kH),len(text),line_size,data_mode,len(kO),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"=ybegin"),tuple(str(
  line_size).encode()),tuple(kP.encode()),tuple(kI.
  encode()),tuple(b"=yend"))
 fields=(("header",len(kO)),("data_bytes",data_bytes),("lines",
  py),("emitted_bytes",len(emitted)),("escape_count",tp),(
  "text_bytes",len(text)))
 return{"total":total,"header":kN,"preamble":kN,
  "payload":jl,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pD,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*tp,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,
  "archive_blocks":2,"fixed":kN,"covering_counts":Counter(seq),
  "covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+tp,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+tp,"archive_pad_bytes":tp,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(py,len(emitted),tp,
  line_start_escapes),"trailer_hex":(tuple(kH),tuple(member_name
  .encode())),"magic":("=ybegin",),"namesize":len(member_name),"mode":
  line_size,"header_name_padded":len(kO),"trailer_padded":0,
  "member_name":member_name,"end_magic":(0,len(member_name),0),"fields":
  fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":
  total if ok else 0,"trailing":0,"header_block":len(kO),
  "main_block":len(kO),"file_block":len(kO),"crc32":
  crc32,"archive_block_bytes":len(kO)+len(kH),
  "dir_offset":len(kO),"dir_length":py,"offsets":(len(
  kO),),"header_bytes":kO,"yenc_text":text,"yenc_data":
  payload,"yenc_emitted":emitted,"yenc_crc32":crc32}
qr=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789+/")
qt=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789-_")
def fX(payload,alphabet_mode,jj,container_mode):
 alphabet=qt if alphabet_mode=="urlsafe"else qr;chars=[]
 for i in range(0,len(payload),3):
  group=payload[i:i+3];value=int.from_bytes(group.ljust(3,b"\x00"),"big")
  take=len(group)+1
  for shift in(18,12,6,0)[:take]:
   chars.append(alphabet[(value>>shift)&63])
 mr=len(chars);nA=(-mr)%4
 if jj=="none"or container_mode=="padding_excluded":
  pA=0
 else:
  pA=nA
 tl=("".join(chars)+"="*pA).encode()
 return tl,mr,pA
def b8(tl,alphabet_mode):
 alphabet=qt if alphabet_mode=="urlsafe"else qr
 try:
  text=tl.decode("ascii")
 except Exception:
  return None
 sB=text.rstrip("=");pA=len(text)-len(sB)
 if pA>2 or"="in sB:
  return None
 if pA and len(text)%4:
  return None
 if len(sB)%4==1:
  return None
 if any(c not in alphabet for c in sB):
  return None
 padded=sB+"="*((-len(sB))%4);out=bytearray()
 for i in range(0,len(padded),4):
  group=padded[i:i+4];value=0
  for c in group:
   value=(value<<6)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(3,"big");take=3-group.count("=");out+=raw[:take]
 return bytes(out)
def j8(seq,line_size=64,alphabet_mode="primary",jj=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ib(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,on(v))if v else 0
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
  pY=(data_bits+7)//8;data_bytes=dict_bytes+pY
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pY*8-data_bits)).to_bytes(pY,"big")if pY else b""
  else:
   sym=bytes(pY)
  payload=dictionary+sym;byte_pad=pY*8-data_bits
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
  kP=(f"-----begin {member_name}-----")
  kI=(f"-----end {member_name}-----")
 else:
  kP=(f"-----BEGIN {member_name}-----")
  kI=(f"-----END {member_name}-----")
 kO=kP.encode()+eol;kH=kI.encode()+eol
 tl,mr,pA=fX(payload,alphabet_mode,
  jj,container_mode)
 if line_size:
  lines=[tl[i:i+line_size]for i in range(0,len(tl),line_size)]
 else:
  lines=[tl]if tl else[]
 py=len(lines)
 rX=container_mode in("no_header_footer","header_footer_excluded")
 mP=b""if rX else kO
 mQ=b""if rX else kH;body=b"".join(line+eol for line in lines)
 text=mP+body+mQ
 split={"header":0 if rX else 8*len(kP),"header_crlf":0 if
  rX else 8*len(eol),"encoded_data_chars":8*mr,
  "padding_chars":8*pA,"encoded_line_crlfs":8*len(eol)*py,
  "footer":0 if rX else 8*len(kI),"footer_crlf":0 if
  rX else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jl=data_bits;kN=total-jl;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rX:
   if not raw.startswith(kO):
    ok=False
   raw=raw[len(kO):]
   if not raw.endswith(kH):
    ok=False
   raw=raw[:len(raw)-len(kH)]if kH else raw
  if not eol:
   iV=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=py:
    ok=False
   iV=b"".join(rows)
  if iV!=tl:
   ok=False
  jk=b8(iV,alphabet_mode)
  if jk is None:
   ok=False;jk=b""
  if jk!=payload:
   ok=False
  if len(jk)!=data_bytes:
   ok=False
  fork=jk
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gB=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gB-wlit*(t+1)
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
 elements=[];element_bases=[];mq=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mq+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mq))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kN/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kN\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pD=((0,n,"base64",data_mode,n,8*len(kO),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kP,member_name,line_size,alphabet_mode,line_size,
  data_bytes,py,len(kO),len(tl),pA,byte_pad,
  len(text),mr,py,len(tl),len(kH),len(
  kH),len(text),line_size,data_mode,len(kO),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kP.encode()),tuple(kI.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kO)),("data_bytes",data_bytes),("lines",
  py),("encoded_chars",len(tl)),("padding_count",pA),(
  "text_bytes",len(text)))
 return{"total":total,"header":kN,"preamble":kN,
  "payload":jl,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pD,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pA,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kN,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pA,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pA,"archive_pad_bytes":pA,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(py,len(tl),pA,mr)
  ,"trailer_hex":(tuple(kH),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kO),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kO),"main_block":len
  (kO),"file_block":len(kO),"archive_block_bytes":len(
  kO)+len(kH),"dir_offset":len(kO),
  "dir_length":py,"offsets":(len(kO),),"header_bytes":
  kO,"base64_text":text,"base64_data":payload,"base64_encoded":
  tl}
qo=("ABCDEFGHIJKLMNOPQRSTUVWXYZ234567")
qm=("0123456789ABCDEFGHIJKLMNOPQRSTUV")
n3={0:0,1:2,2:4,3:5,4:7,5:8}
qn={0:0,2:6,4:4,5:3,7:1}
def fT(payload,alphabet_mode,jj,container_mode):
 alphabet=qm if alphabet_mode=="hex"else qo;chars=[]
 for i in range(0,len(payload),5):
  group=payload[i:i+5];value=int.from_bytes(group.ljust(5,b"\x00"),"big")
  take=n3[len(group)]
  for shift in(35,30,25,20,15,10,5,0)[:take]:
   chars.append(alphabet[(value>>shift)&31])
 mr=len(chars);nA=(-mr)%8
 if jj=="none"or container_mode=="padding_excluded":
  pA=0
 else:
  pA=nA
 tl=("".join(chars)+"="*pA).encode()
 return tl,mr,pA
def b4(tl,alphabet_mode):
 alphabet=qm if alphabet_mode=="hex"else qo
 try:
  text=tl.decode("ascii").upper()
 except Exception:
  return None
 sB=text.rstrip("=");pA=len(text)-len(sB)
 if"="in sB:
  return None
 rem=len(sB)%8
 if rem not in qn:
  return None
 if pA and(len(text)%8 or pA!=qn[rem]):
  return None
 if any(c not in alphabet for c in sB):
  return None
 padded=sB+"="*((-len(sB))%8);out=bytearray()
 for i in range(0,len(padded),8):
  group=padded[i:i+8];value=0
  for c in group:
   value=(value<<5)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(5,"big");take=(8-group.count("="))*5//8;out+=raw[:take]
 return bytes(out)
def j4(seq,line_size=64,alphabet_mode="primary",jj=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ib(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,on(v))if v else 0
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
  pY=(data_bits+7)//8;data_bytes=dict_bytes+pY
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pY*8-data_bits)).to_bytes(pY,"big")if pY else b""
  else:
   sym=bytes(pY)
  payload=dictionary+sym;byte_pad=pY*8-data_bits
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
  kP=(f"-----begin {member_name}-----")
  kI=(f"-----end {member_name}-----")
 else:
  kP=(f"-----BEGIN {member_name}-----")
  kI=(f"-----END {member_name}-----")
 kO=kP.encode()+eol;kH=kI.encode()+eol
 tl,mr,pA=fT(payload,alphabet_mode,
  jj,container_mode)
 if label_mode=="lower_encoded":
  tl=tl.lower()
 if line_size:
  lines=[tl[i:i+line_size]for i in range(0,len(tl),line_size)]
 else:
  lines=[tl]if tl else[]
 py=len(lines)
 rX=container_mode in("no_header_footer","header_footer_excluded")
 mP=b""if rX else kO
 mQ=b""if rX else kH;body=b"".join(line+eol for line in lines)
 text=mP+body+mQ
 split={"header":0 if rX else 8*len(kP),"header_crlf":0 if
  rX else 8*len(eol),"encoded_data_chars":8*mr,
  "padding_chars":8*pA,"encoded_line_crlfs":8*len(eol)*py,
  "footer":0 if rX else 8*len(kI),"footer_crlf":0 if
  rX else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jl=data_bits;kN=total-jl;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rX:
   if not raw.startswith(kO):
    ok=False
   raw=raw[len(kO):]
   if not raw.endswith(kH):
    ok=False
   raw=raw[:len(raw)-len(kH)]if kH else raw
  if not eol:
   iV=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=py:
    ok=False
   iV=b"".join(rows)
  if iV!=tl:
   ok=False
  jk=b4(iV,alphabet_mode)
  if jk is None:
   ok=False;jk=b""
  if jk!=payload:
   ok=False
  if len(jk)!=data_bytes:
   ok=False
  fork=jk
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gB=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gB-wlit*(t+1)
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
 elements=[];element_bases=[];mq=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mq+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mq))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kN/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kN\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pD=((0,n,"base32",data_mode,n,8*len(kO),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kP,member_name,line_size,alphabet_mode,line_size,
  data_bytes,py,len(kO),len(tl),pA,byte_pad,
  len(text),mr,py,len(tl),len(kH),len(
  kH),len(text),line_size,data_mode,len(kO),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kP.encode()),tuple(kI.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kO)),("data_bytes",data_bytes),("lines",
  py),("encoded_chars",len(tl)),("padding_count",pA),(
  "text_bytes",len(text)))
 return{"total":total,"header":kN,"preamble":kN,
  "payload":jl,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pD,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pA,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kN,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pA,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pA,"archive_pad_bytes":pA,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(py,len(tl),pA,mr)
  ,"trailer_hex":(tuple(kH),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kO),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kO),"main_block":len
  (kO),"file_block":len(kO),"archive_block_bytes":len(
  kO)+len(kH),"dir_offset":len(kO),
  "dir_length":py,"offsets":(len(kO),),"header_bytes":
  kO,"base32_text":text,"base32_data":payload,"base32_encoded":
  tl}
_B16="0123456789ABCDEF"
lA="0123456789abcdef"
def fS(payload,alphabet_mode,jj,container_mode):
 pairs=[_B16[b>>4]+_B16[b&15]for b in payload]
 if alphabet_mode=="lower":
  tl="".join(p.lower()for p in pairs)
 elif alphabet_mode=="space":
  tl=" ".join(pairs)
 elif alphabet_mode=="colon":
  tl=":".join(pairs)
 elif alphabet_mode=="0x":
  tl="".join("0x"+p for p in pairs)
 else:
  tl="".join(pairs)
 raw=tl.encode()
 return raw,len(raw),0
def b3(tl,alphabet_mode):
 try:
  text=tl.decode("ascii")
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
 alphabet=lA if alphabet_mode=="lower"else _B16
 if len(text)%2:
  return None
 if any(c not in alphabet for c in text):
  return None
 return bytes(int(text[i:i+2],16)for i in range(0,len(text),2))
def j3(seq,line_size=64,alphabet_mode="primary",jj=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ib(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,on(v))if v else 0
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
  pY=(data_bits+7)//8;data_bytes=dict_bytes+pY
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pY*8-data_bits)).to_bytes(pY,"big")if pY else b""
  else:
   sym=bytes(pY)
  payload=dictionary+sym;byte_pad=pY*8-data_bits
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
  kP=(f"-----begin {member_name}-----")
  kI=(f"-----end {member_name}-----")
 else:
  kP=(f"-----BEGIN {member_name}-----")
  kI=(f"-----END {member_name}-----")
 kO=kP.encode()+eol;kH=kI.encode()+eol
 tl,mr,pA=fS(payload,alphabet_mode,
  jj,container_mode)
 if line_size:
  lines=[tl[i:i+line_size]for i in range(0,len(tl),line_size)]
 else:
  lines=[tl]if tl else[]
 py=len(lines)
 rX=container_mode in("no_header_footer","header_footer_excluded")
 mP=b""if rX else kO
 mQ=b""if rX else kH;body=b"".join(line+eol for line in lines)
 text=mP+body+mQ
 split={"header":0 if rX else 8*len(kP),"header_crlf":0 if
  rX else 8*len(eol),"encoded_data_chars":8*mr,
  "padding_chars":8*pA,"encoded_line_crlfs":8*len(eol)*py,
  "footer":0 if rX else 8*len(kI),"footer_crlf":0 if
  rX else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jl=data_bits;kN=total-jl;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rX:
   if not raw.startswith(kO):
    ok=False
   raw=raw[len(kO):]
   if not raw.endswith(kH):
    ok=False
   raw=raw[:len(raw)-len(kH)]if kH else raw
  if not eol:
   iV=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=py:
    ok=False
   iV=b"".join(rows)
  if iV!=tl:
   ok=False
  jk=b3(iV,alphabet_mode)
  if jk is None:
   ok=False;jk=b""
  if jk!=payload:
   ok=False
  if len(jk)!=data_bytes:
   ok=False
  fork=jk
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gB=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gB-wlit*(t+1)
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
 elements=[];element_bases=[];mq=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mq+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mq))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kN/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kN\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pD=((0,n,"base16",data_mode,n,8*len(kO),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kP,member_name,line_size,alphabet_mode,line_size,
  data_bytes,py,len(kO),len(tl),pA,byte_pad,
  len(text),mr,py,len(tl),len(kH),len(
  kH),len(text),line_size,data_mode,len(kO),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kP.encode()),tuple(kI.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kO)),("data_bytes",data_bytes),("lines",
  py),("encoded_chars",len(tl)),("padding_count",pA),(
  "text_bytes",len(text)))
 return{"total":total,"header":kN,"preamble":kN,
  "payload":jl,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pD,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pA,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kN,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pA,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pA,"archive_pad_bytes":pA,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(py,len(tl),pA,mr)
  ,"trailer_hex":(tuple(kH),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kO),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kO),"main_block":len
  (kO),"file_block":len(kO),"archive_block_bytes":len(
  kO)+len(kH),"dir_offset":len(kO),
  "dir_length":py,"offsets":(len(kO),),"header_bytes":
  kO,"base16_text":text,"base16_data":payload,"base16_encoded":
  tl}
def fZ(payload,alphabet_mode):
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
def fY(payload,alphabet_mode,jj,container_mode):
 groups=fZ(payload,alphabet_mode)
 if alphabet_mode=="space":
  tl=b" ".join(groups)
 else:
  tl=b"".join(groups)
 return tl,len(tl),0
def b9(tl,alphabet_mode):
 try:
  text=tl.decode("ascii")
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
   if fZ(raw,"primary")[0].decode()!=group:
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
def j9(seq,line_size=64,alphabet_mode="primary",jj=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ib(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,on(v))if v else 0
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
  pY=(data_bits+7)//8;data_bytes=dict_bytes+pY
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pY*8-data_bits)).to_bytes(pY,"big")if pY else b""
  else:
   sym=bytes(pY)
  payload=dictionary+sym;byte_pad=pY*8-data_bits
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
  kP=(f"-----begin {member_name}-----")
  kI=(f"-----end {member_name}-----")
 else:
  kP=(f"-----BEGIN {member_name}-----")
  kI=(f"-----END {member_name}-----")
 if alphabet_mode=="adobe":
  kP="<~";kI="~>"
 kO=kP.encode()+eol;kH=kI.encode()+eol
 tl,mr,pA=fY(payload,alphabet_mode,
  jj,container_mode)
 if line_size:
  lines=[tl[i:i+line_size]for i in range(0,len(tl),line_size)]
 else:
  lines=[tl]if tl else[]
 py=len(lines)
 rX=container_mode in("no_header_footer","header_footer_excluded")
 mP=b""if rX else kO
 mQ=b""if rX else kH;body=b"".join(line+eol for line in lines)
 text=mP+body+mQ
 split={"header":0 if rX else 8*len(kP),"header_crlf":0 if
  rX else 8*len(eol),"encoded_data_chars":8*mr,
  "padding_chars":8*pA,"encoded_line_crlfs":8*len(eol)*py,
  "footer":0 if rX else 8*len(kI),"footer_crlf":0 if
  rX else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jl=data_bits;kN=total-jl;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rX:
   if not raw.startswith(kO):
    ok=False
   raw=raw[len(kO):]
   if not raw.endswith(kH):
    ok=False
   raw=raw[:len(raw)-len(kH)]if kH else raw
  if not eol:
   iV=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=py:
    ok=False
   iV=b"".join(rows)
  if iV!=tl:
   ok=False
  jk=b9(iV,alphabet_mode)
  if jk is None:
   ok=False;jk=b""
  if jk!=payload:
   ok=False
  if len(jk)!=data_bytes:
   ok=False
  fork=jk
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gB=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gB-wlit*(t+1)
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
 elements=[];element_bases=[];mq=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mq+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mq))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kN/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kN\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pD=((0,n,"base85",data_mode,n,8*len(kO),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kP,member_name,line_size,alphabet_mode,line_size,
  data_bytes,py,len(kO),len(tl),pA,byte_pad,
  len(text),mr,py,len(tl),len(kH),len(
  kH),len(text),line_size,data_mode,len(kO),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kP.encode()),tuple(kI.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kO)),("data_bytes",data_bytes),("lines",
  py),("encoded_chars",len(tl)),("padding_count",pA),(
  "text_bytes",len(text)))
 return{"total":total,"header":kN,"preamble":kN,
  "payload":jl,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pD,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pA,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kN,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pA,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pA,"archive_pad_bytes":pA,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(py,len(tl),pA,mr)
  ,"trailer_hex":(tuple(kH),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kO),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kO),"main_block":len
  (kO),"file_block":len(kO),"archive_block_bytes":len(
  kO)+len(kH),"dir_offset":len(kO),
  "dir_length":py,"offsets":(len(kO),),"header_bytes":
  kO,"base85_text":text,"base85_data":payload,"base85_encoded":
  tl}
qp=("123456789ABCDEFGHJKLMNPQRSTUVWXYZ""abcdefghijkmnopqrstuvwxyz")
jG=("123456789abcdefghijkmnopqrstuvwxyz"
 "ABCDEFGHJKLMNPQRSTUVWXYZ")
jH=("rpshnaf39wBUDNEGHJKLM4PQRST7VWXYZ2bcde"
 "Cg65jkm8oFqi1tuvAxyz")
def ek(alphabet_mode):
 if alphabet_mode=="flickr":
  return jG
 if alphabet_mode=="ripple":
  return jH
 return qp
def fV(payload,alphabet_mode,jj,container_mode):
 alpha=ek(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,58);digits.append(alpha[rem])
 lm="".join(reversed(digits));tl=alpha[0]*zeros+lm
 if alphabet_mode=="space":
  groups=[tl[i:i+8]for i in range(0,len(tl),8)];tl=" ".join(groups)
 raw=tl.encode()
 return raw,len(raw)-zeros,zeros
def b6(tl,alphabet_mode):
 try:
  text=tl.decode("ascii")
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
 alpha=ek(alphabet_mode)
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
def j6(seq,line_size=64,alphabet_mode="primary",jj=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ib(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,on(v))if v else 0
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
  pY=(data_bits+7)//8;data_bytes=dict_bytes+pY
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pY*8-data_bits)).to_bytes(pY,"big")if pY else b""
  else:
   sym=bytes(pY)
  payload=dictionary+sym;byte_pad=pY*8-data_bits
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
  kP=(f"-----begin {member_name}-----")
  kI=(f"-----end {member_name}-----")
 else:
  kP=(f"-----BEGIN {member_name}-----")
  kI=(f"-----END {member_name}-----")
 kO=kP.encode()+eol;kH=kI.encode()+eol
 tl,mr,pA=fV(payload,alphabet_mode,
  jj,container_mode)
 if line_size:
  lines=[tl[i:i+line_size]for i in range(0,len(tl),line_size)]
 else:
  lines=[tl]if tl else[]
 py=len(lines)
 rX=container_mode in("no_header_footer","header_footer_excluded")
 mP=b""if rX else kO
 mQ=b""if rX else kH;body=b"".join(line+eol for line in lines)
 text=mP+body+mQ
 split={"header":0 if rX else 8*len(kP),"header_crlf":0 if
  rX else 8*len(eol),"encoded_data_chars":8*mr,
  "padding_chars":8*pA,"encoded_line_crlfs":8*len(eol)*py,
  "footer":0 if rX else 8*len(kI),"footer_crlf":0 if
  rX else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jl=data_bits;kN=total-jl;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rX:
   if not raw.startswith(kO):
    ok=False
   raw=raw[len(kO):]
   if not raw.endswith(kH):
    ok=False
   raw=raw[:len(raw)-len(kH)]if kH else raw
  if not eol:
   iV=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=py:
    ok=False
   iV=b"".join(rows)
  if iV!=tl:
   ok=False
  jk=b6(iV,alphabet_mode)
  if jk is None:
   ok=False;jk=b""
  if jk!=payload:
   ok=False
  if len(jk)!=data_bytes:
   ok=False
  fork=jk
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gB=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gB-wlit*(t+1)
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
 elements=[];element_bases=[];mq=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mq+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mq))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kN/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kN\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pD=((0,n,"base58",data_mode,n,8*len(kO),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kP,member_name,line_size,alphabet_mode,line_size,
  data_bytes,py,len(kO),len(tl),pA,byte_pad,
  len(text),mr,py,len(tl),len(kH),len(
  kH),len(text),line_size,data_mode,len(kO),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kP.encode()),tuple(kI.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kO)),("data_bytes",data_bytes),("lines",
  py),("encoded_chars",len(tl)),("padding_count",pA),(
  "text_bytes",len(text)))
 return{"total":total,"header":kN,"preamble":kN,
  "payload":jl,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pD,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pA,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kN,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pA,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pA,"archive_pad_bytes":pA,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(py,len(tl),pA,mr)
  ,"trailer_hex":(tuple(kH),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kO),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kO),"main_block":len
  (kO),"file_block":len(kO),"archive_block_bytes":len(
  kO)+len(kH),"dir_offset":len(kO),
  "dir_length":py,"offsets":(len(kO),),"header_bytes":
  kO,"base58_text":text,"base58_data":payload,"base58_encoded":
  tl}
hQ=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz")
lD=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789")
lC=("abcdefghijklmnopqrstuvwxyz"
 "ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789")
def el(alphabet_mode):
 if alphabet_mode=="upper":
  return lD
 if alphabet_mode=="lower":
  return lC
 return hQ
def fW(payload,alphabet_mode,jj,container_mode):
 alpha=el(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,62);digits.append(alpha[rem])
 lm="".join(reversed(digits));tl=alpha[0]*zeros+lm
 if alphabet_mode=="space":
  groups=[tl[i:i+8]for i in range(0,len(tl),8)];tl=" ".join(groups)
 raw=tl.encode()
 return raw,len(raw)-zeros,zeros
def b7(tl,alphabet_mode):
 try:
  text=tl.decode("ascii")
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
 alpha=el(alphabet_mode)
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
def j7(seq,line_size=64,alphabet_mode="primary",jj=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ib(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,on(v))if v else 0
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
  pY=(data_bits+7)//8;data_bytes=dict_bytes+pY
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pY*8-data_bits)).to_bytes(pY,"big")if pY else b""
  else:
   sym=bytes(pY)
  payload=dictionary+sym;byte_pad=pY*8-data_bits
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
  kP=(f"-----begin {member_name}-----")
  kI=(f"-----end {member_name}-----")
 else:
  kP=(f"-----BEGIN {member_name}-----")
  kI=(f"-----END {member_name}-----")
 kO=kP.encode()+eol;kH=kI.encode()+eol
 tl,mr,pA=fW(payload,alphabet_mode,
  jj,container_mode)
 if line_size:
  lines=[tl[i:i+line_size]for i in range(0,len(tl),line_size)]
 else:
  lines=[tl]if tl else[]
 py=len(lines)
 rX=container_mode in("no_header_footer","header_footer_excluded")
 mP=b""if rX else kO
 mQ=b""if rX else kH;body=b"".join(line+eol for line in lines)
 text=mP+body+mQ
 split={"header":0 if rX else 8*len(kP),"header_crlf":0 if
  rX else 8*len(eol),"encoded_data_chars":8*mr,
  "padding_chars":8*pA,"encoded_line_crlfs":8*len(eol)*py,
  "footer":0 if rX else 8*len(kI),"footer_crlf":0 if
  rX else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jl=data_bits;kN=total-jl;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rX:
   if not raw.startswith(kO):
    ok=False
   raw=raw[len(kO):]
   if not raw.endswith(kH):
    ok=False
   raw=raw[:len(raw)-len(kH)]if kH else raw
  if not eol:
   iV=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=py:
    ok=False
   iV=b"".join(rows)
  if iV!=tl:
   ok=False
  jk=b7(iV,alphabet_mode)
  if jk is None:
   ok=False;jk=b""
  if jk!=payload:
   ok=False
  if len(jk)!=data_bytes:
   ok=False
  fork=jk
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gB=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gB-wlit*(t+1)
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
 elements=[];element_bases=[];mq=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mq+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mq))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kN/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kN\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pD=((0,n,"base62",data_mode,n,8*len(kO),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kP,member_name,line_size,alphabet_mode,line_size,
  data_bytes,py,len(kO),len(tl),pA,byte_pad,
  len(text),mr,py,len(tl),len(kH),len(
  kH),len(text),line_size,data_mode,len(kO),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kP.encode()),tuple(kI.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kO)),("data_bytes",data_bytes),("lines",
  py),("encoded_chars",len(tl)),("padding_count",pA),(
  "text_bytes",len(text)))
 return{"total":total,"header":kN,"preamble":kN,
  "payload":jl,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pD,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pA,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kN,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pA,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pA,"archive_pad_bytes":pA,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(py,len(tl),pA,mr)
  ,"trailer_hex":(tuple(kH),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kO),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kO),"main_block":len
  (kO),"file_block":len(kO),"archive_block_bytes":len(
  kO)+len(kH),"dir_offset":len(kO),
  "dir_length":py,"offsets":(len(kO),),"header_bytes":
  kO,"base62_text":text,"base62_data":payload,"base62_encoded":
  tl}
lB=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"" $%*+-./:")
def fU(payload,alphabet_mode,jj,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 chars=[];i=0
 while i+1<len(data):
  value=data[i]*256+data[i+1];digits=[value%45,(value//45)%45,value//2025]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(lB[d]for d in digits);i+=2
 mR=len(chars);ju=0
 if i<len(data):
  digits=[data[i]%45,data[i]//45]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(lB[d]for d in digits);ju=2
 tl="".join(chars)
 if alphabet_mode=="space":
  groups=[tl[j:j+8]for j in range(0,len(tl),8)];tl=" ".join(groups)
  if groups:
   mR+=len(groups)-1
 raw=tl.encode()
 return raw,mR,ju
def b5(tl,alphabet_mode):
 try:
  text=tl.decode("ascii")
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
 if any(c not in lB for c in text):
  return None
 if len(text)%3==1:
  return None
 idx=[lB.index(c)for c in text];raw=bytearray()
 ro=len(idx)-(2 if len(idx)%3==2 else 0)
 for j in range(0,ro,3):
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
def j5(seq,line_size=64,alphabet_mode="primary",jj=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ib(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,on(v))if v else 0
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
  pY=(data_bits+7)//8;data_bytes=dict_bytes+pY
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pY*8-data_bits)).to_bytes(pY,"big")if pY else b""
  else:
   sym=bytes(pY)
  payload=dictionary+sym;byte_pad=pY*8-data_bits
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
  kP=(f"-----begin {member_name}-----")
  kI=(f"-----end {member_name}-----")
 else:
  kP=(f"-----BEGIN {member_name}-----")
  kI=(f"-----END {member_name}-----")
 kO=kP.encode()+eol;kH=kI.encode()+eol
 tl,mr,pA=fU(payload,alphabet_mode,
  jj,container_mode)
 if line_size:
  lines=[tl[i:i+line_size]for i in range(0,len(tl),line_size)]
 else:
  lines=[tl]if tl else[]
 py=len(lines)
 rX=container_mode in("no_header_footer","header_footer_excluded")
 mP=b""if rX else kO
 mQ=b""if rX else kH;body=b"".join(line+eol for line in lines)
 text=mP+body+mQ
 split={"header":0 if rX else 8*len(kP),"header_crlf":0 if
  rX else 8*len(eol),"full_pair_chars":8*mr,
  "final_single_byte_chars":8*pA,"encoded_line_crlfs":8*len(eol)*
  py,"footer":0 if rX else 8*len(kI),"footer_crlf":
  0 if rX else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jl=data_bits;kN=total-jl;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rX:
   if not raw.startswith(kO):
    ok=False
   raw=raw[len(kO):]
   if not raw.endswith(kH):
    ok=False
   raw=raw[:len(raw)-len(kH)]if kH else raw
  if not eol:
   iV=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=py:
    ok=False
   iV=b"".join(rows)
  if iV!=tl:
   ok=False
  jk=b5(iV,alphabet_mode)
  if jk is None:
   ok=False;jk=b""
  if jk!=payload:
   ok=False
  if len(jk)!=data_bytes:
   ok=False
  fork=jk
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gB=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gB-wlit*(t+1)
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
 elements=[];element_bases=[];mq=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mq+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mq))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kN/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kN\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pD=((0,n,"base45",data_mode,n,8*len(kO),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kP,member_name,line_size,alphabet_mode,line_size,
  data_bytes,py,len(kO),len(tl),pA,byte_pad,
  len(text),mr,py,tl.count(b" "),len(kH),len
  (kH),len(text),line_size,data_mode,len(kO),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kP.encode()),tuple(kI.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kO)),("data_bytes",data_bytes),("lines",
  py),("encoded_chars",len(tl)),("final_single_byte_chars",
  pA),("space_chars",tl.count(b" ")),("text_bytes",len(text))
  )
 return{"total":total,"header":kN,"preamble":kN,
  "payload":jl,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pD,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pA,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kN,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pA,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pA,"archive_pad_bytes":pA,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(py,len(tl),pA,mr)
  ,"trailer_hex":(tuple(kH),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kO),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kO),"main_block":len
  (kO),"file_block":len(kO),"archive_block_bytes":len(
  kO)+len(kH),"dir_offset":len(kO),
  "dir_length":py,"offsets":(len(kO),),"header_bytes":
  kO,"base45_text":text,"space_chars":tl.count(b" "),
  "base45_data":payload,"base45_encoded":tl}
lH=("0123456789abcdefghijklmnopqrstu"
 "vwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ"".-:+=^!/*?&<>()[]{}@%$#")
def jX(payload,alphabet_mode,jj,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 pA=(-len(data))%4;padded=data+bytes(pA);chars=[]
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
  chars.extend(lH[d]for d in digits)
 tl="".join(chars)
 if alphabet_mode=="space":
  groups=[tl[j:j+8]for j in range(0,len(tl),8)];tl=" ".join(groups)
 raw=tl.encode()
 return raw,len(raw),pA
def c6(tl,alphabet_mode):
 try:
  text=tl.decode("ascii")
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
 if any(c not in lH for c in text):
  return None
 if len(text)%5!=0:
  return None
 idx=[lH.index(c)for c in text];raw=bytearray()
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
def sQ(seq,line_size=64,alphabet_mode="primary",jj=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ib(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,on(v))if v else 0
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
  pY=(data_bits+7)//8;data_bytes=dict_bytes+pY
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pY*8-data_bits)).to_bytes(pY,"big")if pY else b""
  else:
   sym=bytes(pY)
  payload=dictionary+sym;byte_pad=pY*8-data_bits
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
  kP=(f"-----begin {member_name}-----")
  kI=(f"-----end {member_name}-----")
 else:
  kP=(f"-----BEGIN {member_name}-----")
  kI=(f"-----END {member_name}-----")
 kO=kP.encode()+eol;kH=kI.encode()+eol
 tl,mr,pA=jX(payload,alphabet_mode,
  jj,container_mode)
 if line_size:
  lines=[tl[i:i+line_size]for i in range(0,len(tl),line_size)]
 else:
  lines=[tl]if tl else[]
 py=len(lines)
 rX=container_mode in("no_header_footer","header_footer_excluded")
 mP=b""if rX else kO
 mQ=b""if rX else kH;body=b"".join(line+eol for line in lines)
 text=mP+body+mQ
 split={"header":0 if rX else 8*len(kP),"header_crlf":0 if
  rX else 8*len(eol),"encoded_chars":8*mr,
  "encoded_line_crlfs":8*len(eol)*py,"footer":0 if rX else 8
  *len(kI),"footer_crlf":0 if rX else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jl=data_bits;kN=total-jl;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rX:
   if not raw.startswith(kO):
    ok=False
   raw=raw[len(kO):]
   if not raw.endswith(kH):
    ok=False
   raw=raw[:len(raw)-len(kH)]if kH else raw
  if not eol:
   iV=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=py:
    ok=False
   iV=b"".join(rows)
  if iV!=tl:
   ok=False
  jk=c6(iV,alphabet_mode)
  if jk is None:
   ok=False;jk=b""
  mD=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jk)<mD:
   ok=False
  if any(jk[mD:]):
   ok=False
  jk=jk[:mD]
  if alphabet_mode=="check":
   if len(jk)<4:
    ok=False;jk=b""
   else:
    body,chk=(jk[:-4],jk[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jk=body
  if jk!=payload:
   ok=False
  if len(jk)!=data_bytes:
   ok=False
  fork=jk
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gB=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gB-wlit*(t+1)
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
 elements=[];element_bases=[];mq=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mq+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mq))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kN/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kN\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pD=((0,n,"z85",data_mode,n,8*len(kO),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kP,member_name,line_size,alphabet_mode,line_size,
  data_bytes,py,len(kO),len(tl),pA,byte_pad,
  len(text),mr,py,tl.count(b" "),len(kH),len
  (kH),len(text),line_size,data_mode,len(kO),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kP.encode()),tuple(kI.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kO)),("data_bytes",data_bytes),("lines",
  py),("encoded_chars",len(tl)),("zero_pad_bytes",pA),
  ("space_chars",tl.count(b" ")),("text_bytes",len(text)))
 return{"total":total,"header":kN,"preamble":kN,
  "payload":jl,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pD,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pA,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kN,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pA,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pA,"archive_pad_bytes":pA,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(py,len(tl),pA,mr)
  ,"trailer_hex":(tuple(kH),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kO),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kO),"main_block":len
  (kO),"file_block":len(kO),"archive_block_bytes":len(
  kO)+len(kH),"dir_offset":len(kO),
  "dir_length":py,"offsets":(len(kO),),"header_bytes":
  kO,"z85_text":text,"space_chars":tl.count(b" "),
  "z85_data":payload,"z85_encoded":tl}
gH=("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789!#$%&()*+,./:;<=>?""@[]^_`{|}~\"")
def gK(mode):
 if mode=="rev_alpha":
  return gH[::-1]
 return gH
def df(data,mode):
 alpha=gK(mode);b=0;n=0;c13=0;c14=0;pairs=0;chars=[]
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
def f0(payload,alphabet_mode,jj,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 tl,stats=df(data,alphabet_mode)
 if alphabet_mode=="space":
  groups=[tl[j:j+8]for j in range(0,len(tl),8)];tl=" ".join(groups)
 raw=tl.encode()
 return raw,len(raw),stats
def ca(tl,alphabet_mode):
 try:
  text=tl.decode("ascii")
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
 alpha=gK(alphabet_mode)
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
 back=bytes(raw);again,_stats=df(back,alphabet_mode)
 if again!=text:
  return None
 return back
def ka(seq,line_size=64,alphabet_mode="primary",jj=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ib(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,on(v))if v else 0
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
  pY=(data_bits+7)//8;data_bytes=dict_bytes+pY
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pY*8-data_bits)).to_bytes(pY,"big")if pY else b""
  else:
   sym=bytes(pY)
  payload=dictionary+sym;byte_pad=pY*8-data_bits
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
  kP=(f"-----begin {member_name}-----")
  kI=(f"-----end {member_name}-----")
 else:
  kP=(f"-----BEGIN {member_name}-----")
  kI=(f"-----END {member_name}-----")
 kO=kP.encode()+eol;kH=kI.encode()+eol
 tl,mr,stats=f0(payload,alphabet_mode,
  jj,container_mode)
 (s4,s5,pair_count,final_n,final_b,pA)=stats
 if line_size:
  lines=[tl[i:i+line_size]for i in range(0,len(tl),line_size)]
 else:
  lines=[tl]if tl else[]
 py=len(lines)
 rX=container_mode in("no_header_footer","header_footer_excluded")
 mP=b""if rX else kO
 mQ=b""if rX else kH;body=b"".join(line+eol for line in lines)
 text=mP+body+mQ
 split={"header":0 if rX else 8*len(kP),"header_crlf":0 if
  rX else 8*len(eol),"encoded_chars":8*mr,
  "encoded_line_crlfs":8*len(eol)*py,"footer":0 if rX else 8
  *len(kI),"footer_crlf":0 if rX else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jl=data_bits;kN=total-jl;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rX:
   if not raw.startswith(kO):
    ok=False
   raw=raw[len(kO):]
   if not raw.endswith(kH):
    ok=False
   raw=raw[:len(raw)-len(kH)]if kH else raw
  if not eol:
   iV=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=py:
    ok=False
   iV=b"".join(rows)
  if iV!=tl:
   ok=False
  jk=ca(iV,alphabet_mode)
  if jk is None:
   ok=False;jk=b""
  mD=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jk)!=mD:
   ok=False
  if alphabet_mode=="check":
   if len(jk)<4:
    ok=False;jk=b""
   else:
    body,chk=(jk[:-4],jk[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jk=body
  if jk!=payload:
   ok=False
  if len(jk)!=data_bytes:
   ok=False
  fork=jk
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gB=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gB-wlit*(t+1)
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
 elements=[];element_bases=[];mq=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mq+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mq))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kN/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kN\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pD=((0,n,"base91",data_mode,n,8*len(kO),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kP,member_name,line_size,alphabet_mode,line_size,
  data_bytes,py,len(kO),len(tl),pA,byte_pad,
  len(text),mr,py,tl.count(b" "),len(kH),len
  (kH),len(text),line_size,data_mode,len(kO),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kP.encode()),tuple(kI.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kO)),("data_bytes",data_bytes),("lines",
  py),("encoded_chars",len(tl)),("final_flush_chars",
  pA),("space_chars",tl.count(b" ")),("text_bytes",len(text))
  ,("chunk13_count",s4),("chunk14_count",s5),("pair_count",
  pair_count),("final_n",final_n),("final_b",final_b))
 return{"total":total,"header":kN,"preamble":kN,
  "payload":jl,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pD,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pA,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kN,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pA,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pA,"archive_pad_bytes":pA,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(py,len(tl),pA,mr)
  ,"trailer_hex":(tuple(kH),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kO),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kO),"main_block":len
  (kO),"file_block":len(kO),"archive_block_bytes":len(
  kO)+len(kH),"dir_offset":len(kO),
  "dir_length":py,"offsets":(len(kO),),"header_bytes":
  kO,"base91_text":text,"space_chars":tl.count(b" "),
  "base91_data":payload,"base91_encoded":tl}
def jT(data,i,cur,limit,mode):
 b=data[i]
 if b in(32,9):
  if mode=="escape_ws"or i==len(data)-1:
   return 3
  nxt=jT(data,i+1,cur+1,limit,mode)
  return 3 if cur+1+nxt>limit else 1
 if(33<=b<=60 or 62<=b<=126)and not(mode=="escape_dot_dash"and b in(46,45
  )):
  return 1
 return 3
def n9(data,i,cur,limit,mode):
 b=data[i];ln=jT(data,i,cur,limit,mode)
 if ln==1:
  kind="litws"if b in(32,9)else"literal"
  return bytes([b]),kind
 fmt="=%02x"if mode=="lower_hex"else"=%02X";kind="escws"if b in(32,9)else"escaped"
 return(fmt%b).encode(),kind
def f9(data,mode,line_size,eol):
 limit=line_size-1 if line_size else 10**9;lines=[];cur=bytearray()
 counts={"literal":0,"escaped":0,"litws":0,"escws":0}
 for i in range(len(data)):
  while True:
   tok,kind=n9(data,i,len(cur),limit,mode)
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
def lW(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return f9(data,alphabet_mode,line_size,eol)
def e7(body,mode,line_size,eol,o7):
 if not body:
  return b""if not o7 else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(o7):
   return None
  q0=[]
  for j,row in enumerate(rows):
   if line_size and len(row)>line_size:
    return None
   if j<len(rows)-1:
    if not row.endswith(b"="):
     return None
    s9=row[:-1]
   else:
    s9=row
   if s9[-1:]in(b" ",b"\t"):
    return None
   q0.append(s9)
 else:
  q0=[];pos=0
  for j,ln in enumerate(o7):
   s9=body[pos:pos+ln]
   if len(s9)!=ln:
    return None
   pos+=ln
   if j<len(o7)-1:
    if body[pos:pos+1]!=b"=":
     return None
    pos+=1
   if s9[-1:]in(b" ",b"\t"):
    return None
   q0.append(s9)
  if pos!=len(body):
   return None
 if[len(c)for c in q0]!=o7:
  return None
 text=b"".join(q0)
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
 back=bytes(out);again,_c,_s,_l=f9(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def t2(seq,line_size=76,alphabet_mode="primary",jj=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ib(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,on(v))if v else 0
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
  pY=(data_bits+7)//8;data_bytes=dict_bytes+pY
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pY*8-data_bits)).to_bytes(pY,"big")if pY else b""
  else:
   sym=bytes(pY)
  payload=dictionary+sym;byte_pad=pY*8-data_bits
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
  kP=(f"-----begin {member_name}-----")
  kI=(f"-----end {member_name}-----")
 else:
  kP=(f"-----BEGIN {member_name}-----")
  kI=(f"-----END {member_name}-----")
 kO=kP.encode()+eol;kH=kI.encode()+eol
 tl,mr,stats,lines=lW(payload,alphabet_mode,
  line_size,eol)
 (o9,oN,kV,ky,pA,lM,
  max_line_len,mean_line_len)=stats
 py=len(lines)
 rX=container_mode in("no_header_footer","header_footer_excluded")
 mP=b""if rX else kO
 mQ=b""if rX else kH;body=tl+(eol if lines else b"")
 text=mP+body+mQ
 split={"header":0 if rX else 8*len(kP),"header_crlf":0 if
  rX else 8*len(eol),"literal_chars":8*o9,"escaped_triplets"
  :24*oN,"literal_space_tab":8*kV,"escaped_space_tab":24*
  ky,"soft_breaks":8*pA,"soft_break_crlfs":8*len(eol)*
  pA,"final_crlf":8*len(eol)if lines else 0,"footer":0 if rX
  else 8*len(kI),"footer_crlf":0 if rX else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jl=data_bits;kN=total-jl;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rX:
   if not raw.startswith(kO):
    ok=False
   raw=raw[len(kO):]
   if not raw.endswith(kH):
    ok=False
   raw=raw[:len(raw)-len(kH)]if kH else raw
  iV=raw
  if iV!=body:
   ok=False
  jk=e7(iV,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if jk is None:
   ok=False;jk=b""
  mD=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jk)!=mD:
   ok=False
  if alphabet_mode=="check":
   if len(jk)<4:
    ok=False;jk=b""
   else:
    body,chk=(jk[:-4],jk[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jk=body
  if jk!=payload:
   ok=False
  if len(jk)!=data_bytes:
   ok=False
  fork=jk
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gB=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gB-wlit*(t+1)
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
 elements=[];element_bases=[];mq=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mq+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mq))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kN/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kN\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pD=((0,n,"qp",data_mode,n,8*len(kO),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kP,member_name,line_size,alphabet_mode,line_size,
  data_bytes,py,len(kO),mr,pA,byte_pad,len
  (text),mr,py,kV,len(kH),len(
  kH),len(text),line_size,data_mode,len(kO),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kP.encode()),tuple(kI.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kO)),("data_bytes",data_bytes),("lines",
  py),("encoded_chars",mr),("soft_breaks",pA),(
  "literal_space_tab",kV),("text_bytes",len(text)),(
  "literal_count",o9),("escaped_count",oN),(
  "escaped_space_tab",ky),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":kN,"preamble":kN,
  "payload":jl,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pD,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pA,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kN,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pA,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pA,"archive_pad_bytes":pA,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(py,mr,pA,mr),
  "trailer_hex":(tuple(kH),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kO),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kO),"main_block":len
  (kO),"file_block":len(kO),"archive_block_bytes":len(
  kO)+len(kH),"dir_offset":len(kO),
  "dir_length":py,"offsets":(len(kO),),"header_bytes":
  kO,"qp_text":text,"space_chars":kV,"qp_data":payload,
  "qp_encoded":tl}
lF=set(b"ABCDEFGHIJKLMNOPQRSTUVWXYZ"b"abcdefghijklmnopqrstuvwxyz"
 b"0123456789-._~")
qu=set(b"!$&'()*+,;=")
def h6(byte,mode):
 if mode=="escape_tilde"and byte==126:
  return False
 if byte in lF:
  return True
 if mode=="subdelims"and byte in qu:
  return True
 if mode=="path"and byte in(47,58):
  return True
 return False
def lV(byte,mode):
 if mode=="form_plus"and byte==32:
  return b"+","plus"
 if h6(byte,mode):
  return bytes([byte]),"literal"
 fmt="%%%02x"if mode=="lower_hex"else"%%%02X"
 return(fmt%byte).encode(),"escaped"
def e6(data,mode,line_size,eol):
 lines=[];cur=bytearray();counts={"literal":0,"escaped":0,"space":0,"plus":0}
 for byte in data:
  tok,kind=lV(byte,mode)
  if line_size and cur and len(cur)+len(tok)>line_size:
   lines.append(bytes(cur));cur=bytearray()
  cur+=tok;counts[kind]+=1
  if kind=="plus":
   counts["literal"]+=1
  if byte==32:
   counts["space"]+=1
 if cur:
  lines.append(bytes(cur))
 pA=len(lines)-1 if lines else 0;body=eol.join(lines)
 encoded_chars=sum(len(r)for r in lines);phys=[len(r)for r in lines]
 stats=(counts["literal"],counts["escaped"],counts["space"],counts["plus"
  ],pA,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def jS(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return e6(data,alphabet_mode,line_size,eol)
def es(body,mode,line_size,eol,o7):
 if not body:
  return b""if not o7 else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(o7):
   return None
  q0=rows
 else:
  q0=[];pos=0
  for ln in o7:
   s9=body[pos:pos+ln]
   if len(s9)!=ln:
    return None
   pos+=ln;q0.append(s9)
  if pos!=len(body):
   return None
 if[len(c)for c in q0]!=o7:
  return None
 for row in q0:
  if line_size and len(row)>line_size:
   return None
  if row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(q0)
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
  elif h6(c,mode):
   out.append(c);i+=1
  else:
   return None
 back=bytes(out);again,_c,_s,_l=e6(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def sb(seq,line_size=64,alphabet_mode="primary",jj=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ib(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,on(v))if v else 0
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
  pY=(data_bits+7)//8;data_bytes=dict_bytes+pY
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pY*8-data_bits)).to_bytes(pY,"big")if pY else b""
  else:
   sym=bytes(pY)
  payload=dictionary+sym;byte_pad=pY*8-data_bits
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
  kP=(f"-----begin {member_name}-----")
  kI=(f"-----end {member_name}-----")
 else:
  kP=(f"-----BEGIN {member_name}-----")
  kI=(f"-----END {member_name}-----")
 kO=kP.encode()+eol;kH=kI.encode()+eol
 tl,mr,stats,lines=jS(payload,alphabet_mode,
  line_size,eol)
 (o9,oN,kV,ky,pA,lM,
  max_line_len,mean_line_len)=stats
 py=len(lines)
 rX=container_mode in("no_header_footer","header_footer_excluded")
 mP=b""if rX else kO
 mQ=b""if rX else kH;body=tl+(eol if lines else b"")
 text=mP+body+mQ
 split={"header":0 if rX else 8*len(kP),"header_crlf":0 if
  rX else 8*len(eol),"literal_chars":8*o9,"percent_triplets"
  :24*oN,"line_crlfs":8*len(eol)*pA,"final_crlf":8*len(eol)
  if lines else 0,"footer":0 if rX else 8*len(kI),
  "footer_crlf":0 if rX else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jl=data_bits;kN=total-jl;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rX:
   if not raw.startswith(kO):
    ok=False
   raw=raw[len(kO):]
   if not raw.endswith(kH):
    ok=False
   raw=raw[:len(raw)-len(kH)]if kH else raw
  iV=raw
  if iV!=body:
   ok=False
  jk=es(iV,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if jk is None:
   ok=False;jk=b""
  mD=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jk)!=mD:
   ok=False
  if alphabet_mode=="check":
   if len(jk)<4:
    ok=False;jk=b""
   else:
    body,chk=(jk[:-4],jk[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jk=body
  if jk!=payload:
   ok=False
  if len(jk)!=data_bytes:
   ok=False
  fork=jk
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gB=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gB-wlit*(t+1)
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
 elements=[];element_bases=[];mq=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mq+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mq))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kN/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kN\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pD=((0,n,"pct",data_mode,n,8*len(kO),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kP,member_name,line_size,alphabet_mode,line_size,
  data_bytes,py,len(kO),mr,pA,byte_pad,len
  (text),mr,py,kV,len(kH),len(
  kH),len(text),line_size,data_mode,len(kO),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kP.encode()),tuple(kI.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kO)),("data_bytes",data_bytes),("lines",
  py),("encoded_chars",mr),("line_breaks",pA),(
  "space_count",kV),("text_bytes",len(text)),("literal_count",
  o9),("escaped_count",oN),("plus_count",ky),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len))
 return{"total":total,"header":kN,"preamble":kN,
  "payload":jl,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pD,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pA,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kN,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pA,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pA,"archive_pad_bytes":pA,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(py,mr,pA,mr),
  "trailer_hex":(tuple(kH),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kO),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kO),"main_block":len
  (kO),"file_block":len(kO),"archive_block_bytes":len(
  kO)+len(kH),"dir_offset":len(kO),
  "dir_length":py,"offsets":(len(kO),),"header_bytes":
  kO,"pct_text":text,"space_chars":kV,"pct_data":
  payload,"pct_encoded":tl}
def h9(mode):
 if mode=="offset0200":
  return 0x200
 if mode=="basic":
  return 0
 return 0x100
def h8(data,mode):
 offset=h9(mode)
 return"".join(chr(offset+byte)for byte in data)
def f8(data,mode):
 mapped=h8(data,mode)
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
def et(data,mode,line_size,eol):
 raw=f8(data,mode);mapped=h8(data,mode)
 basic=sum(1 for ch in mapped if ord(ch)<128);rZ=len(mapped)-basic
 tw=raw.count(b"-");iX=raw.find(b"-")
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pA=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(basic,rZ,tw,iX,pA,encoded_chars,max(
  phys)if phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def h7(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return et(data,alphabet_mode,line_size,eol)
def dG(body,mode,line_size,eol,o7):
 if not body:
  return b""if not o7 else None
 q0=[];pos=0
 for idx,ln in enumerate(o7):
  s9=body[pos:pos+ln]
  if len(s9)!=ln:
   return None
  pos+=ln;q0.append(s9)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in q0:
  if line_size and len(row)>line_size:
   return None
  if mode!="basic"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(q0)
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
 offset=h9(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=et(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def pG(seq,line_size=64,alphabet_mode="primary",jj=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ib(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,on(v))if v else 0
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
  pY=(data_bits+7)//8;data_bytes=dict_bytes+pY
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pY*8-data_bits)).to_bytes(pY,"big")if pY else b""
  else:
   sym=bytes(pY)
  payload=dictionary+sym;byte_pad=pY*8-data_bits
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
  kP=(f"-----begin {member_name}-----")
  kI=(f"-----end {member_name}-----")
 else:
  kP=(f"-----BEGIN {member_name}-----")
  kI=(f"-----END {member_name}-----")
 kO=kP.encode()+eol;kH=kI.encode()+eol
 tl,mr,stats,lines=h7(payload,alphabet_mode,
  line_size,eol)
 (o9,oN,kV,ky,pA,lM,
  max_line_len,mean_line_len)=stats
 py=len(lines)
 rX=container_mode in("no_header_footer","header_footer_excluded")
 mP=b""if rX else kO
 mQ=b""if rX else kH;body=tl+(eol if lines else b"")
 text=mP+body+mQ
 split={"header":0 if rX else 8*len(kP),"header_crlf":0 if
  rX else 8*len(eol),"punycode_body_chars":8*(mr-
  kV),"delimiter_hyphens":8*kV,"line_crlfs":8*len(eol)*
  pA,"final_crlf":8*len(eol)if lines else 0,"footer":0 if rX
  else 8*len(kI),"footer_crlf":0 if rX else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jl=data_bits;kN=total-jl;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rX:
   if not raw.startswith(kO):
    ok=False
   raw=raw[len(kO):]
   if not raw.endswith(kH):
    ok=False
   raw=raw[:len(raw)-len(kH)]if kH else raw
  iV=raw
  if iV!=body:
   ok=False
  jk=dG(iV,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if jk is None:
   ok=False;jk=b""
  mD=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jk)!=mD:
   ok=False
  if alphabet_mode=="check":
   if len(jk)<4:
    ok=False;jk=b""
   else:
    body,chk=(jk[:-4],jk[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jk=body
  if jk!=payload:
   ok=False
  if len(jk)!=data_bytes:
   ok=False
  fork=jk
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gB=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gB-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mq=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mq+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mq))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kN/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kN\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pD=((0,n,"puny",data_mode,n,8*len(kO),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kP,member_name,line_size,alphabet_mode,line_size,
  data_bytes,py,len(kO),mr,pA,byte_pad,len
  (text),mr,py,kV,len(kH),len(
  kH),len(text),line_size,data_mode,len(kO),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kP.encode()),tuple(kI.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kO)),("data_bytes",data_bytes),("lines",
  py),("encoded_chars",mr),("line_breaks",pA),(
  "delimiter_hyphens",kV),("text_bytes",len(text)),(
  "basic_count",o9),("nonbasic_count",oN),(
  "first_hyphen_pos",ky),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":kN,"preamble":kN,
  "payload":jl,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pD,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pA,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kN,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pA,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pA,"archive_pad_bytes":pA,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(py,mr,pA,mr),
  "trailer_hex":(tuple(kH),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kO),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kO),"main_block":len
  (kO),"file_block":len(kO),"archive_block_bytes":len(
  kO)+len(kH),"dir_offset":len(kO),
  "dir_length":py,"offsets":(len(kO),),"header_bytes":
  kO,"puny_text":text,"hyphen_chars":kV,"puny_data":
  payload,"puny_encoded":tl}
def im(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("basic","optional"):
  return 0
 return 0x100
def il(data,mode):
 offset=im(mode)
 return"".join(chr(offset+byte)for byte in data)
sV=set("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789'(),-./:? \t\r\n")
def ii(ch,mode):
 if mode=="optional":
  return ch in sV
 return ch.encode("utf-7")==ch.encode("ascii","ignore")and ord(ch)<128
def ik(mapped):
 import base64 as _b64;out=bytearray();i=0
 while i<len(mapped):
  ch=mapped[i]
  if ch=="+":
   out+=b"+-";i+=1
  elif ch in sV:
   out+=ch.encode();i+=1
  else:
   j=i
   while j<len(mapped)and mapped[j]not in sV and mapped[j]!="+":
    j+=1
   raw=mapped[i:j].encode("utf-16-be")
   out+=b"+"+_b64.b64encode(raw).rstrip(b"=")+b"-";i=j
 return bytes(out)
def ge(data,mode):
 mapped=il(data,mode)
 if mode=="optional":
  return ik(mapped)
 raw=mapped.encode("utf-7")
 if mode=="imap":
  raw=raw.replace(b"/",b",")
 return raw
def l0(raw,mode):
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
def eA(data,mode,line_size,eol):
 raw=ge(data,mode);mapped=il(data,mode)
 direct=sum(1 for ch in mapped if ii(ch,mode));uh=len(mapped)-direct
 starts,terms=l0(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pA=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(direct,uh,len(starts),starts[0]if starts else-1,pA,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,len(terms),tuple(starts),tuple(terms))
 return body,encoded_chars,stats,lines
def ij(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return eA(data,alphabet_mode,line_size,eol)
def dM(body,mode,line_size,eol,o7):
 if not body:
  return b""if not o7 else None
 q0=[];pos=0
 for idx,ln in enumerate(o7):
  s9=body[pos:pos+ln]
  if len(s9)!=ln:
   return None
  pos+=ln;q0.append(s9)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in q0:
  if line_size and len(row)>line_size:
   return None
  if mode not in("basic","optional")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(q0)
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
 offset=im(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=eA(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def p8(seq,line_size=64,alphabet_mode="primary",jj=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ib(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,on(v))if v else 0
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
  pY=(data_bits+7)//8;data_bytes=dict_bytes+pY
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pY*8-data_bits)).to_bytes(pY,"big")if pY else b""
  else:
   sym=bytes(pY)
  payload=dictionary+sym;byte_pad=pY*8-data_bits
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
  kP=(f"-----begin {member_name}-----")
  kI=(f"-----end {member_name}-----")
 else:
  kP=(f"-----BEGIN {member_name}-----")
  kI=(f"-----END {member_name}-----")
 kO=kP.encode()+eol;kH=kI.encode()+eol
 tl,mr,stats,lines=ij(payload,alphabet_mode,
  line_size,eol)
 (o9,oN,kV,ky,pA,lM,
  max_line_len,mean_line_len,nO,pV,sG)=stats
 py=len(lines)
 rX=container_mode in("no_header_footer","header_footer_excluded")
 mP=b""if rX else kO
 mQ=b""if rX else kH;body=tl+(eol if lines else b"")
 text=mP+body+mQ
 split={"header":0 if rX else 8*len(kP),"header_crlf":0 if
  rX else 8*len(eol),"utf7_body_chars":8*(mr-kV-
  nO),"shift_starts":8*kV,"shift_terminators":8*
  nO,"line_crlfs":8*len(eol)*pA,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if rX else 8*len(kI),
  "footer_crlf":0 if rX else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jl=data_bits;kN=total-jl;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rX:
   if not raw.startswith(kO):
    ok=False
   raw=raw[len(kO):]
   if not raw.endswith(kH):
    ok=False
   raw=raw[:len(raw)-len(kH)]if kH else raw
  iV=raw
  if iV!=body:
   ok=False
  jk=dM(iV,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if jk is None:
   ok=False;jk=b""
  mD=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jk)!=mD:
   ok=False
  if alphabet_mode=="check":
   if len(jk)<4:
    ok=False;jk=b""
   else:
    body,chk=(jk[:-4],jk[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jk=body
  if jk!=payload:
   ok=False
  if len(jk)!=data_bytes:
   ok=False
  fork=jk
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gB=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gB-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mq=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mq+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mq))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kN/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kN\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pD=((0,n,"utf7",data_mode,n,8*len(kO),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kP,member_name,line_size,alphabet_mode,line_size,
  data_bytes,py,len(kO),mr,pA,byte_pad,len
  (text),mr,py,kV,len(kH),len(
  kH),len(text),line_size,data_mode,len(kO),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kP.encode()),tuple(kI.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kO)),("data_bytes",data_bytes),("lines",
  py),("encoded_chars",mr),("line_breaks",pA),(
  "shift_starts",kV),("text_bytes",len(text)),("direct_count",
  o9),("shifted_count",oN),("first_shift_pos",ky),
  ("max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "shift_terminators",nO),("shift_start_positions",pV),(
  "shift_terminator_positions",sG))
 return{"total":total,"header":kN,"preamble":kN,
  "payload":jl,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pD,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pA,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kN,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pA,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pA,"archive_pad_bytes":pA,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(py,mr,pA,mr),
  "trailer_hex":(tuple(kH),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kO),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kO),"main_block":len
  (kO),"file_block":len(kO),"archive_block_bytes":len(
  kO)+len(kH),"dir_offset":len(kO),
  "dir_length":py,"offsets":(len(kO),),"header_bytes":
  kO,"utf7_text":text,"shift_chars":kV,"utf7_data":
  payload,"utf7_encoded":tl}
def ih(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("xesc","chrprint"):
  return 0
 return 0x100
def ig(byte,mode):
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
def gd(data,mode):
 return"".join(ig(byte,mode)for byte in data).encode("ascii")
def lZ(raw,mode):
 hexset=set(b"0123456789ABCDEFabcdef");dist=[0]*16;esc=0;first= -1;oX=0;i=0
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
    oX+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 og=raw.count(92);u_count=raw.count(117)+raw.count(85)
 if mode=="chrprint":
  u_count=esc
 elif mode in("xesc","html"):
  u_count=0
 other=len(raw)-og-u_count-oX
 return(og,u_count,esc,first,oX,tuple(dist),other)
def ez(data,mode,line_size,eol):
 raw=gd(data,mode)
 (og,u_count,esc,first,oX,dist,other)=lZ(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pA=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(og,u_count,esc,first,pA,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oX,
  dist,other)
 return body,encoded_chars,stats,lines
def ie(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return ez(data,alphabet_mode,line_size,eol)
def dL(body,mode,line_size,eol,o7):
 if not body:
  return b""if not o7 else None
 q0=[];pos=0
 for idx,ln in enumerate(o7):
  s9=body[pos:pos+ln]
  if len(s9)!=ln:
   return None
  pos+=ln;q0.append(s9)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in q0:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(q0)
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
 back=bytes(out);again,_c,_s,_l=ez(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def p6(seq,line_size=64,alphabet_mode="primary",jj=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ib(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,on(v))if v else 0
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
  pY=(data_bits+7)//8;data_bytes=dict_bytes+pY
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pY*8-data_bits)).to_bytes(pY,"big")if pY else b""
  else:
   sym=bytes(pY)
  payload=dictionary+sym;byte_pad=pY*8-data_bits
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
  kP=(f"-----begin {member_name}-----")
  kI=(f"-----end {member_name}-----")
 else:
  kP=(f"-----BEGIN {member_name}-----")
  kI=(f"-----END {member_name}-----")
 kO=kP.encode()+eol;kH=kI.encode()+eol
 tl,mr,stats,lines=ie(payload,alphabet_mode,
  line_size,eol)
 (o9,oN,kV,ky,pA,lM,
  max_line_len,mean_line_len,nO,pV,sG)=stats
 py=len(lines)
 rX=container_mode in("no_header_footer","header_footer_excluded")
 mP=b""if rX else kO
 mQ=b""if rX else kH;body=tl+(eol if lines else b"")
 text=mP+body+mQ
 split={"header":0 if rX else 8*len(kP),"header_crlf":0 if
  rX else 8*len(eol),"backslash_chars":8*o9,"u_chars":8*
  oN,"hex_digit_chars":8*nO,"other_body_chars":8*sG,
  "line_crlfs":8*len(eol)*pA,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if rX else 8*len(kI),"footer_crlf":0 if
  rX else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jl=data_bits;kN=total-jl;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rX:
   if not raw.startswith(kO):
    ok=False
   raw=raw[len(kO):]
   if not raw.endswith(kH):
    ok=False
   raw=raw[:len(raw)-len(kH)]if kH else raw
  iV=raw
  if iV!=body:
   ok=False
  jk=dL(iV,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if jk is None:
   ok=False;jk=b""
  mD=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jk)!=mD:
   ok=False
  if alphabet_mode=="check":
   if len(jk)<4:
    ok=False;jk=b""
   else:
    body,chk=(jk[:-4],jk[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jk=body
  if jk!=payload:
   ok=False
  if len(jk)!=data_bytes:
   ok=False
  fork=jk
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gB=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gB-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mq=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mq+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mq))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kN/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kN\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pD=((0,n,"uesc",data_mode,n,8*len(kO),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kP,member_name,line_size,alphabet_mode,line_size,
  data_bytes,py,len(kO),mr,pA,byte_pad,len
  (text),mr,py,kV,len(kH),len(
  kH),len(text),line_size,data_mode,len(kO),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kP.encode()),tuple(kI.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kO)),("data_bytes",data_bytes),("lines",
  py),("encoded_chars",mr),("line_breaks",pA),(
  "escape_count",kV),("text_bytes",len(text)),("backslash_count"
  ,o9),("u_count",oN),("first_escape_pos",ky),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",nO),("hex_digit_distribution",pV),(
  "other_body_chars",sG))
 return{"total":total,"header":kN,"preamble":kN,
  "payload":jl,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pD,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pA,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kN,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pA,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pA,"archive_pad_bytes":pA,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(py,mr,pA,mr),
  "trailer_hex":(tuple(kH),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kO),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kO),"main_block":len
  (kO),"file_block":len(kO),"archive_block_bytes":len(
  kO)+len(kH),"dir_offset":len(kO),
  "dir_length":py,"offsets":(len(kO),),"header_bytes":
  kO,"uesc_text":text,"escape_chars":kV,"uesc_data":
  payload,"uesc_encoded":tl}
def hY(byte,mode):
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
def f5(data,mode):
 return"".join(hY(byte,mode)for byte in data).encode("ascii")
def gQ(mode):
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
def lO(raw,mode):
 dist=[0]*16;ent=0;first= -1;oX=0;amp=0;hash_count=0;x_count=0;semi=0
 pat=gQ(mode);i=0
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
     oX+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-amp-hash_count-x_count-oX-semi
 return(amp,hash_count,ent,first,oX,tuple(dist),other,x_count,semi
  )
def eq(data,mode,line_size,eol):
 raw=f5(data,mode)
 (amp,hash_count,ent,first,oX,dist,other,x_count,semi)=lO(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pA=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(amp,hash_count,ent,first,pA,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oX,dist,
  other,x_count,semi)
 return body,encoded_chars,stats,lines
def hX(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return eq(data,alphabet_mode,line_size,eol)
def dE(body,mode,line_size,eol,o7):
 if not body:
  return b""if not o7 else None
 q0=[];pos=0
 for idx,ln in enumerate(o7):
  s9=body[pos:pos+ln]
  if len(s9)!=ln:
   return None
  pos+=ln;q0.append(s9)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in q0:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","css")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(q0)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=gQ(mode)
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
 back=bytes(out);again,_c,_s,_l=eq(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def oW(seq,line_size=64,alphabet_mode="primary",jj=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ib(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,on(v))if v else 0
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
  pY=(data_bits+7)//8;data_bytes=dict_bytes+pY
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pY*8-data_bits)).to_bytes(pY,"big")if pY else b""
  else:
   sym=bytes(pY)
  payload=dictionary+sym;byte_pad=pY*8-data_bits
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
  kP=(f"-----begin {member_name}-----")
  kI=(f"-----end {member_name}-----")
 else:
  kP=(f"-----BEGIN {member_name}-----")
  kI=(f"-----END {member_name}-----")
 kO=kP.encode()+eol;kH=kI.encode()+eol
 tl,mr,stats,lines=hX(payload,alphabet_mode,
  line_size,eol)
 (o9,oN,kV,ky,pA,lM,
  max_line_len,mean_line_len,nO,pV,sG,x_count,
  nH)=stats
 py=len(lines)
 rX=container_mode in("no_header_footer","header_footer_excluded")
 mP=b""if rX else kO
 mQ=b""if rX else kH;body=tl+(eol if lines else b"")
 text=mP+body+mQ
 split={"header":0 if rX else 8*len(kP),"header_crlf":0 if
  rX else 8*len(eol),"ampersand_chars":8*o9,"hash_chars":8*
  oN,"x_chars":8*x_count,"hex_digit_chars":8*nO,
  "semicolon_chars":8*nH,"other_body_chars":8*sG,
  "line_crlfs":8*len(eol)*pA,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if rX else 8*len(kI),"footer_crlf":0 if
  rX else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jl=data_bits;kN=total-jl;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rX:
   if not raw.startswith(kO):
    ok=False
   raw=raw[len(kO):]
   if not raw.endswith(kH):
    ok=False
   raw=raw[:len(raw)-len(kH)]if kH else raw
  iV=raw
  if iV!=body:
   ok=False
  jk=dE(iV,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if jk is None:
   ok=False;jk=b""
  mD=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jk)!=mD:
   ok=False
  if alphabet_mode=="check":
   if len(jk)<4:
    ok=False;jk=b""
   else:
    body,chk=(jk[:-4],jk[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jk=body
  if jk!=payload:
   ok=False
  if len(jk)!=data_bytes:
   ok=False
  fork=jk
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gB=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gB-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mq=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mq+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mq))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kN/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kN\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pD=((0,n,"hent",data_mode,n,8*len(kO),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kP,member_name,line_size,alphabet_mode,line_size,
  data_bytes,py,len(kO),mr,pA,byte_pad,len
  (text),mr,py,kV,len(kH),len(
  kH),len(text),line_size,data_mode,len(kO),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kP.encode()),tuple(kI.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kO)),("data_bytes",data_bytes),("lines",
  py),("encoded_chars",mr),("line_breaks",pA),(
  "entity_count",kV),("text_bytes",len(text)),("ampersand_count"
  ,o9),("hash_count",oN),("first_entity_pos",ky),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",nO),("hex_digit_distribution",pV),(
  "other_body_chars",sG),("x_count",x_count),("semicolon_count",
  nH),("body_chars",mr))
 return{"total":total,"header":kN,"preamble":kN,
  "payload":jl,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pD,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pA,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kN,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pA,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pA,"archive_pad_bytes":pA,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(py,mr,pA,mr),
  "trailer_hex":(tuple(kH),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kO),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kO),"main_block":len
  (kO),"file_block":len(kO),"archive_block_bytes":len(
  kO)+len(kH),"dir_offset":len(kO),
  "dir_length":py,"offsets":(len(kO),),"header_bytes":
  kO,"hent_text":text,"entity_chars":kV,"hent_data":
  payload,"hent_encoded":tl}
def jN(byte,mode):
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
def gL(data,mode):
 return"".join(jN(byte,mode)for byte in data).encode("ascii")
def hW(mode):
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
def n5(raw,mode):
 dist=[0]*16;ent=0;first= -1;oX=0;og=0;tB=0;space=0
 pat=hW(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);og+=token.count(92);space+=token.count(32)
   digits=m.group(1);lead=len(digits)-len(digits.lstrip(b"0"));tB+=lead
   for c in digits:
    oX+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-og-oX-space
 return(og,tB,ent,first,oX,tuple(dist),other,space,
  oX-tB)
def eY(data,mode,line_size,eol):
 raw=gL(data,mode)
 (og,tB,ent,first,oX,dist,other,space,sm)=n5(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pA=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(og,tB,ent,first,pA,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oX,
  dist,other,space,sm)
 return body,encoded_chars,stats,lines
def jM(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return eY(data,alphabet_mode,line_size,eol)
def en(body,mode,line_size,eol,o7):
 if not body:
  return b""if not o7 else None
 q0=[];pos=0
 for idx,ln in enumerate(o7):
  s9=body[pos:pos+ln]
  if len(s9)!=ln:
   return None
  pos+=ln;q0.append(s9)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in q0:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","minimal","hex4","hex5","hex6space")and row[-
   1:]in(b" ",b"\t"):
   return None
 text=b"".join(q0)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=hW(mode)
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
 back=bytes(out);again,_c,_s,_l=eY(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def q4(seq,line_size=64,alphabet_mode="primary",jj=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ib(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,on(v))if v else 0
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
  pY=(data_bits+7)//8;data_bytes=dict_bytes+pY
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pY*8-data_bits)).to_bytes(pY,"big")if pY else b""
  else:
   sym=bytes(pY)
  payload=dictionary+sym;byte_pad=pY*8-data_bits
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
  kP=(f"-----begin {member_name}-----")
  kI=(f"-----end {member_name}-----")
 else:
  kP=(f"-----BEGIN {member_name}-----")
  kI=(f"-----END {member_name}-----")
 kO=kP.encode()+eol;kH=kI.encode()+eol
 tl,mr,stats,lines=jM(payload,alphabet_mode,
  line_size,eol)
 (o9,oN,kV,ky,pA,lM,
  max_line_len,mean_line_len,nO,pV,sG,x_count,
  nH)=stats
 py=len(lines)
 rX=container_mode in("no_header_footer","header_footer_excluded")
 mP=b""if rX else kO
 mQ=b""if rX else kH;body=tl+(eol if lines else b"")
 text=mP+body+mQ
 split={"header":0 if rX else 8*len(kP),"header_crlf":0 if
  rX else 8*len(eol),"backslash_chars":8*o9,
  "leading_zero_hex_digit_chars":8*oN,"other_hex_digit_chars":8*
  nH,"space_chars":8*x_count,"other_body_chars":8*sG,
  "line_crlfs":8*len(eol)*pA,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if rX else 8*len(kI),"footer_crlf":0 if
  rX else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jl=data_bits;kN=total-jl;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rX:
   if not raw.startswith(kO):
    ok=False
   raw=raw[len(kO):]
   if not raw.endswith(kH):
    ok=False
   raw=raw[:len(raw)-len(kH)]if kH else raw
  iV=raw
  if iV!=body:
   ok=False
  jk=en(iV,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if jk is None:
   ok=False;jk=b""
  mD=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jk)!=mD:
   ok=False
  if alphabet_mode=="check":
   if len(jk)<4:
    ok=False;jk=b""
   else:
    body,chk=(jk[:-4],jk[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jk=body
  if jk!=payload:
   ok=False
  if len(jk)!=data_bytes:
   ok=False
  fork=jk
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gB=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gB-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mq=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mq+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mq))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kN/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kN\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pD=((0,n,"css",data_mode,n,8*len(kO),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kP,member_name,line_size,alphabet_mode,line_size,
  data_bytes,py,len(kO),mr,pA,byte_pad,len
  (text),mr,py,kV,len(kH),len(
  kH),len(text),line_size,data_mode,len(kO),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kP.encode()),tuple(kI.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kO)),("data_bytes",data_bytes),("lines",
  py),("encoded_chars",mr),("line_breaks",pA),(
  "escape_count",kV),("text_bytes",len(text)),("backslash_count"
  ,o9),("leading_zero_hex_digit_count",oN),(
  "first_escape_pos",ky),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",nO),(
  "hex_digit_distribution",pV),("other_body_chars",sG),(
  "space_count",x_count),("other_hex_digit_count",nH),(
  "body_chars",mr))
 return{"total":total,"header":kN,"preamble":kN,
  "payload":jl,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pD,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pA,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kN,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pA,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pA,"archive_pad_bytes":pA,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(py,mr,pA,mr),
  "trailer_hex":(tuple(kH),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kO),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kO),"main_block":len
  (kO),"file_block":len(kO),"archive_block_bytes":len(
  kO)+len(kH),"dir_offset":len(kO),
  "dir_length":py,"offsets":(len(kO),),"header_bytes":
  kO,"css_text":text,"escape_chars":kV,"css_data":
  payload,"css_encoded":tl}
def lS(byte,mode):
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
def h3(data,mode):
 return"".join(lS(byte,mode)for byte in data).encode("ascii")
def jQ(mode):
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
def qH(raw,mode):
 dist=[0]*16;ent=0;first= -1;oX=0;og=0;u_count=0;brace=0;oP=0
 pat=jQ(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);og+=token.count(92);u_count+=token.count(117)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    oP+=1
   for c in digits:
    oX+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-og-u_count-brace-oX
 return(og,u_count,ent,first,oX,tuple(dist),other,brace,
  oP)
def f6(data,mode,line_size,eol):
 raw=h3(data,mode)
 (og,u_count,ent,first,oX,dist,other,brace,oP)=qH(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pA=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(og,u_count,ent,first,pA,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oX,
  dist,other,brace,oP)
 return body,encoded_chars,stats,lines
def lR(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return f6(data,alphabet_mode,line_size,eol)
def e4(body,mode,line_size,eol,o7):
 if not body:
  return b""if not o7 else None
 q0=[];pos=0
 for idx,ln in enumerate(o7):
  s9=body[pos:pos+ln]
  if len(s9)!=ln:
   return None
  pos+=ln;q0.append(s9)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in q0:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(q0)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=jQ(mode)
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
 back=bytes(out);again,_c,_s,_l=f6(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def tz(seq,line_size=64,alphabet_mode="primary",jj=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ib(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,on(v))if v else 0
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
  pY=(data_bits+7)//8;data_bytes=dict_bytes+pY
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pY*8-data_bits)).to_bytes(pY,"big")if pY else b""
  else:
   sym=bytes(pY)
  payload=dictionary+sym;byte_pad=pY*8-data_bits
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
  kP=(f"-----begin {member_name}-----")
  kI=(f"-----end {member_name}-----")
 else:
  kP=(f"-----BEGIN {member_name}-----")
  kI=(f"-----END {member_name}-----")
 kO=kP.encode()+eol;kH=kI.encode()+eol
 tl,mr,stats,lines=lR(payload,alphabet_mode,
  line_size,eol)
 (o9,oN,kV,ky,pA,lM,
  max_line_len,mean_line_len,nO,pV,sG,x_count,
  nH)=stats
 py=len(lines)
 rX=container_mode in("no_header_footer","header_footer_excluded")
 mP=b""if rX else kO
 mQ=b""if rX else kH;body=tl+(eol if lines else b"")
 text=mP+body+mQ
 split={"header":0 if rX else 8*len(kP),"header_crlf":0 if
  rX else 8*len(eol),"backslash_chars":8*o9,"u_chars":8*
  oN,"brace_chars":8*x_count,"hex_digit_chars":8*nO,
  "other_body_chars":8*sG,"line_crlfs":8*len(eol)*pA,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if rX else 8*
  len(kI),"footer_crlf":0 if rX else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jl=data_bits;kN=total-jl;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rX:
   if not raw.startswith(kO):
    ok=False
   raw=raw[len(kO):]
   if not raw.endswith(kH):
    ok=False
   raw=raw[:len(raw)-len(kH)]if kH else raw
  iV=raw
  if iV!=body:
   ok=False
  jk=e4(iV,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if jk is None:
   ok=False;jk=b""
  mD=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jk)!=mD:
   ok=False
  if alphabet_mode=="check":
   if len(jk)<4:
    ok=False;jk=b""
   else:
    body,chk=(jk[:-4],jk[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jk=body
  if jk!=payload:
   ok=False
  if len(jk)!=data_bytes:
   ok=False
  fork=jk
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gB=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gB-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mq=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mq+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mq))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kN/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kN\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pD=((0,n,"js",data_mode,n,8*len(kO),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kP,member_name,line_size,alphabet_mode,line_size,
  data_bytes,py,len(kO),mr,pA,byte_pad,len
  (text),mr,py,kV,len(kH),len(
  kH),len(text),line_size,data_mode,len(kO),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kP.encode()),tuple(kI.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kO)),("data_bytes",data_bytes),("lines",
  py),("encoded_chars",mr),("line_breaks",pA),(
  "escape_count",kV),("text_bytes",len(text)),("backslash_count"
  ,o9),("u_count",oN),("first_escape_pos",ky),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",nO),("hex_digit_distribution",pV),(
  "other_body_chars",sG),("brace_count",x_count),(
  "first_hex_digit_one_count",nH),("body_chars",mr))
 return{"total":total,"header":kN,"preamble":kN,
  "payload":jl,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pD,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pA,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kN,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pA,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pA,"archive_pad_bytes":pA,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(py,mr,pA,mr),
  "trailer_hex":(tuple(kH),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kO),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kO),"main_block":len
  (kO),"file_block":len(kO),"archive_block_bytes":len(
  kO)+len(kH),"dir_offset":len(kO),
  "dir_length":py,"offsets":(len(kO),),"header_bytes":
  kO,"js_text":text,"escape_chars":kV,"js_data":payload
  ,"js_encoded":tl}
def gX(byte,mode):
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
def fd(data,mode):
 return"".join(gX(byte,mode)for byte in data).encode("ascii")
def gb(mode):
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
def jU(raw,mode):
 dist=[0]*16;ent=0;first= -1;oX=0;og=0;x_count=0;brace=0;oP=0
 pat=gb(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);og+=token.count(92);x_count+=token.count(120)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    oP+=1
   for c in digits:
    oX+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-og-x_count-brace-oX
 return(og,x_count,ent,first,oX,tuple(dist),other,brace,
  oP)
def dI(data,mode,line_size,eol):
 raw=fd(data,mode)
 (og,x_count,ent,first,oX,dist,other,brace,oP)=jU(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pA=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(og,x_count,ent,first,pA,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oX,
  dist,other,brace,oP)
 return body,encoded_chars,stats,lines
def gW(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dI(data,alphabet_mode,line_size,eol)
def do(body,mode,line_size,eol,o7):
 if not body:
  return b""if not o7 else None
 q0=[];pos=0
 for idx,ln in enumerate(o7):
  s9=body[pos:pos+ln]
  if len(s9)!=ln:
   return None
  pos+=ln;q0.append(s9)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in q0:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(q0)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=gb(mode)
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
 back=bytes(out);again,_c,_s,_l=dI(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def nE(seq,line_size=64,alphabet_mode="primary",jj=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ib(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,on(v))if v else 0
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
  pY=(data_bits+7)//8;data_bytes=dict_bytes+pY
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pY*8-data_bits)).to_bytes(pY,"big")if pY else b""
  else:
   sym=bytes(pY)
  payload=dictionary+sym;byte_pad=pY*8-data_bits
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
  kP=(f"-----begin {member_name}-----")
  kI=(f"-----end {member_name}-----")
 else:
  kP=(f"-----BEGIN {member_name}-----")
  kI=(f"-----END {member_name}-----")
 kO=kP.encode()+eol;kH=kI.encode()+eol
 tl,mr,stats,lines=gW(payload,alphabet_mode,
  line_size,eol)
 (o9,oN,kV,ky,pA,lM,
  max_line_len,mean_line_len,nO,pV,sG,x_count,
  nH)=stats
 py=len(lines)
 rX=container_mode in("no_header_footer","header_footer_excluded")
 mP=b""if rX else kO
 mQ=b""if rX else kH;body=tl+(eol if lines else b"")
 text=mP+body+mQ
 split={"header":0 if rX else 8*len(kP),"header_crlf":0 if
  rX else 8*len(eol),"backslash_chars":8*o9,"x_chars":8*
  oN,"brace_chars":8*x_count,"hex_digit_chars":8*nO,
  "other_body_chars":8*sG,"line_crlfs":8*len(eol)*pA,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if rX else 8*
  len(kI),"footer_crlf":0 if rX else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jl=data_bits;kN=total-jl;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rX:
   if not raw.startswith(kO):
    ok=False
   raw=raw[len(kO):]
   if not raw.endswith(kH):
    ok=False
   raw=raw[:len(raw)-len(kH)]if kH else raw
  iV=raw
  if iV!=body:
   ok=False
  jk=do(iV,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if jk is None:
   ok=False;jk=b""
  mD=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jk)!=mD:
   ok=False
  if alphabet_mode=="check":
   if len(jk)<4:
    ok=False;jk=b""
   else:
    body,chk=(jk[:-4],jk[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jk=body
  if jk!=payload:
   ok=False
  if len(jk)!=data_bytes:
   ok=False
  fork=jk
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gB=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gB-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mq=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mq+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mq))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kN/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kN\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pD=((0,n,"regex",data_mode,n,8*len(kO),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kP,member_name,line_size,alphabet_mode,line_size,
  data_bytes,py,len(kO),mr,pA,byte_pad,len
  (text),mr,py,kV,len(kH),len(
  kH),len(text),line_size,data_mode,len(kO),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kP.encode()),tuple(kI.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kO)),("data_bytes",data_bytes),("lines",
  py),("encoded_chars",mr),("line_breaks",pA),(
  "escape_count",kV),("text_bytes",len(text)),("backslash_count"
  ,o9),("x_count",oN),("first_escape_pos",ky),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",nO),("hex_digit_distribution",pV),(
  "other_body_chars",sG),("brace_count",x_count),(
  "first_hex_digit_one_count",nH),("body_chars",mr))
 return{"total":total,"header":kN,"preamble":kN,
  "payload":jl,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pD,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pA,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kN,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pA,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pA,"archive_pad_bytes":pA,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(py,mr,pA,mr),
  "trailer_hex":(tuple(kH),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kO),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kO),"main_block":len
  (kO),"file_block":len(kO),"archive_block_bytes":len(
  kO)+len(kH),"dir_offset":len(kO),
  "dir_length":py,"offsets":(len(kO),),"header_bytes":
  kO,"regex_text":text,"escape_chars":kV,"regex_data":
  payload,"regex_encoded":tl}
fO={}
def sT(n):
 if n<0x80:
  return 1
 if n<0x4000:
  return 2
 if n<0x200000:
  return 3
 if n<0x10000000:
  return 4
 return min(9,5+(max(0,n.bit_length()-28)+7)//8)
def hP(packed_bytes,n,coder="lzma2",pw="identifiers",bcj
 =False,kA=False,files=1,folders=None,hj=None,
 iY=None):
 if folders is None:
  folders=1;hj=[packed_bytes];iY=[n]
 pack=(1+sT(0)+sT(folders)+1+sum(sT(x)for x in
  hj)+1+1+4*folders+1)
 if coder=="lzma1":
  iJ=1+3+sT(5)+5
 elif coder=="copy":
  iJ=1+1
 else:
  iJ=1+1+sT(1)+1
 if bcj:
  iJ+=1+4
 unpack=(1+1+sT(folders)+1+folders*(sT(2 if bcj else 1)+
  iJ)+1+sum(sT(x)for x in iY)+(sT(n)if bcj
  else 0)+1+1+4*folders+1)
 if pw=="none":
  name_prop=0;name_bytes=0
 elif pw=="x":
  name_bytes=4;name_prop=1+sT(1+4*files)+1+4*files
 else:
  name_bytes=24;name_prop=1+sT(1+24*files)+1+24*files
 mK=(1+sT(files)+name_prop+(32 if kA else 0)+1)
 total=1+1+pack+unpack+1+mK+1
 return{"bytes":total,"pack":pack,"unpack":unpack,"files":mK,
  "name_bytes":name_bytes,"name_prop":name_prop}
def li(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,lu=False,sj=4,coder="lzma2",
 container_mode="primary",pw="identifiers",solid=None,bcj=False,
 kA=False):
 seq=list(seq);n=len(seq);distinct=ib(set(seq));v=len(distinct)
 wlit=max(1,on(v))if v else 0
 oG=chunk_size if coder=="lzma2"else max(1,n)
 mh=[seq[i:i+oG]for i in range(0,n,oG)]if n else[];elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;eR=0
 lit_bits=rep_bits=exp_bits=0;uncomp_bits=0;fw=0;ji=0
 packed_bits=0;mq=0;decoded=[];ok=True;hj=[]
 for ci,chunk in enumerate(mh):
  base=ci*oG;m=len(chunk)
  if coder=="copy":
   payload=m*wlit;pad=(-payload)%8;kN=0;counts["uncompressed_chunk"]+=1
   mq+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    mq))
   element_bases.append(payload)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   uncomp_bits+=payload;ji+=pad;packed_bits+=payload+pad
   hj.append((payload+pad)//8)
   per_chunk.append((ci,m,"copy","copy",0,kN,payload,pad,0))
   decoded.extend(chunk)
   continue
  raw=[];i=0
  while i<m:
   ell,d=lU(chunk,i,window,max_len,overlap,lu)
   iT=ell<min_match
   if lazy and not iT and i+1<m:
    rg,_dn=lU(chunk,i+1,window,max_len,overlap,lu)
    if rg>=ell+1:
     iT=True
   if iT:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[1,1,1,1]if sj>0 else[];tokens=[];nP=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=2+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    rB=on(ell)
    if sj>0 and arg in ring:
     slot=ring.index(arg);charge=4+rB;tkind="rep_match"
    else:
     slot= -1;charge=20+rB;tkind="explicit_match"
    if sj>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[sj:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   nP+=charge
  if coder=="lzma1":
   choice="lzma";kN=0;payload=nP+32;pad=(-payload)%8;ue=0
   reset="lzma1"
  else:
   ja=nP+32;rN=(-ja)%8;gF=m*wlit
   nS=(-gF)%8
   if 48+ja+rN<=24+gF+nS:
    choice="lzma"
   else:
    choice="uncompressed"
   ue=(24+gF+nS-(48+ja+rN))
   if choice=="lzma":
    kN=48;payload=ja;pad=rN;reset="dict+state+props"
   else:
    kN=24;payload=gF;pad=nS;reset="uncompressed"
    ue= -ue
  chunk_headers+=kN;ji+=pad;packed_bits+=kN+payload+pad
  hj.append((kN+payload+pad+8)//8 if solid==
   "nonsolid"else 0)
  counts[choice+"_chunk"]+=1
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   kN,payload,pad,ue))
  if choice=="lzma":
   eR+=nP;fw+=32
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1
    if tkind=="literal":
     lit_bits+=charge
    elif tkind=="rep_match":
     rep_bits+=charge
    else:
     exp_bits+=charge
    mq+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,mq))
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
   uncomp_bits+=payload;mq+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    mq))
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
 if solid=="nonsolid"and len(mh)>1:
  end_control=8*len(mh)
 packed_bits+=end_control;packed_bytes=packed_bits//8;files=1
 if solid in("solid","nonsolid"):
  files=max(1,-(-n//4096))if n else 1
 if solid=="nonsolid":
  meta=hP(packed_bytes,n,coder=coder,pw=pw,bcj=
   bcj,kA=kA,files=files,folders=len(mh)or 1,
   hj=hj or[0],iY=[len(c)for c in
   mh]or[0])
 else:
  meta=hP(packed_bytes,n,coder=coder,pw=pw,bcj=
   bcj,kA=kA,files=files)
 signature=256;hu=8*meta["bytes"]
 if container_mode=="encoded_header":
  tt=meta["bytes"];hm=24+8*tt+8
  enc=hP(hm//8,tt);oJ=1+enc["pack"]+enc["unpack"]+1
  hu=8*oJ+hm
  meta=dict(meta,bytes=oJ,encoded_header_packed=hm)
 elif container_mode=="no_signature":
  signature=0
 elif container_mode=="no_metadata":
  hu=0
 elif container_mode=="no_container":
  signature=0;hu=0
 hI=eR+uncomp_bits
 split={"signature":signature,"metadata":hu,"chunk_headers":
  chunk_headers,"tokens":hI,"end_marker":fw,
  "padding":ji,"end_control":end_control}
 total=sum(split.values());payload=hI+fw;header=total-payload
 fixed=total-hI
 if n:
  per=fixed/n
  for t in range(n):
   allocated[t]+=per
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(mh),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"packed_bits":packed_bits,"packed_bytes":
  packed_bytes,"metadata":meta,"lit_bits":lit_bits,"rep_bits":rep_bits,
  "exp_bits":exp_bits,"uncomp_bits":uncomp_bits,"files":files,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
fO={}
def gZ(byte,mode):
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
def fe(data,mode):
 return"".join(gZ(byte,mode)for byte in data).encode("ascii")
def gc(mode):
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
def jV(raw,mode):
 dist=[0]*16;ent=0;first= -1;oX=0;dollar=0;quote=0;og=0;u_count=0
 zero=0;one=0;pat=gc(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);og+=token.count(92);u_count+=token.count(117)
   rest=token.replace(digits,b"",1);zero+=rest.count(48);one+=rest.count(49)
   for c in digits:
    oX+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-og-u_count-zero-one-oX
 return(dollar,quote,og,u_count,zero,one,ent,first,oX,tuple
  (dist),other)
def dJ(data,mode,line_size,eol):
 raw=fe(data,mode)
 (dollar,quote,og,u_count,zero,one,ent,first,oX,dist,other)\
  =jV(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pA=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,og,u_count,zero,one,ent,first,pA,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,oX,dist,other)
 return body,encoded_chars,stats,lines
def gY(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dJ(data,alphabet_mode,line_size,eol)
def dp(body,mode,line_size,eol,o7):
 if not body:
  return b""if not o7 else None
 q0=[];pos=0
 for idx,ln in enumerate(o7):
  s9=body[pos:pos+ln]
  if len(s9)!=ln:
   return None
  pos+=ln;q0.append(s9)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in q0:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(q0)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=gc(mode)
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
 back=bytes(out);again,_c,_s,_l=dJ(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def nJ(seq,line_size=64,alphabet_mode="primary",jj=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ib(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,on(v))if v else 0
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
  pY=(data_bits+7)//8;data_bytes=dict_bytes+pY
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pY*8-data_bits)).to_bytes(pY,"big")if pY else b""
  else:
   sym=bytes(pY)
  payload=dictionary+sym;byte_pad=pY*8-data_bits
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
  kP=(f"-----begin {member_name}-----")
  kI=(f"-----end {member_name}-----")
 else:
  kP=(f"-----BEGIN {member_name}-----")
  kI=(f"-----END {member_name}-----")
 kO=kP.encode()+eol;kH=kI.encode()+eol
 tl,mr,stats,lines=gY(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,o9,u_count,zero_count,one_count,
  kV,ky,pA,lM,max_line_len,mean_line_len
  ,nO,pV,sG)=stats
 py=len(lines)
 rX=container_mode in("no_header_footer","header_footer_excluded")
 mP=b""if rX else kO
 mQ=b""if rX else kH;body=tl+(eol if lines else b"")
 text=mP+body+mQ
 split={"header":0 if rX else 8*len(kP),"header_crlf":0 if
  rX else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*o9,"u_chars":8*u_count,
  "zero_chars":8*zero_count,"one_chars":8*one_count,"hex_digit_chars":8*
  nO,"other_body_chars":8*sG,"line_crlfs":8*len(eol)*
  pA,"final_crlf":8*len(eol)if lines else 0,"footer":0 if rX
  else 8*len(kI),"footer_crlf":0 if rX else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jl=data_bits;kN=total-jl;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rX:
   if not raw.startswith(kO):
    ok=False
   raw=raw[len(kO):]
   if not raw.endswith(kH):
    ok=False
   raw=raw[:len(raw)-len(kH)]if kH else raw
  iV=raw
  if iV!=body:
   ok=False
  jk=dp(iV,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if jk is None:
   ok=False;jk=b""
  mD=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jk)!=mD:
   ok=False
  if alphabet_mode=="check":
   if len(jk)<4:
    ok=False;jk=b""
   else:
    body,chk=(jk[:-4],jk[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jk=body
  if jk!=payload:
   ok=False
  if len(jk)!=data_bytes:
   ok=False
  fork=jk
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gB=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gB-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mq=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mq+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mq))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kN/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kN\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pD=((0,n,"shell",data_mode,n,8*len(kO),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kP,member_name,line_size,alphabet_mode,line_size,
  data_bytes,py,len(kO),mr,pA,byte_pad,len
  (text),mr,py,kV,len(kH),len(
  kH),len(text),line_size,data_mode,len(kO),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kP.encode()),tuple(kI.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kO)),("data_bytes",data_bytes),("lines",
  py),("encoded_chars",mr),("line_breaks",pA),(
  "escape_count",kV),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",o9)
  ,("u_count",u_count),("zero_count",zero_count),("one_count",one_count),
  ("first_escape_pos",ky),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",nO),(
  "hex_digit_distribution",pV),("other_body_chars",sG),(
  "body_chars",mr))
 return{"total":total,"header":kN,"preamble":kN,
  "payload":jl,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pD,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pA,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kN,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pA,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pA,"archive_pad_bytes":pA,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(py,mr,pA,mr),
  "trailer_hex":(tuple(kH),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kO),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kO),"main_block":len
  (kO),"file_block":len(kO),"archive_block_bytes":len(
  kO)+len(kH),"dir_offset":len(kO),
  "dir_length":py,"offsets":(len(kO),),"header_bytes":
  kO,"shell_text":text,"escape_chars":kV,"shell_data":
  payload,"shell_encoded":tl}
hS=("primary","boundary","check","minimal","twodigit",
 "chrprint")
def gU(byte,mode):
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
def e5(data,mode):
 return"".join(gU(byte,mode)for byte in data).encode("ascii")
def f7(mode):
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
def jR(raw,mode):
 ny=mode in hS;dist=[0]*(8 if ny else 16);ent=0;first= -1
 dollar=0;quote=0;og=0;u_count=0;x_count=0;k0=0;oX=0
 pat=f7(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);og+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if ny:
    k0+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oX+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-og-u_count-x_count-k0-oX
 return(dollar,quote,og,u_count,x_count,k0,ent,first,
  oX,tuple(dist),other)
def dF(data,mode,line_size,eol):
 raw=e5(data,mode)
 (dollar,quote,og,u_count,x_count,k0,ent,first,oX,
  dist,other)=jR(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=gU(byte,mode).encode("ascii")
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
 pA=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,og,u_count,x_count,k0,ent,first,
  pA,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,oX,dist,other)
 return body,encoded_chars,stats,lines
def gT(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dF(data,alphabet_mode,line_size,eol)
def dj(body,mode,line_size,eol,o7):
 if not body:
  return b""if not o7 else None
 q0=[];pos=0
 for idx,ln in enumerate(o7):
  s9=body[pos:pos+ln]
  if len(s9)!=ln:
   return None
  pos+=ln;q0.append(s9)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in q0:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(q0)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=f7(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in hS:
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
 back=bytes(out);again,_c,_s,_l=dF(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def nx(seq,line_size=64,alphabet_mode="primary",jj=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ib(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,on(v))if v else 0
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
  pY=(data_bits+7)//8;data_bytes=dict_bytes+pY
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pY*8-data_bits)).to_bytes(pY,"big")if pY else b""
  else:
   sym=bytes(pY)
  payload=dictionary+sym;byte_pad=pY*8-data_bits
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
  kP=(f"-----begin {member_name}-----")
  kI=(f"-----end {member_name}-----")
 else:
  kP=(f"-----BEGIN {member_name}-----")
  kI=(f"-----END {member_name}-----")
 kO=kP.encode()+eol;kH=kI.encode()+eol
 tl,mr,stats,lines=gT(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,o9,u_count,x_count,octal_digit_count,
  kV,ky,pA,lM,max_line_len,mean_line_len
  ,nO,pV,sG)=stats
 py=len(lines)
 rX=container_mode in("no_header_footer","header_footer_excluded")
 mP=b""if rX else kO
 mQ=b""if rX else kH;body=tl+(eol if lines else b"")
 text=mP+body+mQ
 split={"header":0 if rX else 8*len(kP),"header_crlf":0 if
  rX else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*o9,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  nO,"other_body_chars":8*sG,"line_crlfs":8*len(eol)*
  pA,"final_crlf":8*len(eol)if lines else 0,"footer":0 if rX
  else 8*len(kI),"footer_crlf":0 if rX else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jl=data_bits;kN=total-jl;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rX:
   if not raw.startswith(kO):
    ok=False
   raw=raw[len(kO):]
   if not raw.endswith(kH):
    ok=False
   raw=raw[:len(raw)-len(kH)]if kH else raw
  iV=raw
  if iV!=body:
   ok=False
  jk=dj(iV,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if jk is None:
   ok=False;jk=b""
  mD=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jk)!=mD:
   ok=False
  if alphabet_mode=="check":
   if len(jk)<4:
    ok=False;jk=b""
   else:
    body,chk=(jk[:-4],jk[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jk=body
  if jk!=payload:
   ok=False
  if len(jk)!=data_bytes:
   ok=False
  fork=jk
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gB=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gB-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mq=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mq+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mq))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kN/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kN\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pD=((0,n,"octal",data_mode,n,8*len(kO),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kP,member_name,line_size,alphabet_mode,line_size,
  data_bytes,py,len(kO),mr,pA,byte_pad,len
  (text),mr,py,kV,len(kH),len(
  kH),len(text),line_size,data_mode,len(kO),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kP.encode()),tuple(kI.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kO)),("data_bytes",data_bytes),("lines",
  py),("encoded_chars",mr),("line_breaks",pA),(
  "escape_count",kV),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",o9)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",ky),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  nO),("digit_distribution",pV),("other_body_chars",
  sG),("body_chars",mr))
 return{"total":total,"header":kN,"preamble":kN,
  "payload":jl,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pD,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pA,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kN,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pA,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pA,"archive_pad_bytes":pA,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(py,mr,pA,mr),
  "trailer_hex":(tuple(kH),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kO),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kO),"main_block":len
  (kO),"file_block":len(kO),"archive_block_bytes":len(
  kO)+len(kH),"dir_offset":len(kO),
  "dir_length":py,"offsets":(len(kO),),"header_bytes":
  kO,"octal_text":text,"escape_chars":kV,"octal_data":
  payload,"octal_encoded":tl}
ej=("octalesc",)
def jP(byte,mode):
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
def gR(data,mode):
 return"".join(jP(byte,mode)for byte in data).encode("ascii")
def hZ(mode):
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
def n7(raw,mode):
 ny=mode in ej;dist=[0]*(8 if ny else 16);ent=0
 first= -1;dollar=0;quote=0;og=0;u_count=0;x_count=0;k0=0;oX=0
 pat=hZ(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);og+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if ny:
    k0+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oX+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-og-u_count-x_count-k0-oX
 return(dollar,quote,og,u_count,x_count,k0,ent,first,
  oX,tuple(dist),other)
def e2(data,mode,line_size,eol):
 raw=gR(data,mode)
 (dollar,quote,og,u_count,x_count,k0,ent,first,oX,
  dist,other)=n7(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=jP(byte,mode).encode("ascii")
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
 pA=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,og,u_count,x_count,k0,ent,first,
  pA,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,oX,dist,other)
 return body,encoded_chars,stats,lines
def jO(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return e2(data,alphabet_mode,line_size,eol)
def er(body,mode,line_size,eol,o7):
 if not body:
  return b""if not o7 else None
 q0=[];pos=0
 for idx,ln in enumerate(o7):
  s9=body[pos:pos+ln]
  if len(s9)!=ln:
   return None
  pos+=ln;q0.append(s9)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in q0:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(q0)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=hZ(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in ej:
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
 back=bytes(out);again,_c,_s,_l=e2(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def rr(seq,line_size=64,alphabet_mode="primary",jj=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ib(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,on(v))if v else 0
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
  pY=(data_bits+7)//8;data_bytes=dict_bytes+pY
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pY*8-data_bits)).to_bytes(pY,"big")if pY else b""
  else:
   sym=bytes(pY)
  payload=dictionary+sym;byte_pad=pY*8-data_bits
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
  kP=(f"-----begin {member_name}-----")
  kI=(f"-----end {member_name}-----")
 else:
  kP=(f"-----BEGIN {member_name}-----")
  kI=(f"-----END {member_name}-----")
 kO=kP.encode()+eol;kH=kI.encode()+eol
 tl,mr,stats,lines=jO(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,o9,u_count,x_count,octal_digit_count,
  kV,ky,pA,lM,max_line_len,mean_line_len
  ,nO,pV,sG)=stats
 py=len(lines)
 rX=container_mode in("no_header_footer","header_footer_excluded")
 mP=b""if rX else kO
 mQ=b""if rX else kH;body=tl+(eol if lines else b"")
 text=mP+body+mQ
 split={"header":0 if rX else 8*len(kP),"header_crlf":0 if
  rX else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*o9,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  nO,"other_body_chars":8*sG,"line_crlfs":8*len(eol)*
  pA,"final_crlf":8*len(eol)if lines else 0,"footer":0 if rX
  else 8*len(kI),"footer_crlf":0 if rX else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jl=data_bits;kN=total-jl;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rX:
   if not raw.startswith(kO):
    ok=False
   raw=raw[len(kO):]
   if not raw.endswith(kH):
    ok=False
   raw=raw[:len(raw)-len(kH)]if kH else raw
  iV=raw
  if iV!=body:
   ok=False
  jk=er(iV,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if jk is None:
   ok=False;jk=b""
  mD=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jk)!=mD:
   ok=False
  if alphabet_mode=="check":
   if len(jk)<4:
    ok=False;jk=b""
   else:
    body,chk=(jk[:-4],jk[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jk=body
  if jk!=payload:
   ok=False
  if len(jk)!=data_bytes:
   ok=False
  fork=jk
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gB=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gB-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mq=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mq+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mq))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kN/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kN\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pD=((0,n,"hex",data_mode,n,8*len(kO),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kP,member_name,line_size,alphabet_mode,line_size,
  data_bytes,py,len(kO),mr,pA,byte_pad,len
  (text),mr,py,kV,len(kH),len(
  kH),len(text),line_size,data_mode,len(kO),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kP.encode()),tuple(kI.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kO)),("data_bytes",data_bytes),("lines",
  py),("encoded_chars",mr),("line_breaks",pA),(
  "escape_count",kV),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",o9)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",ky),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  nO),("digit_distribution",pV),("other_body_chars",
  sG),("body_chars",mr))
 return{"total":total,"header":kN,"preamble":kN,
  "payload":jl,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pD,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pA,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kN,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pA,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pA,"archive_pad_bytes":pA,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(py,mr,pA,mr),
  "trailer_hex":(tuple(kH),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kO),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kO),"main_block":len
  (kO),"file_block":len(kO),"archive_block_bytes":len(
  kO)+len(kH),"dir_offset":len(kO),
  "dir_length":py,"offsets":(len(kO),),"header_bytes":
  kO,"hex_text":text,"escape_chars":kV,"hex_data":
  payload,"hex_encoded":tl}
gI=("primary","boundary","check","minimal","prefix0b",
 "grouped","chrprint")
cU=("octalesc",)
def f3(byte,mode):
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
def em(data,mode):
 return"".join(f3(byte,mode)for byte in data).encode("ascii")
def eW(mode):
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
def f1(m,mode):
 if mode=="grouped":
  return m.group(1)+m.group(2)
 return m.group(1)
def hU(raw,mode):
 ke=mode in gI;ny=mode in cU
 if ke:
  dist=[0]*2
 elif ny:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;b_count=0;one_count=0;og=0;zero_count=0;x_count=0
 k0=0;oX=0;iC=0;pat=eW(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=f1(m,mode);b_count+=token.count(98)
   og+=token.count(92);x_count+=token.count(120)
   if ke:
    iC+=len(digits);zero_count+=digits.count(48)
    one_count+=digits.count(49);dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif ny:
    k0+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oX+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-b_count-one_count-og-zero_count-x_count-k0\
  -oX
 return(b_count,one_count,og,zero_count,x_count,k0,ent,
  first,oX,tuple(dist),other,iC)
def dg(data,mode,line_size,eol):
 raw=em(data,mode)
 (b_count,one_count,og,zero_count,x_count,k0,ent,first,
  oX,dist,other,iC)=hU(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=f3(byte,mode).encode("ascii")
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
 pA=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(b_count,one_count,og,zero_count,x_count,k0,ent,
  first,pA,encoded_chars,max(phys)if phys else 0,round(sum(phys)/
  len(phys),12)if phys else 0.0,oX,dist,other,iC)
 return body,encoded_chars,stats,lines
def f2(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dg(data,alphabet_mode,line_size,eol)
def cV(body,mode,line_size,eol,o7):
 if not body:
  return b""if not o7 else None
 q0=[];pos=0
 for idx,ln in enumerate(o7):
  s9=body[pos:pos+ln]
  if len(s9)!=ln:
   return None
  pos+=ln;q0.append(s9)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in q0:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(q0)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=eW(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=f1(m,mode)
   if mode in gI:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in cU:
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
 back=bytes(out);again,_c,_s,_l=dg(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def kd(seq,line_size=64,alphabet_mode="primary",jj=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ib(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,on(v))if v else 0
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
  pY=(data_bits+7)//8;data_bytes=dict_bytes+pY
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pY*8-data_bits)).to_bytes(pY,"big")if pY else b""
  else:
   sym=bytes(pY)
  payload=dictionary+sym;byte_pad=pY*8-data_bits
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
  kP=(f"-----begin {member_name}-----")
  kI=(f"-----end {member_name}-----")
 else:
  kP=(f"-----BEGIN {member_name}-----")
  kI=(f"-----END {member_name}-----")
 kO=kP.encode()+eol;kH=kI.encode()+eol
 tl,mr,stats,lines=f2(payload,alphabet_mode,
  line_size,eol)
 (b_count,one_count,o9,zero_count,x_count,octal_digit_count,
  kV,ky,pA,lM,max_line_len,mean_line_len
  ,nO,pV,sG,binary_digit_count)=stats
 py=len(lines)
 rX=container_mode in("no_header_footer","header_footer_excluded")
 mP=b""if rX else kO
 mQ=b""if rX else kH;body=tl+(eol if lines else b"")
 text=mP+body+mQ
 split={"header":0 if rX else 8*len(kP),"header_crlf":0 if
  rX else 8*len(eol),"b_chars":8*b_count,"one_bit_chars":8*
  one_count,"backslash_chars":8*o9,"zero_bit_chars":8*zero_count,
  "x_chars":8*x_count,"octal_digit_chars":8*octal_digit_count,
  "hex_digit_chars":8*nO,"other_body_chars":8*sG,
  "line_crlfs":8*len(eol)*pA,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if rX else 8*len(kI),"footer_crlf":0 if
  rX else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jl=data_bits;kN=total-jl;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rX:
   if not raw.startswith(kO):
    ok=False
   raw=raw[len(kO):]
   if not raw.endswith(kH):
    ok=False
   raw=raw[:len(raw)-len(kH)]if kH else raw
  iV=raw
  if iV!=body:
   ok=False
  jk=cV(iV,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if jk is None:
   ok=False;jk=b""
  mD=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jk)!=mD:
   ok=False
  if alphabet_mode=="check":
   if len(jk)<4:
    ok=False;jk=b""
   else:
    body,chk=(jk[:-4],jk[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jk=body
  if jk!=payload:
   ok=False
  if len(jk)!=data_bytes:
   ok=False
  fork=jk
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gB=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gB-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mq=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mq+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mq))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kN/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kN\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pD=((0,n,"binary",data_mode,n,8*len(kO),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kP,member_name,line_size,alphabet_mode,line_size,
  data_bytes,py,len(kO),mr,pA,byte_pad,len
  (text),mr,py,kV,len(kH),len(
  kH),len(text),line_size,data_mode,len(kO),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kP.encode()),tuple(kI.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kO)),("data_bytes",data_bytes),("lines",
  py),("encoded_chars",mr),("line_breaks",pA),(
  "escape_count",kV),("text_bytes",len(text)),("b_count",b_count
  ),("one_count",one_count),("backslash_count",o9),("zero_count",
  zero_count),("x_count",x_count),("octal_digit_count",octal_digit_count)
  ,("first_escape_pos",ky),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",nO),(
  "digit_distribution",pV),("other_body_chars",sG),(
  "body_chars",mr),("binary_digit_count",binary_digit_count))
 return{"total":total,"header":kN,"preamble":kN,
  "payload":jl,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pD,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pA,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kN,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pA,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pA,"archive_pad_bytes":pA,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(py,mr,pA,mr),
  "trailer_hex":(tuple(kH),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kO),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kO),"main_block":len
  (kO),"file_block":len(kO),"archive_block_bytes":len(
  kO)+len(kH),"dir_offset":len(kO),
  "dir_length":py,"offsets":(len(kO),),"header_bytes":
  kO,"binary_text":text,"escape_chars":kV,"binary_data"
  :payload,"binary_encoded":tl}
fK=("primary","boundary","check","minimal","chrprint")
cC=("primary","boundary","check","minimal","chrprint",
 "dent")
cn=("binesc",)
cD=("octalesc",)
def e1(byte,mode):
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
def dC(data,mode):
 return"".join(e1(byte,mode)for byte in data).encode("ascii"
  )
def eo(mode):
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
def eZ(m,mode):
 return m.group(1)
def gM(raw,mode):
 iP=mode in cC;ke=mode in cn
 ny=mode in cD
 if iP:
  dist=[0]*10
 elif ke:
  dist=[0]*2
 elif ny:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;d_count=0;decimal_digit_count=0;og=0;binary_digit_count=0
 x_count=0;k0=0;oX=0;pat=eo(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=eZ(m,mode);d_count+=token.count(100)
   og+=token.count(92);x_count+=token.count(120)
   if iP:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif ke:
    binary_digit_count+=len(digits);dist[0]+=digits.count(48)
    dist[1]+=digits.count(49)
   elif ny:
    k0+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oX+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-d_count-decimal_digit_count-og-binary_digit_count-x_count\
  -k0-oX
 total_digit_count=decimal_digit_count+binary_digit_count+k0+oX
 return(d_count,decimal_digit_count,og,binary_digit_count,x_count,
  k0,ent,first,oX,tuple(dist),other,total_digit_count)
def cW(data,mode,line_size,eol):
 raw=dC(data,mode)
 (d_count,decimal_digit_count,og,binary_digit_count,x_count,
  k0,ent,first,oX,dist,other,total_digit_count)=gM(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=e1(byte,mode).encode("ascii")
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
 pA=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(d_count,decimal_digit_count,og,binary_digit_count,x_count,
  k0,ent,first,pA,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,oX,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def e0(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cW(data,alphabet_mode,line_size,eol)
def cI(body,mode,line_size,eol,o7):
 if not body:
  return b""if not o7 else None
 q0=[];pos=0
 for idx,ln in enumerate(o7):
  s9=body[pos:pos+ln]
  if len(s9)!=ln:
   return None
  pos+=ln;q0.append(s9)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in q0:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(q0)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=eo(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=eZ(m,mode)
   if mode in fK:
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in cn:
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
 back=bytes(out);again,_c,_s,_l=cW(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def iO(seq,line_size=64,alphabet_mode="primary",jj=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ib(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,on(v))if v else 0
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
  pY=(data_bits+7)//8;data_bytes=dict_bytes+pY
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pY*8-data_bits)).to_bytes(pY,"big")if pY else b""
  else:
   sym=bytes(pY)
  payload=dictionary+sym;byte_pad=pY*8-data_bits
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
  kP=(f"-----begin {member_name}-----")
  kI=(f"-----end {member_name}-----")
 else:
  kP=(f"-----BEGIN {member_name}-----")
  kI=(f"-----END {member_name}-----")
 kO=kP.encode()+eol;kH=kI.encode()+eol
 tl,mr,stats,lines=e0(payload,alphabet_mode,
  line_size,eol)
 (d_count,decimal_digit_count,o9,binary_digit_count,x_count,
  octal_digit_count,kV,ky,pA,lM,
  max_line_len,mean_line_len,nO,pV,sG,
  total_digit_count)=stats
 py=len(lines)
 rX=container_mode in("no_header_footer","header_footer_excluded")
 mP=b""if rX else kO
 mQ=b""if rX else kH;body=tl+(eol if lines else b"")
 text=mP+body+mQ
 split={"header":0 if rX else 8*len(kP),"header_crlf":0 if
  rX else 8*len(eol),"d_chars":8*d_count,"decimal_digit_chars":8*
  decimal_digit_count,"backslash_chars":8*o9,"binary_digit_chars":
  8*binary_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*nO,"other_body_chars":8*
  sG,"line_crlfs":8*len(eol)*pA,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if rX else 8*len(kI),
  "footer_crlf":0 if rX else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jl=data_bits;kN=total-jl;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rX:
   if not raw.startswith(kO):
    ok=False
   raw=raw[len(kO):]
   if not raw.endswith(kH):
    ok=False
   raw=raw[:len(raw)-len(kH)]if kH else raw
  iV=raw
  if iV!=body:
   ok=False
  jk=cI(iV,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if jk is None:
   ok=False;jk=b""
  mD=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jk)!=mD:
   ok=False
  if alphabet_mode=="check":
   if len(jk)<4:
    ok=False;jk=b""
   else:
    body,chk=(jk[:-4],jk[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jk=body
  if jk!=payload:
   ok=False
  if len(jk)!=data_bytes:
   ok=False
  fork=jk
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gB=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gB-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mq=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mq+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mq))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kN/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kN\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pD=((0,n,"decimal",data_mode,n,8*len(kO),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kP,member_name,line_size,alphabet_mode,line_size,
  data_bytes,py,len(kO),mr,pA,byte_pad,len
  (text),mr,py,kV,len(kH),len(
  kH),len(text),line_size,data_mode,len(kO),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kP.encode()),tuple(kI.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kO)),("data_bytes",data_bytes),("lines",
  py),("encoded_chars",mr),("line_breaks",pA),(
  "escape_count",kV),("text_bytes",len(text)),("d_count",d_count
  ),("decimal_digit_count",decimal_digit_count),("backslash_count",
  o9),("binary_digit_count",binary_digit_count),("x_count",x_count
  ),("octal_digit_count",octal_digit_count),("first_escape_pos",
  ky),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",nO),("digit_distribution",
  pV),("other_body_chars",sG),("body_chars",mr),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":kN,"preamble":kN,
  "payload":jl,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pD,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pA,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kN,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pA,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pA,"archive_pad_bytes":pA,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(py,mr,pA,mr),
  "trailer_hex":(tuple(kH),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kO),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kO),"main_block":len
  (kO),"file_block":len(kO),"archive_block_bytes":len(
  kO)+len(kH),"dir_offset":len(kO),
  "dir_length":py,"offsets":(len(kO),),"header_bytes":
  kO,"decimal_text":text,"escape_chars":kV,
  "decimal_data":payload,"decimal_encoded":tl}
fR=("primary","boundary","check","minimal","chrprint")
cG=("primary","boundary","check","minimal","chrprint")
b2=("descesc","dent")
cq=("binesc",)
cH=("octalesc",)
def ff(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def ex(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def fh(byte,mode):
 if mode=="minimal":
  return"\\t"+ex(byte)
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
  return"\\t"+ff(byte)
 return"\\t"+ff(byte)
def dK(data,mode):
 return"".join(fh(byte,mode)for byte in data).encode("ascii"
  )
def ey(mode):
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
def dq(m,mode):
 return m.group(1)
def g1(raw,mode):
 jA=mode in cG
 iP=mode in b2
 ke=mode in cq;ny=mode in cH
 if jA:
  dist=[0]*3
 elif iP:
  dist=[0]*10
 elif ke:
  dist=[0]*2
 elif ny:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;t_count=0;ternary_digit_count=0;og=0;decimal_digit_count=0
 x_count=0;k0=0;oX=0;pat=ey(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=dq(m,mode)
   t_count+=token.count(116);og+=token.count(92);x_count+=token.count(120)
   if jA:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif iP:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif ke:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif ny:
    k0+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oX+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-t_count-ternary_digit_count-og-decimal_digit_count\
  -x_count-k0-oX
 total_digit_count=ternary_digit_count+decimal_digit_count+k0+oX
 return(t_count,ternary_digit_count,og,decimal_digit_count,x_count
  ,k0,ent,first,oX,tuple(dist),other,total_digit_count)
def c5(data,mode,line_size,eol):
 raw=dK(data,mode)
 (t_count,ternary_digit_count,og,decimal_digit_count,x_count,
  k0,ent,first,oX,dist,other,total_digit_count)=g1(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=fh(byte,mode).encode("ascii")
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
 pA=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(t_count,ternary_digit_count,og,decimal_digit_count,x_count
  ,k0,ent,first,pA,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,oX,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def fg(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return c5(data,alphabet_mode,line_size,eol)
def cL(body,mode,line_size,eol,o7):
 if not body:
  return b""if not o7 else None
 q0=[];pos=0
 for idx,ln in enumerate(o7):
  s9=body[pos:pos+ln]
  if len(s9)!=ln:
   return None
  pos+=ln;q0.append(s9)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in q0:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(q0)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=ey(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=dq(m,mode)
   if mode in fR:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in cq:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in cH:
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
 back=bytes(out);again,_c,_s,_l=c5(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def jz(seq,line_size=64,alphabet_mode="primary",jj=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ib(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,on(v))if v else 0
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
  pY=(data_bits+7)//8;data_bytes=dict_bytes+pY
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pY*8-data_bits)).to_bytes(pY,"big")if pY else b""
  else:
   sym=bytes(pY)
  payload=dictionary+sym;byte_pad=pY*8-data_bits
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
  kP=(f"-----begin {member_name}-----")
  kI=(f"-----end {member_name}-----")
 else:
  kP=(f"-----BEGIN {member_name}-----")
  kI=(f"-----END {member_name}-----")
 kO=kP.encode()+eol;kH=kI.encode()+eol
 tl,mr,stats,lines=fg(payload,alphabet_mode,
  line_size,eol)
 (t_count,ternary_digit_count,o9,decimal_digit_count,x_count,
  octal_digit_count,kV,ky,pA,lM,
  max_line_len,mean_line_len,nO,pV,sG,
  total_digit_count)=stats
 py=len(lines)
 rX=container_mode in("no_header_footer","header_footer_excluded")
 mP=b""if rX else kO
 mQ=b""if rX else kH;body=tl+(eol if lines else b"")
 text=mP+body+mQ
 split={"header":0 if rX else 8*len(kP),"header_crlf":0 if
  rX else 8*len(eol),"t_chars":8*t_count,"ternary_digit_chars":8*
  ternary_digit_count,"backslash_chars":8*o9,"decimal_digit_chars"
  :8*decimal_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*nO,"other_body_chars":8*
  sG,"line_crlfs":8*len(eol)*pA,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if rX else 8*len(kI),
  "footer_crlf":0 if rX else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jl=data_bits;kN=total-jl;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rX:
   if not raw.startswith(kO):
    ok=False
   raw=raw[len(kO):]
   if not raw.endswith(kH):
    ok=False
   raw=raw[:len(raw)-len(kH)]if kH else raw
  iV=raw
  if iV!=body:
   ok=False
  jk=cL(iV,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if jk is None:
   ok=False;jk=b""
  mD=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jk)!=mD:
   ok=False
  if alphabet_mode=="check":
   if len(jk)<4:
    ok=False;jk=b""
   else:
    body,chk=(jk[:-4],jk[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jk=body
  if jk!=payload:
   ok=False
  if len(jk)!=data_bytes:
   ok=False
  fork=jk
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gB=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gB-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mq=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mq+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mq))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kN/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kN\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pD=((0,n,"ternary",data_mode,n,8*len(kO),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kP,member_name,line_size,alphabet_mode,line_size,
  data_bytes,py,len(kO),mr,pA,byte_pad,len
  (text),mr,py,kV,len(kH),len(
  kH),len(text),line_size,data_mode,len(kO),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kP.encode()),tuple(kI.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kO)),("data_bytes",data_bytes),("lines",
  py),("encoded_chars",mr),("line_breaks",pA),(
  "escape_count",kV),("text_bytes",len(text)),("t_count",t_count
  ),("ternary_digit_count",ternary_digit_count),("backslash_count",
  o9),("decimal_digit_count",decimal_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  ky),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",nO),("digit_distribution",
  pV),("other_body_chars",sG),("body_chars",mr),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":kN,"preamble":kN,
  "payload":jl,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pD,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pA,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kN,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pA,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pA,"archive_pad_bytes":pA,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(py,mr,pA,mr),
  "trailer_hex":(tuple(kH),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kO),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kO),"main_block":len
  (kO),"file_block":len(kO),"archive_block_bytes":len(
  kO)+len(kH),"dir_offset":len(kO),
  "dir_length":py,"offsets":(len(kO),),"header_bytes":
  kO,"ternary_text":text,"escape_chars":kV,
  "ternary_data":payload,"ternary_encoded":tl}
dB=("primary","boundary","check","minimal","chrprint")
bT=("primary","boundary","check","minimal",
 "chrprint")
bL=("ternesc",)
bK=("descesc","dent")
bS=("binesc",)
bU=("octalesc",)
def dk(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def cY(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def bI(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def dm(byte,mode):
 if mode=="minimal":
  return"\\q"+cY(byte)
 if mode=="ternesc":
  return"\\t"+bI(byte)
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
  return"\\q"+dk(byte)
 return"\\q"+dk(byte)
def cJ(data,mode):
 return"".join(dm(byte,mode)for byte in data).encode(
  "ascii")
def cZ(mode):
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
def cr(m,mode):
 return m.group(1)
def eu(raw,mode):
 fE=mode in bT
 jA=mode in bL
 iP=mode in bK
 ke=mode in bS
 ny=mode in bU
 if fE:
  dist=[0]*4
 elif jA:
  dist=[0]*3
 elif iP:
  dist=[0]*10
 elif ke:
  dist=[0]*2
 elif ny:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;q_count=0;quaternary_digit_count=0;og=0;ternary_digit_count=0
 x_count=0;k0=0;oX=0;pat=cZ(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=cr(m,mode)
   q_count+=token.count(113);og+=token.count(92);x_count+=token.count(120)
   if fE:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif jA:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif iP:
    for c in digits:
     dist[c-48]+=1
   elif ke:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif ny:
    k0+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oX+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-q_count-quaternary_digit_count-og-ternary_digit_count\
  -x_count-k0-oX
 total_digit_count=quaternary_digit_count+ternary_digit_count+k0\
  +oX
 return(q_count,quaternary_digit_count,og,ternary_digit_count,
  x_count,k0,ent,first,oX,tuple(dist),other,
  total_digit_count)
def cb(data,mode,line_size,eol):
 raw=cJ(data,mode)
 (q_count,quaternary_digit_count,og,ternary_digit_count,x_count,
  k0,ent,first,oX,dist,other,total_digit_count)=eu(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=dm(byte,mode).encode("ascii")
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
 pA=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(q_count,quaternary_digit_count,og,ternary_digit_count,
  x_count,k0,ent,first,pA,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oX,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def dl(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cb(data,alphabet_mode,line_size,eol)
def bW(body,mode,line_size,eol,o7):
 if not body:
  return b""if not o7 else None
 q0=[];pos=0
 for idx,ln in enumerate(o7):
  s9=body[pos:pos+ln]
  if len(s9)!=ln:
   return None
  pos+=ln;q0.append(s9)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in q0:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(q0)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=cZ(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=cr(m,mode)
   if mode in dB:
    value=int(digits,4)
   elif mode in bL:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in bS:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in bU:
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
 back=bytes(out);again,_c,_s,_l=cb(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def fD(seq,line_size=64,alphabet_mode="primary",jj
 ="primary",line_mode="crlf",label_mode="primary",container_mode=
 "primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ib(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,on(v))if v else 0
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
  pY=(data_bits+7)//8;data_bytes=dict_bytes+pY
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pY*8-data_bits)).to_bytes(pY,"big")if pY else b""
  else:
   sym=bytes(pY)
  payload=dictionary+sym;byte_pad=pY*8-data_bits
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
  kP=(f"-----begin {member_name}-----")
  kI=(f"-----end {member_name}-----")
 else:
  kP=(f"-----BEGIN {member_name}-----")
  kI=(f"-----END {member_name}-----")
 kO=kP.encode()+eol;kH=kI.encode()+eol
 tl,mr,stats,lines=dl(payload,alphabet_mode,
  line_size,eol)
 (q_count,quaternary_digit_count,o9,ternary_digit_count,x_count,
  octal_digit_count,kV,ky,pA,lM,
  max_line_len,mean_line_len,nO,pV,sG,
  total_digit_count)=stats
 py=len(lines)
 rX=container_mode in("no_header_footer","header_footer_excluded")
 mP=b""if rX else kO
 mQ=b""if rX else kH;body=tl+(eol if lines else b"")
 text=mP+body+mQ
 split={"header":0 if rX else 8*len(kP),"header_crlf":0 if
  rX else 8*len(eol),"q_chars":8*q_count,"quaternary_digit_chars":8
  *quaternary_digit_count,"backslash_chars":8*o9,
  "ternary_digit_chars":8*ternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*nO,
  "other_body_chars":8*sG,"line_crlfs":8*len(eol)*pA,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if rX else 8*
  len(kI),"footer_crlf":0 if rX else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jl=data_bits;kN=total-jl;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rX:
   if not raw.startswith(kO):
    ok=False
   raw=raw[len(kO):]
   if not raw.endswith(kH):
    ok=False
   raw=raw[:len(raw)-len(kH)]if kH else raw
  iV=raw
  if iV!=body:
   ok=False
  jk=bW(iV,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if jk is None:
   ok=False;jk=b""
  mD=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jk)!=mD:
   ok=False
  if alphabet_mode=="check":
   if len(jk)<4:
    ok=False;jk=b""
   else:
    body,chk=(jk[:-4],jk[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jk=body
  if jk!=payload:
   ok=False
  if len(jk)!=data_bytes:
   ok=False
  fork=jk
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gB=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gB-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mq=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mq+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mq))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kN/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kN\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pD=((0,n,"quaternary",data_mode,n,8*len(kO),8*data_bytes
  ,byte_pad,data_bytes),)
 header_vals=(kP,member_name,line_size,alphabet_mode,line_size,
  data_bytes,py,len(kO),mr,pA,byte_pad,len
  (text),mr,py,kV,len(kH),len(
  kH),len(text),line_size,data_mode,len(kO),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kP.encode()),tuple(kI.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kO)),("data_bytes",data_bytes),("lines",
  py),("encoded_chars",mr),("line_breaks",pA),(
  "escape_count",kV),("text_bytes",len(text)),("q_count",q_count
  ),("quaternary_digit_count",quaternary_digit_count),("backslash_count",
  o9),("ternary_digit_count",ternary_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  ky),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",nO),("digit_distribution",
  pV),("other_body_chars",sG),("body_chars",mr),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":kN,"preamble":kN,
  "payload":jl,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pD,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pA,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kN,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pA,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pA,"archive_pad_bytes":pA,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(py,mr,pA,mr),
  "trailer_hex":(tuple(kH),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kO),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kO),"main_block":len
  (kO),"file_block":len(kO),"archive_block_bytes":len(
  kO)+len(kH),"dir_offset":len(kO),
  "dir_length":py,"offsets":(len(kO),),"header_bytes":
  kO,"quaternary_text":text,"escape_chars":kV,
  "quaternary_data":payload,"quaternary_encoded":tl}
fP=("primary","boundary","check","minimal","chrprint")
cE=("primary","boundary","check","minimal","chrprint")
bM=("quatesc",)
b1=("ternesc",)
b0=("descesc","dent")
co=("binesc",)
cF=("octalesc",)
def e8(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def ev(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def bJ(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def bX(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def fa(byte,mode):
 if mode=="minimal":
  return"\\5"+ev(byte)
 if mode=="quatesc":
  return"\\q"+bJ(byte)
 if mode=="ternesc":
  return"\\t"+bX(byte)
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
  return"\\5"+e8(byte)
 return"\\5"+e8(byte)
def dH(data,mode):
 return"".join(fa(byte,mode)for byte in data).encode("ascii"
  )
def ew(mode):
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
def dn(m,mode):
 return m.group(1)
def gV(raw,mode):
 jo=mode in cE
 fE=mode in bM
 jA=mode in b1
 iP=mode in b0
 ke=mode in co;ny=mode in cF
 if jo:
  dist=[0]*5
 elif fE:
  dist=[0]*4
 elif jA:
  dist=[0]*3
 elif iP:
  dist=[0]*10
 elif ke:
  dist=[0]*2
 elif ny:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;five_count=0;senary_digit_count=0;og=0
 quaternary_digit_count=0;x_count=0;k0=0;oX=0
 pat=ew(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=dn(m,mode)
   if jo:
    five_count+=token.count(53)
   og+=token.count(92);x_count+=token.count(120)
   if jo:
    senary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif fE:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif jA:
    for c in digits:
     dist[c-48]+=1
   elif iP:
    for c in digits:
     dist[c-48]+=1
   elif ke:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif ny:
    k0+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oX+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-five_count-senary_digit_count-og-quaternary_digit_count\
  -x_count-k0-oX
 total_digit_count=senary_digit_count+quaternary_digit_count+k0+oX
 return(five_count,senary_digit_count,og,quaternary_digit_count,
  x_count,k0,ent,first,oX,tuple(dist),other,
  total_digit_count)
def c4(data,mode,line_size,eol):
 raw=dH(data,mode)
 (five_count,senary_digit_count,og,quaternary_digit_count,x_count,
  k0,ent,first,oX,dist,other,total_digit_count)=gV(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=fa(byte,mode).encode("ascii")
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
 pA=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(five_count,senary_digit_count,og,quaternary_digit_count,
  x_count,k0,ent,first,pA,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oX,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def e9(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return c4(data,alphabet_mode,line_size,eol)
def cK(body,mode,line_size,eol,o7):
 if not body:
  return b""if not o7 else None
 q0=[];pos=0
 for idx,ln in enumerate(o7):
  s9=body[pos:pos+ln]
  if len(s9)!=ln:
   return None
  pos+=ln;q0.append(s9)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in q0:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(q0)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=ew(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=dn(m,mode)
   if mode in fP:
    value=int(digits,5)
   elif mode in bM:
    value=int(digits,4)
   elif mode in b1:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in co:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in cF:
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
 back=bytes(out);again,_c,_s,_l=c4(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def jn(seq,line_size=64,alphabet_mode="primary",jj=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ib(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,on(v))if v else 0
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
  pY=(data_bits+7)//8;data_bytes=dict_bytes+pY
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pY*8-data_bits)).to_bytes(pY,"big")if pY else b""
  else:
   sym=bytes(pY)
  payload=dictionary+sym;byte_pad=pY*8-data_bits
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
  kP=(f"-----begin {member_name}-----")
  kI=(f"-----end {member_name}-----")
 else:
  kP=(f"-----BEGIN {member_name}-----")
  kI=(f"-----END {member_name}-----")
 kO=kP.encode()+eol;kH=kI.encode()+eol
 tl,mr,stats,lines=e9(payload,alphabet_mode,
  line_size,eol)
 (five_count,senary_digit_count,o9,quaternary_digit_count,x_count,
  octal_digit_count,kV,ky,pA,lM,
  max_line_len,mean_line_len,nO,pV,sG,
  total_digit_count)=stats
 py=len(lines)
 rX=container_mode in("no_header_footer","header_footer_excluded")
 mP=b""if rX else kO
 mQ=b""if rX else kH;body=tl+(eol if lines else b"")
 text=mP+body+mQ
 split={"header":0 if rX else 8*len(kP),"header_crlf":0 if
  rX else 8*len(eol),"five_chars":8*five_count,"senary_digit_chars"
  :8*senary_digit_count,"backslash_chars":8*o9,
  "quaternary_digit_chars":8*quaternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*nO,
  "other_body_chars":8*sG,"line_crlfs":8*len(eol)*pA,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if rX else 8*
  len(kI),"footer_crlf":0 if rX else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jl=data_bits;kN=total-jl;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rX:
   if not raw.startswith(kO):
    ok=False
   raw=raw[len(kO):]
   if not raw.endswith(kH):
    ok=False
   raw=raw[:len(raw)-len(kH)]if kH else raw
  iV=raw
  if iV!=body:
   ok=False
  jk=cK(iV,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if jk is None:
   ok=False;jk=b""
  mD=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jk)!=mD:
   ok=False
  if alphabet_mode=="check":
   if len(jk)<4:
    ok=False;jk=b""
   else:
    body,chk=(jk[:-4],jk[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jk=body
  if jk!=payload:
   ok=False
  if len(jk)!=data_bytes:
   ok=False
  fork=jk
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gB=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gB-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mq=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mq+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mq))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kN/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kN\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pD=((0,n,"quinary",data_mode,n,8*len(kO),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kP,member_name,line_size,alphabet_mode,line_size,
  data_bytes,py,len(kO),mr,pA,byte_pad,len
  (text),mr,py,kV,len(kH),len(
  kH),len(text),line_size,data_mode,len(kO),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kP.encode()),tuple(kI.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kO)),("data_bytes",data_bytes),("lines",
  py),("encoded_chars",mr),("line_breaks",pA),(
  "escape_count",kV),("text_bytes",len(text)),("five_count",
  five_count),("senary_digit_count",senary_digit_count),(
  "backslash_count",o9),("quaternary_digit_count",
  quaternary_digit_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",ky),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  nO),("digit_distribution",pV),("other_body_chars",
  sG),("body_chars",mr),("total_digit_count",
  total_digit_count))
 return{"total":total,"header":kN,"preamble":kN,
  "payload":jl,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pD,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pA,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kN,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pA,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pA,"archive_pad_bytes":pA,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(py,mr,pA,mr),
  "trailer_hex":(tuple(kH),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kO),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kO),"main_block":len
  (kO),"file_block":len(kO),"archive_block_bytes":len(
  kO)+len(kH),"dir_offset":len(kO),
  "dir_length":py,"offsets":(len(kO),),"header_bytes":
  kO,"quinary_text":text,"escape_chars":kV,
  "quinary_data":payload,"quinary_encoded":tl}
def cg(seq,line_size=64,alphabet_mode="primary",
 jj="primary",line_mode="crlf",label_mode="primary",
 container_mode="primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ib(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,on(v))if v else 0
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
  pY=(data_bits+7)//8;data_bytes=dict_bytes+pY
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pY*8-data_bits)).to_bytes(pY,"big")if pY else b""
  else:
   sym=bytes(pY)
  payload=dictionary+sym;byte_pad=pY*8-data_bits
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
  kP=(f"-----begin {member_name}-----")
  kI=(f"-----end {member_name}-----")
 else:
  kP=(f"-----BEGIN {member_name}-----")
  kI=(f"-----END {member_name}-----")
 kO=kP.encode()+eol;kH=kI.encode()+eol
 tl,mr,stats,lines=bO(payload,
  alphabet_mode,line_size,eol)
 (x_marker_count,pentaquadragesary_digit_count,o9,
  tetraquadragesary_digit_count,x_count,octal_digit_count,kV,
  ky,pA,lM,max_line_len,mean_line_len,nO,
  pV,sG,total_digit_count)=stats
 py=len(lines)
 rX=container_mode in("no_header_footer","header_footer_excluded")
 mP=b""if rX else kO
 mQ=b""if rX else kH;body=tl+(eol if lines else b"")
 text=mP+body+mQ
 split={"header":0 if rX else 8*len(kP),"header_crlf":0 if
  rX else 8*len(eol),"x_marker_chars":8*x_marker_count,
  "pentaquadragesary_digit_chars":8*pentaquadragesary_digit_count,
  "backslash_chars":8*o9,"tetraquadragesary_digit_chars":8*
  tetraquadragesary_digit_count,"x_chars":8*x_count,"octal_digit_chars":8
  *octal_digit_count,"hex_digit_chars":8*nO,"other_body_chars":8*
  sG,"line_crlfs":8*len(eol)*pA,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if rX else 8*len(kI),
  "footer_crlf":0 if rX else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jl=data_bits;kN=total-jl;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rX:
   if not raw.startswith(kO):
    ok=False
   raw=raw[len(kO):]
   if not raw.endswith(kH):
    ok=False
   raw=raw[:len(raw)-len(kH)]if kH else raw
  iV=raw
  if iV!=body:
   ok=False
  jk=bC(iV,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if jk is None:
   ok=False;jk=b""
  mD=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jk)!=mD:
   ok=False
  if alphabet_mode=="check":
   if len(jk)<4:
    ok=False;jk=b""
   else:
    body,chk=(jk[:-4],jk[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jk=body
  if jk!=payload:
   ok=False
  if len(jk)!=data_bytes:
   ok=False
  fork=jk
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gB=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gB-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mq=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mq+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mq))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kN/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kN\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pD=((0,n,"icosididary",data_mode,n,8*len(kO),8*
  data_bytes,byte_pad,data_bytes),)
 header_vals=(kP,member_name,line_size,alphabet_mode,line_size,
  data_bytes,py,len(kO),mr,pA,byte_pad,len
  (text),mr,py,kV,len(kH),len(
  kH),len(text),line_size,data_mode,len(kO),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kP.encode()),tuple(kI.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kO)),("data_bytes",data_bytes),("lines",
  py),("encoded_chars",mr),("line_breaks",pA),(
  "escape_count",kV),("text_bytes",len(text)),("x_marker_count",
  x_marker_count),("pentaquadragesary_digit_count",
  pentaquadragesary_digit_count),("backslase_count",o9),(
  "tetraquadragesary_digit_count",tetraquadragesary_digit_count),(
  "x_count",x_count),("octal_digit_count",octal_digit_count),(
  "first_escape_pos",ky),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",nO),(
  "digit_distribution",pV),("other_body_chars",sG),(
  "body_chars",mr),("total_digit_count",total_digit_count))
 return{"total":total,"header":kN,"preamble":kN,
  "payload":jl,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pD,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pA,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kN,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pA,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pA,"archive_pad_bytes":pA,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(py,mr,pA,mr),
  "trailer_hex":(tuple(kH),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kO),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kO),"main_block":len
  (kO),"file_block":len(kO),"archive_block_bytes":len(
  kO)+len(kH),"dir_offset":len(kO),
  "dir_length":py,"offsets":(len(kO),),"header_bytes":
  kO,"pentaquadragesary_text":text,"escape_chars":kV,
  "pentaquadragesary_data":payload,"pentaquadragesary_encoded":tl}
def bQ(ids):
 key=tuple(ids)
 if key in fO:
  return fO[key]
 result=bc(list(ids));fO[key]=result
 return result
def bc(ids):
 freq=kJ(ids);n,v=len(ids),len(freq);vk=vk_of(freq)
 freqs=list(freq.values());v1,v2=vk.get(1,0),vk.get(2,0)
 h=eO(freq)if n else 0.0;h_bits=h/math.log(2)
 ln_v=math.log(v)if v>1 else 0.0;even=ratio(h,ln_v)
 plugin=(r12(h),r12(h_bits),r12(h/math.log(10)),r12(math.exp(h))if n else
  0.0,r12(even),r12(1-even)if ln_v>0 else 0.0,r12(ln_v-h)if v else 0.0)
 core=cg(ids)
 bZ=float(cg(ids,alphabet_mode=
  "tetraquadragesc")["total"])
 cB=float(cg(ids,alphabet_mode=
  "triquadragesc")["total"])
 ct=float(cg(ids,alphabet_mode=
  "duoquadragesc")["total"])
 ce=float(cg(ids,alphabet_mode=
  "henaquadragesc")["total"])
 dA=float(cg(ids,alphabet_mode=
  "quadragesc")["total"])
 cd=float(cg(ids,alphabet_mode=
  "enneatriacontesc")["total"])
 cy=float(cg(ids,alphabet_mode=
  "octatriacontesc")["total"])
 cf=float(cg(ids,alphabet_mode=
  "heptatriacontesc")["total"])
 cx=float(cg(ids,alphabet_mode=
  "hexatriacontesc")["total"])
 ck=float(cg(ids,alphabet_mode=
  "pentatriacontesc")["total"])
 cm=float(cg(ids,alphabet_mode=
  "tetratriacontesc")["total"])
 cT=float(cg(ids,alphabet_mode=
  "tritriacontesc")["total"])
 c9=float(cg(ids,alphabet_mode=
  "dotriacontesc")["total"])
 cO=float(cg(ids,alphabet_mode=
  "hentriacontesc")["total"])
 eg=float(cg(ids,alphabet_mode=
  "triacontesc")["total"])
 dv=float(cg(ids,alphabet_mode=
  "enneaicosesc")["total"])
 ea=float(cg(ids,alphabet_mode=
  "octaicosesc")["total"])
 dx=float(cg(ids,alphabet_mode=
  "heptaicosesc")["total"])
 d5=float(cg(ids,alphabet_mode=
  "hexaicosesc")["total"])
 dz=float(cg(ids,alphabet_mode=
  "pentaicosesc")["total"])
 cQ=float(cg(ids,alphabet_mode=
  "icositetresc")["total"])
 dy=float(cg(ids,alphabet_mode=
  "icositriesc")["total"])
 d6=float(cg(ids,alphabet_mode=
  "icosididesc")["total"])
 d7=float(cg(ids,alphabet_mode=
  "icosihenesc")["total"])
 hn=float(cg(ids,alphabet_mode="icosaesc")
  ["total"])
 dS=float(cg(ids,alphabet_mode=
  "enneaesc")["total"])
 eM=float(cg(ids,alphabet_mode=
  "octaesc")["total"])
 d0=float(cg(ids,alphabet_mode=
  "heptaesc")["total"])
 eF=float(cg(ids,alphabet_mode=
  "hexaesc")["total"])
 eb=float(cg(ids,alphabet_mode=
  "pentaesc")["total"])
 ef=float(cg(ids,alphabet_mode=
  "tetraesc")["total"])
 fG=float(cg(ids,alphabet_mode="triesc")
  ["total"])
 fr=float(cg(ids,alphabet_mode="duoesc")
  ["total"])
 gG=float(cg(ids,alphabet_mode="unesc")[
  "total"])
 jf=float(cg(ids,alphabet_mode="nonesc")[
  "total"])
 gs=float(cg(ids,alphabet_mode="octesc")[
  "total"])
 fF=float(cg(ids,alphabet_mode="septesc"
  )["total"])
 jq=float(cg(ids,alphabet_mode="senesc")[
  "total"])
 hz=float(jn(ids)["total"])
 eP=float(fD(ids)["total"])
 hH=float(jz(ids)["total"])
 g6=float(iO(ids)["total"])
 iD=float(kd(ids)["total"])
 oY=float(rr(ids)["total"]);k1=float(nx(ids)["total"])
 lk=float(nJ(ids)["total"])
 k5=float(nE(ids)["total"]);rx=float(tz(ids)["total"])
 oy=float(q4(ids)["total"]);mY=float(oW(ids)["total"])
 nR=float(p6(ids)["total"]);nV=float(p8(ids)["total"])
 nC=float(pG(ids)["total"]);pC=float(sb(ids)["total"])
 sf=float(t2(ids)["total"]);iA=float(ka(ids)["total"])
 qe=float(sQ(ids)["total"])
 iv=float(j5(ids)["total"])
 ix=float(j7(ids)["total"])
 iw=float(j6(ids)["total"])
 iz=float(j9(ids)["total"])
 it=float(j3(ids)["total"])
 iu=float(j4(ids)["total"])
 iy=float(j8(ids)["total"])
 nZ=float(qd(ids)["total"]);qc=float(sO(ids)["total"])
 p9=float(sL(ids)["total"]);o0=float(ru(ids)["total"])
 oZ=float(rt(ids)["total"]);oU=float(rp(ids)["total"])
 qa=float(sM(ids)["total"]);pB=float(r9(ids)["total"])
 qj=float(sS(ids)["total"]);od=float(qP(ids)["total"])
 o6=float(rD(ids)["total"]);oe=float(qQ(ids)["total"])
 om=float(qW(ids)["total"]);pK=float(sg(ids)["total"])
 qO=float(s0(ids)["total"]);mp=float(ox(ids)["total"])
 p2=float(sF(ids)["total"])
 jr=float(li(ids)["total"])
 qh=float(sR(ids)["total"]);n0=float(qi(ids)["total"])
 mS=float(oV(ids)["total"]);sP=float(uy(ids)["total"])
 kj=float(ma(ids)["total"]);po=float(rQ(ids)["total"])
 gf=float(g2(ids,0.5)[0])if n else 0.0
 kX=float(ng(ids)["total"])
 nh=float(pm(ids)["total"]);ne=float(pj(ids)["total"])
 pg=float(rM(ids)["total"]);nf=float(pk(ids)["total"])
 pl=float(rO(ids)["total"])
 jv=float(lr(ids)["total"])
 pf=float(rJ(ids)["total"]);n1=float(qk(ids)["total"])
 iF=float(ki(ids)["total"])
 g7=float(iQ(ids)["total"]);b_lz=float(core["total"])
 per_token=ratio(b_lz,n);occ_lengths=core["allocated"];tj=mv(ids)
 pm_c=tX(ids);gol=kL(ids);rans_c=pJ(ids);tans_c=p1(ids)
 o5,_,_=i1(freq)
 mZ=float(sum(f*o5[x]for x,f in freq.items()))
 hE=float(sum(f*(0 if f==n else math.ceil(-math.log2(f/n)))for
  f in freq.values()))if n else 0.0
 tA=n*h_bits;_,rL=tE(ids);bwt=qV(ids);ppm=sd(ids)
 ctw=q5(ids);rep=gx(ids);dmc=rb(ids)
 ni=float(pn(ids)["total"])
 jh=[("pentaquadragesary",b_lz),("tetraquadragesary",
  bZ),("triquadragesary",cB),(
  "duoquadragesary",ct),("henaquadragesary",
  ce),("quadragesary",dA),(
  "enneatriacontary",cd),("octatriacontary",
  cy),("heptatriacontary",cf),(
  "hexatriacontary",cx),("pentatriacontary",
  ck),("tetratriacontary",cm),(
  "tritriacontary",cT),("dotriacontary",
  c9),("hentriacontary",cO),(
  "triacontary",eg),("enneaicosary",dv),(
  "octaicosary",ea),("heptaicosary",dx),(
  "hexaicosary",d5),("pentaicosary",dz),(
  "icositetradary",cQ),("icositridary",
  dy),("icosididary",d6),("icosihenary",
  d7),("icosary",hn),("enneadecary",
  dS),("octodecary",eM),("heptadecary",
  d0),("hexadecary",eF),("pentadecary",
  eb),("tetradecary",ef),("tridecary",
  fG),("duodecary",fr),("undecary",
  gG),("nonary",jf),("octonary",gs),(
  "septenary",fF),("senary",jq),("quinary",
  hz),("quaternary",eP),("ternary",hH
  ),("decimal",g6),("binary",iD),("hex",oY),(
  "octal",k1),("shell",lk),("regex",k5),("js",
  rx),("css",oy),("hent",mY),("uesc",nR),(
  "utf7",nV),("puny",nC),("pct",pC),("qp",sf
  ),("base91",iA),("z85",qe),("base45",iv),(
  "base62",ix),("base58",iw),("base85",iz),
  ("base16",it),("base32",iu),("base64",iy)
  ,("yenc",nZ),("xxe",qc),("uue",p9),("hqx",
  o0),("hog",oZ),("grp",oU),("wad",qa),("pak"
  ,pB),("zoo",qj),("arc",od),("lha",o6),(
  "arj",oe),("cab",om),("rar",pK),("ar",qO),(
  "cpio",mp),("tar",p2),("7z",jr),("zip",
  qh),("zlib",n0),("gzip",mS),("xz",sP),(
  "bzip2",kj),("lzx",po),("lznt1",kX),("lzrw",
  nh),("lzjb",ne),("lzf",pg),("lzma",nf),(
  "lzo",pl),("snappy",jv),("lz4",pf),("zstd",
  n1),("brotli",iF),("deflate",g7),("lzss",
  ni),("lzw",float(rP(ids)["total"])),("lz77",ni),(
  "adaptive_huffman",float(g3(ids))),("elias_delta",float(
  tj["totals"]["delta"])),("elias_gamma",float(tj["totals"][
  "gamma"])),("elias_omega",float(tj["totals"]["omega"])),(
  "package_merge",float(pm_c["total"])),("golomb",float(gol["total"])),(
  "huffman",mZ),("shannon_length",hE),("fixed_length",
  float(n*on(v))if v>1 else 0.0),("byte_8n",float(8*n)),(
  "arithmetic_ideal",tA),("arithmetic_terminated",tA+2 if n
  else 0.0),("adaptive_arithmetic",gf),("tans",tans_c[
  "total_bits"]),("rans",rans_c["total_bits"]),("dmc",dmc["total_bits"]),
  ("repair",rep["b_fixed"]),("ctw",ctw["total_bits"]),("ppm",ppm[
  "total_bits"]),("bwt_mtf",bwt["b_mtf"]),("lz78",rL)]
 kn=tuple((label,r12(other),r12(b_lz-other),r12(ratio(b_lz,other
  )),r12(other-b_lz),r12(ratio(other,b_lz)))for label,other in
  jh)
 elems=core["elements"];counts=core["counts"];pb=counts.get("literal",0)
 rep_n=0;mE=0;ul=pb;i9=core["archive_blocks"]
 gE=core["extra_n"];s6=core["chunks"]
 def pX(vals):
  return(r12(tM(vals)),r12(pu(vals)),min(vals)if vals else 0,
   max(vals)if vals else 0,r12(tY(vals)))
 def oC(vals):
  cnts=Counter(vals)
  return tuple((x,cnts[x],r12(ratio(cnts[x],len(vals))))for x in sorted(
   cnts))
 def mj(pairs):
  tot=sum(c for _lab,c in pairs)
  return tuple((lab,c,r12(ratio(c,tot)))for lab,c in pairs)
 lit_freq=core["lit_freq"];rF=[(x,lit_freq.get(x,0))for x in core["distinct"]]
 tC=sorted(rF,key=lambda r:(-r[1],repr(r[0])))[:10]
 m9=sorted(rF,key=lambda r:(r[1],repr(r[0])))[:10]
 width_v=on(v)if v>1 else 0;header=core["header"];payload=core["payload"]
 split=core["split"]
 nL=tuple((label,bits,r12(ratio(bits,b_lz)))for label,bits in((
  "header",split["header"]),("header_crlf",split["header_crlf"]),(
  "x_marker_chars",split["x_marker_chars"]),(
  "pentaquadragesary_digit_chars",split["pentaquadragesary_digit_chars"])
  ,("backslash_chars",split["backslash_chars"]),(
  "tetraquadragesary_digit_chars",split["tetraquadragesary_digit_chars"])
  ,("x_chars",split["x_chars"]),("octal_digit_chars",split[
  "octal_digit_chars"]),("hex_digit_chars",split["hex_digit_chars"]),(
  "other_body_chars",split["other_body_chars"]),("line_crlfs",split[
  "line_crlfs"]),("final_crlf",split["final_crlf"]),("footer",split[
  "footer"]),("footer_crlf",split["footer_crlf"]),))
 ue=tuple((label,r12(other),r12(other-b_lz),r12(ratio(other,b_lz)))
  for label,other in(("fixed_length",float(n*width_v)),("stored",float(8+
  8*n)),("byte_8n",float(8*n))))
 ml_vals=core["ml_vals"];of_vals=core["of_vals"];kl=[e[6]for e in elems]
 hy=(core["total"],r12(per_token),r12(ratio(payload,n)),r12(
  per_token-h_bits),r12(ratio(per_token,h_bits)),r12(ratio(h_bits,
  per_token)),r12(b_lz-tA),header,payload,r12(ratio(header,b_lz)),
  r12(ratio(payload,b_lz)),ul,pb,rep_n,mE,s6,
  i9,gE,n,r12(ratio(ul,n)),r12(ratio(n,n)),r12
  (ratio(rep_n+mE,ul)),pX(ml_vals),pX(of_vals)
  ,pX(kl),oC(ml_vals),oC(of_vals),oC
  (core["rep_slots"]),oC([e[2]for e in elems]),nL,(core[
  "wlit"],core["chunk_size"],core["window"]),(s6,i9,
  gE),(ul,s6,n),tuple(tC),tuple(m9),(
  core["decode_ok"],core["covered"],core["consumed"],core["trailing"]),
  ue,mj((("ml_2",sum(1 for x in ml_vals if x==2)),("ml_3",
  sum(1 for x in ml_vals if x==3)),("ml_4_6",sum(1 for x in ml_vals if 4
  <=x<=6)),("ml_7_12",sum(1 for x in ml_vals if 7<=x<=12)),("ml_13_32",
  sum(1 for x in ml_vals if 13<=x<=32)),("ml_33_plus",sum(1 for x in
  ml_vals if x>=33)))),mj((("of_1",sum(1 for x in of_vals if x==1
  )),("of_2",sum(1 for x in of_vals if x==2)),("of_3_4",sum(1 for x in
  of_vals if 3<=x<=4)),("of_5_8",sum(1 for x in of_vals if 5<=x<=8)),(
  "of_9_32",sum(1 for x in of_vals if 9<=x<=32)),("of_33_plus",sum(1 for
  x in of_vals if x>=33)))),tuple((lab,c,r12(ratio(c,tot)))for lab,c,tot
  in(("entry",s6,s6),("header_block",i9,s6),(
  "extra_block",gE,s6),("token",ul,ul),(
  "literal",pb,ul),("rep_match",rep_n,ul),(
  "explicit_match",mE,ul),("match",rep_n+mE,ul)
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
 lv=(list(elems[:10]),list(elems[max(0,len(elems)-10):]))
 ks=sorted({k for k in(1,2,4,8,16,32,64,128,256)if k<=n}|({n}if n else
  set()))
 k3,prev=[],None
 for k in ks:
  pc=cg(ids[:k]);pay_k=pc["total"];elem_k=len(pc["elements"])
  vals=(float(pay_k),ratio(pay_k,k),ratio(pay_k,k))
  if prev is None:
   tf=(0.0,)*6
  else:
   tf=(r12(vals[0]-prev[0]),r12(ratio(vals[0],prev[0])),r12(vals[1]-
    prev[1]),r12(ratio(vals[1],prev[1])),r12(vals[2]-prev[2]),r12(ratio(
    vals[2],prev[2])))
  k3.append((k,elem_k,pay_k,r12(vals[1]),r12(vals[2]))+tf);prev=vals
 bY=(hy,kn,lv,tuple(
  k3))
 primary=per_token
 def lw(label,seq=None,**kw):
  if seq is None:
   seq=ids
  seq=list(seq);c=cg(seq,**kw);bpt=ratio(c["total"],len(seq))
  return(label,c["total"],r12(bpt),c["header"],c["payload"],len(c[
   "elements"]),c["counts"].get("rep_match",0)+c["counts"].get(
   "explicit_match",0),c["counts"].get("uncompressed_chunk",0),r12(bpt-
   per_token),r12(ratio(bpt,per_token)),c["decode_ok"])
 hapax={x for x,f in freq.items()if f==1};dis={x for x,f in freq.items()if f<2}
 def mb(cap_k):
  seen=Counter();out=[]
  for x in ids:
   seen[x]+=1;out.append(x if seen[x]<=cap_k else"__overflow__")
  return out
 jB=[lw("line_76",line_size=76),lw("line_72",
  line_size=72),lw("no_wrapping",line_size=0),lw(
  "escape_boundary_60",alphabet_mode="boundary",line_size=60),lw
  ("minimal_pentaquadragesary",alphabet_mode="minimal"),lw(
  "tetraquadragesary_escape",alphabet_mode="tetraquadragesc"),lw
  ("triquadragesary_escape",alphabet_mode="triquadragesc"),lw(
  "duoquadragesary_escape",alphabet_mode="duoquadragesc"),lw(
  "henaquadragesary_escape",alphabet_mode="henaquadragesc"),lw(
  "quadragesary_escape",alphabet_mode="quadragesc"),lw(
  "enneatriacontary_escape",alphabet_mode="enneatriacontesc"),lw
  ("octatriacontary_escape",alphabet_mode="octatriacontesc"),lw(
  "heptatriacontary_escape",alphabet_mode="heptatriacontesc"),lw
  ("hexatriacontary_escape",alphabet_mode="hexatriacontesc"),lw(
  "pentatriacontary_escape",alphabet_mode="pentatriacontesc"),lw
  ("tetratriacontary_escape",alphabet_mode="tetratriacontesc"),
  lw("tritriacontary_escape",alphabet_mode="tritriacontesc"),
  lw("dotriacontary_escape",alphabet_mode="dotriacontesc"),
  lw("hentriacontary_escape",alphabet_mode="hentriacontesc"),
  lw("triacontary_escape",alphabet_mode="triacontesc"),
  lw("enneaicosary_escape",alphabet_mode="enneaicosesc"),
  lw("octaicosary_escape",alphabet_mode="octaicosesc"),
  lw("heptaicosary_escape",alphabet_mode="heptaicosesc"),
  lw("hexaicosary_escape",alphabet_mode="hexaicosesc"),
  lw("pentaicosary_escape",alphabet_mode="pentaicosesc"),
  lw("icositetradary_escape",alphabet_mode="icositetresc"),
  lw("icositridary_escape",alphabet_mode="icositriesc"),
  lw("icosididary_escape",alphabet_mode="icosididesc"),
  lw("icosihenary_escape",alphabet_mode="icosihenesc"),
  lw("icosary_escape",alphabet_mode="icosaesc"),lw(
  "enneadecary_escape",alphabet_mode="enneaesc"),lw(
  "octodecary_escape",alphabet_mode="octaesc"),lw(
  "heptadecary_escape",alphabet_mode="heptaesc"),lw(
  "hexadecary_escape",alphabet_mode="hexaesc"),lw(
  "pentadecary_escape",alphabet_mode="pentaesc"),lw(
  "tetradecary_escape",alphabet_mode="tetraesc"),lw(
  "tridecary_escape",alphabet_mode="triesc"),lw(
  "duodecary_escape",alphabet_mode="duoesc"),lw(
  "undecary_escape",alphabet_mode="unesc"),lw("nonary_escape",
  alphabet_mode="nonesc"),lw("octonary_escape",alphabet_mode=
  "octesc"),lw("septenary_escape",alphabet_mode="septesc"),
  lw("senary_escape",alphabet_mode="senesc"),lw(
  "quinary_escape",alphabet_mode="quinesc"),lw(
  "quaternary_escape",alphabet_mode="quatesc"),lw(
  "ternary_escape",alphabet_mode="ternesc"),lw("decimal_escape",
  alphabet_mode="descesc"),lw("decimal_entity",alphabet_mode=
  "dent"),lw("binary_escape",alphabet_mode="binesc"),lw
  ("hex_escape",alphabet_mode="hexesc"),lw("octal_escape",
  alphabet_mode="octalesc"),lw("shell_escape",alphabet_mode=
  "shellesc"),lw("regex_escape",alphabet_mode="regexesc"),
  lw("js_escape",alphabet_mode="jsesc"),lw("css_escape"
  ,alphabet_mode="cssesc"),lw("html_entity",alphabet_mode="hent"
  ),lw("chr_printable",alphabet_mode="chrprint"),lw(
  "checksum_double_sha256",alphabet_mode="check"),lw("lf",
  line_mode="lf"),lw("longer_label",label_mode="longer"),
  lw("no_header_footer",container_mode="no_header_footer"),
  lw("header_footer_excluded",container_mode=
  "header_footer_excluded"),lw("crlfs_excluded",container_mode=
  "crlfs_excluded"),lw("container_excluded",container_mode=
  "data_only"),lw("data_8bit",data_mode="byte8"),lw(
  "data_utf8_newline",data_mode="utf8"),lw("data_dictionary",
  data_mode="dictionary"),lw("reversed",list(reversed(ids))),
  lw("hapax_merged",["__hapax__"if x in hapax else x for x in
  ids]),lw("hapax_removed",[x for x in ids if x not in hapax]),
  lw("dis_merged",["__dis__"if x in dis else x for x in ids])]
 for cap_k in(2,3,5):
  jB.append(lw(f"cap_{cap_k}_overflow",mb(
   cap_k)))
 half=n//2
 tT=[lw("first_half",ids[:half]),lw("second_half",
  ids[half:]),lw("even_positions",ids[1::2]),lw(
  "odd_positions",ids[0::2])]
 if hapax:
  oF=ib(hapax)[0];rc=[x for x in ids if x!=oF]
 else:
  rc=list(ids)
 th=[]
 for x in ids:
  th.append(x)
  if x in hapax:
   th.append(x)
 le=[lw("drop_one_hapax_type",rc),lw(
  "duplicate_hapax",th)]
 variants=(tuple(jB),tuple(tT),tuple(le))
 sgt=ug(freq)if n else{"h":0.0,"p0":0.0}
 sy=(sgt["h"]-sgt["p0"]*math.log(sgt["p0"]/v1)if sgt["p0"]>0 and v1
  >0 else sgt["h"])
 sb_h=nG(freq)[0];katz_h=i3(freq)[0];jm_h=mA(jm_qs(freqs))
 kn_h,mkn_h,_=m6(freq);wb_h,qb,_=nX(freq)
 tn,so,sd_b=fm(ids);huff_l=ratio(mZ,n)
 pS=ratio(hE,n);tq=float(on(v))if v>1 else 0.0
 jY=(g2(ids,0.5)[0]/n if n else 0.0);lz_pt=ratio(rL,n)
 lz_c=len(nd(ids)["phrases"]);tG=lz_c*math.log2(n)/n if n>1 else 0.0
 ln2=math.log(2);ppm_pt=ratio(ppm["total_bits"],n)
 tZ=ratio(sum(ppm["escape_counts"].values()),n)
 tn=[("pentaquadragesary",ratio(b_lz,n)*ln2),("tetraquadragesary",
  ratio(bZ,n)*ln2),("triquadragesary",ratio(
  cB,n)*ln2),("duoquadragesary",ratio(
  ct,n)*ln2),("henaquadragesary",ratio(
  ce,n)*ln2),("quadragesary",ratio(dA
  ,n)*ln2),("enneatriacontary",ratio(cd,n)*ln2),(
  "octatriacontary",ratio(cy,n)*ln2),(
  "heptatriacontary",ratio(cf,n)*ln2),(
  "hexatriacontary",ratio(cx,n)*ln2),(
  "pentatriacontary",ratio(ck,n)*ln2),(
  "tetratriacontary",ratio(cm,n)*ln2),(
  "tritriacontary",ratio(cT,n)*ln2),("dotriacontary",
  ratio(c9,n)*ln2),("hentriacontary",ratio(
  cO,n)*ln2),("triacontary",ratio(eg,n)*
  ln2),("enneaicosary",ratio(dv,n)*ln2),("octaicosary",
  ratio(ea,n)*ln2),("heptaicosary",ratio(
  dx,n)*ln2),("hexaicosary",ratio(d5,n)*
  ln2),("pentaicosary",ratio(dz,n)*ln2),("icositetradary"
  ,ratio(cQ,n)*ln2),("icositridary",ratio(
  dy,n)*ln2),("icosididary",ratio(d6,n)*
  ln2),("icosihenary",ratio(d7,n)*ln2),("icosary",ratio(
  hn,n)*ln2),("enneadecary",ratio(dS,n)*ln2),(
  "octodecary",ratio(eM,n)*ln2),("heptadecary",ratio(
  d0,n)*ln2),("hexadecary",ratio(eF,n)*ln2),
  ("pentadecary",ratio(eb,n)*ln2),("tetradecary",ratio(
  ef,n)*ln2),("tridecary",ratio(fG,n)*ln2),(
  "duodecary",ratio(fr,n)*ln2),("undecary",ratio(
  gG,n)*ln2),("nonary",ratio(jf,n)*ln2),("octonary"
  ,ratio(gs,n)*ln2),("septenary",ratio(fF,n)*ln2
  ),("senary",ratio(jq,n)*ln2),("quinary",ratio(hz,n
  )*ln2),("quaternary",ratio(eP,n)*ln2),("ternary",ratio(
  hH,n)*ln2),("decimal",ratio(g6,n)*ln2),("binary",
  ratio(iD,n)*ln2),("hex",ratio(oY,n)*ln2),("octal",
  ratio(k1,n)*ln2),("shell",ratio(lk,n)*ln2),("regex",
  ratio(k5,n)*ln2),("js",ratio(rx,n)*ln2),("css",ratio(
  oy,n)*ln2),("hent",ratio(mY,n)*ln2),("uesc",ratio(
  nR,n)*ln2),("utf7",ratio(nV,n)*ln2),("puny",ratio(
  nC,n)*ln2),("pct",ratio(pC,n)*ln2),("qp",ratio(sf,
  n)*ln2),("base91",ratio(iA,n)*ln2),("z85",ratio(qe,n)*
  ln2),("base45",ratio(iv,n)*ln2),("base62",ratio(ix,
  n)*ln2),("base58",ratio(iw,n)*ln2),("base85",ratio(
  iz,n)*ln2),("base16",ratio(it,n)*ln2),("base32",
  ratio(iu,n)*ln2),("base64",ratio(iy,n)*ln2),("yenc"
  ,ratio(nZ,n)*ln2),("xxe",ratio(qc,n)*ln2),("uue",ratio(
  p9,n)*ln2),("hqx",ratio(o0,n)*ln2),("hog",ratio(oZ
  ,n)*ln2),("grp",ratio(oU,n)*ln2),("wad",ratio(qa,n)*ln2),
  ("pak",ratio(pB,n)*ln2),("zoo",ratio(qj,n)*ln2),("arc",
  ratio(od,n)*ln2),("lha",ratio(o6,n)*ln2),("arj",ratio(
  oe,n)*ln2),("cab",ratio(om,n)*ln2),("rar",ratio(pK
  ,n)*ln2),("ar",ratio(qO,n)*ln2),("cpio",ratio(mp,n)*ln2),
  ("tar",ratio(p2,n)*ln2),("7z",ratio(jr,n)*ln2),("zip",
  ratio(qh,n)*ln2),("zlib",ratio(n0,n)*ln2),("gzip",ratio(
  mS,n)*ln2),("xz",ratio(sP,n)*ln2),("bzip2",ratio(
  kj,n)*ln2),("lzx",ratio(po,n)*ln2),("lznt1",ratio(
  kX,n)*ln2),("lzrw",ratio(nh,n)*ln2),("lzjb",ratio(
  ne,n)*ln2),("lzf",ratio(pg,n)*ln2),("lzma",ratio(
  nf,n)*ln2),("lzo",ratio(pl,n)*ln2),("snappy",ratio(
  jv,n)*ln2),("lz4",ratio(pf,n)*ln2),("zstd",ratio(
  n1,n)*ln2),("brotli",ratio(iF,n)*ln2),("deflate",
  ratio(g7,n)*ln2),("lzss",ratio(ni,n)*ln2),("lzw",
  ratio(rP(ids)["total"],n)*ln2),("lz77",ratio(ni,n)*ln2),(
  "adaptive_huffman",ratio(g3(ids),n)*ln2),("elias_delta",
  ratio(tj["totals"]["delta"],n)*ln2),("elias_gamma",ratio(tj[
  "totals"]["gamma"],n)*ln2),("elias_omega",ratio(tj["totals"][
  "omega"],n)*ln2),("package_merge",ratio(pm_c["total"],n)*ln2),(
  "package_merge_l",10.0 if n else 0.0),("golomb",ratio(gol["total"],n)*
  ln2),("golomb_m",float(gol["m"])if n else 0.0),("tans",ratio(tans_c[
  "total_bits"],n)*ln2),("tans_e",float(tans_c["e"])if n else 0.0),(
  "rans",ratio(rans_c["total_bits"],n)*ln2),("rans_e",float(rans_c["e"])
  if n else 0.0),("dmc",ratio(dmc["total_bits"],n)*ln2),("dmc_states",
  float(len(dmc["states"]))if n else 0.0),("repair",rep["per_token"]*ln2)
  ,("repair_g_over_n",rep["g_over_n"]),("ctw",ratio(ctw["total_bits"],n)*
  ln2),("ppm",ppm_pt*ln2),("ppm_escapes_per_token",tZ),("bwt_mtf",
  bwt["per_token"]*ln2),("bwt_run_count_share",ratio(bwt["run_count"],bwt
  ["m"])),("lz78",lz_pt*ln2),("lz78_normalized_complexity",tG),(
  "huffman",huff_l*ln2),("shannon_length",pS*ln2),("fixed_length",
  tq*ln2),("arithmetic_ideal",h_bits*ln2),("arithmetic_terminated",
  ratio(tA+2,n)*ln2 if n else 0.0),("adaptive_arithmetic_alpha_0p5",
  jY*ln2),("simple_good_turing",sgt["h"]),(
  "simple_good_turing_full",sy),("stupid_backoff",sb_h),(
  "katz_backoff",katz_h),("jelinek_mercer",jm_h),("kneser_ney",kn_h),(
  "modified_kneser_ney",mkn_h),("witten_bell",wb_h),("witten_bell_full",
  qb),("perks",iR(freqs,ratio(1,v))[0]),("laplace",
  iR(freqs,1.0)[0]),("jeffreys",iR(freqs,0.5)[0]),(
  "wolpert_wolf",iR(freqs,1/math.sqrt(n)if n else 0.0)[0]),(
  "nsb",tR(freqs)["primary"])]+tn
 nD={"package_merge_l","golomb_m","tans_e","rans_e","simpson",
  "gini_simpson","berger_parker","lz78_normalized_complexity",
  "bwt_run_count_share","ppm_escapes_per_token","repair_g_over_n",
  "dmc_states"}
 uf=sd_b/ln2;entropy_comp=[]
 for label,val in tn:
  val_b=val if label in nD else val/ln2
  entropy_comp.append((label,r12(val_b),r12(val_b-h_bits),r12(ratio(val_b
   ,h_bits)),r12(val_b-per_token),r12(ratio(val_b,per_token)),r12(ratio(
   val_b-h_bits,uf)),r12(ratio(val_b-per_token,uf))))
 exp_h=math.exp(h)if n else 0.0;two_lz=2.0**min(per_token,1000.0)if n else 0.0
 richness_comp=[(label,r12(val),r12(val-exp_h),r12(ratio(val,exp_h)),r12(
  val-two_lz),r12(ratio(val,two_lz)))for label,val in so]
 shares=(r12(ratio(v1,v)),r12(ratio(v2,v)),r12(ratio(v-v1,v)),r12(ratio(
  v1,n)),r12(ratio(2*v2,n)))
 first_pos={}
 for _i,_x in enumerate(ids,1):
  first_pos.setdefault(_x,_i)
 spectrum=[];q6=oz=tc=cum_lz=0.0
 for k in range(1,11):
  group=[x for x in freq if freq[x]==k];count=len(group);q6+=ratio(count,v)
  oz+=ratio(k*count,n)
  oS=(count*(k/n)*(-math.log(k/n))/h if n and h>0 else 0.0);tc+=oS
  idx=[i for i,x in enumerate(ids)if freq[x]==k]
  rK=ratio(sum(occ_lengths[i]for i in idx),b_lz);cum_lz+=rK
  spectrum.append((k,count,r12(ratio(count,v)),r12(ratio(k*count,n)),r12(
   q6),r12(oz),r12(oS),r12(tc),r12(rK),r12
   (cum_lz),r12(tM([occ_lengths[i]for i in idx])),r12(tM([
   first_pos[x]for x in group]))))
 gt=[x for x in freq if freq[x]>10]
 gt_ent=sum((freq[x]/n)*(-math.log(freq[x]/n))/h for x in gt)if n and h>0 else 0.0
 gt_idx=[i for i,x in enumerate(ids)if freq[x]>10]
 gt_lz=ratio(sum(occ_lengths[i]for i in gt_idx),b_lz)
 spectrum.append(("gt10",len(gt),r12(ratio(len(gt),v)),r12(ratio(sum(freq
  [x]for x in gt),n)),r12(ratio(v,v)),r12(ratio(n,n)),r12(gt_ent),r12(
  tc+gt_ent),r12(gt_lz),r12(cum_lz+gt_lz),r12(tM([occ_lengths[i
  ]for i in gt_idx])),r12(tM([first_pos[x]for x in gt]))))
 ow=(h_bits,per_token)
 iS=ib(x for x,f in freq.items()if f>=3);per_id=[]
 t4,t3={},{}
 for ident in iS:
  f=freq[ident];p=ratio(f,n);pQ= -math.log2(p)if p>0 else 0.0
  term= -p*math.log(p)if p>0 else 0.0;tU=list(ids);tU.remove(ident)
  sJ=[x for x in ids if x!=ident]
  def leave(seq):
   sv=kJ(seq)
   hb=(eO(sv)/math.log(2)if seq else 0.0)
   vals=(hb,ratio(cg(seq)["total"],len(seq)))
   out=[r12(x)for x in vals]
   for val,base in zip(vals,ow):
    out.append(r12(val-base));out.append(r12(ratio(val,base)))
   return tuple(out),vals
  occ,r3=leave(tU);typ,sI=leave(sJ)
  t4[ident]=sI[1]-ow[1];t3[ident]=r3[1]-ow[1]
  l5=sum(occ_lengths[i]for i,x in enumerate(ids)if x==ident)
  per_id.append((ident,f,r12(p),r12(pQ),r12(term),r12(ratio(term,h
   )),core["covering_counts"].get(ident,0),core["covered_counts"].get(
   ident,0),r12(l5),r12(ratio(l5,b_lz)))+occ+typ)
 if iS:
  oh=[lambda d:d< -0.1,lambda d:-0.1<=d< -0.01,lambda d:-0.01<=d<0
   ,lambda d:0<=d<0.01,lambda d:0.01<=d<0.1,lambda d:d>=0.1]
  s1=[ib(x for x in iS if test(t4[x]))for
   test in oh]
  oI=sorted(iS,key=lambda x:(-freq[x],repr(x)))
  rf=sorted(iS,key=lambda x:(freq[x],repr(x)))
  def entry(x):
   p=ratio(freq[x],n)
   return(x,freq[x],r12(-math.log2(p))if p>0 else 0.0,r12(sum(occ_lengths
    [i]for i,y in enumerate(ids)if y==x)),r12(t4[x]),r12(t3[x])
    )
  eligible=(len(iS),stats4([t4[x]for x in iS]),
   stats4([t3[x]for x in iS]),[(len(bd),bd)for bd in
   s1],[entry(x)for x in oI[:10]],[entry(x)for x in rf[
   :10]],per_id)
 else:
  eligible=(0,(0.0,)*4,(0.0,)*4,[(0,[])]*6,[],[],[])
 if n and v:
  vals=list(freq.values())
  summary=[r12(v/n),r12(n/v),r12(pu(vals)),r12(tY(vals))]
  bands={"above_mean":ib(x for x,f in freq.items()if f*v>n),
   "at_mean":ib(x for x,f in freq.items()if f*v==n),
   "below_mean":ib(x for x,f in freq.items()if f*v<n)}
 else:
  summary=[0.0,0.0,0.0,0.0];bands={"above_mean":[],"at_mean":[],"below_mean":[]}
 return{"plugin":plugin,"pentaquadragesary":bY,
  "primary":r12(primary),"variants":variants,"entropy_comp":entropy_comp,
  "richness_comp":richness_comp,"shares":shares,"spectrum":spectrum,
  "eligible":eligible,"summary":summary,"bands":bands}
def nQ(ids):
 freq=kJ(ids);n=len(ids)
 if not n:
  return[0.0,0.0,0.0]
 desc=sorted(freq.values(),reverse=True)
 return[r12(sum(desc[:min(k,len(desc))])/n)for k in(1,5,10)]
def oD():
 return[p.read_text(errors="replace")for p in sorted(REPO.rglob("*.md"))]
def kr():
 out=[]
 for text in oD():
  out+=re.findall(r"analyze_results identifier-pentaquadragesary-escape",
   text,flags=re.IGNORECASE)
 return out
def fq():
 return sum(len(re.findall(r"identifier-pentaquadragesary-escape",t,flags
  =re.IGNORECASE))for t in oD())
def test_analyze_results_identifier_pentaquadragesary_escape_total():
 ids=d9();assert len(ids)==EXPECTED_TOTAL
 assert len(set(ids))==EXPECTED_DISTINCT
def test_analyze_results_identifier_pentaquadragesary_escape_maximum():
 ids=d9()
 assert max(kJ(ids).values())==EXPECTED_MAX_FREQUENCY
 assert ir(ids,EXPECTED_MAX_FREQUENCY)==EXPECTED_MAX_SORTED
def test_analyze_results_identifier_pentaquadragesary_escape_minimum():
 ids=d9()
 assert min(kJ(ids).values())==EXPECTED_MIN_FREQUENCY
 assert ir(ids,EXPECTED_MIN_FREQUENCY)==EXPECTED_MIN_SORTED
def test_analyze_results_identifier_pentaquadragesary_escape_plugin():
 t1=bQ(d9())
 assert t1["plugin"]==EXPECTED_PLUGIN;h=EXPECTED_PLUGIN[0]
 assert abs(EXPECTED_PLUGIN[1]-h/math.log(2))<1e-9
 assert abs(EXPECTED_PLUGIN[3]-math.exp(h))<1e-9
def test_analyze_results_identifier_pentaquadragesary_escape_primary():
 t1=bQ(d9())
 assert t1["pentaquadragesary"]==EXPECTED_PENTAQUADRAGESARY
 assert t1["primary"]==EXPECTED_PRIMARY;prim=EXPECTED_PENTAQUADRAGESARY[0]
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
  "pentaquadragesary_digit_chars","backslash_chars",
  "tetraquadragesary_digit_chars","x_chars","octal_digit_chars",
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
 assert sum(prim[42][22][17][1])==2*prim[42][23];assert len(prim[42][22][17][1])==45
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
 assert prim[42][39]==(0,11,0);assert len(EXPECTED_PENTAQUADRAGESARY[1])==124
 assert EXPECTED_PENTAQUADRAGESARY[1][0][0]=="pentaquadragesary"
 assert EXPECTED_PENTAQUADRAGESARY[1][1][0]=="tetraquadragesary"
 assert EXPECTED_PENTAQUADRAGESARY[1][2][0]=="triquadragesary"
 assert EXPECTED_PENTAQUADRAGESARY[1][3][0]=="duoquadragesary"
 assert EXPECTED_PENTAQUADRAGESARY[1][4][0]=="henaquadragesary"
 assert EXPECTED_PENTAQUADRAGESARY[1][5][0]=="quadragesary"
 assert EXPECTED_PENTAQUADRAGESARY[1][6][0]=="enneatriacontary"
 assert EXPECTED_PENTAQUADRAGESARY[1][7][0]=="octatriacontary"
 assert EXPECTED_PENTAQUADRAGESARY[1][8][0]=="heptatriacontary"
 assert EXPECTED_PENTAQUADRAGESARY[1][9][0]=="hexatriacontary"
 assert EXPECTED_PENTAQUADRAGESARY[1][10][0]=="pentatriacontary"
 assert EXPECTED_PENTAQUADRAGESARY[1][11][0]=="tetratriacontary"
 assert EXPECTED_PENTAQUADRAGESARY[1][12][0]=="tritriacontary"
 assert EXPECTED_PENTAQUADRAGESARY[1][13][0]=="dotriacontary"
 assert EXPECTED_PENTAQUADRAGESARY[1][14][0]=="hentriacontary"
 assert EXPECTED_PENTAQUADRAGESARY[1][15][0]=="triacontary"
 assert EXPECTED_PENTAQUADRAGESARY[1][16][0]=="enneaicosary"
 assert EXPECTED_PENTAQUADRAGESARY[1][17][0]=="octaicosary"
 assert EXPECTED_PENTAQUADRAGESARY[1][18][0]=="heptaicosary"
 assert EXPECTED_PENTAQUADRAGESARY[1][19][0]=="hexaicosary"
 assert EXPECTED_PENTAQUADRAGESARY[1][20][0]=="pentaicosary"
 assert EXPECTED_PENTAQUADRAGESARY[1][21][0]=="icositetradary"
 assert EXPECTED_PENTAQUADRAGESARY[1][22][0]=="icositridary"
 assert EXPECTED_PENTAQUADRAGESARY[1][23][0]=="icosididary"
 assert EXPECTED_PENTAQUADRAGESARY[1][24][0]=="icosihenary"
 assert EXPECTED_PENTAQUADRAGESARY[1][25][0]=="icosary"
 assert EXPECTED_PENTAQUADRAGESARY[1][26][0]=="enneadecary"
 assert EXPECTED_PENTAQUADRAGESARY[1][27][0]=="octodecary"
 assert EXPECTED_PENTAQUADRAGESARY[1][28][0]=="heptadecary"
 assert EXPECTED_PENTAQUADRAGESARY[1][29][0]=="hexadecary"
 assert EXPECTED_PENTAQUADRAGESARY[1][30][0]=="pentadecary"
 assert EXPECTED_PENTAQUADRAGESARY[1][31][0]=="tetradecary"
 assert EXPECTED_PENTAQUADRAGESARY[1][32][0]=="tridecary"
 assert EXPECTED_PENTAQUADRAGESARY[1][33][0]=="duodecary"
 assert EXPECTED_PENTAQUADRAGESARY[1][34][0]=="undecary"
 assert EXPECTED_PENTAQUADRAGESARY[1][35][0]=="nonary"
 assert EXPECTED_PENTAQUADRAGESARY[1][36][0]=="octonary"
 assert EXPECTED_PENTAQUADRAGESARY[1][37][0]=="septenary"
 assert EXPECTED_PENTAQUADRAGESARY[1][38][0]=="senary"
 assert EXPECTED_PENTAQUADRAGESARY[1][39][0]=="quinary"
 assert EXPECTED_PENTAQUADRAGESARY[1][40][0]=="quaternary"
 assert EXPECTED_PENTAQUADRAGESARY[1][41][0]=="ternary"
 assert EXPECTED_PENTAQUADRAGESARY[1][42][0]=="decimal"
 assert EXPECTED_PENTAQUADRAGESARY[1][43][0]=="binary"
 assert EXPECTED_PENTAQUADRAGESARY[1][44][0]=="hex"
 assert EXPECTED_PENTAQUADRAGESARY[1][45][0]=="octal"
 assert EXPECTED_PENTAQUADRAGESARY[1][46][0]=="shell"
 assert EXPECTED_PENTAQUADRAGESARY[1][47][0]=="regex"
 assert EXPECTED_PENTAQUADRAGESARY[1][48][0]=="js"
 assert EXPECTED_PENTAQUADRAGESARY[1][49][0]=="css"
 assert EXPECTED_PENTAQUADRAGESARY[1][50][0]=="hent"
 assert EXPECTED_PENTAQUADRAGESARY[1][51][0]=="uesc"
 assert EXPECTED_PENTAQUADRAGESARY[1][52][0]=="utf7"
 assert EXPECTED_PENTAQUADRAGESARY[1][53][0]=="puny"
 assert EXPECTED_PENTAQUADRAGESARY[1][54][0]=="pct"
 assert EXPECTED_PENTAQUADRAGESARY[1][55][0]=="qp"
 assert EXPECTED_PENTAQUADRAGESARY[1][56][0]=="base91"
 assert EXPECTED_PENTAQUADRAGESARY[1][57][0]=="z85"
 assert EXPECTED_PENTAQUADRAGESARY[1][58][0]=="base45"
 assert EXPECTED_PENTAQUADRAGESARY[1][59][0]=="base62"
 assert EXPECTED_PENTAQUADRAGESARY[1][60][0]=="base58"
 assert EXPECTED_PENTAQUADRAGESARY[1][61][0]=="base85"
 assert EXPECTED_PENTAQUADRAGESARY[1][62][0]=="base16"
 assert EXPECTED_PENTAQUADRAGESARY[1][63][0]=="base32"
 assert EXPECTED_PENTAQUADRAGESARY[1][64][0]=="base64"
 assert EXPECTED_PENTAQUADRAGESARY[1][65][0]=="yenc"
 assert EXPECTED_PENTAQUADRAGESARY[1][66][0]=="xxe"
 assert EXPECTED_PENTAQUADRAGESARY[1][67][0]=="uue"
 assert EXPECTED_PENTAQUADRAGESARY[1][68][0]=="hqx"
 assert EXPECTED_PENTAQUADRAGESARY[1][69][0]=="hog"
 assert EXPECTED_PENTAQUADRAGESARY[1][70][0]=="grp"
 assert EXPECTED_PENTAQUADRAGESARY[1][71][0]=="wad"
 assert EXPECTED_PENTAQUADRAGESARY[1][72][0]=="pak"
 assert EXPECTED_PENTAQUADRAGESARY[1][73][0]=="zoo"
 assert EXPECTED_PENTAQUADRAGESARY[1][74][0]=="arc"
 assert EXPECTED_PENTAQUADRAGESARY[1][75][0]=="lha"
 assert EXPECTED_PENTAQUADRAGESARY[1][76][0]=="arj"
 assert EXPECTED_PENTAQUADRAGESARY[1][77][0]=="cab"
 assert EXPECTED_PENTAQUADRAGESARY[1][78][0]=="rar"
 assert EXPECTED_PENTAQUADRAGESARY[1][79][0]=="ar"
 assert EXPECTED_PENTAQUADRAGESARY[1][80][0]=="cpio"
 assert EXPECTED_PENTAQUADRAGESARY[1][81][0]=="tar"
 assert EXPECTED_PENTAQUADRAGESARY[1][82][0]=="7z"
 assert EXPECTED_PENTAQUADRAGESARY[1][83][0]=="zip"
 assert EXPECTED_PENTAQUADRAGESARY[1][84][0]=="zlib"
 assert EXPECTED_PENTAQUADRAGESARY[1][85][0]=="gzip"
 assert prim[42][22][7][0]=="x_marker_count"
 assert prim[42][22][8][0]=="pentaquadragesary_digit_count"
 assert prim[42][22][9][0]=="backslase_count"
 assert prim[42][22][10][0]=="tetraquadragesary_digit_count"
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
 assert EXPECTED_PENTAQUADRAGESARY[1][86][0]=="xz"
 for row in EXPECTED_PENTAQUADRAGESARY[1]:
  assert abs(row[2]-(prim[0]-row[1]))<1e-9;assert abs(row[4]-(row[1]-prim[0]))<1e-9
 token=EXPECTED_PENTAQUADRAGESARY[2];assert len(token[0])==min(10,prim[11]+prim[17])
 assert len(token[1])==min(10,prim[11]+prim[17])
 for elem in token[0]+token[1]:
  assert elem[2]in("literal","rep_match","explicit_match","uncompressed")
  assert elem[6]>0
  if elem[2]=="literal":
   assert elem[4]==1
  elif elem[2]in("rep_match","explicit_match"):
   assert elem[4]>=2;assert elem[5]>=1
def test_analyze_results_identifier_pentaquadragesary_escape_prefix():
 rows=EXPECTED_PENTAQUADRAGESARY[3];prim=EXPECTED_PENTAQUADRAGESARY[0]
 assert rows[-1][0]==EXPECTED_TOTAL;assert rows[-1][2]==prim[0]
 for row in rows:
  assert abs(row[3]-row[2]/row[0])<1e-9;assert abs(row[4]-row[2]/row[0])<1e-9
def test_analyze_results_identifier_pentaquadragesary_escape_variants():
 t1=bQ(d9())
 assert t1["variants"]==EXPECTED_VARIANTS;rows=EXPECTED_VARIANTS[0]
 assert len(rows)==74
 for row in rows:
  assert row[3]+row[4]==row[1];assert row[5]>=row[7]
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
  assert row[10]is True or(row[0]=="data_8bit"and EXPECTED_DISTINCT>256),row[
   0]
def test_analyze_results_identifier_pentaquadragesary_escape_nv_sens():
 nv=EXPECTED_VARIANTS[1]
 assert[r[0]for r in nv]==["first_half","second_half","even_positions",
  "odd_positions"]
 for row in nv:
  assert row[3]+row[4]==row[1];assert row[10]is True
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
 sens=EXPECTED_VARIANTS[2];assert len(sens)==2
 for row in sens:
  assert row[10]is True;assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_pentaquadragesary_escape_comp():
 t1=bQ(d9())
 assert t1["entropy_comp"]==EXPECTED_ENTROPY_COMP
 assert len(EXPECTED_ENTROPY_COMP)==157
 assert[r[0]for r in EXPECTED_ENTROPY_COMP[:6]]==["pentaquadragesary",
  "tetraquadragesary","triquadragesary","duoquadragesary",
  "henaquadragesary","quadragesary"]
 for row in EXPECTED_ENTROPY_COMP:
  assert abs(row[2]-(row[1]-EXPECTED_PLUGIN[1]))<1e-9
  assert abs(row[4]-(row[1]-EXPECTED_PRIMARY))<1e-9
 assert t1["richness_comp"]==EXPECTED_RICHNESS_COMP
 assert len(EXPECTED_RICHNESS_COMP)==14;assert t1["shares"]==EXPECTED_SHARES
 assert abs(EXPECTED_RICHNESS_COMP[-1][1]-EXPECTED_DISTINCT/
  EXPECTED_TOTAL)<1e-9
def test_analyze_results_identifier_pentaquadragesary_escape_spectrum():
 t1=bQ(d9())
 assert t1["spectrum"]==EXPECTED_SPECTRUM
 assert[r[0]for r in EXPECTED_SPECTRUM]==list(range(1,11))+["gt10"]
 assert sum(r[1]for r in EXPECTED_SPECTRUM)==EXPECTED_DISTINCT
 assert EXPECTED_SPECTRUM[-1][4]==1.0;assert EXPECTED_SPECTRUM[-1][5]==1.0
 assert EXPECTED_SPECTRUM[-1][9]==1.0
def test_analyze_results_identifier_pentaquadragesary_escape_eligible():
 t1=bQ(d9())
 assert t1["eligible"]==EXPECTED_ELIGIBLE
def test_analyze_results_identifier_pentaquadragesary_escape_elig_ids():
 qS=[]
 for count,band in EXPECTED_ELIGIBLE[3]:
  assert count==len(band);assert band==sorted(band);qS+=band
 assert len(EXPECTED_ELIGIBLE[3])==6;assert len(qS)==EXPECTED_ELIGIBLE[0]
 assert len(set(qS))==len(qS);per_id=EXPECTED_ELIGIBLE[6]
 assert[e[0]for e in per_id]==sorted(qS);assert all(e[1]>=3 for e in per_id)
 for entry in per_id:
  assert len(entry)==22;assert abs(entry[2]-entry[1]/EXPECTED_TOTAL)<1e-9
  assert abs(entry[3]+math.log2(entry[2]))<1e-9;assert entry[6]>=1
  assert entry[7]<=entry[1];assert entry[8]>=0.0;assert 0.0<=entry[9]<=1.0
  assert abs(entry[14]-(entry[11]-EXPECTED_PRIMARY))<1e-9
  assert abs(entry[20]-(entry[17]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_pentaquadragesary_escape_elig_order():
 top_f=[e[1]for e in EXPECTED_ELIGIBLE[4]]
 qU=[e[1]for e in EXPECTED_ELIGIBLE[5]]
 assert top_f==sorted(top_f,reverse=True);assert qU==sorted(qU)
 for stats in EXPECTED_ELIGIBLE[1:3]:
  assert stats[2]<=stats[1]<=stats[3];assert stats[2]<=stats[0]<=stats[3]
def test_analyze_results_identifier_pentaquadragesary_escape_summary():
 t1=bQ(d9())
 assert t1["summary"]==EXPECTED_SUMMARY
 assert abs(EXPECTED_SUMMARY[0]-EXPECTED_DISTINCT/EXPECTED_TOTAL)<1e-9
 assert abs(EXPECTED_SUMMARY[1]-EXPECTED_TOTAL/EXPECTED_DISTINCT)<1e-9
def test_analyze_results_identifier_pentaquadragesary_escape_bands():
 t1=bQ(d9())
 assert t1["bands"]==EXPECTED_BANDS
 counts={k:len(v)for k,v in EXPECTED_BANDS.items()}
 assert counts==EXPECTED_BAND_COUNTS;assert sum(counts.values())==EXPECTED_DISTINCT
def test_analyze_results_identifier_pentaquadragesary_escape_top_shares():
 ids=d9();assert nQ(ids)==EXPECTED_TOP_SHARES
 assert EXPECTED_TOP_SHARES[0]<=EXPECTED_TOP_SHARES[1]
 assert EXPECTED_TOP_SHARES[1]<=EXPECTED_TOP_SHARES[2]
def test_analyze_results_identifier_pentaquadragesary_escape_top10():
 freq=kJ(d9())
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_TOP10
def test_analyze_results_identifier_pentaquadragesary_escape_bottom10():
 freq=kJ(d9())
 ranked=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_BOTTOM10
def test_analyze_results_identifier_pentaquadragesary_escape_dist():
 freq=kJ(d9())
 dist=dict(sorted(Counter(freq.values()).items()));assert dist==EXPECTED_FOF
 assert sum(dist.values())==EXPECTED_DISTINCT
 assert sum(f*c for f,c in dist.items())==EXPECTED_TOTAL
def test_analyze_results_identifier_pentaquadragesary_escape_probes():
 gamma=0.5772156649015328606;assert abs(tg(1)+gamma)<1e-9
 assert abs(sH(1)-math.pi**2/6)<1e-9;assert gp(5)=="00101"
 assert gl(5)=="01101";assert gu(4)=="101000"
 assert di(1)==[0];assert di(2)==[1]
 assert di(3)==[0,0];assert di(4)==[1,0]
 assert fi(0)==8
 assert bO(b"","primary",64,b"\r\n")==(b"",0,(0,0,
  0,0,0,0,0,-1,0,0,0,0.0,0,(0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0
  ,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0),0,0),[])
 assert bO(b"\x00","primary",64,b"\r\n")[0]==b"\\x00"
 assert bO(b"Hello","primary",64,b"\r\n")[0]==b"\\x1R\\x2B\\x2I"b"\\x2I\\x2L"
 assert bO(b"\x00\xff","primary",64,b"\r\n")[0]==b"\\x00\\x5U"
 assert bO(b"\x00\x01\x0a\xff","minimal",64,
  b"\r\n")[0]==b"\\x0\\x1\\xA\\x5U"
 assert bO(b"\x00\xff","heptaicosesc",64,b"\r\n")[
  0]==b"\\a00\\a9C"
 assert bC(b"\\a00\\a9C\r\n","heptaicosesc",
  64,b"\r\n",[8])==b"\x00\xff"
 assert bC(b"\\a9D\r\n","heptaicosesc",64,
  b"\r\n",[4])is None
 assert bO(b"\x00\xff","tetraquadragesc",64,
  b"\r\n")[0]==b"\\x00\\x5Z"
 assert bC(b"\\x00\\x5Z\r\n",
  "tetraquadragesc",64,b"\r\n",[8])==b"\x00\xff"
 assert bC(b"\\x5a\r\n","tetraquadragesc",64,
  b"\r\n",[4])is None
 assert bO(b"\x00\xff","triquadragesc",64,b"\r\n")[
  0]==b"\\x00\\x5e"
 assert bC(b"\\x00\\x5e\r\n","triquadragesc",
  64,b"\r\n",[8])==b"\x00\xff"
 assert bC(b"\\x5f\r\n","triquadragesc",64,
  b"\r\n",[4])is None
 assert bO(b"\x00\xff","duoquadragesc",64,b"\r\n")[
  0]==b"\\x00\\x63"
 assert bC(b"\\x00\\x63\r\n","duoquadragesc",
  64,b"\r\n",[8])==b"\x00\xff"
 assert bC(b"\\x64\r\n","duoquadragesc",64,
  b"\r\n",[4])is None
 assert bO(b"\x00\xff","henaquadragesc",64,b"\r\n"
  )[0]==b"\\x00\\x69"
 assert bC(b"\\x00\\x69\r\n","henaquadragesc"
  ,64,b"\r\n",[8])==b"\x00\xff"
 assert bC(b"\\x6A\r\n","henaquadragesc",64,
  b"\r\n",[4])is None
 assert bO(b"\x00\xff","quadragesc",64,b"\r\n")[0]\
  ==b"\\x00\\x6F"
 assert bC(b"\\x00\\x6F\r\n","quadragesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bC(b"\\x6G\r\n","quadragesc",64,
  b"\r\n",[4])is None
 assert bO(b"\x00\xff","enneatriacontesc",64,
  b"\r\n")[0]==b"\\x00\\x6L"
 assert bC(b"\\x00\\x6L\r\n",
  "enneatriacontesc",64,b"\r\n",[8])==b"\x00\xff"
 assert bC(b"\\x6M\r\n","enneatriacontesc",64
  ,b"\r\n",[4])is None
 assert bO(b"\x00\xff","octatriacontesc",64,
  b"\r\n")[0]==b"\\x00\\x6R"
 assert bC(b"\\x00\\x6R\r\n",
  "octatriacontesc",64,b"\r\n",[8])==b"\x00\xff"
 assert bC(b"\\x6S\r\n","octatriacontesc",64,
  b"\r\n",[4])is None
 assert bO(b"\x00\xff","heptatriacontesc",64,
  b"\r\n")[0]==b"\\x00\\x6X"
 assert bC(b"\\x00\\x6X\r\n",
  "heptatriacontesc",64,b"\r\n",[8])==b"\x00\xff"
 assert bC(b"\\x6Y\r\n","heptatriacontesc",64
  ,b"\r\n",[4])is None
 assert bO(b"\x00\xff","hexatriacontesc",64,
  b"\r\n")[0]==b"\\x00\\x73"
 assert bC(b"\\x00\\x73\r\n",
  "hexatriacontesc",64,b"\r\n",[8])==b"\x00\xff"
 assert bC(b"\\x74\r\n","hexatriacontesc",64,
  b"\r\n",[4])is None
 assert bO(b"\x00\xff","pentatriacontesc",64,
  b"\r\n")[0]==b"\\x00\\x7A"
 assert bC(b"\\x00\\x7A\r\n",
  "pentatriacontesc",64,b"\r\n",[8])==b"\x00\xff"
 assert bC(b"\\x7B\r\n","pentatriacontesc",64
  ,b"\r\n",[4])is None
 assert bO(b"\x00\xff","tetratriacontesc",64,
  b"\r\n")[0]==b"\\v00\\v7H"
 assert bC(b"\\v00\\v7H\r\n",
  "tetratriacontesc",64,b"\r\n",[8])==b"\x00\xff"
 assert bC(b"\\v7I\r\n","tetratriacontesc",64
  ,b"\r\n",[4])is None
 assert bO(b"\x00\xff","tritriacontesc",64,b"\r\n"
  )[0]==b"\\b00\\b7O"
 assert bC(b"\\b00\\b7O\r\n","tritriacontesc"
  ,64,b"\r\n",[8])==b"\x00\xff"
 assert bC(b"\\b7P\r\n","tritriacontesc",64,
  b"\r\n",[4])is None
 assert bO(b"\x00\xff","dotriacontesc",64,b"\r\n")[
  0]==b"\\r00\\r7V"
 assert bC(b"\\r00\\r7V\r\n","dotriacontesc",
  64,b"\r\n",[8])==b"\x00\xff"
 assert bC(b"\\r80\r\n","dotriacontesc",64,
  b"\r\n",[4])is None
 assert bO(b"\x00\xff","hentriacontesc",64,b"\r\n"
  )[0]==b"\\f00\\f87"
 assert bC(b"\\f00\\f87\r\n","hentriacontesc"
  ,64,b"\r\n",[8])==b"\x00\xff"
 assert bC(b"\\f88\r\n","hentriacontesc",64,
  b"\r\n",[4])is None
 assert bO(b"\x00\xff","triacontesc",64,b"\r\n")[0
  ]==b"\\m00\\m8F"
 assert bC(b"\\m00\\m8F\r\n","triacontesc",64
  ,b"\r\n",[8])==b"\x00\xff"
 assert bC(b"\\m8G\r\n","triacontesc",64,
  b"\r\n",[4])is None
 assert bO(b"\x00\xff","enneaicosesc",64,b"\r\n")[
  0]==b"\\l00\\l8N"
 assert bC(b"\\l00\\l8N\r\n","enneaicosesc",
  64,b"\r\n",[8])==b"\x00\xff"
 assert bC(b"\\l8O\r\n","enneaicosesc",64,
  b"\r\n",[4])is None
 assert bO(b"\x00\xff","octaicosesc",64,b"\r\n")[0
  ]==b"\\j00\\j93"
 assert bC(b"\\j00\\j93\r\n","octaicosesc",64
  ,b"\r\n",[8])==b"\x00\xff"
 assert bC(b"\\j94\r\n","octaicosesc",64,
  b"\r\n",[4])is None
 assert bO(b"\x00\xff","hexaicosesc",64,b"\r\n")[0
  ]==b"\\z00\\z9L"
 assert bC(b"\\z00\\z9L\r\n","hexaicosesc",64
  ,b"\r\n",[8])==b"\x00\xff"
 assert bC(b"\\z9M\r\n","hexaicosesc",64,
  b"\r\n",[4])is None
 assert bO(b"\x00\xff","pentaicosesc",64,b"\r\n")[
  0]==b"\\y00\\yA5"
 assert bC(b"\\y00\\yA5\r\n","pentaicosesc",
  64,b"\r\n",[8])==b"\x00\xff"
 assert bC(b"\\yA6\r\n","pentaicosesc",64,
  b"\r\n",[4])is None
 assert bO(b"\x00\xff","icositetresc",64,b"\r\n")[
  0]==b"\\k00\\kAF"
 assert bC(b"\\k00\\kAF\r\n","icositetresc",
  64,b"\r\n",[8])==b"\x00\xff"
 assert bC(b"\\kB0\r\n","icositetresc",64,
  b"\r\n",[4])is None
 assert bO(b"\x00\xff","icositriesc",64,b"\r\n")[0
  ]==b"\\g00\\gB2"
 assert bC(b"\\g00\\gB2\r\n","icositriesc",64
  ,b"\r\n",[8])==b"\x00\xff"
 assert bC(b"\\gB3\r\n","icositriesc",64,
  b"\r\n",[4])is None
 assert bO(b"\x00\xff","icosididesc",64,b"\r\n")[0
  ]==b"\\v00\\vBD"
 assert bC(b"\\v00\\vBD\r\n","icosididesc",64
  ,b"\r\n",[8])==b"\x00\xff"
 assert bC(b"\\vBE\r\n","icosididesc",64,
  b"\r\n",[4])is None
 assert bO(b"\x00\xff","icosihenesc",64,b"\r\n")[0
  ]==b"\\w00\\wC3"
 assert bC(b"\\w00\\wC3\r\n","icosihenesc",64
  ,b"\r\n",[8])==b"\x00\xff"
 assert bC(b"\\wC4\r\n","icosihenesc",64,
  b"\r\n",[4])is None
 assert bO(b"\x00\xff","icosaesc",64,b"\r\n")[0]==b"\\i00\\iCF"
 assert bC(b"\\i00\\iCF\r\n","icosaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bC(b"\\iCG\r\n","icosaesc",64,b"\r\n"
  ,[4])is None
 assert bO(b"\x00\xff","enneaesc",64,b"\r\n")[0]==b"\\n00\\nD8"
 assert bC(b"\\n00\\nD8\r\n","enneaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bC(b"\\nD9\r\n","enneaesc",64,b"\r\n"
  ,[4])is None
 assert bO(b"\x00\xff","octaesc",64,b"\r\n")[0]==b"\\o00\\oE3"
 assert bC(b"\\o00\\oE3\r\n","octaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bC(b"\\oE4\r\n","octaesc",64,b"\r\n",
  [4])is None
 assert bO(b"\x00\xff","heptaesc",64,b"\r\n")[0]==b"\\e00\\eF0"
 assert bC(b"\\e00\\eF0\r\n","heptaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bC(b"\\eF1\r\n","heptaesc",64,b"\r\n"
  ,[4])is None
 assert bO(b"\x00\xff","hexaesc",64,b"\r\n")[0]==b"\\h00\\hFF"
 assert bC(b"\\h00\\hFF\r\n","hexaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bC(b"\\hff\r\n","hexaesc",64,b"\r\n",
  [4])is None
 assert bO(b"\x00\xff","pentaesc",64,b"\r\n")[0]==b"\\p000\\p120"
 assert bC(b"\\p000\\p120\r\n","pentaesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bC(b"\\p121\r\n","pentaesc",64,
  b"\r\n",[5])is None
 assert bO(b"\x00\xff","tetraesc",64,b"\r\n")[0]==b"\\q000\\q143"
 assert bC(b"\\q000\\q143\r\n","tetraesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bC(b"\\q144\r\n","tetraesc",64,
  b"\r\n",[5])is None
 assert bO(b"\x00\xff","triesc",64,b"\r\n")[0]==b"\\t000\\t168"
 assert bC(b"\\t000\\t168\r\n","triesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bC(b"\\t169\r\n","triesc",64,b"\r\n",
  [5])is None
 assert bO(b"\x00\xff","duoesc",64,b"\r\n")[0]==b"\\d000\\d193"
 assert bO(b"\x00\xff","unesc",64,b"\r\n")[0]==b"\\u000\\u212"
 assert bO(b"\x00\xff","nonesc",64,b"\r\n")[0]==b"\\9000\\9313"
 assert bO(b"\x00\xff","octesc",64,b"\r\n")[0]==b"\\8000\\8377"
 assert bO(b"\x00\xff","septesc",64,b"\r\n")[0]==b"\\7000\\7513"
 assert bO(b"\x00\xff","ternesc",64,b"\r\n")[0]==b"\\t000000\\t100110"
 assert bO(b"Hi&<>$'\\\x00","chrprint",64,b"\r\n")[
  0]==b"Hi&<>$'\\x22\\x00"
 assert bC(b"\\x00\r\n","primary",64,b"\r\n",
  [4])==b"\x00"
 assert bC(b"\\x1R\\x2B\r\n","primary",64,
  b"\r\n",[8])==b"He"
 assert bC(b"\\x5U\r\n","primary",64,b"\r\n",
  [4])==b"\xff"
 assert bC(b"\\x0a\r\n","primary",64,b"\r\n",
  [4])==b"$"
 assert bC(b"\\x0b\r\n","primary",64,b"\r\n",
  [4])==b"%"
 assert bC(b"\\x0c\r\n","primary",64,b"\r\n",
  [4])==b"&"
 assert bC(b"\\x0d\r\n","primary",64,b"\r\n",
  [4])==b"'"
 assert bC(b"\\x0e\r\n","primary",64,b"\r\n",
  [4])==b"("
 assert bC(b"\\x0f\r\n","primary",64,b"\r\n",
  [4])==b")"
 assert bC(b"\\x0g\r\n","primary",64,b"\r\n",
  [4])==b"*"
 assert bC(b"\\x0h\r\n","primary",64,b"\r\n",
  [4])==b"+"
 assert bC(b"\\x0i\r\n","primary",64,b"\r\n",
  [4])==b","
 assert bC(b"\\x0j\r\n","primary",64,b"\r\n",
  [4])is None
 assert bC(b"\\x0k\r\n","primary",64,b"\r\n",
  [4])is None
 assert bC(b"\\x0l\r\n","primary",64,b"\r\n",
  [4])is None
 assert bC(b"\\x0m\r\n","primary",64,b"\r\n",
  [4])is None
 assert bC(b"\\x0n\r\n","primary",64,b"\r\n",
  [4])is None
 assert bC(b"\\x0o\r\n","primary",64,b"\r\n",
  [4])is None
 assert bC(b"\\x0p\r\n","primary",64,b"\r\n",
  [4])is None
 assert bC(b"\\x0q\r\n","primary",64,b"\r\n",
  [4])is None
 assert bC(b"\\x0r\r\n","primary",64,b"\r\n",
  [4])is None
 assert bC(b"\\x0s\r\n","primary",64,b"\r\n",
  [4])is None
 assert bC(b"\\x0t\r\n","primary",64,b"\r\n",
  [4])is None
 assert bC(b"\\x0u\r\n","primary",64,b"\r\n",
  [4])is None
 assert bC(b"\\x0v\r\n","primary",64,b"\r\n",
  [4])is None
 assert bC(b"\\x0w\r\n","primary",64,b"\r\n",
  [4])is None
 assert bC(b"\\x0x\r\n","primary",64,b"\r\n",
  [4])is None
 assert bC(b"\\x0y\r\n","primary",64,b"\r\n",
  [4])is None
 assert bC(b"\\x0z\r\n","primary",64,b"\r\n",
  [4])is None
 assert bC(b"\\x5V\r\n","primary",64,b"\r\n",
  [4])is None
 assert bC(b"\\xii\r\n","primary",64,b"\r\n",
  [4])is None
 assert bC(b"\\x0Z\r\n","primary",64,b"\r\n",
  [4])==b"#"
 assert bC(b"\\v00\r\n","primary",64,b"\r\n",
  [4])is None
 assert bC(b"x00\r\n","primary",64,b"\r\n",[3
  ])is None
 assert bC(b"\\x0\r\n","primary",64,b"\r\n",[
  3])is None
 assert bC(b"\\x0\\x1\\xA\\x5U\r\n","minimal"
  ,64,b"\r\n",[13])==b"\x00\x01\x0a\xff"
 assert bC(b"\\x00\r\n","minimal",64,b"\r\n",
  [4])is None
 assert bC(b"\\d000\\d193\r\n","duoesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bC(b"\\d194\r\n","duoesc",64,b"\r\n",
  [5])is None
 assert bC(b"\\u000\\u212\r\n","unesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bC(b"\\u213\r\n","unesc",64,b"\r\n",[
  5])is None
 assert bC(b"\\9000\\9313\r\n","nonesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bC(b"\\9314\r\n","nonesc",64,b"\r\n",
  [5])is None
 assert bC(b"\\8000\\8377\r\n","octesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bC(b"\\8400\r\n","octesc",64,b"\r\n",
  [5])is None
 assert bC(b"\\7000\\7513\r\n","septesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bC(b"\\7514\r\n","septesc",64,b"\r\n"
  ,[5])is None
 assert bC(b"\\t000000\\t100110\r\n",
  "ternesc",64,b"\r\n",[16])==b"\x00\xff"
 assert bC(b"\\t100111\r\n","ternesc",64,
  b"\r\n",[8])is None
 assert bO(b"\x00\xff","quinesc",64,b"\r\n")[0]==b"\\50000\\52010"
 assert bC(b"\\50000\\52010\r\n","quinesc",64
  ,b"\r\n",[12])==b"\x00\xff"
 assert bO(b"\x00\xff","quatesc",64,b"\r\n")[0]==b"\\q0000\\q3333"
 assert bC(b"\\q0000\\q3333\r\n","quatesc",64
  ,b"\r\n",[12])==b"\x00\xff"
 assert bC(b"Hi&<>$'\\x22\\x00\r\n",
  "chrprint",64,b"\r\n",[15])==b"Hi&<>$'\\\x00"
 assert bC(b"\\x00 \r\n","primary",64,b"\r\n"
  ,[5])is None
 assert bC(b"\\x00\t\r\n","primary",64,
  b"\r\n",[5])is None
 assert bC(b"\xff\\n00\r\n","primary",64,
  b"\r\n",[5])is None
 oo=bO(b"foob","check",64,b"\r\n")
 sh=bC(oo[0]+b"\r\n","check",64,
  b"\r\n",[len(r)for r in oo[3]])
 assert sh[:4]==b"foob";assert len(sh)==8
 single=cg(["a","a","a","a","a"])
 assert single["decode_ok"]is True;assert single["chunks"]==1
 assert single["total"]==sum(single["split"].values())
 assert single["header"]+single["payload"]==single["total"]
 assert single["header_vals"][1]=="IDENTIFIERS";assert single["header_vals"][2]==64
 assert single["header_bytes"]==(b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["pentaquadragesary_text"].startswith(
  b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["pentaquadragesary_text"].endswith(
  b"-----END IDENTIFIERS-----\r\n")
 assert single["fields"][7]==("x_marker_count",single["data_bytes"])
 assert single["fields"][8]==("pentaquadragesary_digit_count",2*single[
  "data_bytes"])
 assert single["fields"][9]==("backslase_count",single["data_bytes"])
 assert single["fields"][10]==("tetraquadragesary_digit_count",0)
 assert single["fields"][11]==("x_count",0)
 assert single["fields"][12]==("octal_digit_count",0)
 assert single["fields"][16]==("hex_digit_count",0)
 assert single["fields"][20]==("total_digit_count",2*single["data_bytes"]
  )
 assert single["fields"][5][1]==single["data_bytes"]
 assert single["fields"][13][1]==0;assert single["fields"][14][1]<=64
 pair=cg(["a","b","a","b","a","b"])
 assert pair["decode_ok"]is True;assert pair["wlit"]==1
 seq=["_a"]*20+["B"]*5+["c","d","e"];core=cg(seq)
 assert core["decode_ok"]is True;assert core["covered"]==len(seq)
 assert core["trailing"]==0;assert core["header"]+core["payload"]==core["total"]
 rH=cg([f"x{i}"for i in range(70)])
 assert rH["chunks"]==1;assert rH["decode_ok"]is True
 for kw in({"line_size":76},{"line_size":72},{"line_size":0},{
  "alphabet_mode":"boundary","line_size":60},{"alphabet_mode":"minimal"},
  {"alphabet_mode":"tetraquadragesc"},{"alphabet_mode":"triquadragesc"},{
  "alphabet_mode":"duoquadragesc"},{"alphabet_mode":"henaquadragesc"},{
  "alphabet_mode":"quadragesc"},{"alphabet_mode":"enneatriacontesc"},{
  "alphabet_mode":"octatriacontesc"},{"alphabet_mode":"heptatriacontesc"}
  ,{"alphabet_mode":"hexatriacontesc"},{"alphabet_mode":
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
  assert cg(seq,**kw)["decode_ok"]is True,kw
 assert jn(seq)["decode_ok"]is True
 assert fD(seq)["decode_ok"]is True
 assert jz(seq)["decode_ok"]is True
 assert nJ(seq)["decode_ok"]is True
 assert nE(seq)["decode_ok"]is True;assert tz(seq)["decode_ok"]is True
 assert q4(seq)["decode_ok"]is True;assert oW(seq)["decode_ok"]is True
 assert pG(seq)["decode_ok"]is True;assert sb(seq)["decode_ok"]is True
 assert ka(seq)["decode_ok"]is True;assert sQ(seq)["decode_ok"]is True
 assert j5(seq)["decode_ok"]is True
 assert j5(seq)["decode_ok"]is True
 assert j7(seq)["decode_ok"]is True;assert sM(seq)["decode_ok"]is True
 assert r9(seq)["decode_ok"]is True;assert qP(seq)["decode_ok"]is True
 assert qQ(seq)["decode_ok"]is True;assert qW(seq)["decode_ok"]is True
 assert sg(seq)["decode_ok"]is True;assert s0(seq)["decode_ok"]is True
 assert ox(seq)["decode_ok"]is True
 assert li(seq)["decode_ok"]is True;assert sR(seq)["decode_ok"]is True
 assert qi(seq)["decode_ok"]is True;assert oV(seq)["decode_ok"]is True
 assert uy(seq)["decode_ok"]is True;assert ma(seq)["decode_ok"]is True
 assert rQ(seq)["decode_ok"]is True;assert ng(seq)["decode_ok"]is True
 assert pj(seq)["decode_ok"]is True;assert rM(seq)["decode_ok"]is True
 assert pk(seq)["decode_ok"]is True;assert rO(seq)["decode_ok"]is True
 assert lr(seq)["decode_ok"]is True;assert rJ(seq)["decode_ok"]is True
 assert qk(seq)["decode_ok"]is True
 assert ki(seq)["decode_ok"]is True
 assert iQ(seq)["decode_ok"]is True
 assert pn(seq)["decode_ok"]is True;assert sZ(seq)["decode_ok"]is True
 assert g3(seq)==sZ(seq)["total"];empty=bQ([])
 assert empty["primary"]==0.0;assert empty["eligible"][0]==0
 assert empty["summary"]==[0.0,0.0,0.0,0.0];assert empty["pentaquadragesary"][3]==()
 sk=bQ(["a"]*20);assert sk["eligible"][0]==1
 assert sk["plugin"][0]==0.0;assert sk["primary"]>0.0
 pv=["a","b","a","c","a","b"];mixed=bQ(pv)
 assert mixed["primary"]>0.0
 h_bits= -(0.5*math.log2(0.5)+(1/3)*math.log2(1/3)+(1/6)*math.log2(1/6))
 assert abs(mixed["plugin"][1]-h_bits)<1e-9;assert tX(seq)["decode_ok"]is True
 assert kL(seq)["decode_ok"]is True
 assert p1(seq)["decode_ok"]is True;assert pJ(seq)["decode_ok"]is True
 assert mv(seq)["decode_ok"]is True;assert rP(seq)["decode_ok"]is True
def test_analyze_results_identifier_pentaquadragesary_escape_first_last():
 ids=d9();assert ids[:10]==EXPECTED_FIRST10
 assert ids[-10:]==EXPECTED_LAST10
 digest=hashlib.sha256(repr(ids).encode()).hexdigest();assert digest==EXPECTED_SHA256
 assert kr()==EXPECTED_DOC_ANCHORS
 assert fq()==EXPECTED_DOC_OCCURRENCES
