"""Static parity contract (#9464): scripts/analyze_results.py identifier-hentriacontary-escape
item-sequence codelength profile vs documented
anchors (none invented); assumptions in PR body.
EXPECTED tables and comparator core segment live in
analyze_results_ident_hentriacontary_expected.py (split to stay under the 1048576-byte
inventory threshold)."""
import ast
import hashlib
import heapq
import math
import re
from collections import Counter
from pathlib import Path
from analyze_results_ident_hentriacontary_expected import (
    EXPECTED_TOTAL,
    EXPECTED_DISTINCT,
    EXPECTED_MAX_FREQUENCY,
    EXPECTED_MAX_SORTED,
    EXPECTED_MIN_FREQUENCY,
    EXPECTED_MIN_SORTED,
    EXPECTED_PLUGIN,
    EXPECTED_HENTRIACONTARY,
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
    bH,
    a6,
    ah,
    az,
    ag,
    aC,
    aw,
    aj,
    ab,
    ai,
    ax,
    ay,
    aY,
    au,
    aH,
    av,
    aG,
    aA,
    aB,
    aP,
    aN,
    aT,
    a4,
    aS,
    aO,
    a5,
    aZ,
    aI,
    a0,
    aX,
    a3,
    a7,
    bB,
    bm,
    ad,
    ap,
    ac,
    at,
    am,
    af,
    aa,
    ae,
    an,
    ao,
    aU,
    ak,
    aE,
    al,
    aD,
    aq,
    ar,
    aM,
    aJ,
    aR,
    a1,
    aQ,
    aL,
    a2,
    aV,
    aF,
    aW,
    bD,
    bj,
    bn,
    bg,
    bS,
    a9,
    bC,
    a8,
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
def dc():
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
def jL(ids):
 return Counter(ids)
def hs(ids,target):
 return sorted(x for x,f in jL(ids).items()if f==target)
def ow(vals):
 if not vals:
  return 0.0
 vals=sorted(vals);h=(len(vals)-1)*0.5;lo,hi=math.floor(h),math.ceil(h)
 return vals[lo]+(h-lo)*(vals[hi]-vals[lo])
def sR(vals):
 return sum(vals)/len(vals)if vals else 0.0
def s4(vals):
 if not vals:
  return 0.0
 mu=sR(vals)
 return math.sqrt(sum((v-mu)**2 for v in vals)/len(vals))
def stats4(vals):
 if not vals:
  return(0.0,0.0,0.0,0.0)
 return(r12(sR(vals)),r12(ow(vals)),r12(min(vals)),r12(max(
  vals)))
def vk_of(freq):
 return Counter(f for f in freq.values()if f>0)
def dQ(freq):
 freq={x:f for x,f in freq.items()if f>0};n=sum(freq.values())
 if not n:
  return 0.0
 return-sum((f/n)*math.log(f/n)for f in freq.values())
def sj(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result-=1.0/x;x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(math.log(x)-0.5*inv-inv2/12.0+inv2**2/120.0-inv2**3/252.0)
 return result
def rJ(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result+=1.0/(x*x);x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(inv+0.5*inv2+inv*inv2/6.0-inv2**2*inv/30.0+inv2**3*inv/42.0)
 return result
ALPHAS=[10**(-3+0.25*j)for j in range(17)]
def sW(freqs,n=None,v=None,js=None,og=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 if js is None:
  js=list(range(17))
 if og is None:
  og=[0.0]*len(js)
 rows=[]
 for j,lp in zip(js,og):
  a=ALPHAS[j];big_a=n+v*a
  if big_a>0 and v>0:
   e_val=sj(big_a+1)-sum(((f+a)/big_a)*sj(f+a+1)for f in freqs)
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
 primary=sum(r["w"]*r["e"]for r in rows);sN=rows[0]if rows else None
 for r in rows:
  if sN is None or r["w"]>sN["w"]:
   sN=r
 return{"rows":rows,"primary":primary,"map":sN,"n":n,"v":v}
iI=0.5772156649015328606
def dF(k):
 qu=sum(1/j for j in range(1,k));psi_k= -iI+qu
 alt=sum(((-1)**(j-1))/j for j in range(1,k))
 qz=(math.log(2)-((-1)**(k-1))*(math.log(2)-alt))
 return-psi_k+((-1)**k)*qz
def dJ(freq):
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
def er(ids):
 freq=jL(ids);n,v=len(ids),len(freq)
 ly=("miller_madow","panzeri_treves","grassberger",
  "hausser_strimmer","chao_shen","basharin_sd","jackknife_entropy",
  "simpson","gini_simpson","renyi_2","berger_parker")
 ka=("chao1","chao1_bc","zelterman","chao_bunge10","chao_lee",
  "efron_thisted10","good_toulmin10","jackknife1","jackknife2",
  "bootstrap","good_turing_v_over_c","margalef","menhinick","ttr")
 if not n or not v:
  return([(label,0.0)for label in ly],[(label,0.0)for label in
   ka],0.0)
 vk=vk_of(freq);v1,v2=vk.get(1,0),vk.get(2,0);h=dQ(freq)
 corr=(v-1)/(2*n);s_val=sum(n/f for f in freq.values())
 s0=h+corr+(s_val-1)/(12*n*n)
 grassberger=sum((f/n)*(math.log(n)+dF(f))for f in freq.
  values())
 p6=1-v1/n;h_cs=0.0
 for f in freq.values():
  ph=p6*f/n;denom=1-(1-ph)**n
  if ph>0 and denom>0:
   h_cs-=ph*math.log(ph)/denom
 m2=sum((f/n)*math.log(f/n)**2 for f in freq.values());q_var=max(m2-h*h,0.0)
 sd_b=math.sqrt(q_var/n+(v-1)/(2*n*n))
 if n>=2:
  qL=0.0
  for ident,f in freq.items():
   tc=dict(freq);tc[ident]-=1;qL+=(f/n)*dQ(tc)
  n6=n*h-(n-1)*qL
 else:
  n6=h
 ps=[f/n for f in freq.values()];simpson=sum(p*p for p in ps)
 sr=[("miller_madow",h+corr),("panzeri_treves",s0),(
  "grassberger",grassberger),("hausser_strimmer",dJ(freq)),
  ("chao_shen",h_cs),("basharin_sd",sd_b),("jackknife_entropy",n6)
  ,("simpson",simpson),("gini_simpson",1-simpson),("renyi_2",-math.log(
  simpson)if simpson>0 else 0.0),("berger_parker",max(ps)),]
 chao1=(v+v1**2/(2*v2)if v2>0 else v+v1*(v1-1)/2);chao1_bc=v+v1*(v1-1)/(2*(v2+1))
 lam_z=2*v2/v1 if v1 else 0.0;q_z=1-math.exp(-lam_z)
 zelterman=v/q_z if q_z>0 else float(v);n_rare=sum(k*vk.get(k,0)for k in range(1,11))
 q_rare=sum(k*k*vk.get(k,0)for k in range(1,11))
 theta=(1-v1*q_rare/n_rare**2 if n_rare else 0.0)
 tj=sum(1 for f in freq.values()if f>10)
 sg=sum(1 for f in freq.values()if 2<=f<=10)
 k8=(tj+sg/theta if theta>0 else float(v))
 if p6>0 and n>1:
  kk=sum(f*(f-1)for f in freq.values());gamma2=max(v/p6*kk/(n*(n-1))-1.0,0.0)
  chao_lee=v/p6+v1/p6*gamma2
 else:
  chao_lee=float(v)
 s10=v+sum(((-1)**(k+1))*vk.get(k,0)for k in range(1,11));jack1=v+v1*(n-1)/n
 jack2=(v+v1*(2*n-3)/n-v2*(n-2)**2/(n*(n-1))if n>=2 else 0.0)
 bootstrap=v+sum((1-f/n)**n for f in freq.values())
 jO=(v/p6 if p6>0 else float(v))
 rt=[("chao1",chao1),("chao1_bc",chao1_bc),("zelterman",zelterman),
  ("chao_bunge10",k8),("chao_lee",chao_lee),("efron_thisted10",
  float(s10)),("good_toulmin10",float(s10)),("jackknife1",jack1),(
  "jackknife2",jack2),("bootstrap",bootstrap),("good_turing_v_over_c",
  jO),("margalef",(v-1)/math.log(n)if n>1 else 0.0),("menhinick"
  ,v/math.sqrt(n)),("ttr",v/n),]
 return sr,rt,sd_b
def hR(freqs,beta,n=None,v=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 big_a=n+v*beta
 if big_a<=0 or not freqs:
  return 0.0,0.0,big_a
 h_val=sj(big_a+1)-sum(((f+beta)/big_a)*sj(f+beta+1)for f in
  freqs)
 hq= -sum(((f+beta)/big_a)*math.log((f+beta)/big_a)for f in freqs if f+
  beta>0)
 return h_val,hq,big_a
def gQ(freqs,td):
 freqs=[f for f in freqs if f>0];n=sum(freqs)
 if not n or td>=1:
  return 0.0
 return-sum((1-td)*(f/n)*math.log((1-td)*(f/n))for f in freqs)
def tC(freqs,td,split):
 base=gQ(freqs,td)
 if td>0 and split>0:
  return base+td*math.log(split/td)
 return base
def mZ(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values());n=sum(freqs)
 if not n:
  return 0.0,0.0,0.0
 v1=sum(1 for f in freqs if f==1);td=v1/(n+v1)if n+v1>0 else 0.0
 return(gQ(freqs,td),tC(freqs,td,v1),td)
def lz(qs):
 return-sum(q*math.log(q)for q in qs if q>0)
def jv(ps,qs):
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
def kn_qs(freqs,qd=0.75,lam=None,lower=None):
 freqs=[f for f in freqs if f>0];n,v=sum(freqs),len(freqs)
 if not n or not v:
  return[],0.0
 if lam is None:
  lam=qd*v/n
 if lower is None:
  lower=[1/v]*v
 qs=[max(f-qd,0.0)/n+lam*u for f,u in zip(freqs,lower)]
 return qs,lam
def gy(freq):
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
 _,_,_,_,c1,c2,c3=gy(freq)
 def disc(f):
  return c1 if f==1 else c2 if f==2 else c3
 lam=sum(disc(f)for f in freqs)/n;qs=[max(f-disc(f),0.0)/n+lam/v for f in freqs]
 return qs,lam
def l5(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0,0.0
 qs,lam=kn_qs(freqs);qms,_=mkn_qs(freq)
 return lz(qs),lz(qms),lam
def h6(freq):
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
def l4(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0
 return(lz(jm_qs(freqs)),h6(freq))
def qB(freq,o4=5,qd=0.75,lower=None,n_q=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"alpha":0.0,"r":0.0,"qs":[],"seen":[],"sum_seen":0.0}
 seen=[f>o4 for f in freqs];sh=n if n_q is None else n_q
 qs=[(f-qd)/sh if s else 0.0 for f,s in zip(freqs,seen)]
 sum_seen=sum(q for q,s in zip(qs,seen)if s);td=1.0-sum_seen
 if not any(not s for s in seen):
  alpha=0.0
  if sum_seen>0:
   qs=[q/sum_seen if s else 0.0 for q,s in zip(qs,seen)];sum_seen=sum(qs)
 else:
  if lower is None:
   u_val=1.0/(v if v_u is None else v_u)if(v if v_u is None else v_u)else 0.0
   lower=[u_val]*v
  to=sum(u for u,s in zip(lower,seen)if not s)
  alpha=td/to if to else 0.0
  qs=[q if s else alpha*u for q,s,u in zip(qs,seen,lower)]
 return{"h":lz(qs),"alpha":alpha,"r":td,"qs":qs,"seen":seen,
  "sum_seen":sum_seen}
def h5(freq):
 raw=qB(freq)
 return raw["h"],raw["alpha"],raw["r"]
def sb_raw(freq,o4=5,alpha=0.4,lower=None,n_s=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"z":0.0,"qs":[],"rs":[],"seen":[]}
 seen=[f>o4 for f in freqs];sh=n if n_s is None else n_s
 if lower is None:
  vv=v if v_u is None else v_u;u_val=1.0/vv if vv else 0.0;lower=[u_val]*v
 rs=[f/sh if s and sh else alpha*u if not s else 0.0 for f,s,u
  in zip(freqs,seen,lower)]
 z=sum(rs);qs=[r/z if z else 0.0 for r in rs]
 return{"h":lz(qs),"z":z,"qs":qs,"rs":rs,"seen":seen}
def mI(freq):
 raw=sb_raw(freq)
 return raw["h"],raw["z"]
def fF(freq,kmax=10,rP=False,use_z=True,km=
 None):
 freq={x:f for x,f in freq.items()if f>0};vk=vk_of(freq)
 q4=sorted(k for k,c in vk.items()if c>0);z_of_k={}
 for idx,k in enumerate(q4):
  q=q4[idx-1]if idx else 0;t=(q4[idx+1]if idx+1<len(q4)else 2*k-q)
  z_of_k[k]=ratio(2*vk[k],t-q)
 ks=[k for k in q4 if kmax is None or k<=kmax]
 if not ks:
  return ks,z_of_k,0.0,0.0,0.0,[]
 ys=[math.log(z_of_k[k])if use_z and z_of_k[k]>0 else math.log(vk[k])if
  not use_z else 0.0 for k in ks]
 xs=[math.log(k)for k in ks]
 if km is not None:
  b=km;a=sR([y-b*x for x,y in zip(xs,ys)])
 elif len(ks)<2:
  b,a=0.0,ys[0]
 else:
  ws=[vk[k]if rP else 1.0 for k in ks];sw=sum(ws)
  mx=sum(w*x for w,x in zip(ws,xs))/sw;my=sum(w*y for w,y in zip(ws,ys))/sw
  denom=sum(w*(x-mx)**2 for w,x in zip(ws,xs))
  b=(sum(w*(x-mx)*(y-my)for w,x,y in zip(ws,xs,ys))/denom if denom else
   0.0)
  a=my-b*mx
 residuals=[y-(a+b*x)for x,y in zip(xs,ys)];my=sR(ys)
 ss_tot=sum((y-my)**2 for y in ys);ss_res=sum(r*r for r in residuals)
 r2=1-ss_res/ss_tot if ss_tot>0 else 0.0
 return ks,z_of_k,a,b,r2,residuals
def oT(k,b):
 if k<1:
  return 0.0
 return(k+1)*(1+1/k)**b
def tm(freq,kmax=10,rP=False,use_z=True,km=None,
 td=None,qd="smoothed"):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 ks,z_of_k,a,b,r2,residuals=fF(freq,kmax=kmax,rP=
  rP,use_z=use_z,km=km)
 if not n or not v:
  return{"h":0.0,"p0":0.0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":z_of_k,
   "residuals":residuals,"qs":[],"fstars":[],"sum_fstar":0.0}
 vk=vk_of(freq);v1=vk.get(1,0);p0=ratio(v1,n)if td is None else td
 def qp(k):
  if qd=="none":
   return float(k)
  if qd=="raw_turing"and vk.get(k+1,0)>0 and vk.get(k,0):
   return(k+1)*vk[k+1]/vk[k]
  return oT(k,b)
 fstars=[qp(f)for f in freqs];sum_fstar=sum(fstars)
 qs=[(1-p0)*fs/sum_fstar if sum_fstar else 0.0 for fs in fstars]
 return{"h":lz(qs),"p0":p0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":
  z_of_k,"residuals":residuals,"qs":qs,"fstars":fstars,"sum_fstar":
  sum_fstar}
def ki(freq):
 raw=tm(freq)
 return raw["h"],raw["p0"],raw["a"],raw["b"]
def dM(ids):
 left={x:set()for x in set(ids)};right={x:set()for x in set(ids)}
 for prev,cur in zip(ids,ids[1:]):
  left[cur].add(prev);right[prev].add(cur)
 return({x:len(s)for x,s in left.items()},{x:len(s)for x,s in right.items
  ()})
def h3(tD):
 items=sorted(tD.items())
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
def b9(lengths):
 out={};code,prev=0,0
 for ident,length in sorted(lengths.items(),key=lambda kv:(kv[1],kv[0])):
  code<<=(length-prev);out[ident]=format(code,"b").zfill(length);code+=1;prev=length
 return out
def iy(freq):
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
def eD(freq):
 freq={x:f for x,f in freq.items()if f>0};n,v=sum(freq.values()),len(freq)
 if not n or not v:
  return(0.0,0.0,0.0,0)
 lengths,_,_=h3(freq);h_bits=dQ(freq)/math.log(2)
 length=sum(f*lengths[x]for x,f in freq.items())/n
 return(length,h_bits,length-h_bits,max(lengths.values()))
def f7(ids,alpha,ks=()):
 v=len(set(ids));counts={};total=0.0;prefix={};wanted=set(ks)
 for t,ident in enumerate(ids,start=1):
  before=counts.get(ident,0.0)+alpha;denom=(t-1)+alpha*v
  if denom>0 and before>0:
   total-=math.log2(before/denom)
  counts[ident]=counts.get(ident,0.0)+1
  if t in wanted:
   prefix[t]=total
 return total,prefix
def nq(x):
 return math.ceil(math.log2(x))if x>1 else 0
def mb(seq):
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
def sJ(seq,mY=None):
 parse=mb(seq);v=(len(set(seq))if mY is None else mY)
 literal=nq(max(v,1))
 bits=sum(nq(max(b,1))+literal for b in parse["bounds"])
 if parse["incomplete"]is not None:
  bits+=nq(max(parse["dict_size"],1))
 return parse,float(bits)
def sK(seq):
 n=len(seq);freq=jL(seq)
 h_bits=(dQ(freq)/math.log(2)if n else 0.0);parse,bits=sJ(seq)
 c=len(parse["phrases"]);norm=(c*math.log2(n)/n if n>1 else 0.0)
 return(h_bits,c,bits,ratio(bits,n),norm)
def mO(x):
 return(1,x)if isinstance(x,str)else(0,x)
def kg(seq):
 sent="__sentinel__";s6=set(seq)
 while sent in s6:
  sent+="_"
 return sent
def iD(ranks):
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
def cw(ranks):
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
def mt(seq,alphabet):
 lst=list(alphabet);out=[]
 for x in seq:
  idx=lst.index(x);out.append(idx)
  if idx:
   lst.pop(idx);lst.insert(0,x)
 return out
def ti(seq):
 runs=[]
 for x in seq:
  if runs and runs[-1][0]==x:
   runs[-1]=(x,runs[-1][1]+1)
  else:
   runs.append((x,1))
 return runs
def ca(counts,total):
 if not total:
  return 0.0
 return-sum((c/total)*math.log2(c/total)for c in counts if c)
def pY(seq,gG="first",qY=None):
 seq=list(seq);n=len(seq);alphabet=sorted(set(seq),key=mO)
 if gG=="none":
  sent=None;ext=seq;rank={x:i for i,x in enumerate(alphabet)}
  order=cw([rank[x]for x in ext])
  last=[ext[i-1]for i in order]if n else[];primary_index=order.index(0)if n else 0
 else:
  sent=kg(seq);ext=seq+[sent]
  if gG=="last":
   rank={x:i for i,x in enumerate(alphabet)};rank[sent]=len(alphabet)
  else:
   rank={sent:0};rank.update({x:i+1 for i,x in enumerate(alphabet)})
  order=iD([rank[x]for x in ext]);last=[ext[i-1]for i in order]
  primary_index=order.index(0)
 m=len(ext);runs=ti(last)
 if qY is not None:
  ii=list(qY)
 elif sent is not None:
  ii=[sent]+alphabet
 else:
  ii=alphabet
 mtf=mt(last,ii)
 h_mtf_bits=ca(Counter(mtf).values(),m);b_mtf=m*h_mtf_bits
 h_l_bits=ca(Counter(last).values(),m);starts={}
 for pos,x in enumerate(sorted(last,key=lambda y:rank[y])):
  starts.setdefault(x,pos)
 seen=Counter();lf=[]
 for x in last:
  lf.append(starts[x]+seen[x]);seen[x]+=1
 nx=[];idx=primary_index
 for _ in range(m):
  nx.append(last[idx]);idx=lf[idx]
 tb=nx[::-1]
 return{"n":n,"m":m,"sentinel":sent,"primary_index":primary_index,"last":
  last,"runs":runs,"run_count":len(runs),"mtf":mtf,"zero_share":ratio(mtf
  .count(0),m),"h_mtf_bits":h_mtf_bits,"b_mtf":b_mtf,"per_token":ratio(
  b_mtf,n),"h_l_bits":h_l_bits,"b_bwt0":m*h_l_bits,"lf":lf,"inverse_ok":
  tb==ext,}
def rg(seq,ov=2,method="C",mV=True,qW=None):
 seq=list(seq);n=len(seq);ty=len(set(seq))
 tz=(ty if qW is None else qW)
 contexts={o:{}for o in range(ov+1)};bits=[];probs=[];coded=[]
 escape_counts=Counter()
 for t,x in enumerate(seq):
  prob=1.0;j4=None
  for order in range(ov,-1,-1):
   if order>t:
    escape_counts[order]+=1
    continue
   ctx=tuple(seq[t-order:t])if order else();sd=contexts[order].get(ctx)
   if not sd:
    escape_counts[order]+=1
    continue
   total=sum(sd.values());distinct=len(sd);c=sd.get(x,0)
   if c>0:
    if method=="A":
     factor=c/(total+1)
    elif method=="B":
     factor=(c-0.5)/total
    elif method=="D":
     factor=(2*c-1)/(2*total)
    else:
     factor=c/(total+distinct)
    prob*=factor;j4=order
    break
   if method=="A":
    factor=1/(total+1)
   elif method in("B","D"):
    factor=distinct/(2*total)
   else:
    factor=distinct/(total+distinct)
   prob*=factor;escape_counts[order]+=1
  if j4 is None:
   j4= -1;prob*=(1/tz if tz>0 else 1.0)
  probs.append(prob);bits.append(-math.log2(prob)if prob>0 else 0.0)
  coded.append(j4)
  if mV or j4<0:
   top=ov
  else:
   top=j4
  for order in range(min(top,t)+1):
   ctx=tuple(seq[t-order:t])if order else()
   sd=contexts[order].setdefault(ctx,Counter());sd[x]+=1
 return{"bits":bits,"probs":probs,"coded":coded,"escape_counts":
  escape_counts,"contexts":contexts,"total_bits":sum(bits)}
def oh(a,b):
 m=max(a,b)
 return m+math.log(math.exp(a-m)+math.exp(b-m))
def p9(seq,ou=2,alpha=0.5,prior=0.5,k2=None):
 seq=list(seq);n=len(seq);ty=len(set(seq))
 tx=(ty if k2 is None else k2);nodes={};bits=[];probs=[]
 kt_bits=[[],[],[]]
 def sV(ctx):
  node=nodes.get(ctx)
  if node is None:
   node={"counts":Counter(),"total":0,"log_pe":0.0,"log_pw":0.0,
    "sum_child":0.0}
   nodes[ctx]=node
  return node
 for t,x in enumerate(seq):
  path=[tuple(seq[t-d:t])if d else()for d in range(min(ou,t)+1)]
  for ctx in path:
   sV(ctx)
  for d in range(3):
   ctx=(tuple(seq[t-d:t])if d and t>=d else());node=nodes.get(ctx)
   c=node["counts"].get(x,0)if node else 0;total=node["total"]if node else 0
   q=((c+alpha)/(total+alpha*tx)if tx>0 else 1.0)
   kt_bits[d].append(-math.log2(q)if q>0 else 0.0)
  kb=nodes[()]["log_pw"]
  for ctx in path:
   node=nodes[ctx]
   if tx>0:
    node["log_pe"]+=math.log((node["counts"].get(x,0)+alpha)/(node[
     "total"]+alpha*tx))
  nt=None;ns=None
  for depth in range(len(path)-1,-1,-1):
   node=nodes[path[depth]];old_pw=node["log_pw"]
   if depth==ou:
    new_pw=node["log_pe"]
   else:
    if nt is not None:
     node["sum_child"]+=(ns-nt)
    new_pw=oh(math.log(prior)+node["log_pe"],math.log(1-prior)+
     node["sum_child"])
   node["log_pw"]=new_pw;nt,ns=old_pw,new_pw
  delta=nodes[()]["log_pw"]-kb;probs.append(math.exp(delta))
  bits.append(-delta/math.log(2))
  for ctx in path:
   node=nodes[ctx];node["counts"][x]+=1;node["total"]+=1
 return{"bits":bits,"probs":probs,"total_bits":sum(bits),"nodes":nodes,
  "kt_bits":kt_bits}
def q1(node,depth,ou=2,prior=0.5):
 if depth==ou:
  return 1.0
 return math.exp(math.log(prior)+node["log_pe"]-node["log_pw"])
def j8(seq,tie="min_repr",lm="overlap",o4=2,cap=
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
  if lm=="nonoverlap":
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
  if best<o4:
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
def gf(sym,rules):
 if sym[0]=="T":
  return[sym[1]]
 a,b=rules[sym[1]]
 return gf(a,rules)+gf(b,rules)
def fC(seq,**kw):
 seq=list(seq);n=len(seq);v=len(set(seq));core=j8(seq,**kw)
 r_count=len(core["rules"]);m=len(core["final"]);g=m+2*r_count;alphabet=v+r_count
 b_fixed=float(g*nq(alphabet))if alphabet>1 else 0.0
 return{"core":core,"n":n,"v":v,"r_count":r_count,"m":m,"g":g,"alphabet":
  alphabet,"b_fixed":b_fixed,"per_token":ratio(b_fixed,n),"g_over_n":
  ratio(g,n)}
def qf(seq,alpha0=0.5,o4=4,beta=0.5,guard=True,reset=True):
 seq=list(seq);v=len(set(seq))
 def oz(b,total):
  return{"b":b,"e":{},"C":total,"next":{},"default":0,"tc":{},"visits":0}
 states=[oz(alpha0,v*alpha0)];current=0;clones=0;bits=[];probs=[];coded_at=[]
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
  cx=states[dest]["visits"]-(1 if dest==current else 0);cloned=False
  if st["tc"][x]>=o4 and(not guard or cx>st["tc"][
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
def oJ(vals,q):
 if not vals:
  return 0.0
 s=sorted(vals)
 if len(s)==1:
  return float(s[0])
 pos=q*(len(s)-1);lo=math.floor(pos);hi=math.ceil(pos)
 if lo==hi:
  return float(s[int(pos)])
 return s[lo]+(s[hi]-s[lo])*(pos-lo)
def hd(syms):
 try:
  return sorted(syms)
 except TypeError:
  return sorted(syms,key=repr)
def pA(freq,m,alloc="primary"):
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
def oL(seq,m=None,alloc="primary",fk="asc",sx=
 False,lower=1<<23,flush=4):
 seq=list(seq);freq=jL(seq);n,v=len(seq),len(freq)
 if m is None:
  m=4096 if v<=4096 else 1
  while m<2*v:
   m<<=1
 elif m<v:
  m=1
  while m<2*v:
   m<<=1
 mbits=int(math.log2(m))if m>0 else 0
 if fk=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=hd(freq)
 q=pA(freq,m,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/m)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/m)*math.log2(q[x]/m)for x in alphabet)if v else 0.0)
 oB=(list(range(n))if sx else list(range(n-1,-1,-1)));state=lower
 emitted=[];rows=[]
 for pos in oB:
  x=seq[pos];before=state;qq,cc=q[x],cum[x];x_max=((lower>>mbits)<<8)*qq;cnt=0
  while state>=x_max:
   emitted.append(state&255);state>>=8;cnt+=1
  state=((state//qq)<<mbits)+(state%qq)+cc
  rows.append((pos+1,x,qq,cc,before,cnt,state))
 x_final=state;sl=len(emitted)
 if not n:
  total_bits=0.0
 elif flush is None:
  total_bits=8*sl+math.log2(x_final)
 else:
  total_bits=float(8*(sl+flush))
 stack=list(emitted);dstate=x_final;decoded=[];rC=[None]*m if v else[]
 for x in alphabet:
  for slot in range(cum[x],cum[x]+q[x]):
   rC[slot]=x
 ok=True
 for _ in range(n):
  slot=dstate&(m-1);x=rC[slot]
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
 ql=list(reversed(seq))if sx else list(seq)
 decode_ok=bool(ok and decoded==ql)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"m":m,"mbits":
  mbits,"lower":lower,"ideal":ideal,"cross":cross,"h_q":h_q,"x_final":
  x_final,"emitted":emitted,"e":sl,"total_bits":total_bits,"rows":
  rows,"decode_ok":decode_ok,"decode_final":dstate,"consumed":sl-len
  (stack),"decoded":decoded}
def he(slot,table_l,r_bits,spread):
 if spread=="bitrev":
  rank=0;x=slot
  for _ in range(r_bits):
   rank=(rank<<1)|(x&1);x>>=1
  return rank
 return(slot*spread)%table_l
def o2(seq,table_l=None,alloc="primary",fk="asc",
 sx=False,end_state=None,iB=None,spread=2654435761):
 seq=list(seq);freq=jL(seq);n,v=len(seq),len(freq)
 if table_l is None:
  table_l=4096 if v<=4096 else 1
  while table_l<2*v:
   table_l<<=1
 elif table_l<v:
  table_l=1
  while table_l<2*v:
   table_l<<=1
 r_bits=int(math.log2(table_l))if table_l>0 else 0
 if fk=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=hd(freq)
 q=pA(freq,table_l,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/table_l)*math.log2(q[x]/table_l)for x in alphabet)if v
  else 0.0)
 ends=[cum[x]+q[x]for x in alphabet];slot_symbol=[];slot_rank=[]
 for slot in range(table_l):
  rank=he(slot,table_l,r_bits,spread);slot_rank.append(rank)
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
 oB=(list(range(n))if sx else list(range(n-1,-1,-1)));cur=end_state
 emitted=[];rows=[];nb_by_pos=[0]*n
 for pos in oB:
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
 initial=cur;sl=sum(nb_by_pos)
 if iB is None:
  iB=r_bits
 total_bits=float(iB+sl)if n else 0.0;stack=list(emitted)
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
 ql=list(reversed(seq))if sx else list(seq)
 decode_ok=bool(ok and decoded==ql and dstate==end_state and not
  stack)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"l":table_l,"r":
  r_bits,"ideal":ideal,"cross":cross,"h_q":h_q,"slot_symbol":slot_symbol,
  "slot_rank":slot_rank,"slots_of":slots_of,"slot_j":slot_j,"slot_t":
  slot_t,"slot_nb":slot_nb,"initial":initial,"end_state":end_state,
  "emitted":emitted,"e":sl,"total_bits":total_bits,"rows":rows,
  "nb_by_pos":nb_by_pos,"decode_ok":decode_ok,"decode_final":dstate,
  "consumed":sl if decode_ok else 0,"decoded":decoded,"visits":
  visits,"spread":spread}
def go(m):
 b=0 if m==1 else(m-1).bit_length()
 return b,(1<<b)-m
def gn(n,m):
 q,rem=divmod(n,m)
 if m==1:
  return q+1
 b,cutoff=go(m)
 return q+1+(b-1 if rem<cutoff else b)
def eB(n,m,unary="zeros_one"):
 q,rem=divmod(n,m)
 if unary=="ones_zero":
  prefix="1"*q+"0"
 else:
  prefix="0"*q+"1"
 if m==1:
  return prefix
 b,cutoff=go(m)
 if rem<cutoff:
  return prefix+(format(rem,f"0{b-1}b")if b>1 else"")
 return prefix+format(rem+cutoff,f"0{b}b")
def gD(ids,freq,mode="freq_desc"):
 if mode=="id_asc":
  return hd(freq)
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
def jN(ids,oK="freq_desc",sv=None,unary="zeros_one"):
 ids=list(ids);freq=jL(ids);order=gD(ids,freq,oK)
 ranks={x:i for i,x in enumerate(order)};occ_ranks=[ranks[x]for x in ids]
 if sv is not None:
  m_star=sv
 elif ids:
  m_star=min(range(1,65),key=lambda m:(sum(gn(r,m)for r in
   occ_ranks),m))
 else:
  m_star=1
 lengths=[gn(r,m_star)for r in occ_ranks]
 codewords={x:eB(ranks[x],m_star,unary)for x in order}
 bits="".join(codewords[x]for x in ids);decoded=[];pos=0
 b,cutoff=go(m_star);ok=True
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
def ey(v):
 return 2*(v.bit_length()-1)+1
def ex(v):
 fl=v.bit_length()-1
 return ey(fl+1)+fl
def ez(v):
 total=1;k=v
 while k>1:
  bits=k.bit_length();total+=bits;k=bits-1
 return total
def gj(v):
 a,b=1,2;k=2
 while b<=v:
  a,b=b,a+b;k+=1
 return k
def fv(v):
 fl=v.bit_length()-1
 return"0"*fl+format(v,"b")
def fq(v):
 fl=v.bit_length()-1;suffix=(format(v-(1<<fl),f"0{fl}b")if fl else"")
 return fv(fl+1)+suffix
def fz(v):
 groups=[];k=v
 while k>1:
  groups.append(format(k,"b"));k=len(groups[-1])-1
 return"".join(reversed(groups))+"0"
def cz(v):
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
def fI(v):
 return"0"*(v-1)+"1"
iH=(("delta",fq,ex),("gamma",
 fv,ey),("omega",fz,ez)
 ,("fibonacci",cz,gj),("unary",fI,
 lambda v:v))
def fT(bits,pos):
 z=0
 while pos<len(bits)and bits[pos]=="0":
  z+=1;pos+=1
 if pos+z+1>len(bits):
  return None,pos
 return int(bits[pos:pos+z+1],2),pos+z+1
def fS(bits,pos):
 head,pos=fT(bits,pos)
 if head is None:
  return None,pos
 fl=head-1
 if pos+fl>len(bits):
  return None,pos
 suffix=int(bits[pos:pos+fl],2)if fl else 0
 return(1<<fl)+suffix,pos+fl
def fU(bits,pos):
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
eL={"delta":fS,"gamma":fT,"omega":
 fU}
def lw(ids,oK="freq_desc",offset=0):
 ids=list(ids);freq=jL(ids);order=gD(ids,freq,oK)
 ranks={x:i+1 for i,x in enumerate(order)};coded={x:ranks[x]+offset for x in order}
 totals,codewords,lengths={},{},{}
 for label,cw_fn,len_fn in iH:
  codewords[label]={x:cw_fn(coded[x])for x in order}
  lengths[label]={x:len_fn(coded[x])for x in order}
  totals[label]=sum(lengths[label][x]for x in ids)
 occ_lengths=[lengths["delta"][x]for x in ids];decode={}
 for label in("delta","gamma","omega"):
  bits="".join(codewords[label][x]for x in ids);inv={coded[x]:x for x in order}
  decoded,pos,ok=[],0,True
  for _ in ids:
   value,pos=eL[label](bits,pos)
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
def mD(freq,limit=10,n7=False,rF=False,
 fw=False):
 freq={x:f for x,f in freq.items()if f>0};v=len(freq)
 if not v:
  return{},True,limit
 feasible=v<=(1<<limit);used=limit if feasible else nq(v)
 if v==1:
  return{next(iter(freq)):1},feasible,used
 asc=hd(freq);rank={x:i for i,x in enumerate(asc)}
 def tp(x):
  return-rank[x]if rF else rank[x]
 tq=[(freq[x],0,tp(x),x)for x in asc]
 tq.sort(key=lambda t:(t[0],t[1],t[2]))
 if fw:
  queue=sorted(tq,key=lambda t:(-t[0],repr(t[3])))
 else:
  queue=list(tq)
 for _level in range(used,1,-1):
  q9=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];q9.append((a[0]+b[0],1,len(q9),(a,b)))
  merged=tq+q9
  merged.sort(key=lambda t:(t[0],-t[1]if n7 else t[1],t[2]));queue=merged
 lengths={x:0 for x in freq}
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*v-2]:
  count(item)
 return lengths,feasible,used
def s3(ids,limit=10,**kw):
 ids=list(ids);freq=jL(ids)
 lengths,feasible,used=mD(freq,limit,**kw);codewords={}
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
pp="\uffffNYT"
def pz(counts,distinct,mw,jS,gs):
 rank={x:i for i,x in enumerate(distinct)};heap=[]
 for x in distinct:
  if x in counts or gs is not None:
   weight=counts.get(x,0)+(gs or 0.0)
   heap.append((weight,0,x,rank[x],("leaf",x)))
 if jS:
  heap.append((mw,0,pp,len(distinct),("leaf",pp)))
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
def kG(seq,bitstring,distinct,width,l0,mw,
 mH,gs):
 counts={};pos=0;decoded=[];v=len(distinct)
 for _ in range(len(seq)):
  sC=(mH or gs is not None or len(counts)<v)
  root,_paths,rZ=pz(counts,distinct,mw,sC,
   gs)
  if root is None:
   return False,pos,len(bitstring)-pos
  node=root
  while node[0]!="leaf":
   if pos>=len(bitstring):
    return False,pos,0
   bit=bitstring[pos];pos+=1;node=node[1]if bit=="0"else node[2]
  if node[1]==pp:
   if width:
    chunk=bitstring[pos:pos+width]
    if len(chunk)<width:
     return False,pos,0
    pos+=width;idx=int(chunk,2)
   else:
    idx=0
   if idx>=len(l0):
    return False,pos,len(bitstring)-pos
   symbol=l0[idx]
  else:
   symbol=node[1]
  decoded.append(symbol);counts[symbol]=counts.get(symbol,0)+1
 ok=decoded==list(seq)and pos==len(bitstring)
 return ok,pos,len(bitstring)-pos
def r1(seq,mw=1.0,mH=False,jT="id_asc",
 kt=False,gP=False,gs=None):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct)
 if kt:
  width=nq(v+1)
 else:
  width=nq(v)
 if jT=="first":
  l0=[]
  for x in seq:
   if x not in l0:
    l0.append(x)
 else:
  l0=list(distinct)
 qy={x:i for i,x in enumerate(l0)};counts={};rows=[];nm=[]
 attributed={};first_pos={};first_bits={};split=[0,0,0];new_count=0;repeat_count=0
 cum=0
 for pos,x in enumerate(seq,1):
  kc=x in counts;hM=counts.get(x,0)
  if gP:
   counts[x]=hM+1
  sC=(mH or gs is not None or len(counts)<v)
  _root,paths,rZ=pz(counts,distinct,mw,sC,
   gs)
  if kc:
   repeat_count+=1
  else:
   new_count+=1;first_pos[x]=pos
  if gs is not None or kc or gP:
   code=paths[x]
   if kc:
    split[2]+=len(code)
   else:
    split[0]+=len(code)
  else:
   q3=paths[pp];fixed=format(qy[x],"b").zfill(width)if width else""
   code=q3+fixed;split[0]+=len(q3);split[1]+=width
  if not kc:
   first_bits[x]=len(code)
  cum+=len(code);nm.append(code);attributed[x]=attributed.get(x,0)+len(code)
  rows.append((pos,x,kc,hM,code,len(code),cum))
  if not gP:
   counts[x]=hM+1
 bitstring="".join(nm)
 gr=(mH or gs is not None or len(counts)<v)
 _root,final_paths,final_depths=pz(counts,distinct,mw,
  gr,gs)
 if gP:
  decode_ok=False;consumed=0;trailing=len(bitstring)
 elif seq:
  decode_ok,consumed,trailing=kG(seq,bitstring,distinct,width,
   l0,mw,mH,gs)
 else:
  decode_ok,consumed,trailing=True,0,0
 return{"total":cum,"rows":rows,"bitstring":bitstring,"occ_lengths":[r[5]
  for r in rows],"attributed":attributed,"first_pos":first_pos,
  "first_bits":first_bits,"split":tuple(split),"new_count":new_count,
  "repeat_count":repeat_count,"final_paths":final_paths,"final_depths":
  final_depths,"decode_ok":decode_ok,"consumed":consumed,"trailing":
  trailing,"width":width,"distinct":distinct}
def f8(seq):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct);width=nq(v)
 rank={x:i for i,x in enumerate(distinct)};counts={};total=0;pop=heapq.heappop
 push=heapq.heappush;sA=heapq.heapify
 for x in seq:
  nyt=x not in counts;leaves=[(c,0,s,rank[s],s==x)for s,c in counts.items()]
  if len(counts)<v:
   leaves.append((1.0,0,pp,v,nyt))
  sA(leaves);seqn=v+1;depth=0
  while len(leaves)>1:
   w1,h1,m1,_a,c1=pop(leaves);w2,h2,m2,_b,c2=pop(leaves);p3=c1 or c2
   if p3:
    depth+=1
   push(leaves,(w1+w2,1+(h1 if h1>h2 else h2),m1 if m1<m2 else m2,seqn,
    p3))
   seqn+=1
  total+=depth+(width if nyt else 0);counts[x]=counts.get(x,0)+1
 return total
def kS(seq,i,window,max_len,overlap,kp):
 n=len(seq);pW,best_d=0,0;sP=min(max_len,n-i)
 for d in range(1,min(window,i)+1):
  ell=0;limit=sP if overlap else min(sP,d)
  while ell<limit and seq[i+ell]==seq[i-d+ell]:
   ell+=1
  if ell>pW or(kp and ell==pW and ell>0):
   pW,best_d=ell,d
   if pW==sP and not kp:
    break
 return pW,best_d
def op(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,kp=False,h7=True,mq=True,gw=
 "sorted",width_v=None):
 seq=list(seq);n=len(seq);v=len(set(seq))if width_v is None else width_v
 width=nq(v)if v>1 else 0;l9=(1 if h7 else 0)+width
 nD=nq(window)if window>1 else 0
 qD=nq(max_len-min_match+1)if max_len>=min_match else 0;tokens=[]
 allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter();cum=0;i=0
 while i<n:
  ell,d=kS(seq,i,window,max_len,overlap,kp)
  hT=ell<min_match
  if lazy and not hT and i+1<n:
   qi,rY=kS(seq,i+1,window,max_len,overlap,kp
    )
   if qi>=ell+1:
    hT=True
  if hT:
   charge=l9;cum+=charge
   tokens.append((i+1,"literal",seq[i],1,charge,cum,(seq[i],)));allocated[i]+=charge
   lit_counts[seq[i]]+=1;i+=1
  else:
   charge=((1 if mq else 0)+nD+qD);cum+=charge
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
def g6(seq,order):
 freq=jL(seq)
 if order=="freq_desc":
  return[x for x,_f in sorted(freq.items(),key=lambda kv:(-kv[1],repr(kv[
   0])))]
 if order=="first":
  seen=[]
  for x in seq:
   if x not in seen:
    seen.append(x)
  return seen
 return hd(freq)
def mh(codes,initial,offset=0,cap=None,p1=None,mr=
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
  out.extend(cur);skip=(mr is not None and len(prev)>=mr)
  if not skip:
   if cap is not None and p1=="freeze"and next_code>=cap:
    pass
   else:
    dictionary[next_code]=prev+(cur[0],);next_code+=1
    if cap is not None and p1=="reset"and next_code>=cap and cap>len(
     initial):
     dictionary={offset+i:(x,)for i,x in enumerate(initial)}
     next_code=offset+len(initial)
  prev=cur
 return{"ok":ok,"out":out,"kwkwk":kwkwk,"final_size":len(dictionary),
  "next_code":next_code}
def qS(seq,order="sorted",offset=0,cap=None,p1=None,
 mr=None,m0="primary",width_v=None):
 seq=list(seq);n=len(seq);initial=g6(seq,order);v=len(initial)
 dictionary={(x,):offset+i for i,x in enumerate(initial)};next_code=offset+v;raw=[]
 additions=[]
 if n:
  w=(seq[0],);start=1
  for i in range(1,n):
   c=seq[i]
   if mr is not None and len(w)>=mr:
    raw.append((start,dictionary[w],w,next_code));w=(c,);start=i+1
   elif w+(c,)in dictionary:
    w=w+(c,)
   else:
    raw.append((start,dictionary[w],w,next_code))
    if cap is not None and p1=="freeze"and next_code>=cap:
     pass
    else:
     phrase=w+(c,);dictionary[phrase]=next_code
     additions.append((next_code,phrase,len(phrase),len(raw)));next_code+=1
     if cap is not None and p1=="reset"and next_code>=cap and cap>v:
      dictionary={(x,):offset+j for j,x in enumerate(initial)};next_code=offset+v
    w=(c,);start=i+1
  raw.append((start,dictionary[w],w,next_code))
 final_size=len(dictionary);widths=[]
 for _start,code,r0,sU in raw:
  if m0=="fixed_final":
   width=nq(max(2,final_size))
  elif m0=="fixed_initial":
   vv=v if width_v is None else width_v;width=max(1,nq(vv))
  elif m0=="code_value":
   width=max(1,code.bit_length())
  elif v<=1:
   width=1
  elif offset:
   width=max(1,nq(sU+1))
  else:
   width=max(1,nq(sU))
  widths.append(width)
 emissions=[];allocated=[0.0]*n;contain_counts=Counter();multi_counts=Counter();cum=0
 for idx,((start,code,phrase,sU),width)in enumerate(zip(raw,widths),
  1):
  cum+=width;emissions.append((idx,start,code,phrase,len(phrase),width,cum,sU))
  for j,x in enumerate(phrase):
   allocated[start-1+j]+=width/len(phrase)
   if len(phrase)>1:
    multi_counts[x]+=1
  for x in set(phrase):
   contain_counts[x]+=1
 dec=mh([e[2]for e in emissions],initial,offset=offset,cap=cap,
  p1=p1,mr=mr)
 return{"total":cum,"emissions":emissions,"additions":additions,
  "allocated":allocated,"contain_counts":contain_counts,"multi_counts":
  multi_counts,"final_size":final_size,"final_next_code":next_code,
  "decode_ok":dec["ok"]and dec["out"]==seq,"covered":len(dec["out"]),
  "trailing":0,"kwkwk":dec["kwkwk"],"decoder_final_size":dec["final_size"
  ]}
def b2(freq,alphabet,limit=15):
 used=[x for x in alphabet if freq.get(x,0)>0];lengths={x:0 for x in alphabet}
 m=len(used)
 if not m:
  return lengths
 if m==1:
  lengths[used[0]]=1
  return lengths
 feasible=m<=(1<<limit);mW=limit if feasible else nq(m)
 order={x:i for i,x in enumerate(alphabet)}
 tq=sorted([(freq[x],0,order[x],x)for x in used],key=lambda t:(t[0],
  t[1],t[2]))
 queue=list(tq)
 for _level in range(mW,1,-1):
  q9=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];q9.append((a[0]+b[0],1,len(q9),(a,b)))
  queue=sorted(tq+q9,key=lambda t:(t[0],t[1],t[2]))
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*m-2]:
  count(item)
 return lengths
def kJ(lengths,alphabet):
 codes={};code,prev=0,0
 for x in sorted((x for x in alphabet if lengths.get(x,0)>0),key=lambda x
  :(lengths[x],alphabet.index(x))):
  ln=lengths[x];code<<=(ln-prev);codes[x]=format(code,"b").zfill(ln);code+=1;prev=ln
 return codes
def hQ(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,kp=False,header_mode="primary",jy=4,qU=15,
 qo=False,lN=False,p2=False,h9=False,
 c4=None):
 seq=list(seq);n=len(seq);distinct=hd(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if h9:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=kS(seq,i,window,max_len,overlap,kp)
  hT=ell<min_match
  if lazy and not hT and i+1<n:
   qi,_dn=kS(seq,i+1,window,max_len,overlap,kp)
   if qi>=ell+1:
    hT=True
  if hT:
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
 if p2:
  alphabet=(distinct+len_syms+[("dist",d)for d in dist_alphabet]+[("eob",
   )])
  freq=Counter(ll_freq)
  for d,c in dist_freq.items():
   freq[("dist",d)]+=c
  lengths=b2(freq,alphabet,qU)
  ll_lengths={x:lengths[x]for x in ll_alphabet}
  dist_lengths={d:lengths[("dist",d)]for d in dist_alphabet}
  codes=kJ(lengths,alphabet)
  qJ={x:codes[x]for x in ll_alphabet if x in codes}
  lv={d:codes[("dist",d)]for d in dist_alphabet if("dist",d)in
   codes}
 else:
  if qo:
   w_ll=nq(v+16)if v+16>1 else 1;ll_lengths={x:w_ll for x in ll_alphabet}
  else:
   ll_lengths=b2(ll_freq,ll_alphabet,qU)
  if lN:
   dist_lengths={d:6 for d in dist_alphabet}
  else:
   dist_lengths=b2(dist_freq,dist_alphabet,qU)
  qJ=kJ(ll_lengths,ll_alphabet)
  lv=kJ(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 elif header_mode=="three_only":
  header=3
 elif p2:
  header=3+jy*len(alphabet)
 else:
  ma=(len(ll_alphabet)if c4 is None else
   c4)
  header=(3+jy*ma+jy*window)
 tokens=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;k3=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   ll_len=ll_lengths[arg];d_len=0;charge=ll_len;shown=arg
   k3.append(qJ[arg]);lit_counts[arg]+=1;covering_counts[arg]+=1
  else:
   ll_len=ll_lengths[("len",ell)];d_len=dist_lengths[arg];charge=ll_len+d_len
   shown=(ell,arg);k3.append(qJ[("len",ell)])
   k3.append(lv[arg])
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
 k3.append(qJ[("eob",)]);bits="".join(k3)
 rev_ll={c:x for x,c in qJ.items()}
 rq={c:x for x,c in lv.items()}
 max_ll=max((len(c)for c in rev_ll),default=0)
 max_d=max((len(c)for c in rq),default=0);decoded=[];pos=0;ok=True;trailing=0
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
    if bits[pos:end]in rq:
     hit_d=bits[pos:end]
     break
   if hit_d is None:
    ok=False
    break
   pos+=len(hit_d);d=rq[hit_d]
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
def dZ(seq,pos,gk,mode):
 if mode=="single":
  return 0
 if gk:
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
  if gk:
   return 0
  return 1 if base in(1,2)else 2
 if mode=="eight":
  return 2*base+(pos%2)
 raise ValueError(mode)
def ck(mode):
 return{"primary":4,"single":1,"two":3,"eight":8}[mode]
def jn(seq,window=128,max_len=24,min_match=2,overlap=True,lazy=
 False,kp=False,hL="primary",oP=4,jy=4
 ,header_mode="primary",qU=15,h9=False):
 seq=list(seq);n=len(seq);distinct=hd(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if h9:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=kS(seq,i,window,max_len,overlap,kp)
  hT=ell<min_match
  if lazy and not hT and i+1<n:
   qi,_dn=kS(seq,i+1,window,max_len,overlap,kp)
   if qi>=ell+1:
    hT=True
  if hT:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 hK=[];s1=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   s1.append((start,arg))
  else:
   oW=s1[0][0]if s1 else start
   hK.append((oW,list(s1),ell,arg));s1=[]
 if s1:
  hK.append((s1[0][0],list(s1),0,0))
 n_ctx=ck(hL);lit_freq=[Counter()for _ in range(n_ctx)]
 lit_contexts={};gk=True
 for _start,lits,_ell,_d in hK:
  for pos1,sym in lits:
   ctx=dZ(seq,pos1-1,gk,hL);gk=False
   lit_contexts[pos1]=ctx;lit_freq[ctx][sym]+=1
 lit_lengths=[b2(lit_freq[c],distinct,64 if qU is
  None else qU)for c in range(n_ctx)]
 ob=[kJ(lit_lengths[c],distinct)for c in range(n_ctx)]
 nw=sorted({(len(lits),ell)for _s,lits,ell,_d in hK})
 cmd_alphabet=nw+[("eob",)];cmd_freq=Counter()
 for _s,lits,ell,_d in hK:
  cmd_freq[(len(lits),ell)]+=1
 cmd_freq[("eob",)]+=1
 cmd_lengths=b2(cmd_freq,cmd_alphabet,64 if qU is
  None else qU)
 nu=kJ(cmd_lengths,cmd_alphabet)
 dist_alphabet=([("short",k)for k in range(oP)]+[("dist",d)for d
  in range(1,window+1)])
 dist_freq=Counter();ring=[];ring_hits=[0]*oP;explicit=0;hI=[]
 for _s,_lits,ell,d in hK:
  if not ell:
   hI.append(None)
   continue
  if oP and d in ring:
   slot=ring.index(d);sym=("short",slot);ring_hits[slot]+=1
  else:
   sym=("dist",d);explicit+=1
  dist_freq[sym]+=1;hI.append(sym)
  if oP:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:oP]
 dist_lengths=b2(dist_freq,dist_alphabet,64 if qU
  is None else qU)
 lv=kJ(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 else:
  header=(6+2+jy*(n_ctx*v+len(cmd_alphabet)+len(dist_alphabet))+
   10*(len(cmd_alphabet)-1))
 commands=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;k3=[]
 for idx,(start,lits,ell,d)in enumerate(hK,1):
  pair=(len(lits),ell);sb=cmd_lengths[pair];k3.append(nu[pair])
  qH=[];contexts=[]
  for pos1,sym in lits:
   ctx=lit_contexts[pos1];contexts.append(ctx);ln=lit_lengths[ctx][sym]
   qH.append(ln);k3.append(ob[ctx][sym]);allocated[pos1-1]+=ln
   lit_counts[sym]+=1
  qe=0
  if ell:
   sym_d=hI[idx-1];qe=dist_lengths[sym_d]
   k3.append(lv[sym_d]);lk=start+len(lits)
   for j in range(ell):
    allocated[lk-1+j]+=(sb+qe)/ell
    covered_counts[seq[lk-1+j]]+=1
  charge=sb+sum(qH)+qe;payload+=charge
  commands.append((idx,start,len(lits),ell,d,tuple(contexts),sb,
   qe,tuple(qH),sum(qH),charge,payload))
  hN=[sym for _p,sym in lits]
  if ell:
   cs=start+len(lits);hN+=seq[cs-1:cs-1+ell]
  for x in set(hN):
   covering_counts[x]+=1
 eob_len=cmd_lengths[("eob",)];payload+=eob_len
 k3.append(nu[("eob",)]);bits="".join(k3)
 te={c:x for x,c in nu.items()}
 tf=[{c:x for x,c in codes.items()}for codes in ob]
 rq={c:x for x,c in lv.items()}
 sO=max((len(c)for c in te),default=0)
 sQ=[max((len(c)for c in rev),default=0)for rev in tf]
 qV=max((len(c)for c in rq),default=0)
 def rl(rev,pos,maxlen):
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];pos=0;ok=True;trailing=0;qc=[];cT=True
 while True:
  sym,pos2=rl(te,pos,sO)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   trailing=len(bits)-pos
   break
  ins,ell=sym
  for _ in range(ins):
   if hL=="single":
    ctx=0
   elif cT:
    base=0;ctx=(2*base+(len(decoded)%2)if hL=="eight"else base)
   else:
    prev=decoded[-1]
    if isinstance(prev,str)and prev.startswith("_"):
     base=1
    elif isinstance(prev,str)and prev[:1].isupper():
     base=2
    else:
     base=3
    if hL=="primary":
     ctx=base
    elif hL=="two":
     ctx=1 if base in(1,2)else 2
    else:
     ctx=2*base+(len(decoded)%2)
   cT=False;lit,pos2=rl(tf[ctx],pos,sQ[ctx])
   if lit is None:
    ok=False
    break
   pos=pos2;decoded.append(lit)
  if not ok:
   break
  if ell:
   dsym,pos2=rl(rq,pos,qV)
   if dsym is None:
    ok=False
    break
   pos=pos2
   if dsym[0]=="short":
    if dsym[1]>=len(qc):
     ok=False
     break
    d=qc[dsym[1]]
   else:
    d=dsym[1]
   if d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
   if oP:
    qc=[d]+[x for x in qc if x!=d];qc=qc[:oP]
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
def kL(tD,alphabet,table_l):
 v=len(alphabet)
 if not v:
  return{}
 q={x:1 for x in alphabet};rest=table_l-v
 tt=sum(tD.get(x,0)for x in alphabet)
 if rest<=0 or tt<=0:
  return q
 raw={x:rest*tD.get(x,0)/tt for x in alphabet}
 base={x:math.floor(raw[x])for x in alphabet}
 for x in alphabet:
  q[x]+=base[x]
 rem=rest-sum(base.values())
 order=sorted(alphabet,key=lambda x:(-(raw[x]-base[x]),-tD.get(x,0),
  repr(x)))
 for x in order[:rem]:
  q[x]+=1
 return q
def po(seq,window=128,max_len=24,min_match=3,overlap=True,lazy=
 False,kp=False,oP=3,fse_l=4096,h8="fse",
 jy=4,header_mode="primary",qU=15,h9=False):
 seq=list(seq);n=len(seq);distinct=hd(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if h9:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=kS(seq,i,window,max_len,overlap,kp)
  hT=ell<min_match
  if lazy and not hT and i+1<n:
   qi,_dn=kS(seq,i+1,window,max_len,overlap,kp)
   if qi>=ell+1:
    hT=True
  if hT:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 rz=[];s1=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   s1.append((start,arg))
  else:
   oY=s1[0][0]if s1 else start
   rz.append((oY,list(s1),ell,arg));s1=[]
 if s1:
  rz.append((s1[0][0],list(s1),0,0))
 gu=[];jW=[]
 for _s,lits,_ell,_d in rz:
  for pos1,sym in lits:
   gu.append(pos1);jW.append(sym)
 lit_n=len(jW);lit_freq=Counter(jW);table_l=fse_l
 while table_l<max(2,v):
  table_l<<=1
 r_bits=int(math.log2(table_l));q=kL(lit_freq,distinct,table_l);cum={};run=0
 for x in distinct:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in distinct};nb_by_pos={}
 if h8=="huffman":
  lit_lengths=b2(lit_freq,distinct,64 if qU is
   None else qU)
  for pos1,sym in zip(gu,jW):
   nb_by_pos[pos1]=lit_lengths[sym]
  renorm_bits=sum(nb_by_pos.values());final_bits=0;lit_bits=renorm_bits
  jM=list(jW);fse_ok=True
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
   x=jW[idx];found=None
   for nb in range(r_bits+1):
    t=cur>>nb
    if q[x]<=t<2*q[x]and nb==r_bits-(t.bit_length()-1):
     found=(t-q[x],nb,t)
     break
   if found is None:
    raise ValueError("FSE encode state")
   j,nb,t=found;emitted.append(cur-(t<<nb));nb_by_pos[gu[idx]]=nb
   cur=table_l+slots_of[x][j]
  initial=cur;renorm_bits=sum(nb_by_pos.values());final_bits=r_bits if lit_n else 0
  lit_bits=renorm_bits+final_bits;stack=list(emitted);dstate=initial;jM=[]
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
   jM.append(x);t=slot_t[slot];nb=slot_nb[slot]
   value=stack.pop()if stack else 0;dstate=(t<<nb)+value
  fse_ok=bool(fse_ok and jM==jW and dstate==table_l and
   not stack)
 ll_values=sorted({len(lits)for _s,lits,_e,_d in rz})
 ll_alphabet=ll_values+[("eob",)]
 ll_freq=Counter(len(lits)for _s,lits,_e,_d in rz);ll_freq[("eob",)]+=1
 ml_alphabet=sorted({ell for _s,_l,ell,_d in rz if ell})
 ml_freq=Counter(ell for _s,_l,ell,_d in rz if ell);ring=[]
 ring_hits=[0]*oP;explicit=0;repeat_n=0;mK=[]
 for _s,_lits,ell,d in rz:
  if not ell:
   mK.append(None)
   continue
  if oP and d in ring:
   slot=ring.index(d);sym=("R",slot+1);ring_hits[slot]+=1;repeat_n+=1
  else:
   sym=("OF",d);explicit+=1
  mK.append(sym)
  if oP:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:oP]
 mB={s for s in mK if s}
 of_alphabet=([("R",k+1)for k in range(oP)if("R",k+1)in mB
  ]+sorted((s for s in mB if s[0]=="OF"),key=lambda s:s[1]))
 of_freq=Counter(s for s in mK if s)
 limit=64 if qU is None else qU
 ll_lengths=b2(ll_freq,ll_alphabet,limit)
 ml_lengths=b2(ml_freq,ml_alphabet,limit)
 of_lengths=b2(of_freq,of_alphabet,limit)
 qJ=kJ(ll_lengths,ll_alphabet)
 qX=kJ(ml_lengths,ml_alphabet)
 q6=kJ(of_lengths,of_alphabet)
 cX=sum(1 for s in of_alphabet if s[0]=="OF")
 if header_mode=="excluded":
  header=0
 else:
  header=(8+jy*(v+len(ll_alphabet)+len(ml_alphabet)+len(
   of_alphabet))+6*(len(ll_values)+len(ml_alphabet))+8*cX)
 sequences=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 rx=0;lr=0;k3=[];jE=ratio(final_bits,lit_n)
 for idx,(start,lits,ell,d)in enumerate(rz,1):
  ll=len(lits);ll_len=ll_lengths[ll];ml_len=ml_lengths[ell]if ell else 0
  of_sym=mK[idx-1];of_len=of_lengths[of_sym]if ell else 0
  lit_nb=sum(nb_by_pos[pos1]for pos1,_sym in lits)
  for pos1,_sym in lits:
   allocated[pos1-1]+=nb_by_pos[pos1]+jE
  if ell:
   lk=start+ll
   for j in range(ell):
    allocated[lk-1+j]+=(ll_len+ml_len+of_len)/ell
    covered_counts[seq[lk-1+j]]+=1
  charge=lit_nb+ll_len+ml_len+of_len;lr+=charge
  rx+=ll_len+ml_len+of_len;k3.append(qJ[ll])
  if ell:
   k3.append(qX[ell]);k3.append(q6[of_sym])
  li=(of_sym[0]+str(of_sym[1])if of_sym and of_sym[0]=="R"else d)
  sequences.append((idx,start,ll,ell,d,li,lit_nb,ll_len,ml_len,
   of_len,charge,lr))
  hN=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;hN+=seq[cs-1:cs-1+ell]
  for x in set(hN):
   covering_counts[x]+=1
 eob_len=ll_lengths[("eob",)];rx+=eob_len;k3.append(qJ[("eob",)])
 bits="".join(k3);payload=lit_bits+rx
 rev_ll={c:x for x,c in qJ.items()};rev_ml={c:x for x,c in qX.items()}
 rev_of={c:x for x,c in q6.items()}
 def rl(rev,pos):
  maxlen=max((len(c)for c in rev),default=0)
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];od=list(jM);pos=0;ok=fse_ok;qc=[]
 while ok:
  sym,pos2=rl(rev_ll,pos)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   break
  ll=sym
  if ll>len(od):
   ok=False
   break
  decoded.extend(od[:ll]);od=od[ll:]
  if len(decoded)==n:
   continue
  if len(decoded)>n:
   ok=False
   break
  ml,pos2=rl(rev_ml,pos)
  if ml is None:
   ok=False
   break
  pos=pos2;of_sym,pos2=rl(rev_of,pos)
  if of_sym is None:
   ok=False
   break
  pos=pos2
  if of_sym[0]=="R":
   if of_sym[1]-1>=len(qc):
    ok=False
    break
   d=qc[of_sym[1]-1]
  else:
   d=of_sym[1]
  if d>len(decoded)or not d:
   ok=False
   break
  for _ in range(ml):
   decoded.append(decoded[-d])
  if oP:
   qc=[d]+[x for x in qc if x!=d];qc=qc[:oP]
 trailing=len(bits)-pos;consumed=lit_bits+pos
 ok=bool(ok and decoded==seq and not od and pos==rx==len(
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
def qM(seq,window=256,max_len=64,min_match=4,overlap=True,lazy=
 False,kp=False,ik=16,h8="fixed",mR=
 8,header_mode="primary",h9=False):
 seq=list(seq);n=len(seq);distinct=hd(set(seq));v=len(distinct)
 width_v=max(1,nq(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if h9:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=kS(seq,i,window,max_len,overlap,kp)
  hT=ell<min_match
  if lazy and not hT and i+1<n:
   qi,_dn=kS(seq,i+1,window,max_len,overlap,kp)
   if qi>=ell+1:
    hT=True
  if hT:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 rz=[];s1=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   s1.append((start,arg))
  else:
   oY=s1[0][0]if s1 else start
   rz.append((oY,list(s1),ell,arg));s1=[]
 if s1:
  rz.append((s1[0][0],list(s1),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in rz for _p,sym in lits)
 if h8=="huffman":
  lit_lengths=b2(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def nR(x):
  return 0 if x<15 else(x-15)//255+1
 header=0 if header_mode=="excluded"else 64;sequences=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();lr=0
 split={"token":0,"ll_ext":0,"ml_ext":0,"offset":0,"literal":0}
 for idx,(start,lits,ell,d)in enumerate(rz,1):
  ll=len(lits);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
  ll_ext=8*nR(ll);ml_ext=8*nR(ell-4)if ell else 0
  q7=ik if ell else 0
  charge=(mR+ll_ext+ml_ext+q7+lit_bits);lr+=charge
  split["token"]+=mR;split["ll_ext"]+=ll_ext;split["ml_ext"]+=ml_ext
  split["offset"]+=q7;split["literal"]+=lit_bits
  for pos1,sym in lits:
   allocated[pos1-1]+=lit_lengths[sym]
  if ell:
   lk=start+ll;per=(mR+ll_ext+ml_ext+q7)/ell
   for j in range(ell):
    allocated[lk-1+j]+=per;covered_counts[seq[lk-1+j]]+=1
  sequences.append((idx,start,ll,ell,d,mR,lit_bits,ll_ext,ml_ext,
   q7,charge,lr))
  hN=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;hN+=seq[cs-1:cs-1+ell]
  for x in set(hN):
   covering_counts[x]+=1
 payload=lr;decoded=[]
 od=[sym for _s,lits,_e,_d in rz for _p,sym in lits];ok=True
 for _start,lits,ell,d in rz:
  ll=len(lits)
  if ll>len(od):
   ok=False
   break
  decoded.extend(od[:ll]);od=od[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=header+payload;ok=bool(ok and decoded==seq and not od)
 return{"total":total,"header":header,"payload":payload,"sequences":
  sequences,"raw":raw,"allocated":allocated,"lit_freq":lit_freq,
  "lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def kn(seq,window=65536,max_len=64,min_match=4,overlap=True,lazy
 =False,kp=False,ny="cheapest",h8="fixed",
 gA="primary",rG="primary",h9=False):
 seq=list(seq);n=len(seq);distinct=hd(set(seq));v=len(distinct)
 width_v=max(1,nq(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if h9:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=kS(seq,i,window,max_len,overlap,kp)
  hT=ell<min_match
  if lazy and not hT and i+1<n:
   qi,_dn=kS(seq,i+1,window,max_len,overlap,kp)
   if qi>=ell+1:
    hT=True
  if hT:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 nK=[];s1=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   s1.append((start,arg))
  else:
   if s1:
    nK.append((s1[0][0],list(s1),0,0));s1=[]
   nK.append((start,[],ell,arg))
 if s1:
  nK.append((s1[0][0],list(s1),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in nK for _p,sym in lits)
 if h8=="huffman":
  lit_lengths=b2(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def o1(ll):
  if rG=="extended":
   return 2
  if ll-1<60:
   return 1
  return min(5,1+max(1,(ll-1).bit_length()//8+(1 if(ll-1).bit_length()%8
   else 0)))
 def jt(ell,d):
  if ny=="copy2":
   return 24,"copy_2"
  if ny=="copy4":
   return 40,"copy_4"
  if 4<=ell<=11 and d<2048:
   return 16,"copy_1"
  if d<65536:
   return 24,"copy_2"
  return 40,"copy_4"
 preamble=0
 if gA!="excluded":
  varint=max(1,(n.bit_length()+6)//7 if n else 1);preamble=8*varint
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 lr=0
 split={"preamble":preamble,"literal_tag":0,"literal_payload":0,"copy_1":
  0,"copy_2":0,"copy_4":0}
 for idx,(start,lits,ell,d)in enumerate(nK,1):
  if lits:
   ll=len(lits);tag=8*o1(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;lr+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    lr))
   hN=[sym for _p,sym in lits]
  else:
   charge,label=jt(ell,d);lr+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,lr))
   hN=seq[start-1:start-1+ell]
  for x in set(hN):
   covering_counts[x]+=1
 payload=lr;decoded=[]
 od=[sym for _s,lits,_e,_d in nK for _p,sym in lits];ok=True
 for _start,lits,ell,d in nK:
  ll=len(lits)
  if ll>len(od):
   ok=False
   break
  decoded.extend(od[:ll]);od=od[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=preamble+payload;ok=bool(ok and decoded==seq and not od)
 return{"total":total,"header":preamble,"preamble":preamble,"payload":
  payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq":
  lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def qR(seq,window=65536,max_len=64,min_match=3,overlap=True,lazy=
 False,kp=False,ny="cheapest",h8="fixed",
 header_mode="primary",rG="primary",h9=False):
 seq=list(seq);n=len(seq);distinct=hd(set(seq));v=len(distinct)
 width_v=max(1,nq(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if h9:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=kS(seq,i,window,max_len,overlap,kp)
  hT=ell<min_match
  if lazy and not hT and i+1<n:
   qi,_dn=kS(seq,i+1,window,max_len,overlap,kp)
   if qi>=ell+1:
    hT=True
  if hT:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 nK=[];s1=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   s1.append((start,arg))
  else:
   if s1:
    nK.append((s1[0][0],list(s1),0,0));s1=[]
   nK.append((start,[],ell,arg))
 if s1:
  nK.append((s1[0][0],list(s1),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in nK for _p,sym in lits)
 if h8=="huffman":
  lit_lengths=b2(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def o1(ll):
  if rG=="extended":
   return 2
  if ll<=18:
   return 1
  return 1+(ll-18+254)//255
 def jt(ell,d):
  if ny=="medium":
   return 24,"medium_copy"
  if ny=="long":
   extra=(max(0,ell-33)+254)//255
   return 24+8*extra,"long_copy"
  if ell<=8 and d<=16384:
   return 16,"short_copy"
  if ell<=33 and d<=49151:
   return 24,"medium_copy"
  extra=(max(0,ell-33)+254)//255
  return 24+8*extra,"long_copy"
 lU=0
 if header_mode!="excluded":
  lU=48
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 lr=0
 split={"header":lU//2,"literal_tag":0,"literal_payload":0,
  "short_copy":0,"medium_copy":0,"long_copy":0,"eos":lU//2}
 for idx,(start,lits,ell,d)in enumerate(nK,1):
  if lits:
   ll=len(lits);tag=8*o1(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;lr+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    lr))
   hN=[sym for _p,sym in lits]
  else:
   charge,label=jt(ell,d);lr+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,lr))
   hN=seq[start-1:start-1+ell]
  for x in set(hN):
   covering_counts[x]+=1
 payload=lr;decoded=[]
 od=[sym for _s,lits,_e,_d in nK for _p,sym in lits];ok=True
 for _start,lits,ell,d in nK:
  ll=len(lits)
  if ll>len(od):
   ok=False
   break
  decoded.extend(od[:ll]);od=od[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=lU+payload;ok=bool(ok and decoded==seq and not od)
 return{"total":total,"header":lU,"preamble":lU,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def om(seq,window=4096,max_len=273,min_match=2,overlap=True,lazy=
 False,kp=False,rm=4,h8="fixed",header_mode=
 "primary",h9=False):
 seq=list(seq);n=len(seq);distinct=hd(set(seq));v=len(distinct)
 width_v=max(1,nq(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if h9:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=kS(seq,i,window,max_len,overlap,kp)
  hT=ell<min_match
  if lazy and not hT and i+1<n:
   qi,_dn=kS(seq,i+1,window,max_len,overlap,kp)
   if qi>=ell+1:
    hT=True
  if hT:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 lit_freq=Counter(arg for _s,kind,arg,_e in raw if kind=="literal")
 if h8=="huffman":
  lit_lengths=b2(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 104
 end_marker=0 if header_mode=="excluded"else 32;lT=header+end_marker
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 lr=0
 split={"header":header,"literal":0,"rep_match":0,"explicit_match":0,
  "end_marker":end_marker}
 ring=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   charge=2+lit_lengths[arg];oO= -1;d=0;split["literal"]+=charge
   allocated[start-1]+=charge;hN=[arg]
  else:
   d=arg;qE=nq(ell)
   if rm>0 and d in ring:
    oO=ring.index(d);charge=4+qE;split["rep_match"]+=charge
   else:
    oO= -1;charge=20+qE;split["explicit_match"]+=charge
   if rm>0:
    if d in ring:
     ring.remove(d)
    ring.insert(0,d);del ring[rm:]
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   hN=seq[start-1:start-1+ell]
  lr+=charge
  elements.append((idx,kind,start,ell,d,oO,charge,lr))
  for x in set(hN):
   covering_counts[x]+=1
 payload=lr;decoded=[];ok=True
 for _s,kind,arg,ell in raw:
  if kind=="literal":
   decoded.append(arg)
  else:
   if not arg or arg>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-arg])
 total=lT+payload;ok=bool(ok and decoded==seq)
 return{"total":total,"header":lT,"preamble":lT,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "ring":list(ring),"covered_counts":covered_counts,"covering_counts":
  covering_counts,"distinct":distinct,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0}
def qP(seq,window=8192,max_len=262,min_match=3,overlap=True,lazy=
 False,kp=False,tg=32,h8="fixed",header_mode=
 "primary",o4=8,h9=False):
 seq=list(seq);n=len(seq);distinct=hd(set(seq));v=len(distinct)
 width_v=max(1,nq(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if h9:
   raw.append(("literal",i));i+=1
   continue
  ell,d=kS(seq,i,window,max_len,overlap,kp)
  hT=ell<min_match
  if lazy and not hT and i+1<n:
   qi,_dn=kS(seq,i+1,window,max_len,overlap,kp)
   if qi>=ell+1:
    hT=True
  if hT:
   raw.append(("literal",i));i+=1
  else:
   raw.append(("match",i,d,ell));i+=ell
 grouped=[];j=0
 while j<len(raw):
  if raw[j][0]=="match":
   grouped.append(raw[j]);j+=1
   continue
  start=raw[j][1];run=0
  while(j<len(raw)and raw[j][0]=="literal"and run<tg):
   run+=1;j+=1
  grouped.append(("literal",start,run))
 lit_freq=Counter()
 for item in grouped:
  if item[0]=="literal":
   for x in seq[item[1]:item[1]+item[2]]:
    lit_freq[x]+=1
 if h8=="huffman":
  lit_lengths=b2(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;elements=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();lr=0
 split={"control":0,"literal_payload":0,"short_match":0,"long_match":0}
 for idx,item in enumerate(grouped,1):
  if item[0]=="literal":
   _k,start,ll=item;iq=sum(lit_lengths[x]for x in seq[start:start+ll])
   charge=8+iq;split["control"]+=8;split["literal_payload"]+=iq
   per=charge/ll
   for t in range(ll):
    allocated[start+t]+=per
   hN=seq[start:start+ll]
   elements.append((idx,"literal",start+1,ll,0,charge,lr+charge))
  else:
   _k,start,d,ell=item
   if ell<=o4:
    charge=16;split["short_match"]+=charge
   else:
    charge=24;split["long_match"]+=charge
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   hN=seq[start:start+ell]
   elements.append((idx,"match",start+1,ell,d,charge,lr+charge))
  lr+=charge
  for x in set(hN):
   covering_counts[x]+=1
 payload=lr;decoded=[];ok=True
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
def ol(seq,window=1024,max_len=10,min_match=3,overlap=True,lazy=
 False,kp=False,block=8,h8="fixed",header_mode=
 "primary",match_charge=16,h9=False):
 seq=list(seq);n=len(seq);distinct=hd(set(seq));v=len(distinct)
 width_v=max(1,nq(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if h9:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=kS(seq,i,window,max_len,overlap,kp)
  hT=ell<min_match
  if lazy and not hT and i+1<n:
   qi,_dn=kS(seq,i+1,window,max_len,overlap,kp)
   if qi>=ell+1:
    hT=True
  if hT:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if h8=="huffman":
  lit_lengths=b2(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;sD=len(raw)
 blocks=(sD+block-1)//block if sD else 0;full_blocks=sD//block
 partial_items=sD%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();lr=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  jl=block if idx<=full_blocks*block else partial_items
  mp=8.0/jl if jl else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+mp
   allocated[start]+=charge;hN=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+mp;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   hN=seq[start:start+ell]
  lr+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),lr if lr!=int(lr)else int(
   lr)))
  for x in set(hN):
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
def oo(seq,window=4096,max_len=18,min_match=3,overlap=True,lazy=
 False,kp=False,block=8,h8="fixed",header_mode=
 "primary",match_charge=16,h9=False):
 seq=list(seq);n=len(seq);distinct=hd(set(seq));v=len(distinct)
 width_v=max(1,nq(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if h9:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=kS(seq,i,window,max_len,overlap,kp)
  hT=ell<min_match
  if lazy and not hT and i+1<n:
   qi,_dn=kS(seq,i+1,window,max_len,overlap,kp)
   if qi>=ell+1:
    hT=True
  if hT:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if h8=="huffman":
  lit_lengths=b2(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;sD=len(raw)
 blocks=(sD+block-1)//block if sD else 0;full_blocks=sD//block
 partial_items=sD%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();lr=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  jl=block if idx<=full_blocks*block else partial_items
  mp=8.0/jl if jl else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+mp
   allocated[start]+=charge;hN=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+mp;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   hN=seq[start:start+ell]
  lr+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),lr if lr!=int(lr)else int(
   lr)))
  for x in set(hN):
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
def g5(pos):
 for limit,bits in((16,12),(32,11),(64,10),(128,9),(256,8),(512,7),(1024,
  6),(2048,5)):
  if pos<limit:
   return bits
 return 4
def me(seq,window=4096,chunk_size=4096,min_match=3,overlap=True,
 lazy=False,kp=False,block=8,h8="fixed",header_mode=
 "primary",match_charge=16,h9=False,cY=None):
 seq=list(seq);n=len(seq);distinct=hd(set(seq));v=len(distinct)
 width_v=max(1,nq(v))if v>1 else 1
 chunks=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[];raw=[]
 for ci,chunk in enumerate(chunks):
  base=ci*chunk_size;i=0
  while i<len(chunk):
   if h9:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
    continue
   lb=cY if cY else g5(i);cap=(1<<lb)+2
   eff_w=min(window,i,1<<(16-lb))
   ell,d=kS(chunk,i,eff_w,cap,overlap,kp);hT=ell<min_match
   if lazy and not hT and i+1<len(chunk):
    lb2=cY if cY else g5(i+1)
    qi,_dn=kS(chunk,i+1,min(window,i+1,1<<(16-lb2)),(1<<lb2
     )+2,overlap,kp)
    if qi>=ell+1:
     hT=True
   if hT:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
   else:
    raw.append((ci,"match",base+i,i,ell,d,lb));i+=ell
 lit_freq=Counter()
 for _ci,kind,start,_pos,_ell,_d,_lb in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if h8=="huffman":
  lit_lengths=b2(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 16*len(chunks)
 eG=[0]*len(chunks)
 for item in raw:
  eG[item[0]]+=1
 blocks=sum((c+block-1)//block for c in eG)
 full_blocks=sum(c//block for c in eG)
 partial_blocks=sum(1 for c in eG if c%block)
 partial_items=eG[-1]%block if eG else 0;p5=Counter()
 jm=[];l3=[]
 for item in raw:
  ci=item[0];ir=p5[ci];p5[ci]+=1;bi=ir//block
  l3.append((ci,bi))
 jk=Counter(l3);block_starts=[];kd=set()
 for item,key in zip(raw,l3):
  if key not in kd:
   kd.add(key);block_starts.append(item[2]+1)
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 lr=0.0
 split={"chunk_header":header,"flag_mask":8*blocks,"literal":0,"match":0}
 fB=[0]*len(chunks)
 for idx,(ci,kind,start,pos,ell,d,lb)in enumerate(raw,1):
  mp=8.0/jk[l3[idx-1]]
  h0=(16.0/eG[ci]if header else 0.0)
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base
   charge=base+mp+h0;allocated[start]+=charge
   hN=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+mp+h0
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   hN=seq[start:start+ell]
  fB[ci]+=base;lr+=charge
  elements.append((idx,ci,kind,start+1,pos,ell,d,lb,charge if charge!=int
   (charge)else int(charge),lr if lr!=int(lr)else
   int(lr)))
  for x in set(hN):
   covering_counts[x]+=1
 for ci in range(len(chunks)):
  r5=(eG[ci]+block-1)//block
  fB[ci]+=8*r5+(16 if header else 0)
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
 per_chunk=tuple((ci,min(chunk_size,n-ci*chunk_size),eG[ci],
  sum(1 for r in raw if r[0]==ci and r[1]=="literal"),sum(1 for r in raw
  if r[0]==ci and r[1]=="match"),fB[ci])for ci in range(len(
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
def nd(of,ring,j9):
 if j9 and of in ring:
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
 if j9:
  ring[:]=[of,ring[0],ring[1]]
 return slot,extra,value
def qT(seq,window=32768,block_size=32768,min_match=2,max_len=257,
 overlap=True,lazy=False,kp=False,j9=True,h8=
 "huffman",header_mode="primary",lF=0,h9=False):
 seq=list(seq);n=len(seq);distinct=hd(set(seq));v=len(distinct)
 qy={x:i for i,x in enumerate(distinct)}
 width_v=max(1,nq(v))if v>1 else 1
 k5=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 raw=[]
 for bi,block in enumerate(k5):
  base=bi*block_size;ring=[1,1,1];i=0
  while i<len(block):
   if h9:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,qy[block[i]],None
     ))
    i+=1
    continue
   ell,d=kS(block,i,window,max_len,overlap,kp)
   hT=ell<min_match
   if lazy and not hT and i+1<len(block):
    qi,_dn=kS(block,i+1,window,max_len,overlap,kp)
    if qi>=ell+1:
     hT=True
   if hT:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,qy[block[i]],None
     ))
    i+=1
   else:
    slot,extra,value=nd(d,ring,j9);lh=min(ell-2,7)
    ls=ell-10 if ell>=10 else None
    raw.append((bi,"match",base+i,ell,d,slot,lh,extra,value,v+slot*8+lh,
     ls))
    i+=ell
 lit_freq=Counter()
 for item in raw:
  if item[1]=="literal":
   lit_freq[seq[item[2]]]+=1
 eF=[0]*len(k5)
 for item in raw:
  eF[item[0]]+=1
 ie=[];fx=[];block_headers=[]
 for bi in range(len(k5)):
  items=[r for r in raw if r[0]==bi];ot=Counter(r[9]for r in items)
  qF=Counter(r[10]for r in items if r[10]is not None)
  ml,_,_=h3(ot);ll,_,_=h3(qF)
  ie.append(ml);fx.append(ll)
  block_headers.append(0 if header_mode=="excluded"else 24+4*len(
   ot)+4*len(qF))
 header=sum(block_headers);elements=[];element_bases=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();lr=0.0
 split={"block_header":header,"main_tree":0,"length_tree":0,
  "extra_offset":0}
 fA=list(block_headers)
 for idx,(bi,kind,start,ell,d,slot,lh,extra,_value,sym,ls)in enumerate(
  raw,1):
  if kind=="literal"and h8=="fixed":
   os=width_v
  else:
   os=ie[bi][sym]
  jU=fx[bi][ls]if ls is not None else 0
  lE=extra+(lF if kind=="match"and slot>=3 else 0)
  split["main_tree"]+=os;split["length_tree"]+=jU
  split["extra_offset"]+=lE;jg=os+jU+lE
  element_bases.append(jg)
  h0=(block_headers[bi]/eF[bi]if eF[
   bi]else 0.0)
  charge=jg+h0
  if kind=="literal":
   allocated[start]+=charge;hN=seq[start:start+1]
  else:
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   hN=seq[start:start+ell]
  fA[bi]+=jg;lr+=charge
  elements.append((idx,bi,kind,start+1,ell,d,slot,lh,extra,charge if
   charge!=int(charge)else int(charge),lr if lr!=int(
   lr)else int(lr)))
  for x in set(hN):
   covering_counts[x]+=1
 payload=split["main_tree"]+split["length_tree"]+split["extra_offset"];decoded=[]
 ok=True
 for bi,block in enumerate(k5):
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
     if j9:
      ring[:]=[of,ring[0],ring[1]]
    else:
     e=slot-3;of=(1<<e)+value
     if j9:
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
 per_block=tuple((bi,min(block_size,n-bi*block_size),eF[bi],
  sum(1 for r in raw if r[0]==bi and r[1]=="literal"),sum(1 for r in raw
  if r[0]==bi and r[1]=="match"),fA[bi])for bi in range(len(
  k5)))
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"raw":raw,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"width_v":width_v,"split":
  split,"blocks":len(k5),"block_size":block_size,"window":window,
  "min_match":min_match,"max_len":max_len,"block_headers":block_headers,
  "main_distinct":sum(len(x)for x in ie),"length_distinct":sum(
  len(x)for x in fx),"covered_counts":covered_counts,
  "covering_counts":covering_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "per_block":per_block}
def cl(th):
 bits=bin(th+1)[3:]
 return[int(ch)for ch in reversed(bits)]
def k6(seq,block_size=4096,tu=True,tv=True,tw=True
 ,fD=False,group_size=50,header_mode="primary",jH=
 False):
 seq=list(seq);n=len(seq);distinct=hd(set(seq))
 k5=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 elements=[];element_bases=[];element_ends=[];allocated=[0.0]*n
 covering_counts=Counter();covered_counts=Counter()
 split={"block_header":0,"selector":0,"table_header":0,"coded":0};block_headers=[]
 block_overheads=[];per_block=[];sS=[];zero_runs=[];huff_lengths=[]
 counts=Counter();a_sizes=[];hZ=0;lr=0.0;decoded=[];ok=True
 for bi,block in enumerate(k5):
  base=bi*block_size;fn=hd(set(block));sent=kg(block)
  if fD:
   alphabet=[sent]+fn
  else:
   alphabet=fn+[sent]
  a_size=len(alphabet);a_sizes.append(a_size)
  rank={x:i for i,x in enumerate(alphabet)}
  if tu:
   ext=block+[sent];order=cw([rank[x]for x in ext])
   last=[ext[i-1]for i in order];primary_index=order.index(0)
   ju=[base+i-1 if i else None for i in order]
  else:
   ext=list(block);last=list(block);primary_index=0
   ju=[base+j for j in range(len(block))]
  if tv:
   mtf=mt(last,alphabet)
  else:
   mtf=[]
  sS.extend(mtf)
  eq=([ln for val,ln in ti(mtf)if val==0]if tv
   else[])
  zero_runs.extend(eq);coded=[]
  if tv:
   j=0
   while j<len(mtf):
    if mtf[j]==0 and tw:
     th=1
     while j+th<len(mtf)and mtf[j+th]==0:
      th+=1
     cover=tuple(range(j,j+th))
     for sym in cl(th):
      coded.append((sym,"runa"if sym==0 else"runb",cover))
     j+=th
    elif mtf[j]==0:
     coded.append((0,"zero",(j,)));j+=1
    else:
     coded.append((mtf[j]+1,"nonzero",(j,)));j+=1
   eob=a_size+1;jq=a_size+2
  else:
   for j,x in enumerate(last):
    coded.append((rank[x],"bwt",(j,)))
   eob=a_size;jq=a_size+1
  coded.append((eob,"eob",()));freq=Counter(sym for sym,_k,_c in coded)
  if jH:
   width=max(1,nq(jq))if jq>1 else 1
   lengths={sym:(width if freq.get(sym)else 0)for sym in range(
    jq)}
   mP=0
  else:
   lengths=b2(freq,list(range(jq)),20);mP=5
   rh=lengths[0]
   for sym in range(jq):
    mP+=1+2*abs(lengths[sym]-rh);rh=lengths[sym]
  huff_lengths.extend(lengths[sym]for sym in range(jq))
  groups= -(-len(coded)//group_size);hZ+=groups;gF=3+15+groups
  jP=0 if header_mode=="excluded"else 48+16+16*(-(-a_size//16))
  lj=sum(lengths[sym]for sym,_k,_c in coded)
  q8=(jP+gF+mP);block_headers.append(jP)
  block_overheads.append(q8);split["block_header"]+=jP
  split["selector"]+=gF;split["table_header"]+=mP
  split["coded"]+=lj
  per_block.append((bi,len(block),a_size,primary_index,len(
   eq),len(coded),groups,q8+lj))
  spread=(q8+lengths[eob])/len(block)
  for t in range(len(block)):
   allocated[base+t]+=spread
  for sym,kind,cover in coded:
   counts[kind]+=1;element_bases.append(lengths[sym])
   if kind=="eob":
    element_ends.append(len(block))
   else:
    element_ends.append(max(cover)+1)
   charge=lengths[sym]+q8/len(coded);lr+=charge
   elements.append((len(elements)+1,bi,sym,kind,charge if charge!=int(
    charge)else int(charge),lr if lr!=int(lr)else
    int(lr)))
   if kind=="eob":
    continue
   share=lengths[sym]/len(cover);oR=set()
   for j in cover:
    pos=ju[j]
    if pos is None:
     for t in range(len(block)):
      allocated[base+t]+=share/len(block)
    else:
     allocated[pos]+=share;oR.add(seq[pos])
   for x in oR:
    covering_counts[x]+=1
  if tv:
   for j,v in enumerate(mtf):
    if v==0 and ju[j]is not None:
     covered_counts[seq[ju[j]]]+=1
  tq=[sym for sym,_k,_c in coded]
  if jH:
   bitstr="".join(format(sym,"b").zfill(width)for sym in tq)
   got=[int(bitstr[i:i+width],2)for i in range(0,len(bitstr),width)]
   consumed=len(bitstr)
  else:
   codes=kJ(lengths,list(range(jq)))
   bitstr="".join(codes[sym]for sym in tq)
   rev={c:sym for sym,c in codes.items()};got=[];cur=""
   for ch in bitstr:
    cur+=ch
    if cur in rev:
     got.append(rev[cur]);cur=""
   consumed=len(bitstr)-len(cur)
   if cur:
    ok=False
  if got!=tq or consumed!=lj:
   ok=False
  if tv:
   sT=[];s1=[]
   for sym in got:
    if sym==eob:
     break
    if tw and sym in(0,1):
     s1.append(sym)
     continue
    if s1:
     th=sum((d+1)*(1<<k)for k,d in enumerate(s1))
     sT.extend([0]*th);s1=[]
    sT.append(0 if sym==0 else sym-1)
   if s1:
    th=sum((d+1)*(1<<k)for k,d in enumerate(s1))
    sT.extend([0]*th)
   lst=list(alphabet);qC=[]
   for idx in sT:
    x=lst[idx];qC.append(x)
    if idx:
     lst.pop(idx);lst.insert(0,x)
  else:
   qC=[alphabet[sym]for sym in got if sym!=eob]
  if tu:
   starts={}
   for pos,x in enumerate(sorted(qC,key=lambda y:rank[y])):
    starts.setdefault(x,pos)
   seen=Counter();lf=[]
   for x in qC:
    lf.append(starts[x]+seen[x]);seen[x]+=1
   nx=[];idx=primary_index
   for _ in range(len(qC)):
    nx.append(qC[idx]);idx=lf[idx]
   tb=nx[::-1];nn=tb[:-1]
   if tb!=ext:
    ok=False
  else:
   nn=qC
  if nn!=block:
   ok=False
  decoded.extend(nn)
 header=split["block_header"];total=sum(split.values());payload=total-header
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"element_ends":
  element_ends,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"blocks":len(k5),"block_size":block_size,"group_size":
  group_size,"block_headers":block_headers,"block_overheads":
  block_overheads,"per_block":tuple(per_block),"mtf":sS,"zero_runs":
  zero_runs,"huff_lengths":huff_lengths,"counts":counts,"a_sizes":a_sizes
  ,"groups":hZ,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def eo(value):
 return 8*(-(-max(1,value.bit_length())//7))
def tE(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,kp=False,rm=4,dD=
 False,dg=True,lc="choice",container_mode=
 "primary",gv=2):
 seq=list(seq);n=len(seq);distinct=hd(set(seq));v=len(distinct)
 wlit=max(1,nq(v))if v else 0
 le=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[
  ]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;chunk_payloads=0;lr=0;decoded=[]
 ok=True
 for ci,chunk in enumerate(le):
  base=ci*chunk_size;m=len(chunk);raw=[];i=0
  while i<m:
   ell,d=kS(chunk,i,window,max_len,overlap,kp)
   hT=ell<min_match
   if lazy and not hT and i+1<m:
    qi,_dn=kS(chunk,i+1,window,max_len,overlap,kp)
    if qi>=ell+1:
     hT=True
   if hT:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[];tokens=[];mR=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=gv+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    qE=nq(ell)
    if rm>0 and arg in ring:
     slot=ring.index(arg);charge=4+qE;tkind="rep_match"
    else:
     slot= -1;charge=20+qE;tkind="explicit_match"
    if rm>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[rm:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   mR+=charge
  props=8 if(dg or ci==0)else 0;jY=40+props
  ic=mR+32;gN=24;fK=m*wlit
  if lc=="uncompressed":
   choice="uncompressed"
  elif lc=="lzma":
   choice="lzma"
  else:
   choice=("lzma"if jY+ic<=gN+
    fK else"uncompressed")
  if dD or ci==0:
   reset="dict+state+props"
  elif dg:
   reset="state+props"
  else:
   reset="none"
  if choice=="lzma":
   jP=jY;iq=ic
  else:
   jP=gN;iq=fK;reset="uncompressed"
  chunk_headers+=jP;chunk_payloads+=iq
  tk=(gN+fK-jP-iq)
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   jP,iq,tk))
  counts[choice+"_chunk"]+=1;spread=jP/m
  for t in range(m):
   allocated[base+t]+=spread
  if choice=="lzma":
   lx=32/m
   for t in range(m):
    allocated[base+t]+=lx
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1;lr+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,lr))
    element_bases.append(charge);hN=chunk[start:start+ell];per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    for x in set(hN):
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
   lr+=iq
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,
    iq,lr))
   element_bases.append(iq)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   out=list(chunk)
  if out!=chunk:
   ok=False
  decoded.extend(out)
 end_control=8;block_padding=(-(64+chunk_headers+chunk_payloads+end_control))%32
 k9=64
 unpadded= -(-(64+chunk_headers+chunk_payloads+end_control+k9)//8
  )
 varints=(eo(1),eo(unpadded),eo(n)
  )
 n5=8+sum(varints);lZ=n5+(-n5)%32+32
 split={"stream_header":96,"block_header":64,"chunk_headers":
  chunk_headers,"chunk_payloads":chunk_payloads,"end_control":end_control
  ,"block_padding":block_padding,"check":k9,"index":lZ,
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
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(le),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"unpadded":unpadded,"varints":varints,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
eQ=(3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,
 83,99,115,131,163,195,227,258)
dW=(0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,
 0)
dV=(1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,
 769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577)
dj=(0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11
 ,12,12,13,13)
def dq(ml):
 if ml<=3:
  return 257,3,0
 if ml>=258:
  return 285,258,0
 for idx in range(len(eQ)-1):
  if eQ[idx]<=ml<eQ[idx+1]:
   return(257+idx,eQ[idx],dW[idx])
 return 285,258,0
def cF(of):
 of=min(max(of,1),32768)
 for idx in range(len(dV)-1):
  if dV[idx]<=of<dV[idx+1]:
   return(idx,dV[idx],dj[idx])
 return(29,dV[29],dj[29])
def na(lengths):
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
def nY(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,kp=False,k4="dynamic",container_mode="primary",
 j0=None,cZ=0):
 seq=list(seq);n=len(seq);distinct=hd(set(seq));v=len(distinct)
 wlit=max(1,nq(v))if v else 0
 if j0:
  chunks=[seq[i:i+j0]for i in range(0,n,j0)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"gzip_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 lr=0;decoded=[];ok=True;qn=tuple(0 for _ in range(286))
 lK=tuple(0 for _ in range(30));qm=tuple(0 for _ in range(19))
 nT=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*j0 if j0 else 0);m=len(chunk)
  fp=hd(set(chunk))
  sym_of={x:i for i,x in enumerate(fp)};raw=[]
  if k4=="stored":
   raw=[]
  elif k4=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=kS(chunk,i,window,max_len,overlap,kp);emit=ell<min_match
    if lazy and not emit and i+1<m:
     qi,_dn=kS(chunk,i+1,window,max_len,overlap,kp
      )
     if qi>=ell+1:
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
    ll_freq[dq(ell)[0]]+=1;dist_freq[cF(arg)[0]]+=1
  if k4!="stored":
   ll_freq[256]+=1
  if k4 in("dynamic","static"):
   ia=b2(ll_freq,list(range(286)),15)
   fr=b2(dist_freq,list(range(30)),15)
  elif k4=="fixed":
   ia={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   fr={x:5 for x in range(30)}
  else:
   ia={x:0 for x in range(286)};fr={x:0 for x in range(30)}
  sI=[ia[x]for x in range(286)]
  nE=[fr[x]for x in range(30)]
  if k4 in("dynamic","static"):
   rle=na(sI+nE);r9=Counter(sym for sym,_t,_e in rle)
   hH=b2(r9,list(range(19)),7)
   table=sum(hH[sym]+extra for sym,_t,extra in rle);block_header=74
  elif k4=="fixed":
   rle=[];hH={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];hH={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   qn=tuple(sI);lK=tuple(nE)
   qm=tuple(hH[x]for x in range(19));nT=list(rle)
  mR=0;ms=0;ig=0
  if k4=="stored":
   mR=m*wlit;lr+=mR
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,mR,
    lr))
   element_bases.append(mR)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=ia[sym_of[arg]];ms+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=dq(ell);dsym,_db,dextra=cF(arg)
     charge=(ia[lsym]+lextra+fr[dsym]+dextra);ig+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     hN=chunk[start:start+ell]
     for x in set(hN):
      covering_counts[x]+=1
     for x in hN:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    mR+=charge;lr+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     lr))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  qk=(0 if k4=="stored"else ia[256])
  if k4!="stored":
   lr+=qk
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,qk,
    lr))
   element_bases.append(qk);counts["eob"]+=1
  if k4=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+mR+qk))%8
  gzip_header=80+cZ;trailer=64;gJ=table
  if container_mode=="no_container":
   gzip_header=0;trailer=0
  elif container_mode=="no_header":
   gzip_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   gJ=0
  ih=(gzip_header+block_header+gJ+mR+
   qk+padding+trailer)
  split["gzip_header"]+=gzip_header;split["block_header"]+=block_header
  split["table"]+=gJ;split["tokens"]+=mR;split["eob"]+=qk
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,ms+ig,ms,ig
   ,gzip_header,block_header,gJ,mR,qk,padding,
   trailer,ih))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":qn
  ,"dist_lengths":lK,"cl_lengths":qm,"rle":nT,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def pm(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,kp=False,k4="dynamic",container_mode="primary",
 j0=None,cZ=0,cinfo=7,flevel=2,fdict=False):
 seq=list(seq);n=len(seq);distinct=hd(set(seq));v=len(distinct)
 wlit=max(1,nq(v))if v else 0
 if j0:
  chunks=[seq[i:i+j0]for i in range(0,n,j0)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"zlib_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 lr=0;decoded=[];ok=True;qn=tuple(0 for _ in range(286))
 lK=tuple(0 for _ in range(30));qm=tuple(0 for _ in range(19))
 nT=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*j0 if j0 else 0);m=len(chunk)
  fp=hd(set(chunk))
  sym_of={x:i for i,x in enumerate(fp)};raw=[]
  if k4=="stored":
   raw=[]
  elif k4=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=kS(chunk,i,window,max_len,overlap,kp);emit=ell<min_match
    if lazy and not emit and i+1<m:
     qi,_dn=kS(chunk,i+1,window,max_len,overlap,kp
      )
     if qi>=ell+1:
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
    ll_freq[dq(ell)[0]]+=1;dist_freq[cF(arg)[0]]+=1
  if k4!="stored":
   ll_freq[256]+=1
  if k4 in("dynamic","static"):
   ia=b2(ll_freq,list(range(286)),15)
   fr=b2(dist_freq,list(range(30)),15)
  elif k4=="fixed":
   ia={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   fr={x:5 for x in range(30)}
  else:
   ia={x:0 for x in range(286)};fr={x:0 for x in range(30)}
  sI=[ia[x]for x in range(286)]
  nE=[fr[x]for x in range(30)]
  if k4 in("dynamic","static"):
   rle=na(sI+nE);r9=Counter(sym for sym,_t,_e in rle)
   hH=b2(r9,list(range(19)),7)
   table=sum(hH[sym]+extra for sym,_t,extra in rle);block_header=74
  elif k4=="fixed":
   rle=[];hH={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];hH={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   qn=tuple(sI);lK=tuple(nE)
   qm=tuple(hH[x]for x in range(19));nT=list(rle)
  mR=0;ms=0;ig=0
  if k4=="stored":
   mR=m*wlit;lr+=mR
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,mR,
    lr))
   element_bases.append(mR)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=ia[sym_of[arg]];ms+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=dq(ell);dsym,_db,dextra=cF(arg)
     charge=(ia[lsym]+lextra+fr[dsym]+dextra);ig+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     hN=chunk[start:start+ell]
     for x in set(hN):
      covering_counts[x]+=1
     for x in hN:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    mR+=charge;lr+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     lr))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  qk=(0 if k4=="stored"else ia[256])
  if k4!="stored":
   lr+=qk
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,qk,
    lr))
   element_bases.append(qk);counts["eob"]+=1
  if k4=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+mR+qk))%8
  zlib_header=16+cZ;trailer=32;gJ=table
  if container_mode=="no_container":
   zlib_header=0;trailer=0
  elif container_mode=="no_header":
   zlib_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   gJ=0
  ih=(zlib_header+block_header+gJ+mR+
   qk+padding+trailer)
  split["zlib_header"]+=zlib_header;split["block_header"]+=block_header
  split["table"]+=gJ;split["tokens"]+=mR;split["eob"]+=qk
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,ms+ig,ms,ig
   ,zlib_header,block_header,gJ,mR,qk,padding,
   trailer,ih))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":qn
  ,"dist_lengths":lK,"cl_lengths":qm,"rle":nT,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,"cmf"
  :(cinfo<<4)|8,"flg":((flevel<<6)|(32 if fdict else 0)|((-(((cinfo<<4)|8
  )*256+(flevel<<6)+(32 if fdict else 0)))%31))}
def rT(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,kp=False,k4="dynamic",container_mode="primary",
 j0=None,cZ=0):
 seq=list(seq);n=len(seq);distinct=hd(set(seq));v=len(distinct)
 wlit=max(1,nq(v))if v else 0
 if j0:
  chunks=[seq[i:i+j0]for i in range(0,n,j0)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"local_header":0,"central_directory":0,"eocd":0,"extra":0,
  "block_header":0,"table":0,"tokens":0,"eob":0,"padding":0}
 lr=0;decoded=[];ok=True;qn=tuple(0 for _ in range(286))
 lK=tuple(0 for _ in range(30));qm=tuple(0 for _ in range(19))
 nT=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*j0 if j0 else 0);m=len(chunk)
  fp=hd(set(chunk))
  sym_of={x:i for i,x in enumerate(fp)};raw=[]
  if k4=="stored":
   raw=[]
  elif k4=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=kS(chunk,i,window,max_len,overlap,kp);emit=ell<min_match
    if lazy and not emit and i+1<m:
     qi,_dn=kS(chunk,i+1,window,max_len,overlap,kp
      )
     if qi>=ell+1:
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
    ll_freq[dq(ell)[0]]+=1;dist_freq[cF(arg)[0]]+=1
  if k4!="stored":
   ll_freq[256]+=1
  if k4 in("dynamic","static"):
   ia=b2(ll_freq,list(range(286)),15)
   fr=b2(dist_freq,list(range(30)),15)
  elif k4=="fixed":
   ia={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   fr={x:5 for x in range(30)}
  else:
   ia={x:0 for x in range(286)};fr={x:0 for x in range(30)}
  sI=[ia[x]for x in range(286)]
  nE=[fr[x]for x in range(30)]
  if k4 in("dynamic","static"):
   rle=na(sI+nE);r9=Counter(sym for sym,_t,_e in rle)
   hH=b2(r9,list(range(19)),7)
   table=sum(hH[sym]+extra for sym,_t,extra in rle);block_header=74
  elif k4=="fixed":
   rle=[];hH={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];hH={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   qn=tuple(sI);lK=tuple(nE)
   qm=tuple(hH[x]for x in range(19));nT=list(rle)
  mR=0;ms=0;ig=0
  if k4=="stored":
   mR=m*wlit;lr+=mR
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,mR,
    lr))
   element_bases.append(mR)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=ia[sym_of[arg]];ms+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=dq(ell);dsym,_db,dextra=cF(arg)
     charge=(ia[lsym]+lextra+fr[dsym]+dextra);ig+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     hN=chunk[start:start+ell]
     for x in set(hN):
      covering_counts[x]+=1
     for x in hN:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    mR+=charge;lr+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     lr))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  qk=(0 if k4=="stored"else ia[256])
  if k4!="stored":
   lr+=qk
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,qk,
    lr))
   element_bases.append(qk);counts["eob"]+=1
  if k4=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+mR+qk))%8
  local_header=328;central_directory=456;eocd=176 if mi==0 else 0
  extra=cZ if mi==0 else 0;gJ=table
  if container_mode=="no_container":
   local_header=0;central_directory=0;eocd=0;extra=0
  elif container_mode=="no_local":
   local_header=0
  elif container_mode=="no_cd":
   central_directory=0
  elif container_mode=="no_eocd":
   eocd=0
  elif container_mode=="no_table":
   gJ=0
  ih=(local_header+central_directory+eocd+extra+block_header+
   gJ+mR+qk+padding)
  split["local_header"]+=local_header;split["central_directory"]+=central_directory
  split["eocd"]+=eocd;split["extra"]+=extra;split["block_header"]+=block_header
  split["table"]+=gJ;split["tokens"]+=mR;split["eob"]+=qk
  split["padding"]+=padding;counts["member"]+=1;counts["rle"]+=len(rle)
  per_member.append((mi,m,ms+ig,ms,ig
   ,local_header,block_header,gJ,mR,qk,padding,
   central_directory,eocd,extra,ih))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":qn
  ,"dist_lengths":lK,"cl_lengths":qm,"rle":nT,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "container":(split["local_header"]+split["central_directory"]+split[
  "eocd"]+split["extra"]),"filename_len":11,"entries":len(chunks),
  "method":(0 if k4=="stored"else 8)}
iP=(("name",100),("mode",8),("uid",8),("gid",8),("size",12),(
 "mtime",12),("chksum",8),("typeflag",1),("linkname",100),("magic",6),(
 "version",2),("uname",32),("gname",32),("devmajor",8),("devminor",8),(
 "prefix",155),("padding",12))
def i1(name,size,fmt="ustar",typeflag=b"0",prefix=b""):
 magic=b"ustar "if fmt=="gnu"else b"ustar\x00"
 version=b" \x00"if fmt=="gnu"else b"00"
 parts=[name,b"0000644\x00",b"0000000\x00",b"0000000\x00",("%011o\x00"%
  size).encode(),b"00000000000\x00",b"        ",typeflag,b"",magic,
  version,b"",b"",b"0000000\x00",b"0000000\x00",prefix,b""]
 out=b""
 for(_label,width),val in zip(iP,parts):
  out+=val[:width].ljust(width,b"\x00")
 assert len(out)==512
 return out
def f5(header):
 return sum(header)
def rH(seq,blocking=20,end_blocks=2,record_padding=True,fmt="ustar"
 ,container_mode="primary",data_mode="wlit",lB=None):
 seq=list(seq);n=len(seq);distinct=hd(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nq(v))if v else 0
 if lB:
  chunks=[seq[i:i+lB]for i in range(0,n,lB)]or[[]]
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
 gh=0;jB=0
 if fmt in("pax","longname"):
  gh=1;jB=1024
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oF=[]
 et=0;ga=0;fo=0;jP=0;eu=0
 lr=0;decoded=[];ok=True;hW=None;lL=0;rf=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m
  elif data_mode=="utf8":
   data_bytes=sum(len(str(x).encode())+1 for x in chunk);data_bits=8*data_bytes
  elif data_mode=="dictionary":
   rE=m*wlit;data_bytes=dict_bytes+(rE+7)//8;data_bits=rE
  else:
   data_bits=m*wlit;data_bytes=(data_bits+7)//8
  byte_pad=data_bytes*8-data_bits if data_mode in("wlit","dictionary")else 0
  if data_mode=="dictionary":
   byte_pad=(data_bytes-dict_bytes)*8-data_bits
  hE=((data_bytes+511)//512)*512 if data_bytes else 0
  no=hE-data_bytes
  hdr=i1(name if fmt!="longname"else b"identifiers",data_bytes,
   fmt="gnu"if fmt=="gnu"else"ustar",prefix=prefix)
  if ei==0:
   hW=hdr;lL=data_bytes
  jP+=4096;eu+=8*hE;et+=data_bits
  ga+=byte_pad;fo+=no;counts["entry"]+=1
  counts["literal"]+=m;counts["data_block"]+=hE//512
  oF.append((ei,m,fmt,data_mode,m,4096,8*hE,8*no+
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   lr+=wlit if data_mode in("wlit","dictionary")else 8
   charge=wlit if data_mode in("wlit","dictionary")else 8
   elements.append((len(elements)+1,ei,"literal",rf+t+1,1,(x,index[
    x]),charge,lr))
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
  rf+=m
 qj=8*512*end_blocks
 subtotal_bytes=512*gh+(512 if gh else 0)+sum(512+(
  (r[8]+511)//512)*512 if r[8]else 512 for r in oF)+512*end_blocks
 if record_padding and blocking:
  record_bytes=(-subtotal_bytes)%(512*blocking)
 else:
  record_bytes=0
 j6=8*record_bytes;lE=8*jB;nP=len(chunks)
 split={"header_name":800*nP,"header_rest":3296*nP,
  "extra_entry":lE,"data_bits":et,"dictionary":8*
  dict_bytes*nP if data_mode=="dictionary"else 0,"byte_padding":
  ga,"block_padding":8*(sum((((r[8]+511)//512)*512-r[8])if r[8
  ]else 0 for r in oF)),"end_blocks":qj,"record_padding":
  j6}
 if data_mode in("byte8","utf8"):
  pass
 total=sum(split.values());payload=et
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
 checksum=f5(hW)if hW else 0;total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":nP,
  "chunk_size":lB or 0,"window":blocking,"per_chunk":tuple(
  oF),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":eu,"packed_bytes":
  eu//8,"metadata":{"bytes":total_bytes,"pack":nP,
  "unpack":end_blocks,"files":nP+gh,"name_bytes":len(
  name)},"lit_bits":et,"rep_bits":ga,"exp_bits":
  split["block_padding"],"uncomp_bits":j6,"files":nP+
  gh,"fixed":fixed,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"checksum":checksum
  ,"checksum_octal":"%06o"%checksum,"data_bytes":lL,
  "data_blocks_bytes":((lL+511)//512)*512 if lL else 0,
  "total_bytes":total_bytes,"blocking":blocking,"end_blocks":end_blocks,
  "record_bytes":record_bytes,"subtotal_bytes":subtotal_bytes,
  "dict_bytes":dict_bytes,"decode_ok":ok,"covered":len(decoded),
  "consumed":total if ok else 0,"trailing":0}
gU=(("magic",6),("ino",8),("mode",8),("uid",8),("gid",8),(
 "nlink",8),("mtime",8),("filesize",8),("devMajor",8),("devMinor",8),(
 "rdevMajor",8),("rdevMinor",8),("namesize",8),("check",8))
def gY(name,size,fmt="newc",ino=1,mode=0o100644,nlink=1,check=0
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
def m8(fmt,lV,qZ):
 total=lV+qZ+1
 if fmt in("newc","newc_crc"):
  return(-total)%4
 if fmt=="binary":
  return total%2
 return 0
def e8(fmt,data_bytes):
 if fmt in("newc","newc_crc"):
  return(-data_bytes)%4
 if fmt=="binary":
  return data_bytes%2
 return 0
def nA(seq,fmt="newc",trailer=True,archive_block=512,oy=
 "primary",extra_entry=None,container_mode="primary",data_mode="wlit",
 lB=None):
 seq=list(seq);n=len(seq);distinct=hd(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nq(v))if v else 0
 if lB:
  chunks=[seq[i:i+lB]for i in range(0,n,lB)]or[[]]
 else:
  chunks=[seq]
 if oy=="short":
  name=b"x"
 elif oy=="long":
  name=b"a"*101
 else:
  name=b"identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oF=[]
 et=0;ga=0;lr=0;decoded=[];ok=True;rf=0
 split={"header_magic":0,"header_fields":0,"name":0,"name_padding":0,
  "extra_entry":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0,"trailer_header":0,"trailer_name":0,"trailer_padding":
  0,"archive_padding":0}
 lM=();lL=0;jF=0;fu=0;subtotal_bytes=0
 def jB(kind):
  if kind=="directory":
   return(b"d",0o040755,b"",2)
  if kind=="symlink":
   return(b"link",0o120777,b"identifiers",2)
  return(name,0o100644,b"",1)
 def ng(kind):
  nonlocal subtotal_bytes;ename,emode,edata,eino=jB(kind)
  hdr,_vals=gY(ename,len(edata),fmt=fmt,ino=eino,mode=emode)
  npad=m8(fmt,len(hdr),len(ename));dpad=e8(fmt,len(edata))
  ts=len(hdr)+len(ename)+1+npad+len(edata)+dpad;split["extra_entry"]+=8*ts
  subtotal_bytes+=ts;counts["extra_entry"]+=1
 if extra_entry in("directory","symlink"):
  ng(extra_entry)
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;o0=(data_bits+7)//8;data_bytes=dict_bytes+o0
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
  hdr,vals=gY(name,data_bytes,fmt=fmt,check=check)
  npad=m8(fmt,len(hdr),len(name));dpad=e8(fmt,data_bytes)
  if ei==0:
   lM=vals;lL=data_bytes;jF=check;fu=dpad
  sM=6 if fmt!="binary"else 2;split["header_magic"]+=8*sM
  split["header_fields"]+=8*(len(hdr)-sM);split["name"]+=8*(len(name)+1)
  split["name_padding"]+=8*npad;split["data_bits"]+=data_bits
  split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
  split["byte_padding"]+=byte_pad;split["data_padding"]+=8*dpad
  jx=len(hdr)+len(name)+1+npad+data_bytes+dpad;subtotal_bytes+=jx
  et+=data_bits;ga+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  oF.append((ei,m,fmt,data_mode,m,8*(len(hdr)+len(name)+1+npad),8*
   (data_bytes+dpad),byte_pad+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lr+=charge
   elements.append((len(elements)+1,ei,"literal",rf+t+1,1,(x,index[
    x]),charge,lr))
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
  rf+=m
 if extra_entry=="hardlink":
  ng("hardlink")
 trailer_vals=()
 if trailer:
  thdr,trailer_vals=gY(b"TRAILER!!!",0,fmt=fmt,ino=0,mode=0)
  tpad=m8(fmt,len(thdr),10);split["trailer_header"]=8*len(thdr)
  split["trailer_name"]=8*11;split["trailer_padding"]=8*tpad
  subtotal_bytes+=len(thdr)+11+tpad
 if archive_block:
  i4=(-subtotal_bytes)%archive_block
 else:
  i4=0
 split["archive_padding"]=8*i4;total=sum(split.values())
 iq=et
 if container_mode=="data_only":
  total=iq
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
 header=total-iq
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);nP=len(chunks)
 extra_n=counts.get("extra_entry",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  iq,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  nP,"chunk_size":lB or 0,"window":archive_block,
  "per_chunk":tuple(oF),"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*(lL+fu),
  "packed_bytes":lL+fu,"metadata":{"bytes":
  total_bytes,"pack":nP,"unpack":1 if trailer else 0,"files":
  nP+extra_n+(1 if trailer else 0),"name_bytes":len(name)},
  "lit_bits":et,"rep_bits":ga,"exp_bits":split[
  "data_padding"],"uncomp_bits":split["archive_padding"],"files":
  nP+extra_n,"extra_n":extra_n,"archive_blocks":total_bytes//512
  if archive_block==512 else(total_bytes+511)//512,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":jF,"check_hex":"%08x"%jF,
  "data_bytes":lL,"data_padded_bytes":lL+fu,
  "total_bytes":total_bytes,"archive_block":archive_block,"trailer":1 if
  trailer else 0,"archive_pad_bytes":i4,"subtotal_bytes":
  subtotal_bytes,"dict_bytes":dict_bytes,"header_vals":lM,
  "header_hex":tuple("%08x"%x for x in lM),"trailer_vals":
  trailer_vals,"trailer_hex":tuple("%08x"%x for x in trailer_vals),
  "magic":"070702"if fmt=="newc_crc"else"070707"if fmt in("odc","binary")
  else"070701","namesize":len(name)+1,"mode":0o100644,
  "header_name_padded":oF[0][5]//8 if oF else 0,
  "trailer_padded":(split["trailer_header"]+split["trailer_name"]+split[
  "trailer_padding"])//8,"decode_ok":ok,"covered":len(decoded),"consumed"
  :total if ok else 0,"trailing":0}
kx=(("name",16),("mtime",12),("uid",6),("gid",6),("mode",8),(
 "size",10),("end_magic",2))
m6=b"!<arch>\n"
eM=b"!<thin>\n"
def kH(name_field,size,mtime=0,uid=0,gid=0,mode="100644"):
 vals=(name_field,mtime,uid,gid,mode,size,"`\n")
 renders=(name_field.ljust(16),str(mtime).ljust(12),str(uid).ljust(6),str
  (gid).ljust(6),mode.ljust(8),str(size).ljust(10),"`\n")
 hdr="".join(renders).encode();assert len(hdr)==60,renders
 return hdr,vals,renders
def gW(data_bytes):
 return data_bytes%2
def r3(seq,fmt="primary",oy="primary",extra_member=None,
 container_mode="primary",data_mode="wlit",lB=None,nonzero=False):
 seq=list(seq);n=len(seq);distinct=hd(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nq(v))if v else 0
 if lB:
  chunks=[seq[i:i+lB]for i in range(0,n,lB)]or[[]]
 else:
  chunks=[seq]
 if oy=="short":
  member_name="x/"
 elif oy=="no_slash":
  member_name="identifiers"
 elif oy=="long":
  member_name="a"*101
 else:
  member_name="identifiers/"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oF=[]
 et=0;ga=0;lr=0;decoded=[];ok=True;rf=0
 split={"global_magic":64,"header_name":0,"header_mtime":0,"header_uid":0
  ,"header_gid":0,"header_mode":0,"header_size":0,"header_end_magic":0,
  "extra_member":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0}
 lM=();gl=();lL=0;fu=0;lG=()
 gi=();mtime,uid,gid=(1,1000,1000)if nonzero else(0,0,0)
 def nh(ko):
  nonlocal lG,gi
  hdr,vals,renders=kH("//",len(ko),mtime=mtime,uid=uid,
   gid=gid)
  dpad=gW(len(ko));ts=60+len(ko)+dpad
  split["extra_member"]+=8*ts;counts["extra_member"]+=1;lG=vals
  gi=renders
 if fmt=="gnu"or oy=="long":
  nh((member_name+"\n").encode())
 if extra_member=="symbol_table":
  hdr,vals,renders=kH("/",4,mtime=mtime,uid=uid,gid=gid)
  split["extra_member"]+=8*(60+4);counts["extra_member"]+=1;lG=vals
  gi=renders
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;o0=(data_bits+7)//8;data_bytes=dict_bytes+o0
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
   name_field="#1/11";mM=data_bytes+11;split["extra_member"]+=88
   dpad=gW(mM)
  elif fmt=="gnu"or oy=="long":
   name_field="/0";mM=data_bytes;dpad=gW(data_bytes)
  else:
   name_field=member_name;mM=data_bytes;dpad=gW(data_bytes)
  if fmt=="thin":
   dpad=0
  hdr,vals,renders=kH(name_field,mM,mtime=mtime,uid=uid,
   gid=gid)
  if ei==0:
   lM=vals;gl=renders;lL=data_bytes;fu=dpad
  split["header_name"]+=128;split["header_mtime"]+=96;split["header_uid"]+=48
  split["header_gid"]+=48;split["header_mode"]+=64;split["header_size"]+=80
  split["header_end_magic"]+=16
  if fmt=="thin":
   split["data_bits"]+=0;split["byte_padding"]+=0
  else:
   split["data_bits"]+=data_bits
   split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
   split["byte_padding"]+=byte_pad
  split["data_padding"]+=8*dpad;et+=data_bits
  ga+=byte_pad if fmt!="thin"else 0;counts["entry"]+=1
  counts["literal"]+=m;stored=0 if fmt=="thin"else data_bytes
  oF.append((ei,m,fmt,data_mode,m,480,8*(stored+dpad),(byte_pad if
   fmt!="thin"else 0)+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lr+=charge
   elements.append((len(elements)+1,ei,"literal",rf+t+1,1,(x,index[
    x]),charge,lr))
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
  rf+=m
 total=sum(split.values());iq=0 if fmt=="thin"else et
 if container_mode=="data_only":
  total=iq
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
 header=total-iq
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);nP=len(chunks)
 extra_n=counts.get("extra_member",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  iq,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  nP,"chunk_size":lB or 0,"window":68,"per_chunk":tuple(
  oF),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*((0 if fmt=="thin"else lL)+
  fu),"packed_bytes":(0 if fmt=="thin"else lL)+
  fu,"metadata":{"bytes":total_bytes,"pack":nP,
  "unpack":extra_n,"files":nP+extra_n,"name_bytes":len(member_name
  )},"lit_bits":et,"rep_bits":ga,"exp_bits":split
  ["data_padding"],"uncomp_bits":split["extra_member"],"files":nP+
  extra_n,"extra_n":extra_n,"archive_blocks":nP+extra_n,"fixed":
  header,"covering_counts":covering_counts,"covered_counts":
  covered_counts,"distinct":distinct,"check":lL,"check_hex":str(
  lL).ljust(10),"data_bytes":lL,"data_padded_bytes":
  lL+fu,"total_bytes":total_bytes,"archive_block":2,
  "trailer":0,"archive_pad_bytes":fu,"subtotal_bytes":
  total_bytes,"dict_bytes":dict_bytes,"header_vals":lM,
  "header_hex":gl,"trailer_vals":lG,"trailer_hex":
  gi,"magic":"!<thin>"if fmt=="thin"else"!<arch>","namesize":
  len(member_name),"mode":"100644","header_name_padded":60,
  "trailer_padded":8,"member_name":member_name,"end_magic":(0x60,0x0A),
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
eU=(0x52,0x61,0x72,0x21,0x1A,0x07,0x01,0x00)
dX=(0x52,0x61,0x72,0x21,0x1A,0x07,0x00)
def nf(value):
 out=[];value=int(value)
 while True:
  byte=value&0x7F;value>>=7
  if value:
   out.append(byte|0x80)
  else:
   out.append(byte)
   return bytes(out)
def hc(value):
 return len(nf(value))
def kW(data):
 crc=0xFFFFFFFF
 for byte in data:
  crc^=byte
  for _ in range(8):
   crc=(crc>>1)^(0xEDB88320 if crc&1 else 0)
 return crc^0xFFFFFFFF
def kV(fields):
 size=len(fields);body=nf(size)+fields;crc=kW(body)
 return crc.to_bytes(4,"little")+body,crc,size
def eh(solid=False):
 fields=(nf(1)+nf(0)+nf(1 if solid else 0))
 return kV(fields)
def fe():
 fields=(nf(5)+nf(0)+nf(0))
 return kV(fields)
def eg(name,data_bytes,rM=None):
 if rM is None:
  rM=data_bytes
 name_b=name.encode();vals=(2,2,data_bytes,0,rM,32,0,2,len(name_b))
 fields=b"".join(nf(x)for x in vals)+name_b;block,crc,size=kV(fields)
 renders=tuple(tuple(nf(x))for x in vals)+(tuple(name_b),)
 widths=(("crc32",4),("header_size",hc(size)),("type",1),(
  "header_flags",1),("data_size",hc(data_bytes)),("file_flags",
  1),("unpacked_size",hc(rM)),("attributes",1),(
  "compression_info",1),("host_os",1),("name_length",hc(len(
  name_b))),("name",len(name_b)))
 return block,crc,size,vals,renders,widths
def rj(seq,rar4=False,solid=False,extra_block=None,oy=
 "primary",container_mode="primary",data_mode="wlit",lB=None,
 gI=False):
 seq=list(seq);n=len(seq);distinct=hd(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nq(v))if v else 0
 if lB or gI:
  size=lB or 4096;chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if oy=="short":
  member_name="x"
 elif oy=="long":
  member_name="a"*101
 elif oy=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oF=[]
 et=0;ga=0;lr=0;decoded=[];ok=True;rf=0
 split={"signature":0,"main_header":0,"file_crc":0,"file_header_size":0,
  "file_type":0,"file_header_flags":0,"file_data_size":0,"file_flags":0,
  "file_unpacked":0,"file_attributes":0,"file_compression":0,"file_host":
  0,"file_name_length":0,"file_name":0,"extra_block":0,"data_bits":0,
  "dictionary":0,"byte_padding":0,"end_header":0}
 jD={"recovery":24,"encryption":32,"comment":16}
 extra_n=1 if extra_block else 0
 if extra_block:
  split["extra_block"]+=8*jD[extra_block];counts["extra_member"]+=1
 first={};tB=len(chunks)if gI else 1;oV=7 if rar4 else 8
 mm=13 if rar4 else 8;split["signature"]+=8*oV*tB
 split["main_header"]+=8*mm*tB;split["end_header"]+=64*tB
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;o0=(data_bits+7)//8;data_bytes=dict_bytes+o0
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
  directory=oy=="directory";stored=0 if directory else data_bytes
  rM=0 if directory else data_bytes
  block,crc,hsize,vals,renders,widths=eg(member_name,stored,
   rM)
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
  et+=data_bits;ga+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  oF.append((ei,m,"rar4"if rar4 else"rar5",data_mode,m,8*len(block
   ),8*stored,byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lr+=charge
   elements.append((len(elements)+1,ei,"literal",rf+t+1,1,(x,index[
    x]),charge,lr))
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
  rf+=m
 total=sum(split.values())
 iq=0 if oy=="directory"else et
 if container_mode=="data_only":
  total=iq
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_signature":
  total-=split["signature"];split["signature"]=0
 elif container_mode=="no_headers":
  nH=("main_header","file_crc","file_header_size","file_type",
   "file_header_flags","file_data_size","file_flags","file_unpacked",
   "file_attributes","file_compression","file_host","file_name_length",
   "file_name","extra_block","end_header")
  total-=sum(split[k]for k in nH)
  for k in nH:
   split[k]=0
 elif container_mode=="no_end":
  total-=split["end_header"];split["end_header"]=0
 header=total-iq
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);nP=len(chunks);total_bytes=total//8
 main_block,main_crc,mo=eh(solid)
 nN,sp,nO=fe()
 return{"total":total,"header":header,"preamble":header,"payload":
  iq,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  nP,"chunk_size":(lB or 4096)if(lB or
  gI)else 0,"window":51,"per_chunk":tuple(oF),"counts":
  counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*first["stored"],"packed_bytes":first["stored"],
  "metadata":{"bytes":total_bytes,"pack":nP,"unpack":extra_n,
  "files":nP+extra_n,"name_bytes":len(member_name)},"lit_bits":
  et,"rep_bits":ga,"exp_bits":split["extra_block"
  ],"uncomp_bits":split["dictionary"],"files":nP+extra_n,"extra_n"
  :extra_n,"archive_blocks":nP+extra_n,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":first["data_bytes"],"check_hex":tuple(
  nf(first["data_bytes"])),"data_bytes":first["data_bytes"],
  "data_padded_bytes":first["stored"],"total_bytes":total_bytes,
  "archive_block":2+nP+extra_n+(2*(tB-1)if gI else
  0),"trailer":8,"archive_pad_bytes":0,"subtotal_bytes":total_bytes,
  "dict_bytes":dict_bytes,"header_vals":first["vals"]+(first["hsize"],
  first["crc"],1 if solid else 0,main_crc,mo,sp,nO),
  "header_hex":first["renders"],"trailer_vals":(5,0,0,nO,sp),
  "trailer_hex":tuple(tuple(nf(x))for x in(5,0,0)),"magic":
  dX if rar4 else eU,"namesize":len(member_name)
  ,"mode":32,"header_name_padded":first["block_bytes"],"trailer_padded":8
  ,"member_name":member_name,"end_magic":(5,0,0),"fields":first["widths"]
  ,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
eN=tuple(b"MSCF")
def pG(value):
 return int(value).to_bytes(2,"little")
def pH(value):
 return int(value).to_bytes(4,"little")
def pZ(seq,gM=0,reserved_area=False,oH=False,
 set_id=0,n4=0,oy="primary",container_mode="primary",
 data_mode="wlit",lB=None,jI=None,block_size=32768):
 seq=list(seq);n=len(seq);distinct=hd(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nq(v))if v else 0
 size=lB or jI
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if oy=="short":
  member_name="x"
 elif oy=="long":
  member_name="a"*101
 elif oy=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 directory=oy=="directory";files=len(chunks)
 folders=files if jI else 1
 jB=12 if reserved_area else 24 if oH else 0
 extra_n=1 if reserved_area else 2 if oH else 0
 flags=0x0004 if reserved_area else 0x0003 if oH else 0
 coff_files=36+jB+8*folders;hG=16+len(member_name)+1
 data_start=coff_files+hG*files;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();oF=[];ld=[];et=0
 ga=0;lr=0;decoded=[];ok=True;rf=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;o0=(data_bits+7)//8;data_bytes=dict_bytes+o0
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
  ld.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"blocks":blocks,"byte_pad":byte_pad,"payload":payload}
   )
  et+=data_bits;ga+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  oF.append((ei,m,"cab",data_mode,m,8*hG,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lr+=charge
   elements.append((len(elements)+1,ei,"literal",rf+t+1,1,(x,index[
    x]),charge,lr))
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
  rf+=m
 total_blocks=sum(r["blocks"]for r in ld)
 iC=sum(r["stored"]for r in ld)
 total_bytes=data_start+iC+8*total_blocks;folder_starts=[]
 cursor=data_start
 if jI:
  for row in ld:
   folder_starts.append(cursor);cursor+=8*row["blocks"]+row["stored"]
 else:
  folder_starts=[data_start]
 cb=[r["blocks"]for r in ld]if jI else[
  total_blocks]
 split={"cfheader_signature":32,"cfheader_reserved1":32,
  "cfheader_cb_cabinet":32,"cfheader_reserved2":32,"cfheader_coff_files":
  32,"cfheader_reserved3":32,"cfheader_version_minor":8,
  "cfheader_version_major":8,"cfheader_c_folders":16,"cfheader_c_files":
  16,"cfheader_flags":16,"cfheader_set_id":16,"cfheader_i_cabinet":16,
  "reserved_area":8*12 if reserved_area else 0,"prev_next_strings":8*24
  if oH else 0,"cffolder_coff_cab_start":32*folders,
  "cffolder_c_cf_data":16*folders,"cffolder_type_compress":16*folders,
  "cffile_cb_file":32*files,"cffile_uoff_folder_start":32*files,
  "cffile_i_folder":16*files,"cffile_date":16*files,"cffile_time":16*
  files,"cffile_attribs":16*files,"cffile_name":8*len(member_name)*files,
  "cffile_nul":8*files,"extra_entry":0,"cfdata_headers":64*total_blocks,
  "data_bits":0 if directory else et,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":ga}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());iq=0 if directory else et
 if container_mode=="data_only":
  total=iq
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
 header=total-iq
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=ld[0]
 jG=min(block_size,first["stored"])
 archive_blocks=1+folders+files+total_blocks
 header_vals=(0,total_bytes,0,coff_files,0,3,1,folders,files,flags,set_id
  ,n4,folder_starts[0],total_blocks,gM,first["stored"],
  0,0,0x0021,0,0x20)
 header_hex=(tuple(b"MSCF"),tuple(pH(total_bytes)),tuple(pH(
  coff_files)),tuple(pH(folder_starts[0])),tuple(pG(
  total_blocks)),tuple(pG(gM)),tuple(pH(first[
  "stored"])),tuple(member_name.encode()),(0,))
 fields=(("cfheader",36),("cffolder",8),("cffile_fixed",16),("name",len(
  member_name)),("nul",1),("cfdata_header",8))
 return{"total":total,"header":header,"preamble":header,"payload":
  iq,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":block_size,"per_chunk":tuple(oF)
  ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*iC,"packed_bytes":iC,"metadata":{
  "bytes":total_bytes,"pack":folders,"unpack":total_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":et,"rep_bits":
  ga,"exp_bits":split["reserved_area"]+split[
  "prev_next_strings"],"uncomp_bits":split["dictionary"],"files":files,
  "extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(pH(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  iC,"total_bytes":total//8,"trailer":8,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0,jG,jG,first["blocks"]),
  "trailer_hex":(tuple(pH(0)),tuple(pG(jG)),tuple(
  pG(jG))),"magic":eN,"namesize":len(
  member_name),"mode":0x20,"header_name_padded":hG,
  "trailer_padded":8,"member_name":member_name,"end_magic":(gM
  ,flags,coff_files),"fields":fields,"decode_ok":ok,"covered":len(decoded
  ),"consumed":total if ok else 0,"trailing":0,"folders":folders,
  "folder_starts":tuple(folder_starts),"folder_blocks":tuple(
  cb),"data_start":data_start,"coff_files":coff_files,
  "total_blocks":total_blocks}
rW=(0x60,0xEA)
def pE(value):
 return int(value).to_bytes(2,"little")
def pF(value):
 return int(value).to_bytes(4,"little")
def pD(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def pT(seq,method=0,nU=None,extended=False,ep=0
 ,file_comment=0,oy="primary",container_mode="primary",data_mode=
 "wlit",lB=None):
 seq=list(seq);n=len(seq);distinct=hd(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nq(v))if v else 0
 size=lB
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if oy=="short":
  member_name="x"
 elif oy=="long":
  member_name="a"*101
 elif oy=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 hr="identifiers.arj";directory=oy=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);mn={"volume":0x04,"chapter":0x08}.get(nU,0)
 file_flags=0x01 if nU=="garble"else 0
 extra_n=((1 if extended else 0)+(1 if ep else 0)+(1 if
  file_comment else 0))
 main_block=(34+len(hr)+1+ep+1+4+2+(16 if extended
  else 0))
 file_block=(34+len(member_name)+1+file_comment+1+4+2);elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();oF=[];ld=[];et=0
 ga=0;lr=0;decoded=[];ok=True;rf=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;o0=(data_bits+7)//8;data_bytes=dict_bytes+o0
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
  ld.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  et+=data_bits;ga+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  oF.append((ei,m,"arj",data_mode,m,8*file_block,8*stored,byte_pad
   if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lr+=charge
   elements.append((len(elements)+1,ei,"literal",rf+t+1,1,(x,index[
    x]),charge,lr))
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
  rf+=m
 iC=sum(r["stored"]for r in ld)
 total_bytes=main_block+files*file_block+iC+4
 split={"main_header_id":16,"main_basic_size":16,"main_first_size":8,
  "main_archiver_version":8,"main_min_version":8,"main_host_os":8,
  "main_arj_flags":8,"main_security_version":8,"main_file_type":8,
  "main_reserved":8,"main_time_created":32,"main_time_modified":32,
  "main_archive_size":32,"main_security_offset":32,"main_filespec_pos":16
  ,"main_security_length":16,"main_encryption_version":8,
  "main_last_chapter":8,"main_name":8*len(hr),"main_name_nul":8
  ,"main_comment":8*ep,"main_comment_nul":8,"main_crc":32,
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
  directory else et,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":ga,
  "end_marker_id":16,"end_marker_size":16}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());iq=0 if directory else et
 if container_mode=="data_only":
  total=iq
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
 header=total-iq
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=ld[0];archive_blocks=files+2
 mk=(pE(0xEA60)+pE(30)+bytes([30,11,1,2,mn,0,
  2,0])+pF(0)+pF(0)+pF(total_bytes)+pF(0)+
  pE(0)+pE(0)+bytes([0,0]))
 assert len(mk)==34
 main_crc=pD(mk+hr.encode()+b"\x00"+b"c"*
  ep+b"\x00")
 lI=(pE(0xEA60)+pE(30)+bytes([30,11,1,2,file_flags,
  method,1 if directory else 0,0])+pF(0)+pF(first["stored"])+
  pF(first["stored"])+pF(pD(first["payload"]))+pE
  (0)+pE(0x20)+pE(0))
 assert len(lI)==34
 file_crc=pD(lI+member_name.encode()+b"\x00"+b"c"*
  file_comment+b"\x00")
 header_vals=(0xEA60,30,30,11,1,2,mn,0,2,0,0,0,total_bytes,0,0,0,
  0,0,main_crc,16 if extended else 0,0xEA60,30,30,11,1,2,file_flags,
  method,1 if directory else 0,0,0,first["stored"],first["stored"],
  pD(first["payload"]),0,0x20,0,file_crc,0)
 header_hex=(tuple(mk),tuple(hr.encode()),(0,),tuple(
  pF(main_crc)),tuple(lI),tuple(member_name.encode()),(0,),
  tuple(pF(file_crc)),tuple(pE(0xEA60)+pE(0)))
 fields=(("main_header",main_block),("file_header",file_block),(
  "end_marker",4))
 return{"total":total,"header":header,"preamble":header,"payload":
  iq,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":114,"per_chunk":tuple(oF),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*iC,"packed_bytes":iC,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":et,"rep_bits":
  ga,"exp_bits":split["main_comment"]+split["file_comment"]+
  split["main_extended_data"],"uncomp_bits":split["dictionary"],"files":
  files,"extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(pF(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  iC,"total_bytes":total//8,"trailer":4,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0xEA60,0,method,mn,file_flags),"trailer_hex":(
  tuple(pE(0xEA60)),tuple(pE(0)),tuple(pF(main_crc))),
  "magic":rW,"namesize":len(member_name),"mode":0x20,
  "header_name_padded":file_block,"trailer_padded":4,"member_name":
  member_name,"end_magic":(method,mn,file_flags),"fields":fields,
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0,"main_block":main_block,"file_block":file_block,"main_crc"
  :main_crc,"file_crc":file_crc}
iO="-lh0-"
def pL(value):
 return int(value).to_bytes(2,"little")
def pM(value):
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
def fX(mode):
 if mode=="extended16":
  return bytes(16)
 if mode=="directory":
  return b"\x02identifiers/\x00"
 if mode=="comment16":
  return b"\x3f"+b"c"*16+b"\x00"
 return b""
def qG(seq,method="-lh0-",level=1,gg=None,oy=
 "primary",container_mode="primary",data_mode="wlit",lB=None):
 seq=list(seq);n=len(seq);distinct=hd(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nq(v))if v else 0
 size=lB
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if oy=="short":
  member_name="x"
 elif oy=="long":
  member_name="a"*101
 elif oy=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 directory=oy=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extended_data=fX(gg)
 extra_n=1 if gg else 0
 if level==0:
  header_block=22+len(member_name)
 elif level==2:
  header_block=28+len(member_name)
 else:
  header_block=27+len(member_name)
 header_block+=len(extended_data)
 c5=(20+len(member_name)if level==0 else 25+len(
  member_name))
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oF=[]
 ld=[];et=0;ga=0;lr=0;decoded=[];ok=True
 rf=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;o0=(data_bits+7)//8;data_bytes=dict_bytes+o0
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
  ld.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  et+=data_bits;ga+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  oF.append((ei,m,"lha",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lr+=charge
   elements.append((len(elements)+1,ei,"literal",rf+t+1,1,(x,index[
    x]),charge,lr))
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
  rf+=m
 iC=sum(r["stored"]for r in ld)
 total_bytes=files*header_block+iC+1;sz=0 if level==0 else 1
 split={"header_size":(16 if level==2 else 8)*files,"header_checksum":8*
  files,"method_id":40*files,"compressed_size":32*files,"original_size":
  32*files,"timestamp":32*files,"file_attribute":8*files,"level":8*files,
  "filename_length":8*files,"filename":8*len(member_name)*files,"crc16":
  16*sz*files,"os_id":8*sz*files,"extended_size":16*sz*
  files,"extended_data":8*len(extended_data)*files,"extra_entry":0,
  "data_bits":0 if directory else et,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":ga,"end_marker":8}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());iq=0 if directory else et
 if container_mode=="data_only":
  total=iq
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
 header=total-iq
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=ld[0];archive_blocks=files+1
 crc16=kR(first["payload"])
 body=(method.encode()+pM(first["stored"])+pM(first["stored"]
  )+pM(0)+bytes([0x20,level,len(member_name)])+member_name.encode()
  )
 if level:
  body+=(pL(crc16)+b"U"+pL(len(extended_data)))
 assert len(body)==c5;checksum=sum(body)%256
 mM=(pL(c5)if level==2 else bytes([
  c5]))
 header_bytes=(mM+bytes([checksum])+body+extended_data)
 assert len(header_bytes)==header_block
 header_vals=(c5,checksum,method,first["stored"],first[
  "stored"],0,0x20,level,len(member_name),crc16 if level else 0,0x55 if
  level else 0,len(extended_data)if level else 0,total_bytes,files,
  header_block,1)
 header_hex=(tuple(mM),(checksum,),tuple(method.encode()),tuple(
  pM(first["stored"])),tuple(member_name.encode()),tuple(pL(
  crc16)),(0x55,)if level else(),tuple(pL(len(extended_data))),(0,)
  )
 fields=(("header",header_block),("end_marker",1))
 return{"total":total,"header":header,"preamble":header,"payload":
  iq,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":39,"per_chunk":tuple(oF),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*iC,"packed_bytes":iC,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":et,"rep_bits":
  ga,"exp_bits":split["extended_data"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(method.encode()),"data_bytes":first["data_bytes"],
  "data_padded_bytes":iC,"total_bytes":total//8,"trailer":1,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,level,len(
  extended_data),files),"trailer_hex":((0,),tuple(method.encode()),tuple(
  pL(crc16))),"magic":tuple(method.encode()),"namesize":len(
  member_name),"mode":0x20,"header_name_padded":header_block,
  "trailer_padded":1,"member_name":member_name,"end_magic":(method,level,
  len(extended_data)),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "header_checksum":checksum,"crc16":crc16,"header_bytes":header_bytes}
iK=2
iJ=0x1A
def pB(value):
 return int(value).to_bytes(2,"little")
def pC(value):
 return int(value).to_bytes(4,"little")
def kI(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def pS(seq,method=2,oy="primary",container_mode="primary",
 data_mode="wlit",lB=None):
 seq=list(seq);n=len(seq);distinct=hd(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nq(v))if v else 0
 size=lB
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if oy=="short":
  member_name="x"
 elif oy=="long13":
  member_name="a"*13
 elif oy=="truncated":
  member_name=("a"*101)[:13]
 elif oy=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 lH=member_name[:13];sX=13-len(lH)
 directory=oy=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=29;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();oF=[];ld=[];et=0
 ga=0;lr=0;decoded=[];ok=True;rf=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;o0=(data_bits+7)//8;data_bytes=dict_bytes+o0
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
  ld.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  et+=data_bits;ga+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  oF.append((ei,m,"arc",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lr+=charge
   elements.append((len(elements)+1,ei,"literal",rf+t+1,1,(x,index[
    x]),charge,lr))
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
  rf+=m
 iC=sum(r["stored"]for r in ld)
 total_bytes=files*header_block+iC+2
 split={"marker":8*files,"method":8*files,"filename":8*len(lH)*
  files,"nul_padding":8*sX*files,"compressed_size":32*files,
  "dos_date":16*files,"dos_time":16*files,"crc16":16*files,
  "original_size":32*files,"extra_entry":0,"data_bits":0 if directory
  else et,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":ga,
  "end_marker":16}
 total=sum(split.values());iq=0 if directory else et
 if container_mode=="data_only":
  total=iq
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
 header=total-iq
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=ld[0];archive_blocks=files+1
 crc16=kI(first["payload"]);field=lH.encode()+bytes(sX)
 assert len(field)==13
 header_bytes=(bytes([0x1A,method])+field+pC(first["stored"])+
  pB(0x0021)+pB(0)+pB(crc16)+pC(first["stored"]))
 assert len(header_bytes)==header_block;checksum=crc16
 header_vals=(0x1A,method,lH,first["stored"],0x0021,0,crc16,first
  ["stored"],total_bytes,files,header_block,2,len(lH),sX,13,
  method)
 header_hex=((0x1A,),(method,),tuple(field),tuple(pC(first["stored"
  ])),tuple(pB(0x0021)),tuple(pB(crc16)),tuple(pC(first
  ["stored"])),(0x1A,0),(13,))
 fields=(("header",header_block),("end_marker",2))
 return{"total":total,"header":header,"preamble":header,"payload":
  iq,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":31,"per_chunk":tuple(oF),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*iC,"packed_bytes":iC,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":et,"rep_bits":
  ga,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":iC,"total_bytes":total//8,"trailer":2,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0x1A,0,method,sX,files),
  "trailer_hex":((0x1A,0),tuple(field),tuple(pB(crc16))),"magic":(
  0x1A,method),"namesize":len(lH),"mode":method,
  "header_name_padded":header_block,"trailer_padded":2,"member_name":
  member_name,"end_magic":(method,len(lH),sX),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc16":
  crc16,"header_bytes":header_bytes}
iQ=0
py=0xFDC4A7DC
def pP(value):
 return int(value).to_bytes(2,"little")
def pQ(value):
 return int(value).to_bytes(4,"little")
def kZ(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def k0(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def rU(seq,method=0,oy="primary",container_mode="primary",
 data_mode="wlit",lB=None,ep=0,ge=0,
 tA=0,deleted=0):
 seq=list(seq);n=len(seq);distinct=hd(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nq(v))if v else 0
 size=lB
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if oy=="short":
  member_name="x"
 elif oy=="long13":
  member_name="a"*13
 elif oy=="truncated":
  member_name=("a"*101)[:13]
 else:
  member_name="identifiers"
 lH=member_name[:13];sX=13-len(lH);directory=False;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks)
 extra_n=((1 if ep else 0)+(1 if ge else 0)+(1 if
  tA else 0))
 header_block=56;archive_block_bytes=34;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();oF=[];ld=[];et=0
 ga=0;lr=0;decoded=[];ok=True;rf=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;o0=(data_bits+7)//8;data_bytes=dict_bytes+o0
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
  ld.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  et+=data_bits;ga+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  oF.append((ei,m,"zoo",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lr+=charge
   elements.append((len(elements)+1,ei,"literal",rf+t+1,1,(x,index[
    x]),charge,lr))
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
  rf+=m
 iC=sum(r["stored"]for r in ld)
 jB=ep+files*(ge+tA)
 total_bytes=archive_block_bytes+ep+files*header_block+jB\
  -ep+iC
 split={"archive_tag":32,"first_offset":32,"zero":32,"major_version":8,
  "minor_version":8,"archive_comment_offset":32,"archive_comment_length":
  16,"reserved":96,"archive_padding":16,"entry_tag":32*files,
  "next_offset":32*files,"entry_offset":32*files,"dos_date":16*files,
  "dos_time":16*files,"crc16":16*files,"original_size":32*files,
  "compressed_size":32*files,"entry_major":8*files,"entry_minor":8*files,
  "deleted":8*files,"structure":8*files,"entry_comment_offset":32*files,
  "entry_comment_length":16*files,"filename":8*len(lH)*files,
  "nul_padding":8*sX*files,"variable_dir_length":8*files,"timezone":
  8*files,"crc32":32*files,"entry_padding":8*files,"extra_entry":8*
  jB,"data_bits":0 if directory else et,
  "dictionary":8*dict_bytes if data_mode=="dictionary"and not directory
  else 0,"byte_padding":ga}
 total=sum(split.values());iq=0 if directory else et
 hp=tuple(k for k in split if k in("archive_tag","first_offset"
  ,"zero","major_version","minor_version","archive_comment_offset",
  "archive_comment_length","reserved","archive_padding"))
 lA=tuple(k for k in split if k not in hp and k not in(
  "extra_entry","data_bits","dictionary","byte_padding"))
 if container_mode=="data_only":
  total=iq
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in hp)
  for k in hp:
   split[k]=0
 elif container_mode=="no_entry_header":
  total-=sum(split[k]for k in lA)
  for k in lA:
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
 header=total-iq
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=ld[0];archive_blocks=files+1
 crc16=kZ(first["payload"]);field=lH.encode()+bytes(sX)
 assert len(field)==13;first_offset=archive_block_bytes+ep;offsets=[]
 pos=first_offset
 for r in ld:
  offsets.append(pos);pos+=header_block+tA+ge+r["stored"]
 assert pos==total_bytes,(pos,total_bytes);crc16=kZ(first["payload"])
 crc32=k0(first["payload"])
 b8=archive_block_bytes if ep else 0
 cW=(offsets[0]+header_block+tA if ge else
  0)
 next_offset=offsets[1]if files>1 else 0
 f9=(pQ(py)+pQ(first_offset)+pQ(0)+
  bytes([2,10])+pQ(b8)+pP(ep)+
  bytes(12)+bytes(2))
 assert len(f9)==34
 jx=(pQ(py)+pQ(next_offset)+pQ(offsets[0
  ])+pP(0x0021)+pP(0)+pP(crc16)+pQ(first["stored"
  ])+pQ(first["stored"])+bytes([2,10,deleted,0])+pQ(
  cW)+pP(ge)+field+bytes([tA,0])+
  pQ(crc32)+bytes(1))
 assert len(jx)==header_block;header_bytes=f9+jx
 checksum=crc16
 header_vals=(py,first_offset,0,2,10,b8,
  ep,12,py,next_offset,offsets[0],0x0021,0,crc16,first
  ["stored"],first["stored"],2,10,deleted,0,cW,
  ge,lH,tA,0,crc32,total_bytes,files,
  archive_block_bytes,header_block,len(lH),sX,13,method)
 header_hex=(tuple(pQ(py)),tuple(pQ(first_offset)),
  tuple(pQ(0)),(2,),(10,),tuple(pQ(b8)),
  tuple(pP(ep)),tuple(bytes(12)),tuple(bytes(2)),tuple
  (pQ(py)),tuple(pQ(next_offset)),tuple(pQ(
  offsets[0])),tuple(pP(0x0021)),tuple(pP(0)),tuple(pP(
  crc16)),tuple(pQ(first["stored"])),tuple(pQ(first["stored"]
  )),(2,),(10,),(deleted,),(0,),tuple(pQ(cW)),tuple(
  pP(ge)),tuple(field),(tA,),(0,),tuple(pQ(
  crc32)),tuple(bytes(1)))
 fields=(("archive_header",archive_block_bytes),("entry_header",
  header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  iq,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":90,"per_chunk":tuple(oF),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*iC,"packed_bytes":iC,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":et,"rep_bits":
  ga,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":iC,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,deleted,sX,files)
  ,"trailer_hex":((0,),tuple(field),tuple(pP(crc16))),"magic":(
  py,),"namesize":len(lH),"mode":method,
  "header_name_padded":header_block,"trailer_padded":0,"member_name":
  member_name,"end_magic":(method,len(lH),sX),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc32":
  crc32,"archive_block_bytes":archive_block_bytes,"first_offset":
  first_offset,"offsets":tuple(offsets),"crc16":crc16,"header_bytes":
  header_bytes}
kC=b"PACK"
def pN(value):
 return int(value).to_bytes(4,"little")
def rb(seq,oy="primary",container_mode="primary",data_mode=
 "wlit",lB=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=hd(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nq(v))if v else 0
 size=lB
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if oy=="short":
  member_name="x"
 elif oy=="long56":
  member_name="a"*56
 elif oy=="truncated":
  member_name=("a"*101)[:56]
 else:
  member_name="identifiers"
 lH=member_name[:56];sX=56-len(lH);dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=64;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oF=[]
 ld=[];et=0;ga=0;lr=0;decoded=[];ok=True
 rf=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;o0=(data_bits+7)//8;data_bytes=dict_bytes+o0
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
  ld.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  et+=data_bits;ga+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  oF.append((ei,m,"pak",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lr+=charge
   elements.append((len(elements)+1,ei,"literal",rf+t+1,1,(x,index[
    x]),charge,lr))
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
  rf+=m
 iC=sum(r["stored"]for r in ld);jB=0
 total_bytes=archive_block_bytes+iC+files*header_block
 split={"magic":32,"directory_offset":32,"directory_length":32,"filename"
  :8*len(lH)*files,"nul_padding":8*sX*files,"file_offset":32
  *files,"file_length":32*files,"extra_entry":0,"data_bits":
  et,"dictionary":8*dict_bytes if data_mode=="dictionary"
  else 0,"byte_padding":ga}
 total=sum(split.values());iq=et
 hp=("magic","directory_offset","directory_length")
 lA=("filename","nul_padding","file_offset","file_length")
 if container_mode=="data_only":
  total=iq
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in hp)
  for k in hp:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in lA)
  for k in lA:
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
 header=total-iq
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=ld[0];archive_blocks=files+1
 field=lH.encode()+bytes(sX);assert len(field)==56
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in ld:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in ld:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 f9=(kC+pN(dir_offset)+pN(dir_length))
 assert len(f9)==12
 jx=(field+pN(offsets[0])+pN(first["stored"]))
 assert len(jx)==header_block;header_bytes=f9+jx
 header_vals=("PACK",dir_offset,dir_length,lH,offsets[0],first[
  "stored"],total_bytes,files,archive_block_bytes,header_block,len(
  lH),sX,56,0,layout,data_mode)
 header_hex=(tuple(kC),tuple(pN(dir_offset)),tuple(pN
  (dir_length)),tuple(field),tuple(pN(offsets[0])),tuple(pN(
  first["stored"])))
 fields=(("archive_header",archive_block_bytes),("directory",header_block
  ))
 return{"total":total,"header":header,"preamble":header,"payload":
  iq,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":76,"per_chunk":tuple(oF),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*iC,"packed_bytes":iC,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":et,"rep_bits":
  ga,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":iC,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,sX,files),
  "trailer_hex":((0,),tuple(field)),"magic":("PACK",),"namesize":len(
  lH),"mode":0,"header_name_padded":header_block,"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(lH),sX),
  "fields":fields,"decode_ok":ok,"covered":len(decoded),"consumed":total
  if ok else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"crc32":0,"archive_block_bytes":
  archive_block_bytes,"dir_offset":dir_offset,"dir_length":dir_length,
  "offsets":tuple(offsets),"header_bytes":header_bytes}
kE=b"PWAD"
def pO(value):
 return int(value).to_bytes(4,"little")
def rO(seq,oy="primary",mj="primary",container_mode=
 "primary",data_mode="wlit",lB=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=hd(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nq(v))if v else 0
 size=lB
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if oy=="short":
  member_name="X"
 elif oy=="lower":
  member_name="identifi"
 elif oy=="truncated":
  member_name="identifiers".upper()[:8]
 else:
  member_name="IDENTIFI"
 lH=member_name[:8];sX=8-len(lH)
 magic=b"IWAD"if mj=="iwad"else kE;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oF=[]
 ld=[];et=0;ga=0;lr=0;decoded=[];ok=True
 rf=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;o0=(data_bits+7)//8;data_bytes=dict_bytes+o0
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
  ld.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  et+=data_bits;ga+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  oF.append((ei,m,"wad",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lr+=charge
   elements.append((len(elements)+1,ei,"literal",rf+t+1,1,(x,index[
    x]),charge,lr))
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
  rf+=m
 iC=sum(r["stored"]for r in ld);jB=0
 total_bytes=archive_block_bytes+iC+files*header_block
 split={"magic":32,"numlumps":32,"infotableofs":32,"filepos":32*files,
  "size":32*files,"name_field":8*len(lH)*files,"nul_padding":8*
  sX*files,"extra_entry":0,"data_bits":et,"dictionary":
  8*dict_bytes if data_mode=="dictionary"else 0,"byte_padding":
  ga}
 total=sum(split.values());iq=et
 hp=("magic","numlumps","infotableofs")
 lA=("filepos","size","name_field","nul_padding")
 if container_mode=="data_only":
  total=iq
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in hp)
  for k in hp:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in lA)
  for k in lA:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_filepos_size":
  drop=("filepos","size");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-iq
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=ld[0];archive_blocks=files+1
 field=lH.encode()+bytes(sX);assert len(field)==8
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in ld:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in ld:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 f9=(magic+pO(files)+pO(dir_offset))
 assert len(f9)==12
 jx=(pO(offsets[0])+pO(first["stored"])+field)
 assert len(jx)==header_block;header_bytes=f9+jx
 header_vals=(magic.decode(),files,dir_offset,lH,offsets[0],first
  ["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  lH),sX,8,0,layout,data_mode)
 header_hex=(tuple(magic),tuple(pO(files)),tuple(pO(
  dir_offset)),tuple(pO(offsets[0])),tuple(pO(first["stored"]
  )),tuple(field))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  iq,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":28,"per_chunk":tuple(oF),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*iC,"packed_bytes":iC,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":et,"rep_bits":
  ga,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":iC,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,sX,files),
  "trailer_hex":((0,),tuple(field)),"magic":(magic.decode(),),"namesize":
  len(lH),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  lH),sX),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
eP=b"KenSilverman"
def pI(value):
 return int(value).to_bytes(4,"little")
def qt(seq,oy="primary",rB="primary",container_mode=
 "primary",data_mode="wlit",lB=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=hd(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nq(v))if v else 0
 size=lB
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if oy=="short":
  member_name="X.DAT"
 elif oy=="lower":
  member_name="identifi.dat"
 elif oy=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFI.DAT"
 lH=member_name[:12];sX=12-len(lH)
 signature=b"kensilverman"if rB=="lower_sig"else eP;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=16;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oF=[]
 ld=[];et=0;ga=0;lr=0;decoded=[];ok=True
 rf=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;o0=(data_bits+7)//8;data_bytes=dict_bytes+o0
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
  ld.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  et+=data_bits;ga+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  oF.append((ei,m,"grp",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lr+=charge
   elements.append((len(elements)+1,ei,"literal",rf+t+1,1,(x,index[
    x]),charge,lr))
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
  rf+=m
 iC=sum(r["stored"]for r in ld);jB=0
 total_bytes=archive_block_bytes+iC+files*header_block
 split={"signature":96,"numfiles":32,"name_field":8*len(lH)*files
  ,"nul_padding":8*sX*files,"size":32*files,"extra_entry":0,
  "data_bits":et,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":ga}
 total=sum(split.values());iq=et
 hp=("signature","numfiles");lA=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=iq
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in hp)
  for k in hp:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in lA)
  for k in lA:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-iq
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=ld[0];archive_blocks=files+1
 field=lH.encode()+bytes(sX);assert len(field)==12
 if layout=="dir_after":
  offsets=[];pos=16
  for r in ld:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=16;offsets=[];pos=16+files*header_block
  for r in ld:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 f9=(signature+pI(files));assert len(f9)==16
 jx=(field+pI(first["stored"]));assert len(jx)==header_block
 header_bytes=f9+jx
 header_vals=(signature.decode(),files,dir_offset,lH,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  lH),sX,12,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(pI(files)),tuple(pI(
  dir_offset)),tuple(field),tuple(pI(first["stored"])),tuple(
  pI(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  iq,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":32,"per_chunk":tuple(oF),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*iC,"packed_bytes":iC,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":et,"rep_bits":
  ga,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":iC,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,sX,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(lH),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  lH),sX),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
eR=b"DHF"
def pJ(value):
 return int(value).to_bytes(4,"little")
def qw(seq,oy="primary",rB="primary",container_mode=
 "primary",data_mode="wlit",lB=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=hd(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nq(v))if v else 0
 size=lB
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if oy=="short":
  member_name="X.DAT"
 elif oy=="lower":
  member_name="identifiers.d"
 elif oy=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFIERS.D"
 lH=member_name[:13];sX=13-len(lH)
 signature=b"dhf"if rB=="lower_sig"else eR;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=17;archive_block_bytes=7;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oF=[]
 ld=[];et=0;ga=0;lr=0;decoded=[];ok=True
 rf=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;o0=(data_bits+7)//8;data_bytes=dict_bytes+o0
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
  ld.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  et+=data_bits;ga+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  oF.append((ei,m,"hog",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lr+=charge
   elements.append((len(elements)+1,ei,"literal",rf+t+1,1,(x,index[
    x]),charge,lr))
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
  rf+=m
 iC=sum(r["stored"]for r in ld);jB=0
 total_bytes=archive_block_bytes+iC+files*header_block
 split={"signature":24,"numfiles":32,"name_field":8*len(lH)*files
  ,"nul_padding":8*sX*files,"size":32*files,"extra_entry":0,
  "data_bits":et,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":ga}
 total=sum(split.values());iq=et
 hp=("signature","numfiles");lA=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=iq
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in hp)
  for k in hp:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in lA)
  for k in lA:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-iq
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=ld[0];archive_blocks=files+1
 field=lH.encode()+bytes(sX);assert len(field)==13
 if layout=="dir_after":
  offsets=[];pos=7
  for r in ld:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=7;offsets=[];pos=7+files*header_block
  for r in ld:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 f9=(signature+pJ(files));assert len(f9)==7
 jx=(field+pJ(first["stored"]));assert len(jx)==header_block
 header_bytes=f9+jx
 header_vals=(signature.decode(),files,dir_offset,lH,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  lH),sX,13,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(pJ(files)),tuple(pJ(
  dir_offset)),tuple(field),tuple(pJ(first["stored"])),tuple(
  pJ(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  iq,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":24,"per_chunk":tuple(oF),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*iC,"packed_bytes":iC,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":et,"rep_bits":
  ga,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":iC,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,sX,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(lH),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  lH),sX),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
iN=b"(This file must be converted with BinHex 4.0)"
fO=("!\"#$%&'()*+,-012345689@ABCDEFGHIJKLMN"
 "PQRSTUVXYZ[`abcdefhijklmpqr")
assert len(fO)==64
assert len(iN)==45
def kN(data):
 crc=0
 for byte in data:
  crc^=byte<<8
  for _ in range(8):
   crc=((crc<<1)^0x1021)&0xFFFF if crc&0x8000 else(crc<<1)&0xFFFF
 return crc
def d8(data):
 out=bytearray();escaped=0
 for byte in data:
  out.append(byte)
  if byte==0x90:
   out.append(0);escaped+=1
 return bytes(out),escaped
def g3(data):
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
def kO(data,rw):
 out=bytearray();i=0
 while i<len(data):
  byte=data[i]
  if byte==0x90:
   if i+1>=len(data):
    return None
   nxt=data[i+1]
   if nxt==0:
    out.append(0x90);i+=2
   elif rw and out:
    out.extend([out[-1]]*nxt);i+=2
   else:
    return None
  else:
   out.append(byte);i+=1
 return bytes(out)
def qx(seq,i6="primary",line_mode="lf",wrap=64,oy=
 "primary",o6="primary",gE="empty",rv="escape",
 container_mode="primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hd(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nq(v))if v else 0
 if oy=="short":
  member_name="X.DAT"
 elif oy=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 o5="BINA"if o6=="bina_muse"else"TEXT"
 se="MUSE"if o6=="bina_muse"else"????";dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  o0=(data_bits+7)//8;data_bytes=dict_bytes+o0
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(o0*8-data_bits)).to_bytes(o0,"big")if o0 else b""
  else:
   sym=bytes(o0)
  payload=dictionary+sym;byte_pad=o0*8-data_bits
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
 ro=payload if gE=="copy"else b"";name_bytes=member_name.encode()
 lW=(bytes([len(name_bytes)])+name_bytes+bytes([0])+o5.
  encode()+se.encode()+(0).to_bytes(2,"big")+data_bytes.to_bytes(4,
  "big")+len(ro).to_bytes(4,"big"))
 lS=kN(lW);qb=kN(payload)
 iv=kN(ro);header=lW+lS.to_bytes(2,"big")
 assert len(header)==22+len(name_bytes)
 if container_mode=="no_header":
  binary=(payload+qb.to_bytes(2,"big")+ro+iv.
   to_bytes(2,"big"))
 elif container_mode=="no_crcs":
  binary=lW+payload+ro
 else:
  binary=(header+payload+qb.to_bytes(2,"big")+ro+iv
   .to_bytes(2,"big"))
 hB=len(binary)
 if rv=="run":
  rle,escaped=g3(binary)
 else:
  rle,escaped=d8(binary)
 oQ=len(rle);encoded_chars=(8*oQ+5)//6
 ra=encoded_chars*6-8*oQ
 acc=int.from_bytes(rle,"big")<<ra if oQ else 0;chars=[]
 for pos in range(encoded_chars):
  shift=6*(encoded_chars-1-pos);chars.append(fO[(acc>>shift)&63])
 so="".join(chars).encode();assert len(so)==encoded_chars
 width=wrap if wrap else max(1,encoded_chars)
 lines=[so[i:i+width]for i in range(0,encoded_chars,width)]or[b""]
 l6=len(lines)if encoded_chars else 0
 if not encoded_chars:
  lines=[]
 eol=b"\r\n"if line_mode=="crlf"else b"\n";banner=iN
 if i6 in("no_banner","banner_excluded"):
  i7=b"";i5=0;fm=0
 elif i6=="banner_no_lf":
  i7=banner;i5=8*len(banner);fm=0
 else:
  i7=banner+eol;i5=8*len(banner);fm=8*len(eol)
 if i6=="colons_lfs_excluded":
  text=banner+so
  split={"banner":i5,"banner_lf":0,"opening_colon":0,
   "encoded_chars":8*encoded_chars,"line_lfs":0,"closing_colon":0,
   "final_lf":0}
 else:
  body=eol.join(lines)
  if lines:
   body+=eol
  text=(i7+b":"+body+b":"+eol)
  split={"banner":i5,"banner_lf":fm,"opening_colon":
   8,"encoded_chars":8*encoded_chars,"line_lfs":8*len(eol)*l6,
   "closing_colon":8,"final_lf":8*len(eol)}
 total=sum(split.values());assert total==8*len(text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split};split["encoded_chars"]=0
 iq=data_bits;jP=total-iq;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if i6 not in("no_banner","banner_excluded",
   "colons_lfs_excluded"):
   if i6=="banner_no_lf":
    assert raw.startswith(banner);raw=raw[len(banner):]
   else:
    assert raw.startswith(banner+eol);raw=raw[len(banner)+len(eol):]
  elif i6=="colons_lfs_excluded":
   assert raw.startswith(banner);raw=raw[len(banner):]
  if i6!="colons_lfs_excluded":
   assert raw.startswith(b":");assert raw.endswith(b":"+eol);raw=raw[1:-1-len(eol)]
   raw=raw.replace(eol,b"")
  if raw!=so:
   ok=False
  rev={c:i for i,c in enumerate(fO)};value=0
  for byte in raw:
   value=(value<<6)|rev[chr(byte)]
  if ra and value&((1<<ra)-1):
   ok=False
  ru=(value>>ra).to_bytes(oQ,"big")if oQ else b""
  if ru!=rle:
   ok=False
  jh=kO(ru,rv=="run")
  if jh!=binary:
   ok=False
  if container_mode=="no_header":
   fork=jh[:data_bytes]if jh else b""
   rest=jh[data_bytes:]if jh else b""
   if len(rest)!=4+len(ro):
    ok=False
   elif int.from_bytes(rest[:2],"big")!=qb:
    ok=False
   elif rest[2:2+len(ro)]!=ro:
    ok=False
   elif int.from_bytes(rest[2+len(ro):],"big")!=iv:
    ok=False
  elif container_mode=="no_crcs":
   fork=jh[len(lW):len(lW)+data_bytes]if jh else b""
   if jh[:len(lW)]!=lW:
    ok=False
  else:
   if jh[:len(header)]!=header:
    ok=False
   fork=jh[len(header):len(header)+data_bytes]if jh else b""
   tail=jh[len(header)+data_bytes:]if jh else b""
   if len(tail)!=4+len(ro):
    ok=False
   elif int.from_bytes(tail[:2],"big")!=qb:
    ok=False
   elif tail[2:2+len(ro)]!=ro:
    ok=False
   elif int.from_bytes(tail[2+len(ro):],"big")!=iv:
    ok=False
   if kN(lW)!=lS:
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
    packed=int.from_bytes(sym,"big");fG=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fG-wlit*(t+1)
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
 elements=[];element_bases=[];lr=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lr+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lr))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jP/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jP\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oF=((0,n,"hqx",data_mode,n,8*len(header),8*data_bytes,byte_pad,
  data_bytes),)
 header_vals=(iN.decode(),member_name,0,o5,se,0,
  data_bytes,len(ro),lS,qb,iv,hB,
  oQ,escaped,encoded_chars,l6,ra,len(text),wrap,
  data_mode,len(header),byte_pad)
 header_hex=(tuple(name_bytes),tuple(o5.encode()),tuple(se.
  encode()),tuple(lS.to_bytes(2,"big")),tuple(qb.to_bytes(2
  ,"big")),tuple(iv.to_bytes(2,"big")))
 fields=(("banner",45),("header",len(header)),("data_fork",data_bytes),(
  "resource_fork",len(ro)),("encoded_chars",encoded_chars),("lines"
  ,l6))
 return{"total":total,"header":jP,"preamble":jP,
  "payload":iq,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":0,"window":wrap,"per_chunk":oF,
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*oQ,"packed_bytes":oQ,"metadata":{"bytes":
  len(text),"pack":1,"unpack":2,"files":1,"name_bytes":len(member_name)},
  "lit_bits":data_bits,"rep_bits":byte_pad,"exp_bits":8*escaped,
  "uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,"archive_blocks":2,
  "fixed":jP,"covering_counts":Counter(seq),"covered_counts":
  Counter(),"distinct":distinct,"check":hB,"check_hex":tuple(
  name_bytes),"data_bytes":data_bytes,"data_padded_bytes":data_bytes,
  "total_bytes":total//8 if container_mode!="data_only"else data_bytes,
  "trailer":0,"subtotal_bytes":hB,"archive_pad_bytes":ra,
  "archive_block":2,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(lS,qb,
  iv,escaped),"trailer_hex":(tuple(lS.to_bytes(2,"big")
  ),tuple(name_bytes)),"magic":(iN.decode(),),"namesize":len(
  member_name),"mode":0,"header_name_padded":len(header),"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(member_name),0),
  "fields":fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,
  "consumed":total if ok else 0,"trailing":0,"header_block":len(header),
  "main_block":len(header),"file_block":len(header),"crc32":0,
  "archive_block_bytes":41,"dir_offset":len(header),"dir_length":
  l6,"offsets":(len(header),),"header_bytes":header,"hqx_text":
  text,"hqx_binary":binary,"hqx_rle":rle,"hqx_encoded":so}
def cQ(data,pk):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];spaces=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    spaces+=1;out.append(96 if pk=="backtick"else 32)
   else:
    out.append(32+group)
 return bytes(out),pad,spaces
def cP(chars,pk):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if byte==32 or byte==96:
    group=0;want=96 if pk=="backtick"else 32
    if byte!=want:
     return None
   else:
    group=byte-32
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def rN(seq,oG="644",oy="primary",line_mode="lf",
 pk="space",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=hd(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nq(v))if v else 0
 if oy=="short":
  member_name="X.DAT"
 elif oy=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=oG;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  o0=(data_bits+7)//8;data_bytes=dict_bytes+o0
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(o0*8-data_bits)).to_bytes(o0,"big")if o0 else b""
  else:
   sym=bytes(o0)
  payload=dictionary+sym;byte_pad=o0*8-data_bits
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
 jR=f"begin {perm} {member_name}";jQ=jR.encode()+eol
 pj=b"`"if pk=="backtick"else b" ";zero_line=pj+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 mv=len(chunks);gd=[];nW=0;space_count=0;lu=[]
 for chunk in chunks:
  enc,pad,spaces=cQ(chunk,pk);nW+=pad
  space_count+=spaces;gd.append(enc)
  if container_mode=="length_excluded":
   lu.append(enc)
  else:
   lu.append(bytes([32+len(chunk)])+enc)
 so=b"".join(gd);encoded_chars=len(so)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 q0=container_mode in("no_header_end","header_end_excluded")
 lO=b""if q0 else jQ;lP=b""if q0 else end_line
 body=b"".join(line+eol for line in lu)
 text=lO+body+zero_line+lP
 split={"header":0 if q0 else 8*len(jR),"header_lf":0 if
  q0 else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*mv,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*mv,"zero_line":8*len(zero_line),
  "end_line":0 if q0 else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iq=data_bits;jP=total-iq;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not q0:
   if not raw.startswith(jQ):
    ok=False
   raw=raw[len(jQ):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  ip=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=pj:
    length=raw[0]-32;sn=4*((length+2)//3)
    la=cP(raw[1:1+sn],pk)
    if la is None or length<1:
     ok=False
     break
    parts.append(la[:length]);raw=raw[1+sn:]
   if raw!=pj:
    ok=False
   ip=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=pj:
    ok=False;es=lines
   else:
    es=lines[:-1]
   if len(es)!=mv:
    ok=False
   parts=[]
   for line in es:
    if container_mode=="length_excluded":
     la=cP(line,pk)
     if la is None:
      ok=False;la=b""
     parts.append(la)
    else:
     if not line:
      ok=False
      continue
     length=line[0]-32
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     la=cP(line[1:],pk)
     if la is None:
      ok=False;la=b""
     parts.append(la[:length])
   ip=b"".join(parts)
   if container_mode=="length_excluded":
    ip=ip[:data_bytes]
  if ip!=payload:
   ok=False
  fork=ip
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fG=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fG-wlit*(t+1)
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
 elements=[];element_bases=[];lr=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lr+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lr))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jP/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jP\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oF=((0,n,"uue",data_mode,n,8*len(jQ),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jR,member_name,int(perm),pk,chunk_size,
  data_bytes,mv,len(jQ),encoded_chars,nW,byte_pad
  ,len(text),mv,mv,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(jQ),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(jR.encode()),tuple(pj),tuple(b"end"))
 fields=(("header",len(jQ)),("data_bytes",data_bytes),("chunks",
  mv),("encoded_chars",encoded_chars),("length_chars",mv)
  ,("text_bytes",len(text)))
 return{"total":total,"header":jP,"preamble":jP,
  "payload":iq,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":oF,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nW,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jP,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nW,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nW,"archive_pad_bytes":nW,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(mv,encoded_chars,nW,
  space_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode()
  )),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(jQ),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jQ),"main_block":len
  (jQ),"file_block":len(jQ),"crc32":0,
  "archive_block_bytes":len(jQ)+len(zero_line)+len(end_line),
  "dir_offset":len(jQ),"dir_length":mv,"offsets":(len(
  jQ),),"header_bytes":jQ,"uue_text":text,"uue_data":
  payload,"uue_encoded":so}
gR=(b"+-0123456789ABCDEFGHIJKLMNOPQR"
 b"STUVWXYZabcdefghijklmnopqrstuv"b"wxyz")
def cS(data,alphabet_mode):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];ku=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    ku+=1
   if alphabet_mode=="uue":
    out.append(32+group)
   else:
    out.append(gR[group])
 return bytes(out),pad,ku
def cR(chars,alphabet_mode):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if alphabet_mode=="uue":
    group=byte-32
   elif byte in gR:
    group=gR.index(byte)
   else:
    return None
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def rQ(seq,oG="644",oy="primary",line_mode="lf",
 alphabet_mode="xxe",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=hd(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nq(v))if v else 0
 if oy=="short":
  member_name="X.DAT"
 elif oy=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=oG;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  o0=(data_bits+7)//8;data_bytes=dict_bytes+o0
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(o0*8-data_bits)).to_bytes(o0,"big")if o0 else b""
  else:
   sym=bytes(o0)
  payload=dictionary+sym;byte_pad=o0*8-data_bits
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
 jR=f"begin {perm} {member_name}";jQ=jR.encode()+eol
 pj=b" "if alphabet_mode=="uue"else b"+";zero_line=pj+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 mv=len(chunks);gd=[];nW=0;zero_count=0;lu=[]
 for chunk in chunks:
  enc,pad,zeros=cS(chunk,alphabet_mode);nW+=pad
  zero_count+=zeros;gd.append(enc)
  if container_mode=="length_excluded":
   lu.append(enc)
  else:
   if alphabet_mode=="uue":
    jV=bytes([32+len(chunk)])
   else:
    jV=gR[len(chunk):len(chunk)+1]
   lu.append(jV+enc)
 so=b"".join(gd);encoded_chars=len(so)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 q0=container_mode in("no_header_end","header_end_excluded")
 lO=b""if q0 else jQ;lP=b""if q0 else end_line
 body=b"".join(line+eol for line in lu)
 text=lO+body+zero_line+lP
 split={"header":0 if q0 else 8*len(jR),"header_lf":0 if
  q0 else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*mv,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*mv,"zero_line":8*len(zero_line),
  "end_line":0 if q0 else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iq=data_bits;jP=total-iq;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not q0:
   if not raw.startswith(jQ):
    ok=False
   raw=raw[len(jQ):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  ip=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=pj:
    if alphabet_mode=="uue":
     length=raw[0]-32
    elif raw[0]in gR:
     length=gR.index(raw[0])
    else:
     length= -1
    sn=4*((length+2)//3)
    la=cR(raw[1:1+sn],alphabet_mode)
    if la is None or length<1:
     ok=False
     break
    parts.append(la[:length]);raw=raw[1+sn:]
   if raw!=pj:
    ok=False
   ip=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=pj:
    ok=False;es=lines
   else:
    es=lines[:-1]
   if len(es)!=mv:
    ok=False
   parts=[]
   for line in es:
    if container_mode=="length_excluded":
     la=cR(line,alphabet_mode)
     if la is None:
      ok=False;la=b""
     parts.append(la)
    else:
     if not line:
      ok=False
      continue
     if alphabet_mode=="uue":
      length=line[0]-32
     elif line[0]in gR:
      length=gR.index(line[0])
     else:
      length= -1
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     la=cR(line[1:],alphabet_mode)
     if la is None:
      ok=False;la=b""
     parts.append(la[:length])
   ip=b"".join(parts)
   if container_mode=="length_excluded":
    ip=ip[:data_bytes]
  if ip!=payload:
   ok=False
  fork=ip
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fG=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fG-wlit*(t+1)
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
 elements=[];element_bases=[];lr=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lr+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lr))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jP/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jP\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oF=((0,n,"xxe",data_mode,n,8*len(jQ),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jR,member_name,int(perm),alphabet_mode,chunk_size,
  data_bytes,mv,len(jQ),encoded_chars,nW,byte_pad
  ,len(text),mv,mv,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(jQ),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(jR.encode()),tuple(pj),tuple(b"end"))
 fields=(("header",len(jQ)),("data_bytes",data_bytes),("chunks",
  mv),("encoded_chars",encoded_chars),("length_chars",mv)
  ,("text_bytes",len(text)))
 return{"total":total,"header":jP,"preamble":jP,
  "payload":iq,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":oF,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nW,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jP,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nW,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nW,"archive_pad_bytes":nW,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(mv,encoded_chars,nW,
  zero_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode())
  ),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(jQ),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jQ),"main_block":len
  (jQ),"file_block":len(jQ),"crc32":0,
  "archive_block_bytes":len(jQ)+len(zero_line)+len(end_line),
  "dir_offset":len(jQ),"dir_length":mv,"offsets":(len(
  jQ),),"header_bytes":jQ,"xxe_text":text,"xxe_data":
  payload,"xxe_encoded":so,"xxe_alphabet":gR}
def ho(payload,line_size,jz,container_mode):
 p7={0,10,13,61}
 if jz=="tab":
  p7=p7|{9}
 emitted=bytearray();o8=0;ss=0;line_start_escapes=0
 for byte in payload:
  c=(byte+42)%256;pU=len(emitted)%line_size==0
  l7=(pU and c in(32,46)and jz!="no_line_start")
  if container_mode=="escapes_excluded":
   emitted.append(c);o8+=1
  elif c in p7 or l7:
   emitted.append(61);emitted.append((c+64)%256);ss+=1
   if l7 and c not in p7:
    line_start_escapes+=1
  else:
   emitted.append(c);o8+=1
 return(bytes(emitted),o8,ss,line_start_escapes)
def bW(emitted,container_mode):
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
def pf(seq,line_size=128,oy="primary",line_mode="crlf",
 jz="primary",header_mode="primary",container_mode="primary",
 data_mode="wlit"):
 import binascii;seq=list(seq);n=len(seq);distinct=hd(set(seq))
 v=len(distinct);index={x:i for i,x in enumerate(distinct)}
 wlit=max(1,nq(v))if v else 0
 if oy=="short":
  member_name="X.DAT"
 elif oy=="lower":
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
  o0=(data_bits+7)//8;data_bytes=dict_bytes+o0
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(o0*8-data_bits)).to_bytes(o0,"big")if o0 else b""
  else:
   sym=bytes(o0)
  payload=dictionary+sym;byte_pad=o0*8-data_bits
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
  jR=(f"=ybegin part=1 total=1 "f"line={line_size} size={
   data_bytes} "f"name={member_name}")
 else:
  jR=(f"=ybegin line={line_size} "f"size={data_bytes} "f"name={
   member_name}")
 jK=(f"=yend size={data_bytes} "f"crc32={crc32:08x}")
 if header_mode=="pcrc32":
  jK+=f" pcrc32={crc32:08x}"
 jQ=jR.encode()+eol;jJ=jK.encode()+eol
 emitted,o8,ss,line_start_escapes=ho(payload,
  line_size,jz,container_mode)
 lines=[emitted[i:i+line_size]for i in range(0,len(emitted),line_size)]
 oA=len(lines)
 q0=container_mode in("no_header_footer","header_footer_excluded")
 lO=b""if q0 else jQ
 lP=b""if q0 else jJ;body=b"".join(line+eol for line in lines)
 text=lO+body+lP
 split={"header":0 if q0 else 8*len(jR),"header_crlf":0 if
  q0 else 8*len(eol),"unescaped_bytes":8*o8,
  "escape_introducers":8*(ss-line_start_escapes),"escaped_bytes":8*(
  ss-line_start_escapes),"line_start_escapes":16*line_start_escapes,
  "encoded_line_crlfs":8*len(eol)*oA,"footer":0 if q0 else 8
  *len(jK),"footer_crlf":0 if q0 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iq=data_bits;jP=total-iq;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not q0:
   if not raw.startswith(jQ):
    ok=False
   if f"size={data_bytes}"not in jR:
    ok=False
   raw=raw[len(jQ):]
   if not raw.endswith(jJ):
    ok=False
   if f"crc32={crc32:08x}"not in jK:
    ok=False
   raw=raw[:len(raw)-len(jJ)]if jJ else raw
  if container_mode=="escapes_excluded":
   parts=[];pos=0;oN=len(emitted)
   while oN>0:
    take=min(line_size,oN);parts.append(raw[pos:pos+take]);pos+=take
    if raw[pos:pos+len(eol)]!=eol:
     ok=False
    pos+=len(eol);oN-=take
   if pos!=len(raw):
    ok=False
   hU=b"".join(parts)
  elif not eol:
   hU=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=oA:
    ok=False
   hU=b"".join(rows)
  if hU!=emitted:
   ok=False
  ip=bW(hU,container_mode)
  if ip is None:
   ok=False;ip=b""
  if ip!=payload:
   ok=False
  if binascii.crc32(ip)&0xFFFFFFFF!=crc32:
   ok=False
  fork=ip
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fG=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fG-wlit*(t+1)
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
 elements=[];element_bases=[];lr=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lr+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lr))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jP/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jP\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oF=((0,n,"yenc",data_mode,n,8*len(jQ),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jR,member_name,line_size,jz,line_size,
  data_bytes,oA,len(jQ),len(emitted),ss,byte_pad,len
  (text),o8,oA,len(emitted),len(jJ),len(
  jJ),len(text),line_size,data_mode,len(jQ),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"=ybegin"),tuple(str(
  line_size).encode()),tuple(jR.encode()),tuple(jK.
  encode()),tuple(b"=yend"))
 fields=(("header",len(jQ)),("data_bytes",data_bytes),("lines",
  oA),("emitted_bytes",len(emitted)),("escape_count",ss),(
  "text_bytes",len(text)))
 return{"total":total,"header":jP,"preamble":jP,
  "payload":iq,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oF,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ss,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,
  "archive_blocks":2,"fixed":jP,"covering_counts":Counter(seq),
  "covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ss,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ss,"archive_pad_bytes":ss,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oA,len(emitted),ss,
  line_start_escapes),"trailer_hex":(tuple(jJ),tuple(member_name
  .encode())),"magic":("=ybegin",),"namesize":len(member_name),"mode":
  line_size,"header_name_padded":len(jQ),"trailer_padded":0,
  "member_name":member_name,"end_magic":(0,len(member_name),0),"fields":
  fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":
  total if ok else 0,"trailing":0,"header_block":len(jQ),
  "main_block":len(jQ),"file_block":len(jQ),"crc32":
  crc32,"archive_block_bytes":len(jQ)+len(jJ),
  "dir_offset":len(jQ),"dir_length":oA,"offsets":(len(
  jQ),),"header_bytes":jQ,"yenc_text":text,"yenc_data":
  payload,"yenc_emitted":emitted,"yenc_crc32":crc32}
pv=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789+/")
pw=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789-_")
def e1(payload,alphabet_mode,io,container_mode):
 alphabet=pw if alphabet_mode=="urlsafe"else pv;chars=[]
 for i in range(0,len(payload),3):
  group=payload[i:i+3];value=int.from_bytes(group.ljust(3,b"\x00"),"big")
  take=len(group)+1
  for shift in(18,12,6,0)[:take]:
   chars.append(alphabet[(value>>shift)&63])
 lt=len(chars);mC=(-lt)%4
 if io=="none"or container_mode=="padding_excluded":
  oC=0
 else:
  oC=mC
 so=("".join(chars)+"="*oC).encode()
 return so,lt,oC
def by(so,alphabet_mode):
 alphabet=pw if alphabet_mode=="urlsafe"else pv
 try:
  text=so.decode("ascii")
 except Exception:
  return None
 rD=text.rstrip("=");oC=len(text)-len(rD)
 if oC>2 or"="in rD:
  return None
 if oC and len(text)%4:
  return None
 if len(rD)%4==1:
  return None
 if any(c not in alphabet for c in rD):
  return None
 padded=rD+"="*((-len(rD))%4);out=bytearray()
 for i in range(0,len(padded),4):
  group=padded[i:i+4];value=0
  for c in group:
   value=(value<<6)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(3,"big");take=3-group.count("=");out+=raw[:take]
 return bytes(out)
def jd(seq,line_size=64,alphabet_mode="primary",io=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hd(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nq(v))if v else 0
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
  o0=(data_bits+7)//8;data_bytes=dict_bytes+o0
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(o0*8-data_bits)).to_bytes(o0,"big")if o0 else b""
  else:
   sym=bytes(o0)
  payload=dictionary+sym;byte_pad=o0*8-data_bits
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
  jR=(f"-----begin {member_name}-----")
  jK=(f"-----end {member_name}-----")
 else:
  jR=(f"-----BEGIN {member_name}-----")
  jK=(f"-----END {member_name}-----")
 jQ=jR.encode()+eol;jJ=jK.encode()+eol
 so,lt,oC=e1(payload,alphabet_mode,
  io,container_mode)
 if line_size:
  lines=[so[i:i+line_size]for i in range(0,len(so),line_size)]
 else:
  lines=[so]if so else[]
 oA=len(lines)
 q0=container_mode in("no_header_footer","header_footer_excluded")
 lO=b""if q0 else jQ
 lP=b""if q0 else jJ;body=b"".join(line+eol for line in lines)
 text=lO+body+lP
 split={"header":0 if q0 else 8*len(jR),"header_crlf":0 if
  q0 else 8*len(eol),"encoded_data_chars":8*lt,
  "padding_chars":8*oC,"encoded_line_crlfs":8*len(eol)*oA,
  "footer":0 if q0 else 8*len(jK),"footer_crlf":0 if
  q0 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iq=data_bits;jP=total-iq;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not q0:
   if not raw.startswith(jQ):
    ok=False
   raw=raw[len(jQ):]
   if not raw.endswith(jJ):
    ok=False
   raw=raw[:len(raw)-len(jJ)]if jJ else raw
  if not eol:
   hV=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=oA:
    ok=False
   hV=b"".join(rows)
  if hV!=so:
   ok=False
  ip=by(hV,alphabet_mode)
  if ip is None:
   ok=False;ip=b""
  if ip!=payload:
   ok=False
  if len(ip)!=data_bytes:
   ok=False
  fork=ip
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fG=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fG-wlit*(t+1)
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
 elements=[];element_bases=[];lr=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lr+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lr))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jP/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jP\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oF=((0,n,"base64",data_mode,n,8*len(jQ),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jR,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oA,len(jQ),len(so),oC,byte_pad,
  len(text),lt,oA,len(so),len(jJ),len(
  jJ),len(text),line_size,data_mode,len(jQ),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jR.encode()),tuple(jK.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jQ)),("data_bytes",data_bytes),("lines",
  oA),("encoded_chars",len(so)),("padding_count",oC),(
  "text_bytes",len(text)))
 return{"total":total,"header":jP,"preamble":jP,
  "payload":iq,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oF,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oC,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jP,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oC,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oC,"archive_pad_bytes":oC,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oA,len(so),oC,lt)
  ,"trailer_hex":(tuple(jJ),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jQ),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jQ),"main_block":len
  (jQ),"file_block":len(jQ),"archive_block_bytes":len(
  jQ)+len(jJ),"dir_offset":len(jQ),
  "dir_length":oA,"offsets":(len(jQ),),"header_bytes":
  jQ,"base64_text":text,"base64_data":payload,"base64_encoded":
  so}
pt=("ABCDEFGHIJKLMNOPQRSTUVWXYZ234567")
pq=("0123456789ABCDEFGHIJKLMNOPQRSTUV")
m7={0:0,1:2,2:4,3:5,4:7,5:8}
pr={0:0,2:6,4:4,5:3,7:1}
def eX(payload,alphabet_mode,io,container_mode):
 alphabet=pq if alphabet_mode=="hex"else pt;chars=[]
 for i in range(0,len(payload),5):
  group=payload[i:i+5];value=int.from_bytes(group.ljust(5,b"\x00"),"big")
  take=m7[len(group)]
  for shift in(35,30,25,20,15,10,5,0)[:take]:
   chars.append(alphabet[(value>>shift)&31])
 lt=len(chars);mC=(-lt)%8
 if io=="none"or container_mode=="padding_excluded":
  oC=0
 else:
  oC=mC
 so=("".join(chars)+"="*oC).encode()
 return so,lt,oC
def bu(so,alphabet_mode):
 alphabet=pq if alphabet_mode=="hex"else pt
 try:
  text=so.decode("ascii").upper()
 except Exception:
  return None
 rD=text.rstrip("=");oC=len(text)-len(rD)
 if"="in rD:
  return None
 rem=len(rD)%8
 if rem not in pr:
  return None
 if oC and(len(text)%8 or oC!=pr[rem]):
  return None
 if any(c not in alphabet for c in rD):
  return None
 padded=rD+"="*((-len(rD))%8);out=bytearray()
 for i in range(0,len(padded),8):
  group=padded[i:i+8];value=0
  for c in group:
   value=(value<<5)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(5,"big");take=(8-group.count("="))*5//8;out+=raw[:take]
 return bytes(out)
def i9(seq,line_size=64,alphabet_mode="primary",io=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hd(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nq(v))if v else 0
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
  o0=(data_bits+7)//8;data_bytes=dict_bytes+o0
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(o0*8-data_bits)).to_bytes(o0,"big")if o0 else b""
  else:
   sym=bytes(o0)
  payload=dictionary+sym;byte_pad=o0*8-data_bits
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
  jR=(f"-----begin {member_name}-----")
  jK=(f"-----end {member_name}-----")
 else:
  jR=(f"-----BEGIN {member_name}-----")
  jK=(f"-----END {member_name}-----")
 jQ=jR.encode()+eol;jJ=jK.encode()+eol
 so,lt,oC=eX(payload,alphabet_mode,
  io,container_mode)
 if label_mode=="lower_encoded":
  so=so.lower()
 if line_size:
  lines=[so[i:i+line_size]for i in range(0,len(so),line_size)]
 else:
  lines=[so]if so else[]
 oA=len(lines)
 q0=container_mode in("no_header_footer","header_footer_excluded")
 lO=b""if q0 else jQ
 lP=b""if q0 else jJ;body=b"".join(line+eol for line in lines)
 text=lO+body+lP
 split={"header":0 if q0 else 8*len(jR),"header_crlf":0 if
  q0 else 8*len(eol),"encoded_data_chars":8*lt,
  "padding_chars":8*oC,"encoded_line_crlfs":8*len(eol)*oA,
  "footer":0 if q0 else 8*len(jK),"footer_crlf":0 if
  q0 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iq=data_bits;jP=total-iq;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not q0:
   if not raw.startswith(jQ):
    ok=False
   raw=raw[len(jQ):]
   if not raw.endswith(jJ):
    ok=False
   raw=raw[:len(raw)-len(jJ)]if jJ else raw
  if not eol:
   hV=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=oA:
    ok=False
   hV=b"".join(rows)
  if hV!=so:
   ok=False
  ip=bu(hV,alphabet_mode)
  if ip is None:
   ok=False;ip=b""
  if ip!=payload:
   ok=False
  if len(ip)!=data_bytes:
   ok=False
  fork=ip
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fG=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fG-wlit*(t+1)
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
 elements=[];element_bases=[];lr=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lr+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lr))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jP/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jP\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oF=((0,n,"base32",data_mode,n,8*len(jQ),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jR,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oA,len(jQ),len(so),oC,byte_pad,
  len(text),lt,oA,len(so),len(jJ),len(
  jJ),len(text),line_size,data_mode,len(jQ),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jR.encode()),tuple(jK.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jQ)),("data_bytes",data_bytes),("lines",
  oA),("encoded_chars",len(so)),("padding_count",oC),(
  "text_bytes",len(text)))
 return{"total":total,"header":jP,"preamble":jP,
  "payload":iq,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oF,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oC,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jP,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oC,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oC,"archive_pad_bytes":oC,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oA,len(so),oC,lt)
  ,"trailer_hex":(tuple(jJ),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jQ),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jQ),"main_block":len
  (jQ),"file_block":len(jQ),"archive_block_bytes":len(
  jQ)+len(jJ),"dir_offset":len(jQ),
  "dir_length":oA,"offsets":(len(jQ),),"header_bytes":
  jQ,"base32_text":text,"base32_data":payload,"base32_encoded":
  so}
_B16="0123456789ABCDEF"
ky="0123456789abcdef"
def eW(payload,alphabet_mode,io,container_mode):
 pairs=[_B16[b>>4]+_B16[b&15]for b in payload]
 if alphabet_mode=="lower":
  so="".join(p.lower()for p in pairs)
 elif alphabet_mode=="space":
  so=" ".join(pairs)
 elif alphabet_mode=="colon":
  so=":".join(pairs)
 elif alphabet_mode=="0x":
  so="".join("0x"+p for p in pairs)
 else:
  so="".join(pairs)
 raw=so.encode()
 return raw,len(raw),0
def bt(so,alphabet_mode):
 try:
  text=so.decode("ascii")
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
 alphabet=ky if alphabet_mode=="lower"else _B16
 if len(text)%2:
  return None
 if any(c not in alphabet for c in text):
  return None
 return bytes(int(text[i:i+2],16)for i in range(0,len(text),2))
def i8(seq,line_size=64,alphabet_mode="primary",io=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hd(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nq(v))if v else 0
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
  o0=(data_bits+7)//8;data_bytes=dict_bytes+o0
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(o0*8-data_bits)).to_bytes(o0,"big")if o0 else b""
  else:
   sym=bytes(o0)
  payload=dictionary+sym;byte_pad=o0*8-data_bits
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
  jR=(f"-----begin {member_name}-----")
  jK=(f"-----end {member_name}-----")
 else:
  jR=(f"-----BEGIN {member_name}-----")
  jK=(f"-----END {member_name}-----")
 jQ=jR.encode()+eol;jJ=jK.encode()+eol
 so,lt,oC=eW(payload,alphabet_mode,
  io,container_mode)
 if line_size:
  lines=[so[i:i+line_size]for i in range(0,len(so),line_size)]
 else:
  lines=[so]if so else[]
 oA=len(lines)
 q0=container_mode in("no_header_footer","header_footer_excluded")
 lO=b""if q0 else jQ
 lP=b""if q0 else jJ;body=b"".join(line+eol for line in lines)
 text=lO+body+lP
 split={"header":0 if q0 else 8*len(jR),"header_crlf":0 if
  q0 else 8*len(eol),"encoded_data_chars":8*lt,
  "padding_chars":8*oC,"encoded_line_crlfs":8*len(eol)*oA,
  "footer":0 if q0 else 8*len(jK),"footer_crlf":0 if
  q0 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iq=data_bits;jP=total-iq;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not q0:
   if not raw.startswith(jQ):
    ok=False
   raw=raw[len(jQ):]
   if not raw.endswith(jJ):
    ok=False
   raw=raw[:len(raw)-len(jJ)]if jJ else raw
  if not eol:
   hV=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=oA:
    ok=False
   hV=b"".join(rows)
  if hV!=so:
   ok=False
  ip=bt(hV,alphabet_mode)
  if ip is None:
   ok=False;ip=b""
  if ip!=payload:
   ok=False
  if len(ip)!=data_bytes:
   ok=False
  fork=ip
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fG=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fG-wlit*(t+1)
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
 elements=[];element_bases=[];lr=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lr+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lr))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jP/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jP\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oF=((0,n,"base16",data_mode,n,8*len(jQ),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jR,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oA,len(jQ),len(so),oC,byte_pad,
  len(text),lt,oA,len(so),len(jJ),len(
  jJ),len(text),line_size,data_mode,len(jQ),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jR.encode()),tuple(jK.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jQ)),("data_bytes",data_bytes),("lines",
  oA),("encoded_chars",len(so)),("padding_count",oC),(
  "text_bytes",len(text)))
 return{"total":total,"header":jP,"preamble":jP,
  "payload":iq,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oF,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oC,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jP,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oC,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oC,"archive_pad_bytes":oC,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oA,len(so),oC,lt)
  ,"trailer_hex":(tuple(jJ),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jQ),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jQ),"main_block":len
  (jQ),"file_block":len(jQ),"archive_block_bytes":len(
  jQ)+len(jJ),"dir_offset":len(jQ),
  "dir_length":oA,"offsets":(len(jQ),),"header_bytes":
  jQ,"base16_text":text,"base16_data":payload,"base16_encoded":
  so}
def e3(payload,alphabet_mode):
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
def e2(payload,alphabet_mode,io,container_mode):
 groups=e3(payload,alphabet_mode)
 if alphabet_mode=="space":
  so=b" ".join(groups)
 else:
  so=b"".join(groups)
 return so,len(so),0
def bz(so,alphabet_mode):
 try:
  text=so.decode("ascii")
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
   if e3(raw,"primary")[0].decode()!=group:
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
def je(seq,line_size=64,alphabet_mode="primary",io=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hd(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nq(v))if v else 0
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
  o0=(data_bits+7)//8;data_bytes=dict_bytes+o0
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(o0*8-data_bits)).to_bytes(o0,"big")if o0 else b""
  else:
   sym=bytes(o0)
  payload=dictionary+sym;byte_pad=o0*8-data_bits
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
  jR=(f"-----begin {member_name}-----")
  jK=(f"-----end {member_name}-----")
 else:
  jR=(f"-----BEGIN {member_name}-----")
  jK=(f"-----END {member_name}-----")
 if alphabet_mode=="adobe":
  jR="<~";jK="~>"
 jQ=jR.encode()+eol;jJ=jK.encode()+eol
 so,lt,oC=e2(payload,alphabet_mode,
  io,container_mode)
 if line_size:
  lines=[so[i:i+line_size]for i in range(0,len(so),line_size)]
 else:
  lines=[so]if so else[]
 oA=len(lines)
 q0=container_mode in("no_header_footer","header_footer_excluded")
 lO=b""if q0 else jQ
 lP=b""if q0 else jJ;body=b"".join(line+eol for line in lines)
 text=lO+body+lP
 split={"header":0 if q0 else 8*len(jR),"header_crlf":0 if
  q0 else 8*len(eol),"encoded_data_chars":8*lt,
  "padding_chars":8*oC,"encoded_line_crlfs":8*len(eol)*oA,
  "footer":0 if q0 else 8*len(jK),"footer_crlf":0 if
  q0 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iq=data_bits;jP=total-iq;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not q0:
   if not raw.startswith(jQ):
    ok=False
   raw=raw[len(jQ):]
   if not raw.endswith(jJ):
    ok=False
   raw=raw[:len(raw)-len(jJ)]if jJ else raw
  if not eol:
   hV=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=oA:
    ok=False
   hV=b"".join(rows)
  if hV!=so:
   ok=False
  ip=bz(hV,alphabet_mode)
  if ip is None:
   ok=False;ip=b""
  if ip!=payload:
   ok=False
  if len(ip)!=data_bytes:
   ok=False
  fork=ip
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fG=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fG-wlit*(t+1)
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
 elements=[];element_bases=[];lr=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lr+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lr))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jP/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jP\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oF=((0,n,"base85",data_mode,n,8*len(jQ),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jR,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oA,len(jQ),len(so),oC,byte_pad,
  len(text),lt,oA,len(so),len(jJ),len(
  jJ),len(text),line_size,data_mode,len(jQ),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jR.encode()),tuple(jK.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jQ)),("data_bytes",data_bytes),("lines",
  oA),("encoded_chars",len(so)),("padding_count",oC),(
  "text_bytes",len(text)))
 return{"total":total,"header":jP,"preamble":jP,
  "payload":iq,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oF,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oC,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jP,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oC,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oC,"archive_pad_bytes":oC,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oA,len(so),oC,lt)
  ,"trailer_hex":(tuple(jJ),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jQ),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jQ),"main_block":len
  (jQ),"file_block":len(jQ),"archive_block_bytes":len(
  jQ)+len(jJ),"dir_offset":len(jQ),
  "dir_length":oA,"offsets":(len(jQ),),"header_bytes":
  jQ,"base85_text":text,"base85_data":payload,"base85_encoded":
  so}
pu=("123456789ABCDEFGHJKLMNPQRSTUVWXYZ""abcdefghijkmnopqrstuvwxyz")
iL=("123456789abcdefghijkmnopqrstuvwxyz"
 "ABCDEFGHJKLMNPQRSTUVWXYZ")
iM=("rpshnaf39wBUDNEGHJKLM4PQRST7VWXYZ2bcde"
 "Cg65jkm8oFqi1tuvAxyz")
def dl(alphabet_mode):
 if alphabet_mode=="flickr":
  return iL
 if alphabet_mode=="ripple":
  return iM
 return pu
def eZ(payload,alphabet_mode,io,container_mode):
 alpha=dl(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,58);digits.append(alpha[rem])
 kl="".join(reversed(digits));so=alpha[0]*zeros+kl
 if alphabet_mode=="space":
  groups=[so[i:i+8]for i in range(0,len(so),8)];so=" ".join(groups)
 raw=so.encode()
 return raw,len(raw)-zeros,zeros
def bw(so,alphabet_mode):
 try:
  text=so.decode("ascii")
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
 alpha=dl(alphabet_mode)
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
def jb(seq,line_size=64,alphabet_mode="primary",io=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hd(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nq(v))if v else 0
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
  o0=(data_bits+7)//8;data_bytes=dict_bytes+o0
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(o0*8-data_bits)).to_bytes(o0,"big")if o0 else b""
  else:
   sym=bytes(o0)
  payload=dictionary+sym;byte_pad=o0*8-data_bits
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
  jR=(f"-----begin {member_name}-----")
  jK=(f"-----end {member_name}-----")
 else:
  jR=(f"-----BEGIN {member_name}-----")
  jK=(f"-----END {member_name}-----")
 jQ=jR.encode()+eol;jJ=jK.encode()+eol
 so,lt,oC=eZ(payload,alphabet_mode,
  io,container_mode)
 if line_size:
  lines=[so[i:i+line_size]for i in range(0,len(so),line_size)]
 else:
  lines=[so]if so else[]
 oA=len(lines)
 q0=container_mode in("no_header_footer","header_footer_excluded")
 lO=b""if q0 else jQ
 lP=b""if q0 else jJ;body=b"".join(line+eol for line in lines)
 text=lO+body+lP
 split={"header":0 if q0 else 8*len(jR),"header_crlf":0 if
  q0 else 8*len(eol),"encoded_data_chars":8*lt,
  "padding_chars":8*oC,"encoded_line_crlfs":8*len(eol)*oA,
  "footer":0 if q0 else 8*len(jK),"footer_crlf":0 if
  q0 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iq=data_bits;jP=total-iq;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not q0:
   if not raw.startswith(jQ):
    ok=False
   raw=raw[len(jQ):]
   if not raw.endswith(jJ):
    ok=False
   raw=raw[:len(raw)-len(jJ)]if jJ else raw
  if not eol:
   hV=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=oA:
    ok=False
   hV=b"".join(rows)
  if hV!=so:
   ok=False
  ip=bw(hV,alphabet_mode)
  if ip is None:
   ok=False;ip=b""
  if ip!=payload:
   ok=False
  if len(ip)!=data_bytes:
   ok=False
  fork=ip
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fG=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fG-wlit*(t+1)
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
 elements=[];element_bases=[];lr=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lr+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lr))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jP/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jP\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oF=((0,n,"base58",data_mode,n,8*len(jQ),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jR,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oA,len(jQ),len(so),oC,byte_pad,
  len(text),lt,oA,len(so),len(jJ),len(
  jJ),len(text),line_size,data_mode,len(jQ),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jR.encode()),tuple(jK.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jQ)),("data_bytes",data_bytes),("lines",
  oA),("encoded_chars",len(so)),("padding_count",oC),(
  "text_bytes",len(text)))
 return{"total":total,"header":jP,"preamble":jP,
  "payload":iq,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oF,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oC,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jP,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oC,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oC,"archive_pad_bytes":oC,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oA,len(so),oC,lt)
  ,"trailer_hex":(tuple(jJ),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jQ),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jQ),"main_block":len
  (jQ),"file_block":len(jQ),"archive_block_bytes":len(
  jQ)+len(jJ),"dir_offset":len(jQ),
  "dir_length":oA,"offsets":(len(jQ),),"header_bytes":
  jQ,"base58_text":text,"base58_data":payload,"base58_encoded":
  so}
gT=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz")
kB=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789")
kA=("abcdefghijklmnopqrstuvwxyz"
 "ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789")
def dm(alphabet_mode):
 if alphabet_mode=="upper":
  return kB
 if alphabet_mode=="lower":
  return kA
 return gT
def e0(payload,alphabet_mode,io,container_mode):
 alpha=dm(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,62);digits.append(alpha[rem])
 kl="".join(reversed(digits));so=alpha[0]*zeros+kl
 if alphabet_mode=="space":
  groups=[so[i:i+8]for i in range(0,len(so),8)];so=" ".join(groups)
 raw=so.encode()
 return raw,len(raw)-zeros,zeros
def bx(so,alphabet_mode):
 try:
  text=so.decode("ascii")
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
 alpha=dm(alphabet_mode)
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
def jc(seq,line_size=64,alphabet_mode="primary",io=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hd(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nq(v))if v else 0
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
  o0=(data_bits+7)//8;data_bytes=dict_bytes+o0
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(o0*8-data_bits)).to_bytes(o0,"big")if o0 else b""
  else:
   sym=bytes(o0)
  payload=dictionary+sym;byte_pad=o0*8-data_bits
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
  jR=(f"-----begin {member_name}-----")
  jK=(f"-----end {member_name}-----")
 else:
  jR=(f"-----BEGIN {member_name}-----")
  jK=(f"-----END {member_name}-----")
 jQ=jR.encode()+eol;jJ=jK.encode()+eol
 so,lt,oC=e0(payload,alphabet_mode,
  io,container_mode)
 if line_size:
  lines=[so[i:i+line_size]for i in range(0,len(so),line_size)]
 else:
  lines=[so]if so else[]
 oA=len(lines)
 q0=container_mode in("no_header_footer","header_footer_excluded")
 lO=b""if q0 else jQ
 lP=b""if q0 else jJ;body=b"".join(line+eol for line in lines)
 text=lO+body+lP
 split={"header":0 if q0 else 8*len(jR),"header_crlf":0 if
  q0 else 8*len(eol),"encoded_data_chars":8*lt,
  "padding_chars":8*oC,"encoded_line_crlfs":8*len(eol)*oA,
  "footer":0 if q0 else 8*len(jK),"footer_crlf":0 if
  q0 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iq=data_bits;jP=total-iq;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not q0:
   if not raw.startswith(jQ):
    ok=False
   raw=raw[len(jQ):]
   if not raw.endswith(jJ):
    ok=False
   raw=raw[:len(raw)-len(jJ)]if jJ else raw
  if not eol:
   hV=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=oA:
    ok=False
   hV=b"".join(rows)
  if hV!=so:
   ok=False
  ip=bx(hV,alphabet_mode)
  if ip is None:
   ok=False;ip=b""
  if ip!=payload:
   ok=False
  if len(ip)!=data_bytes:
   ok=False
  fork=ip
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fG=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fG-wlit*(t+1)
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
 elements=[];element_bases=[];lr=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lr+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lr))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jP/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jP\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oF=((0,n,"base62",data_mode,n,8*len(jQ),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jR,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oA,len(jQ),len(so),oC,byte_pad,
  len(text),lt,oA,len(so),len(jJ),len(
  jJ),len(text),line_size,data_mode,len(jQ),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jR.encode()),tuple(jK.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jQ)),("data_bytes",data_bytes),("lines",
  oA),("encoded_chars",len(so)),("padding_count",oC),(
  "text_bytes",len(text)))
 return{"total":total,"header":jP,"preamble":jP,
  "payload":iq,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oF,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oC,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jP,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oC,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oC,"archive_pad_bytes":oC,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oA,len(so),oC,lt)
  ,"trailer_hex":(tuple(jJ),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jQ),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jQ),"main_block":len
  (jQ),"file_block":len(jQ),"archive_block_bytes":len(
  jQ)+len(jJ),"dir_offset":len(jQ),
  "dir_length":oA,"offsets":(len(jQ),),"header_bytes":
  jQ,"base62_text":text,"base62_data":payload,"base62_encoded":
  so}
kz=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"" $%*+-./:")
def eY(payload,alphabet_mode,io,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 chars=[];i=0
 while i+1<len(data):
  value=data[i]*256+data[i+1];digits=[value%45,(value//45)%45,value//2025]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(kz[d]for d in digits);i+=2
 lQ=len(chars);iz=0
 if i<len(data):
  digits=[data[i]%45,data[i]//45]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(kz[d]for d in digits);iz=2
 so="".join(chars)
 if alphabet_mode=="space":
  groups=[so[j:j+8]for j in range(0,len(so),8)];so=" ".join(groups)
  if groups:
   lQ+=len(groups)-1
 raw=so.encode()
 return raw,lQ,iz
def bv(so,alphabet_mode):
 try:
  text=so.decode("ascii")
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
 if any(c not in kz for c in text):
  return None
 if len(text)%3==1:
  return None
 idx=[kz.index(c)for c in text];raw=bytearray()
 qr=len(idx)-(2 if len(idx)%3==2 else 0)
 for j in range(0,qr,3):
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
def ja(seq,line_size=64,alphabet_mode="primary",io=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hd(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nq(v))if v else 0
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
  o0=(data_bits+7)//8;data_bytes=dict_bytes+o0
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(o0*8-data_bits)).to_bytes(o0,"big")if o0 else b""
  else:
   sym=bytes(o0)
  payload=dictionary+sym;byte_pad=o0*8-data_bits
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
  jR=(f"-----begin {member_name}-----")
  jK=(f"-----end {member_name}-----")
 else:
  jR=(f"-----BEGIN {member_name}-----")
  jK=(f"-----END {member_name}-----")
 jQ=jR.encode()+eol;jJ=jK.encode()+eol
 so,lt,oC=eY(payload,alphabet_mode,
  io,container_mode)
 if line_size:
  lines=[so[i:i+line_size]for i in range(0,len(so),line_size)]
 else:
  lines=[so]if so else[]
 oA=len(lines)
 q0=container_mode in("no_header_footer","header_footer_excluded")
 lO=b""if q0 else jQ
 lP=b""if q0 else jJ;body=b"".join(line+eol for line in lines)
 text=lO+body+lP
 split={"header":0 if q0 else 8*len(jR),"header_crlf":0 if
  q0 else 8*len(eol),"full_pair_chars":8*lt,
  "final_single_byte_chars":8*oC,"encoded_line_crlfs":8*len(eol)*
  oA,"footer":0 if q0 else 8*len(jK),"footer_crlf":
  0 if q0 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iq=data_bits;jP=total-iq;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not q0:
   if not raw.startswith(jQ):
    ok=False
   raw=raw[len(jQ):]
   if not raw.endswith(jJ):
    ok=False
   raw=raw[:len(raw)-len(jJ)]if jJ else raw
  if not eol:
   hV=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=oA:
    ok=False
   hV=b"".join(rows)
  if hV!=so:
   ok=False
  ip=bv(hV,alphabet_mode)
  if ip is None:
   ok=False;ip=b""
  if ip!=payload:
   ok=False
  if len(ip)!=data_bytes:
   ok=False
  fork=ip
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fG=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fG-wlit*(t+1)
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
 elements=[];element_bases=[];lr=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lr+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lr))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jP/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jP\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oF=((0,n,"base45",data_mode,n,8*len(jQ),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jR,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oA,len(jQ),len(so),oC,byte_pad,
  len(text),lt,oA,so.count(b" "),len(jJ),len
  (jJ),len(text),line_size,data_mode,len(jQ),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jR.encode()),tuple(jK.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jQ)),("data_bytes",data_bytes),("lines",
  oA),("encoded_chars",len(so)),("final_single_byte_chars",
  oC),("space_chars",so.count(b" ")),("text_bytes",len(text))
  )
 return{"total":total,"header":jP,"preamble":jP,
  "payload":iq,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oF,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oC,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jP,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oC,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oC,"archive_pad_bytes":oC,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oA,len(so),oC,lt)
  ,"trailer_hex":(tuple(jJ),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jQ),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jQ),"main_block":len
  (jQ),"file_block":len(jQ),"archive_block_bytes":len(
  jQ)+len(jJ),"dir_offset":len(jQ),
  "dir_length":oA,"offsets":(len(jQ),),"header_bytes":
  jQ,"base45_text":text,"space_chars":so.count(b" "),
  "base45_data":payload,"base45_encoded":so}
kF=("0123456789abcdefghijklmnopqrstu"
 "vwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ"".-:+=^!/*?&<>()[]{}@%$#")
def i2(payload,alphabet_mode,io,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 oC=(-len(data))%4;padded=data+bytes(oC);chars=[]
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
  chars.extend(kF[d]for d in digits)
 so="".join(chars)
 if alphabet_mode=="space":
  groups=[so[j:j+8]for j in range(0,len(so),8)];so=" ".join(groups)
 raw=so.encode()
 return raw,len(raw),oC
def b7(so,alphabet_mode):
 try:
  text=so.decode("ascii")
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
 if any(c not in kF for c in text):
  return None
 if len(text)%5!=0:
  return None
 idx=[kF.index(c)for c in text];raw=bytearray()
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
def rS(seq,line_size=64,alphabet_mode="primary",io=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hd(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nq(v))if v else 0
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
  o0=(data_bits+7)//8;data_bytes=dict_bytes+o0
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(o0*8-data_bits)).to_bytes(o0,"big")if o0 else b""
  else:
   sym=bytes(o0)
  payload=dictionary+sym;byte_pad=o0*8-data_bits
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
  jR=(f"-----begin {member_name}-----")
  jK=(f"-----end {member_name}-----")
 else:
  jR=(f"-----BEGIN {member_name}-----")
  jK=(f"-----END {member_name}-----")
 jQ=jR.encode()+eol;jJ=jK.encode()+eol
 so,lt,oC=i2(payload,alphabet_mode,
  io,container_mode)
 if line_size:
  lines=[so[i:i+line_size]for i in range(0,len(so),line_size)]
 else:
  lines=[so]if so else[]
 oA=len(lines)
 q0=container_mode in("no_header_footer","header_footer_excluded")
 lO=b""if q0 else jQ
 lP=b""if q0 else jJ;body=b"".join(line+eol for line in lines)
 text=lO+body+lP
 split={"header":0 if q0 else 8*len(jR),"header_crlf":0 if
  q0 else 8*len(eol),"encoded_chars":8*lt,
  "encoded_line_crlfs":8*len(eol)*oA,"footer":0 if q0 else 8
  *len(jK),"footer_crlf":0 if q0 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iq=data_bits;jP=total-iq;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not q0:
   if not raw.startswith(jQ):
    ok=False
   raw=raw[len(jQ):]
   if not raw.endswith(jJ):
    ok=False
   raw=raw[:len(raw)-len(jJ)]if jJ else raw
  if not eol:
   hV=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=oA:
    ok=False
   hV=b"".join(rows)
  if hV!=so:
   ok=False
  ip=b7(hV,alphabet_mode)
  if ip is None:
   ok=False;ip=b""
  lC=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(ip)<lC:
   ok=False
  if any(ip[lC:]):
   ok=False
  ip=ip[:lC]
  if alphabet_mode=="check":
   if len(ip)<4:
    ok=False;ip=b""
   else:
    body,chk=(ip[:-4],ip[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    ip=body
  if ip!=payload:
   ok=False
  if len(ip)!=data_bytes:
   ok=False
  fork=ip
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fG=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fG-wlit*(t+1)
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
 elements=[];element_bases=[];lr=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lr+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lr))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jP/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jP\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oF=((0,n,"z85",data_mode,n,8*len(jQ),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jR,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oA,len(jQ),len(so),oC,byte_pad,
  len(text),lt,oA,so.count(b" "),len(jJ),len
  (jJ),len(text),line_size,data_mode,len(jQ),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jR.encode()),tuple(jK.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jQ)),("data_bytes",data_bytes),("lines",
  oA),("encoded_chars",len(so)),("zero_pad_bytes",oC),
  ("space_chars",so.count(b" ")),("text_bytes",len(text)))
 return{"total":total,"header":jP,"preamble":jP,
  "payload":iq,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oF,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oC,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jP,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oC,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oC,"archive_pad_bytes":oC,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oA,len(so),oC,lt)
  ,"trailer_hex":(tuple(jJ),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jQ),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jQ),"main_block":len
  (jQ),"file_block":len(jQ),"archive_block_bytes":len(
  jQ)+len(jJ),"dir_offset":len(jQ),
  "dir_length":oA,"offsets":(len(jQ),),"header_bytes":
  jQ,"z85_text":text,"space_chars":so.count(b" "),
  "z85_data":payload,"z85_encoded":so}
fM=("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789!#$%&()*+,./:;<=>?""@[]^_`{|}~\"")
def fP(mode):
 if mode=="rev_alpha":
  return fM[::-1]
 return fM
def cg(data,mode):
 alpha=fP(mode);b=0;n=0;c13=0;c14=0;pairs=0;chars=[]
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
def e4(payload,alphabet_mode,io,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 so,stats=cg(data,alphabet_mode)
 if alphabet_mode=="space":
  groups=[so[j:j+8]for j in range(0,len(so),8)];so=" ".join(groups)
 raw=so.encode()
 return raw,len(raw),stats
def bA(so,alphabet_mode):
 try:
  text=so.decode("ascii")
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
 alpha=fP(alphabet_mode)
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
 back=bytes(raw);again,_stats=cg(back,alphabet_mode)
 if again!=text:
  return None
 return back
def jf(seq,line_size=64,alphabet_mode="primary",io=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hd(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nq(v))if v else 0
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
  o0=(data_bits+7)//8;data_bytes=dict_bytes+o0
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(o0*8-data_bits)).to_bytes(o0,"big")if o0 else b""
  else:
   sym=bytes(o0)
  payload=dictionary+sym;byte_pad=o0*8-data_bits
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
  jR=(f"-----begin {member_name}-----")
  jK=(f"-----end {member_name}-----")
 else:
  jR=(f"-----BEGIN {member_name}-----")
  jK=(f"-----END {member_name}-----")
 jQ=jR.encode()+eol;jJ=jK.encode()+eol
 so,lt,stats=e4(payload,alphabet_mode,
  io,container_mode)
 (r6,r7,pair_count,final_n,final_b,oC)=stats
 if line_size:
  lines=[so[i:i+line_size]for i in range(0,len(so),line_size)]
 else:
  lines=[so]if so else[]
 oA=len(lines)
 q0=container_mode in("no_header_footer","header_footer_excluded")
 lO=b""if q0 else jQ
 lP=b""if q0 else jJ;body=b"".join(line+eol for line in lines)
 text=lO+body+lP
 split={"header":0 if q0 else 8*len(jR),"header_crlf":0 if
  q0 else 8*len(eol),"encoded_chars":8*lt,
  "encoded_line_crlfs":8*len(eol)*oA,"footer":0 if q0 else 8
  *len(jK),"footer_crlf":0 if q0 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iq=data_bits;jP=total-iq;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not q0:
   if not raw.startswith(jQ):
    ok=False
   raw=raw[len(jQ):]
   if not raw.endswith(jJ):
    ok=False
   raw=raw[:len(raw)-len(jJ)]if jJ else raw
  if not eol:
   hV=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=oA:
    ok=False
   hV=b"".join(rows)
  if hV!=so:
   ok=False
  ip=bA(hV,alphabet_mode)
  if ip is None:
   ok=False;ip=b""
  lC=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(ip)!=lC:
   ok=False
  if alphabet_mode=="check":
   if len(ip)<4:
    ok=False;ip=b""
   else:
    body,chk=(ip[:-4],ip[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    ip=body
  if ip!=payload:
   ok=False
  if len(ip)!=data_bytes:
   ok=False
  fork=ip
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fG=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fG-wlit*(t+1)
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
 elements=[];element_bases=[];lr=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lr+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lr))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jP/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jP\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oF=((0,n,"base91",data_mode,n,8*len(jQ),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jR,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oA,len(jQ),len(so),oC,byte_pad,
  len(text),lt,oA,so.count(b" "),len(jJ),len
  (jJ),len(text),line_size,data_mode,len(jQ),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jR.encode()),tuple(jK.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jQ)),("data_bytes",data_bytes),("lines",
  oA),("encoded_chars",len(so)),("final_flush_chars",
  oC),("space_chars",so.count(b" ")),("text_bytes",len(text))
  ,("chunk13_count",r6),("chunk14_count",r7),("pair_count",
  pair_count),("final_n",final_n),("final_b",final_b))
 return{"total":total,"header":jP,"preamble":jP,
  "payload":iq,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oF,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oC,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jP,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oC,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oC,"archive_pad_bytes":oC,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oA,len(so),oC,lt)
  ,"trailer_hex":(tuple(jJ),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jQ),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jQ),"main_block":len
  (jQ),"file_block":len(jQ),"archive_block_bytes":len(
  jQ)+len(jJ),"dir_offset":len(jQ),
  "dir_length":oA,"offsets":(len(jQ),),"header_bytes":
  jQ,"base91_text":text,"space_chars":so.count(b" "),
  "base91_data":payload,"base91_encoded":so}
def iY(data,i,cur,limit,mode):
 b=data[i]
 if b in(32,9):
  if mode=="escape_ws"or i==len(data)-1:
   return 3
  nxt=iY(data,i+1,cur+1,limit,mode)
  return 3 if cur+1+nxt>limit else 1
 if(33<=b<=60 or 62<=b<=126)and not(mode=="escape_dot_dash"and b in(46,45
  )):
  return 1
 return 3
def ne(data,i,cur,limit,mode):
 b=data[i];ln=iY(data,i,cur,limit,mode)
 if ln==1:
  kind="litws"if b in(32,9)else"literal"
  return bytes([b]),kind
 fmt="=%02x"if mode=="lower_hex"else"=%02X";kind="escws"if b in(32,9)else"escaped"
 return(fmt%b).encode(),kind
def fd(data,mode,line_size,eol):
 limit=line_size-1 if line_size else 10**9;lines=[];cur=bytearray()
 counts={"literal":0,"escaped":0,"litws":0,"escws":0}
 for i in range(len(data)):
  while True:
   tok,kind=ne(data,i,len(cur),limit,mode)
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
def kU(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return fd(data,alphabet_mode,line_size,eol)
def ec(body,mode,line_size,eol,oa):
 if not body:
  return b""if not oa else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(oa):
   return None
  p4=[]
  for j,row in enumerate(rows):
   if line_size and len(row)>line_size:
    return None
   if j<len(rows)-1:
    if not row.endswith(b"="):
     return None
    sc=row[:-1]
   else:
    sc=row
   if sc[-1:]in(b" ",b"\t"):
    return None
   p4.append(sc)
 else:
  p4=[];pos=0
  for j,ln in enumerate(oa):
   sc=body[pos:pos+ln]
   if len(sc)!=ln:
    return None
   pos+=ln
   if j<len(oa)-1:
    if body[pos:pos+1]!=b"=":
     return None
    pos+=1
   if sc[-1:]in(b" ",b"\t"):
    return None
   p4.append(sc)
  if pos!=len(body):
   return None
 if[len(c)for c in p4]!=oa:
  return None
 text=b"".join(p4)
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
 back=bytes(out);again,_c,_s,_l=fd(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def s8(seq,line_size=76,alphabet_mode="primary",io=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hd(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nq(v))if v else 0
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
  o0=(data_bits+7)//8;data_bytes=dict_bytes+o0
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(o0*8-data_bits)).to_bytes(o0,"big")if o0 else b""
  else:
   sym=bytes(o0)
  payload=dictionary+sym;byte_pad=o0*8-data_bits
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
  jR=(f"-----begin {member_name}-----")
  jK=(f"-----end {member_name}-----")
 else:
  jR=(f"-----BEGIN {member_name}-----")
  jK=(f"-----END {member_name}-----")
 jQ=jR.encode()+eol;jJ=jK.encode()+eol
 so,lt,stats,lines=kU(payload,alphabet_mode,
  line_size,eol)
 (oc,nQ,jX,jA,oC,kK,
  max_line_len,mean_line_len)=stats
 oA=len(lines)
 q0=container_mode in("no_header_footer","header_footer_excluded")
 lO=b""if q0 else jQ
 lP=b""if q0 else jJ;body=so+(eol if lines else b"")
 text=lO+body+lP
 split={"header":0 if q0 else 8*len(jR),"header_crlf":0 if
  q0 else 8*len(eol),"literal_chars":8*oc,"escaped_triplets"
  :24*nQ,"literal_space_tab":8*jX,"escaped_space_tab":24*
  jA,"soft_breaks":8*oC,"soft_break_crlfs":8*len(eol)*
  oC,"final_crlf":8*len(eol)if lines else 0,"footer":0 if q0
  else 8*len(jK),"footer_crlf":0 if q0 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iq=data_bits;jP=total-iq;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not q0:
   if not raw.startswith(jQ):
    ok=False
   raw=raw[len(jQ):]
   if not raw.endswith(jJ):
    ok=False
   raw=raw[:len(raw)-len(jJ)]if jJ else raw
  hV=raw
  if hV!=body:
   ok=False
  ip=ec(hV,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if ip is None:
   ok=False;ip=b""
  lC=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(ip)!=lC:
   ok=False
  if alphabet_mode=="check":
   if len(ip)<4:
    ok=False;ip=b""
   else:
    body,chk=(ip[:-4],ip[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    ip=body
  if ip!=payload:
   ok=False
  if len(ip)!=data_bytes:
   ok=False
  fork=ip
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fG=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fG-wlit*(t+1)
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
 elements=[];element_bases=[];lr=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lr+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lr))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jP/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jP\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oF=((0,n,"qp",data_mode,n,8*len(jQ),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jR,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oA,len(jQ),lt,oC,byte_pad,len
  (text),lt,oA,jX,len(jJ),len(
  jJ),len(text),line_size,data_mode,len(jQ),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jR.encode()),tuple(jK.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jQ)),("data_bytes",data_bytes),("lines",
  oA),("encoded_chars",lt),("soft_breaks",oC),(
  "literal_space_tab",jX),("text_bytes",len(text)),(
  "literal_count",oc),("escaped_count",nQ),(
  "escaped_space_tab",jA),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":jP,"preamble":jP,
  "payload":iq,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oF,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oC,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jP,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oC,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oC,"archive_pad_bytes":oC,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oA,lt,oC,lt),
  "trailer_hex":(tuple(jJ),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jQ),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jQ),"main_block":len
  (jQ),"file_block":len(jQ),"archive_block_bytes":len(
  jQ)+len(jJ),"dir_offset":len(jQ),
  "dir_length":oA,"offsets":(len(jQ),),"header_bytes":
  jQ,"qp_text":text,"space_chars":jX,"qp_data":payload,
  "qp_encoded":so}
kD=set(b"ABCDEFGHIJKLMNOPQRSTUVWXYZ"b"abcdefghijklmnopqrstuvwxyz"
 b"0123456789-._~")
px=set(b"!$&'()*+,;=")
def g7(byte,mode):
 if mode=="escape_tilde"and byte==126:
  return False
 if byte in kD:
  return True
 if mode=="subdelims"and byte in px:
  return True
 if mode=="path"and byte in(47,58):
  return True
 return False
def kT(byte,mode):
 if mode=="form_plus"and byte==32:
  return b"+","plus"
 if g7(byte,mode):
  return bytes([byte]),"literal"
 fmt="%%%02x"if mode=="lower_hex"else"%%%02X"
 return(fmt%byte).encode(),"escaped"
def eb(data,mode,line_size,eol):
 lines=[];cur=bytearray();counts={"literal":0,"escaped":0,"space":0,"plus":0}
 for byte in data:
  tok,kind=kT(byte,mode)
  if line_size and cur and len(cur)+len(tok)>line_size:
   lines.append(bytes(cur));cur=bytearray()
  cur+=tok;counts[kind]+=1
  if kind=="plus":
   counts["literal"]+=1
  if byte==32:
   counts["space"]+=1
 if cur:
  lines.append(bytes(cur))
 oC=len(lines)-1 if lines else 0;body=eol.join(lines)
 encoded_chars=sum(len(r)for r in lines);phys=[len(r)for r in lines]
 stats=(counts["literal"],counts["escaped"],counts["space"],counts["plus"
  ],oC,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def iX(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return eb(data,alphabet_mode,line_size,eol)
def du(body,mode,line_size,eol,oa):
 if not body:
  return b""if not oa else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(oa):
   return None
  p4=rows
 else:
  p4=[];pos=0
  for ln in oa:
   sc=body[pos:pos+ln]
   if len(sc)!=ln:
    return None
   pos+=ln;p4.append(sc)
  if pos!=len(body):
   return None
 if[len(c)for c in p4]!=oa:
  return None
 for row in p4:
  if line_size and len(row)>line_size:
   return None
  if row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(p4)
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
  elif g7(c,mode):
   out.append(c);i+=1
  else:
   return None
 back=bytes(out);again,_c,_s,_l=eb(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def rc(seq,line_size=64,alphabet_mode="primary",io=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hd(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nq(v))if v else 0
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
  o0=(data_bits+7)//8;data_bytes=dict_bytes+o0
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(o0*8-data_bits)).to_bytes(o0,"big")if o0 else b""
  else:
   sym=bytes(o0)
  payload=dictionary+sym;byte_pad=o0*8-data_bits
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
  jR=(f"-----begin {member_name}-----")
  jK=(f"-----end {member_name}-----")
 else:
  jR=(f"-----BEGIN {member_name}-----")
  jK=(f"-----END {member_name}-----")
 jQ=jR.encode()+eol;jJ=jK.encode()+eol
 so,lt,stats,lines=iX(payload,alphabet_mode,
  line_size,eol)
 (oc,nQ,jX,jA,oC,kK,
  max_line_len,mean_line_len)=stats
 oA=len(lines)
 q0=container_mode in("no_header_footer","header_footer_excluded")
 lO=b""if q0 else jQ
 lP=b""if q0 else jJ;body=so+(eol if lines else b"")
 text=lO+body+lP
 split={"header":0 if q0 else 8*len(jR),"header_crlf":0 if
  q0 else 8*len(eol),"literal_chars":8*oc,"percent_triplets"
  :24*nQ,"line_crlfs":8*len(eol)*oC,"final_crlf":8*len(eol)
  if lines else 0,"footer":0 if q0 else 8*len(jK),
  "footer_crlf":0 if q0 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iq=data_bits;jP=total-iq;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not q0:
   if not raw.startswith(jQ):
    ok=False
   raw=raw[len(jQ):]
   if not raw.endswith(jJ):
    ok=False
   raw=raw[:len(raw)-len(jJ)]if jJ else raw
  hV=raw
  if hV!=body:
   ok=False
  ip=du(hV,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if ip is None:
   ok=False;ip=b""
  lC=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(ip)!=lC:
   ok=False
  if alphabet_mode=="check":
   if len(ip)<4:
    ok=False;ip=b""
   else:
    body,chk=(ip[:-4],ip[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    ip=body
  if ip!=payload:
   ok=False
  if len(ip)!=data_bytes:
   ok=False
  fork=ip
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fG=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fG-wlit*(t+1)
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
 elements=[];element_bases=[];lr=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lr+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lr))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jP/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jP\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oF=((0,n,"pct",data_mode,n,8*len(jQ),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jR,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oA,len(jQ),lt,oC,byte_pad,len
  (text),lt,oA,jX,len(jJ),len(
  jJ),len(text),line_size,data_mode,len(jQ),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jR.encode()),tuple(jK.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jQ)),("data_bytes",data_bytes),("lines",
  oA),("encoded_chars",lt),("line_breaks",oC),(
  "space_count",jX),("text_bytes",len(text)),("literal_count",
  oc),("escaped_count",nQ),("plus_count",jA),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len))
 return{"total":total,"header":jP,"preamble":jP,
  "payload":iq,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oF,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oC,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jP,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oC,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oC,"archive_pad_bytes":oC,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oA,lt,oC,lt),
  "trailer_hex":(tuple(jJ),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jQ),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jQ),"main_block":len
  (jQ),"file_block":len(jQ),"archive_block_bytes":len(
  jQ)+len(jJ),"dir_offset":len(jQ),
  "dir_length":oA,"offsets":(len(jQ),),"header_bytes":
  jQ,"pct_text":text,"space_chars":jX,"pct_data":
  payload,"pct_encoded":so}
def ha(mode):
 if mode=="offset0200":
  return 0x200
 if mode=="basic":
  return 0
 return 0x100
def g9(data,mode):
 offset=ha(mode)
 return"".join(chr(offset+byte)for byte in data)
def fc(data,mode):
 mapped=g9(data,mode)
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
def dv(data,mode,line_size,eol):
 raw=fc(data,mode);mapped=g9(data,mode)
 basic=sum(1 for ch in mapped if ord(ch)<128);q2=len(mapped)-basic
 sB=raw.count(b"-");hX=raw.find(b"-")
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 oC=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(basic,q2,sB,hX,oC,encoded_chars,max(
  phys)if phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def g8(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dv(data,alphabet_mode,line_size,eol)
def cI(body,mode,line_size,eol,oa):
 if not body:
  return b""if not oa else None
 p4=[];pos=0
 for idx,ln in enumerate(oa):
  sc=body[pos:pos+ln]
  if len(sc)!=ln:
   return None
  pos+=ln;p4.append(sc)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in p4:
  if line_size and len(row)>line_size:
   return None
  if mode!="basic"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(p4)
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
 offset=ha(mode);out=bytearray()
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
def oI(seq,line_size=64,alphabet_mode="primary",io=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hd(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nq(v))if v else 0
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
  o0=(data_bits+7)//8;data_bytes=dict_bytes+o0
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(o0*8-data_bits)).to_bytes(o0,"big")if o0 else b""
  else:
   sym=bytes(o0)
  payload=dictionary+sym;byte_pad=o0*8-data_bits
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
  jR=(f"-----begin {member_name}-----")
  jK=(f"-----end {member_name}-----")
 else:
  jR=(f"-----BEGIN {member_name}-----")
  jK=(f"-----END {member_name}-----")
 jQ=jR.encode()+eol;jJ=jK.encode()+eol
 so,lt,stats,lines=g8(payload,alphabet_mode,
  line_size,eol)
 (oc,nQ,jX,jA,oC,kK,
  max_line_len,mean_line_len)=stats
 oA=len(lines)
 q0=container_mode in("no_header_footer","header_footer_excluded")
 lO=b""if q0 else jQ
 lP=b""if q0 else jJ;body=so+(eol if lines else b"")
 text=lO+body+lP
 split={"header":0 if q0 else 8*len(jR),"header_crlf":0 if
  q0 else 8*len(eol),"punycode_body_chars":8*(lt-
  jX),"delimiter_hyphens":8*jX,"line_crlfs":8*len(eol)*
  oC,"final_crlf":8*len(eol)if lines else 0,"footer":0 if q0
  else 8*len(jK),"footer_crlf":0 if q0 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iq=data_bits;jP=total-iq;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not q0:
   if not raw.startswith(jQ):
    ok=False
   raw=raw[len(jQ):]
   if not raw.endswith(jJ):
    ok=False
   raw=raw[:len(raw)-len(jJ)]if jJ else raw
  hV=raw
  if hV!=body:
   ok=False
  ip=cI(hV,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if ip is None:
   ok=False;ip=b""
  lC=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(ip)!=lC:
   ok=False
  if alphabet_mode=="check":
   if len(ip)<4:
    ok=False;ip=b""
   else:
    body,chk=(ip[:-4],ip[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    ip=body
  if ip!=payload:
   ok=False
  if len(ip)!=data_bytes:
   ok=False
  fork=ip
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fG=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fG-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lr=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lr+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lr))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jP/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jP\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oF=((0,n,"puny",data_mode,n,8*len(jQ),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jR,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oA,len(jQ),lt,oC,byte_pad,len
  (text),lt,oA,jX,len(jJ),len(
  jJ),len(text),line_size,data_mode,len(jQ),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jR.encode()),tuple(jK.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jQ)),("data_bytes",data_bytes),("lines",
  oA),("encoded_chars",lt),("line_breaks",oC),(
  "delimiter_hyphens",jX),("text_bytes",len(text)),(
  "basic_count",oc),("nonbasic_count",nQ),(
  "first_hyphen_pos",jA),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":jP,"preamble":jP,
  "payload":iq,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oF,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oC,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jP,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oC,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oC,"archive_pad_bytes":oC,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oA,lt,oC,lt),
  "trailer_hex":(tuple(jJ),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jQ),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jQ),"main_block":len
  (jQ),"file_block":len(jQ),"archive_block_bytes":len(
  jQ)+len(jJ),"dir_offset":len(jQ),
  "dir_length":oA,"offsets":(len(jQ),),"header_bytes":
  jQ,"puny_text":text,"hyphen_chars":jX,"puny_data":
  payload,"puny_encoded":so}
def hn(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("basic","optional"):
  return 0
 return 0x100
def hm(data,mode):
 offset=hn(mode)
 return"".join(chr(offset+byte)for byte in data)
rX=set("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789'(),-./:? \t\r\n")
def hj(ch,mode):
 if mode=="optional":
  return ch in rX
 return ch.encode("utf-7")==ch.encode("ascii","ignore")and ord(ch)<128
def hl(mapped):
 import base64 as _b64;out=bytearray();i=0
 while i<len(mapped):
  ch=mapped[i]
  if ch=="+":
   out+=b"+-";i+=1
  elif ch in rX:
   out+=ch.encode();i+=1
  else:
   j=i
   while j<len(mapped)and mapped[j]not in rX and mapped[j]!="+":
    j+=1
   raw=mapped[i:j].encode("utf-16-be")
   out+=b"+"+_b64.b64encode(raw).rstrip(b"=")+b"-";i=j
 return bytes(out)
def fi(data,mode):
 mapped=hm(data,mode)
 if mode=="optional":
  return hl(mapped)
 raw=mapped.encode("utf-7")
 if mode=="imap":
  raw=raw.replace(b"/",b",")
 return raw
def kY(raw,mode):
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
def dC(data,mode,line_size,eol):
 raw=fi(data,mode);mapped=hm(data,mode)
 direct=sum(1 for ch in mapped if hj(ch,mode));tn=len(mapped)-direct
 starts,terms=kY(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 oC=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(direct,tn,len(starts),starts[0]if starts else-1,oC,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,len(terms),tuple(starts),tuple(terms))
 return body,encoded_chars,stats,lines
def hk(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dC(data,alphabet_mode,line_size,eol)
def cO(body,mode,line_size,eol,oa):
 if not body:
  return b""if not oa else None
 p4=[];pos=0
 for idx,ln in enumerate(oa):
  sc=body[pos:pos+ln]
  if len(sc)!=ln:
   return None
  pos+=ln;p4.append(sc)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in p4:
  if line_size and len(row)>line_size:
   return None
  if mode not in("basic","optional")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(p4)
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
 offset=hn(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=dC(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def o9(seq,line_size=64,alphabet_mode="primary",io=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hd(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nq(v))if v else 0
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
  o0=(data_bits+7)//8;data_bytes=dict_bytes+o0
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(o0*8-data_bits)).to_bytes(o0,"big")if o0 else b""
  else:
   sym=bytes(o0)
  payload=dictionary+sym;byte_pad=o0*8-data_bits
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
  jR=(f"-----begin {member_name}-----")
  jK=(f"-----end {member_name}-----")
 else:
  jR=(f"-----BEGIN {member_name}-----")
  jK=(f"-----END {member_name}-----")
 jQ=jR.encode()+eol;jJ=jK.encode()+eol
 so,lt,stats,lines=hk(payload,alphabet_mode,
  line_size,eol)
 (oc,nQ,jX,jA,oC,kK,
  max_line_len,mean_line_len,mQ,oX,rI)=stats
 oA=len(lines)
 q0=container_mode in("no_header_footer","header_footer_excluded")
 lO=b""if q0 else jQ
 lP=b""if q0 else jJ;body=so+(eol if lines else b"")
 text=lO+body+lP
 split={"header":0 if q0 else 8*len(jR),"header_crlf":0 if
  q0 else 8*len(eol),"utf7_body_chars":8*(lt-jX-
  mQ),"shift_starts":8*jX,"shift_terminators":8*
  mQ,"line_crlfs":8*len(eol)*oC,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if q0 else 8*len(jK),
  "footer_crlf":0 if q0 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iq=data_bits;jP=total-iq;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not q0:
   if not raw.startswith(jQ):
    ok=False
   raw=raw[len(jQ):]
   if not raw.endswith(jJ):
    ok=False
   raw=raw[:len(raw)-len(jJ)]if jJ else raw
  hV=raw
  if hV!=body:
   ok=False
  ip=cO(hV,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if ip is None:
   ok=False;ip=b""
  lC=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(ip)!=lC:
   ok=False
  if alphabet_mode=="check":
   if len(ip)<4:
    ok=False;ip=b""
   else:
    body,chk=(ip[:-4],ip[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    ip=body
  if ip!=payload:
   ok=False
  if len(ip)!=data_bytes:
   ok=False
  fork=ip
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fG=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fG-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lr=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lr+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lr))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jP/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jP\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oF=((0,n,"utf7",data_mode,n,8*len(jQ),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jR,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oA,len(jQ),lt,oC,byte_pad,len
  (text),lt,oA,jX,len(jJ),len(
  jJ),len(text),line_size,data_mode,len(jQ),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jR.encode()),tuple(jK.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jQ)),("data_bytes",data_bytes),("lines",
  oA),("encoded_chars",lt),("line_breaks",oC),(
  "shift_starts",jX),("text_bytes",len(text)),("direct_count",
  oc),("shifted_count",nQ),("first_shift_pos",jA),
  ("max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "shift_terminators",mQ),("shift_start_positions",oX),(
  "shift_terminator_positions",rI))
 return{"total":total,"header":jP,"preamble":jP,
  "payload":iq,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oF,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oC,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jP,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oC,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oC,"archive_pad_bytes":oC,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oA,lt,oC,lt),
  "trailer_hex":(tuple(jJ),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jQ),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jQ),"main_block":len
  (jQ),"file_block":len(jQ),"archive_block_bytes":len(
  jQ)+len(jJ),"dir_offset":len(jQ),
  "dir_length":oA,"offsets":(len(jQ),),"header_bytes":
  jQ,"utf7_text":text,"shift_chars":jX,"utf7_data":
  payload,"utf7_encoded":so}
def hh(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("xesc","chrprint"):
  return 0
 return 0x100
def hg(byte,mode):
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
def fh(data,mode):
 return"".join(hg(byte,mode)for byte in data).encode("ascii")
def kX(raw,mode):
 hexset=set(b"0123456789ABCDEFabcdef");dist=[0]*16;esc=0;first= -1;n0=0;i=0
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
    n0+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 nk=raw.count(92);u_count=raw.count(117)+raw.count(85)
 if mode=="chrprint":
  u_count=esc
 elif mode in("xesc","html"):
  u_count=0
 other=len(raw)-nk-u_count-n0
 return(nk,u_count,esc,first,n0,tuple(dist),other)
def dB(data,mode,line_size,eol):
 raw=fh(data,mode)
 (nk,u_count,esc,first,n0,dist,other)=kX(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 oC=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(nk,u_count,esc,first,oC,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,n0,
  dist,other)
 return body,encoded_chars,stats,lines
def hf(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dB(data,alphabet_mode,line_size,eol)
def cN(body,mode,line_size,eol,oa):
 if not body:
  return b""if not oa else None
 p4=[];pos=0
 for idx,ln in enumerate(oa):
  sc=body[pos:pos+ln]
  if len(sc)!=ln:
   return None
  pos+=ln;p4.append(sc)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in p4:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(p4)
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
 back=bytes(out);again,_c,_s,_l=dB(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def o7(seq,line_size=64,alphabet_mode="primary",io=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hd(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nq(v))if v else 0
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
  o0=(data_bits+7)//8;data_bytes=dict_bytes+o0
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(o0*8-data_bits)).to_bytes(o0,"big")if o0 else b""
  else:
   sym=bytes(o0)
  payload=dictionary+sym;byte_pad=o0*8-data_bits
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
  jR=(f"-----begin {member_name}-----")
  jK=(f"-----end {member_name}-----")
 else:
  jR=(f"-----BEGIN {member_name}-----")
  jK=(f"-----END {member_name}-----")
 jQ=jR.encode()+eol;jJ=jK.encode()+eol
 so,lt,stats,lines=hf(payload,alphabet_mode,
  line_size,eol)
 (oc,nQ,jX,jA,oC,kK,
  max_line_len,mean_line_len,mQ,oX,rI)=stats
 oA=len(lines)
 q0=container_mode in("no_header_footer","header_footer_excluded")
 lO=b""if q0 else jQ
 lP=b""if q0 else jJ;body=so+(eol if lines else b"")
 text=lO+body+lP
 split={"header":0 if q0 else 8*len(jR),"header_crlf":0 if
  q0 else 8*len(eol),"backslash_chars":8*oc,"u_chars":8*
  nQ,"hex_digit_chars":8*mQ,"other_body_chars":8*rI,
  "line_crlfs":8*len(eol)*oC,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if q0 else 8*len(jK),"footer_crlf":0 if
  q0 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iq=data_bits;jP=total-iq;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not q0:
   if not raw.startswith(jQ):
    ok=False
   raw=raw[len(jQ):]
   if not raw.endswith(jJ):
    ok=False
   raw=raw[:len(raw)-len(jJ)]if jJ else raw
  hV=raw
  if hV!=body:
   ok=False
  ip=cN(hV,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if ip is None:
   ok=False;ip=b""
  lC=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(ip)!=lC:
   ok=False
  if alphabet_mode=="check":
   if len(ip)<4:
    ok=False;ip=b""
   else:
    body,chk=(ip[:-4],ip[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    ip=body
  if ip!=payload:
   ok=False
  if len(ip)!=data_bytes:
   ok=False
  fork=ip
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fG=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fG-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lr=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lr+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lr))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jP/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jP\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oF=((0,n,"uesc",data_mode,n,8*len(jQ),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jR,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oA,len(jQ),lt,oC,byte_pad,len
  (text),lt,oA,jX,len(jJ),len(
  jJ),len(text),line_size,data_mode,len(jQ),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jR.encode()),tuple(jK.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jQ)),("data_bytes",data_bytes),("lines",
  oA),("encoded_chars",lt),("line_breaks",oC),(
  "escape_count",jX),("text_bytes",len(text)),("backslash_count"
  ,oc),("u_count",nQ),("first_escape_pos",jA),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",mQ),("hex_digit_distribution",oX),(
  "other_body_chars",rI))
 return{"total":total,"header":jP,"preamble":jP,
  "payload":iq,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oF,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oC,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jP,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oC,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oC,"archive_pad_bytes":oC,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oA,lt,oC,lt),
  "trailer_hex":(tuple(jJ),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jQ),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jQ),"main_block":len
  (jQ),"file_block":len(jQ),"archive_block_bytes":len(
  jQ)+len(jJ),"dir_offset":len(jQ),
  "dir_length":oA,"offsets":(len(jQ),),"header_bytes":
  jQ,"uesc_text":text,"escape_chars":jX,"uesc_data":
  payload,"uesc_encoded":so}
def g1(byte,mode):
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
def e9(data,mode):
 return"".join(g1(byte,mode)for byte in data).encode("ascii")
def fV(mode):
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
def kM(raw,mode):
 dist=[0]*16;ent=0;first= -1;n0=0;amp=0;hash_count=0;x_count=0;semi=0
 pat=fV(mode);i=0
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
     n0+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-amp-hash_count-x_count-n0-semi
 return(amp,hash_count,ent,first,n0,tuple(dist),other,x_count,semi
  )
def dr(data,mode,line_size,eol):
 raw=e9(data,mode)
 (amp,hash_count,ent,first,n0,dist,other,x_count,semi)=kM(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 oC=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(amp,hash_count,ent,first,oC,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,n0,dist,
  other,x_count,semi)
 return body,encoded_chars,stats,lines
def g0(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dr(data,alphabet_mode,line_size,eol)
def cG(body,mode,line_size,eol,oa):
 if not body:
  return b""if not oa else None
 p4=[];pos=0
 for idx,ln in enumerate(oa):
  sc=body[pos:pos+ln]
  if len(sc)!=ln:
   return None
  pos+=ln;p4.append(sc)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in p4:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","css")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(p4)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=fV(mode)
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
 back=bytes(out);again,_c,_s,_l=dr(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def nZ(seq,line_size=64,alphabet_mode="primary",io=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hd(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nq(v))if v else 0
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
  o0=(data_bits+7)//8;data_bytes=dict_bytes+o0
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(o0*8-data_bits)).to_bytes(o0,"big")if o0 else b""
  else:
   sym=bytes(o0)
  payload=dictionary+sym;byte_pad=o0*8-data_bits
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
  jR=(f"-----begin {member_name}-----")
  jK=(f"-----end {member_name}-----")
 else:
  jR=(f"-----BEGIN {member_name}-----")
  jK=(f"-----END {member_name}-----")
 jQ=jR.encode()+eol;jJ=jK.encode()+eol
 so,lt,stats,lines=g0(payload,alphabet_mode,
  line_size,eol)
 (oc,nQ,jX,jA,oC,kK,
  max_line_len,mean_line_len,mQ,oX,rI,x_count,
  mJ)=stats
 oA=len(lines)
 q0=container_mode in("no_header_footer","header_footer_excluded")
 lO=b""if q0 else jQ
 lP=b""if q0 else jJ;body=so+(eol if lines else b"")
 text=lO+body+lP
 split={"header":0 if q0 else 8*len(jR),"header_crlf":0 if
  q0 else 8*len(eol),"ampersand_chars":8*oc,"hash_chars":8*
  nQ,"x_chars":8*x_count,"hex_digit_chars":8*mQ,
  "semicolon_chars":8*mJ,"other_body_chars":8*rI,
  "line_crlfs":8*len(eol)*oC,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if q0 else 8*len(jK),"footer_crlf":0 if
  q0 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iq=data_bits;jP=total-iq;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not q0:
   if not raw.startswith(jQ):
    ok=False
   raw=raw[len(jQ):]
   if not raw.endswith(jJ):
    ok=False
   raw=raw[:len(raw)-len(jJ)]if jJ else raw
  hV=raw
  if hV!=body:
   ok=False
  ip=cG(hV,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if ip is None:
   ok=False;ip=b""
  lC=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(ip)!=lC:
   ok=False
  if alphabet_mode=="check":
   if len(ip)<4:
    ok=False;ip=b""
   else:
    body,chk=(ip[:-4],ip[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    ip=body
  if ip!=payload:
   ok=False
  if len(ip)!=data_bytes:
   ok=False
  fork=ip
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fG=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fG-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lr=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lr+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lr))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jP/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jP\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oF=((0,n,"hent",data_mode,n,8*len(jQ),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jR,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oA,len(jQ),lt,oC,byte_pad,len
  (text),lt,oA,jX,len(jJ),len(
  jJ),len(text),line_size,data_mode,len(jQ),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jR.encode()),tuple(jK.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jQ)),("data_bytes",data_bytes),("lines",
  oA),("encoded_chars",lt),("line_breaks",oC),(
  "entity_count",jX),("text_bytes",len(text)),("ampersand_count"
  ,oc),("hash_count",nQ),("first_entity_pos",jA),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",mQ),("hex_digit_distribution",oX),(
  "other_body_chars",rI),("x_count",x_count),("semicolon_count",
  mJ),("body_chars",lt))
 return{"total":total,"header":jP,"preamble":jP,
  "payload":iq,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oF,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oC,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jP,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oC,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oC,"archive_pad_bytes":oC,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oA,lt,oC,lt),
  "trailer_hex":(tuple(jJ),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jQ),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jQ),"main_block":len
  (jQ),"file_block":len(jQ),"archive_block_bytes":len(
  jQ)+len(jJ),"dir_offset":len(jQ),
  "dir_length":oA,"offsets":(len(jQ),),"header_bytes":
  jQ,"hent_text":text,"entity_chars":jX,"hent_data":
  payload,"hent_encoded":so}
def iS(byte,mode):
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
def fQ(data,mode):
 return"".join(iS(byte,mode)for byte in data).encode("ascii")
def gZ(mode):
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
def m9(raw,mode):
 dist=[0]*16;ent=0;first= -1;n0=0;nk=0;sG=0;space=0
 pat=gZ(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);nk+=token.count(92);space+=token.count(32)
   digits=m.group(1);lead=len(digits)-len(digits.lstrip(b"0"));sG+=lead
   for c in digits:
    n0+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-nk-n0-space
 return(nk,sG,ent,first,n0,tuple(dist),other,space,
  n0-sG)
def d0(data,mode,line_size,eol):
 raw=fQ(data,mode)
 (nk,sG,ent,first,n0,dist,other,space,rp)=m9(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 oC=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(nk,sG,ent,first,oC,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,n0,
  dist,other,space,rp)
 return body,encoded_chars,stats,lines
def iR(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return d0(data,alphabet_mode,line_size,eol)
def do(body,mode,line_size,eol,oa):
 if not body:
  return b""if not oa else None
 p4=[];pos=0
 for idx,ln in enumerate(oa):
  sc=body[pos:pos+ln]
  if len(sc)!=ln:
   return None
  pos+=ln;p4.append(sc)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in p4:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","minimal","hex4","hex5","hex6space")and row[-
   1:]in(b" ",b"\t"):
   return None
 text=b"".join(p4)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=gZ(mode)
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
 back=bytes(out);again,_c,_s,_l=d0(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def p8(seq,line_size=64,alphabet_mode="primary",io=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hd(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nq(v))if v else 0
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
  o0=(data_bits+7)//8;data_bytes=dict_bytes+o0
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(o0*8-data_bits)).to_bytes(o0,"big")if o0 else b""
  else:
   sym=bytes(o0)
  payload=dictionary+sym;byte_pad=o0*8-data_bits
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
  jR=(f"-----begin {member_name}-----")
  jK=(f"-----end {member_name}-----")
 else:
  jR=(f"-----BEGIN {member_name}-----")
  jK=(f"-----END {member_name}-----")
 jQ=jR.encode()+eol;jJ=jK.encode()+eol
 so,lt,stats,lines=iR(payload,alphabet_mode,
  line_size,eol)
 (oc,nQ,jX,jA,oC,kK,
  max_line_len,mean_line_len,mQ,oX,rI,x_count,
  mJ)=stats
 oA=len(lines)
 q0=container_mode in("no_header_footer","header_footer_excluded")
 lO=b""if q0 else jQ
 lP=b""if q0 else jJ;body=so+(eol if lines else b"")
 text=lO+body+lP
 split={"header":0 if q0 else 8*len(jR),"header_crlf":0 if
  q0 else 8*len(eol),"backslash_chars":8*oc,
  "leading_zero_hex_digit_chars":8*nQ,"other_hex_digit_chars":8*
  mJ,"space_chars":8*x_count,"other_body_chars":8*rI,
  "line_crlfs":8*len(eol)*oC,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if q0 else 8*len(jK),"footer_crlf":0 if
  q0 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iq=data_bits;jP=total-iq;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not q0:
   if not raw.startswith(jQ):
    ok=False
   raw=raw[len(jQ):]
   if not raw.endswith(jJ):
    ok=False
   raw=raw[:len(raw)-len(jJ)]if jJ else raw
  hV=raw
  if hV!=body:
   ok=False
  ip=do(hV,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if ip is None:
   ok=False;ip=b""
  lC=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(ip)!=lC:
   ok=False
  if alphabet_mode=="check":
   if len(ip)<4:
    ok=False;ip=b""
   else:
    body,chk=(ip[:-4],ip[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    ip=body
  if ip!=payload:
   ok=False
  if len(ip)!=data_bytes:
   ok=False
  fork=ip
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fG=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fG-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lr=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lr+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lr))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jP/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jP\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oF=((0,n,"css",data_mode,n,8*len(jQ),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jR,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oA,len(jQ),lt,oC,byte_pad,len
  (text),lt,oA,jX,len(jJ),len(
  jJ),len(text),line_size,data_mode,len(jQ),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jR.encode()),tuple(jK.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jQ)),("data_bytes",data_bytes),("lines",
  oA),("encoded_chars",lt),("line_breaks",oC),(
  "escape_count",jX),("text_bytes",len(text)),("backslash_count"
  ,oc),("leading_zero_hex_digit_count",nQ),(
  "first_escape_pos",jA),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",mQ),(
  "hex_digit_distribution",oX),("other_body_chars",rI),(
  "space_count",x_count),("other_hex_digit_count",mJ),(
  "body_chars",lt))
 return{"total":total,"header":jP,"preamble":jP,
  "payload":iq,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oF,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oC,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jP,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oC,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oC,"archive_pad_bytes":oC,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oA,lt,oC,lt),
  "trailer_hex":(tuple(jJ),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jQ),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jQ),"main_block":len
  (jQ),"file_block":len(jQ),"archive_block_bytes":len(
  jQ)+len(jJ),"dir_offset":len(jQ),
  "dir_length":oA,"offsets":(len(jQ),),"header_bytes":
  jQ,"css_text":text,"escape_chars":jX,"css_data":
  payload,"css_encoded":so}
def kQ(byte,mode):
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
def g4(data,mode):
 return"".join(kQ(byte,mode)for byte in data).encode("ascii")
def iV(mode):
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
def pK(raw,mode):
 dist=[0]*16;ent=0;first= -1;n0=0;nk=0;u_count=0;brace=0;nS=0
 pat=iV(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);nk+=token.count(92);u_count+=token.count(117)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    nS+=1
   for c in digits:
    n0+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-nk-u_count-brace-n0
 return(nk,u_count,ent,first,n0,tuple(dist),other,brace,
  nS)
def fa(data,mode,line_size,eol):
 raw=g4(data,mode)
 (nk,u_count,ent,first,n0,dist,other,brace,nS)=pK(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 oC=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(nk,u_count,ent,first,oC,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,n0,
  dist,other,brace,nS)
 return body,encoded_chars,stats,lines
def kP(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return fa(data,alphabet_mode,line_size,eol)
def d9(body,mode,line_size,eol,oa):
 if not body:
  return b""if not oa else None
 p4=[];pos=0
 for idx,ln in enumerate(oa):
  sc=body[pos:pos+ln]
  if len(sc)!=ln:
   return None
  pos+=ln;p4.append(sc)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in p4:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(p4)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=iV(mode)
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
 back=bytes(out);again,_c,_s,_l=fa(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def sE(seq,line_size=64,alphabet_mode="primary",io=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hd(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nq(v))if v else 0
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
  o0=(data_bits+7)//8;data_bytes=dict_bytes+o0
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(o0*8-data_bits)).to_bytes(o0,"big")if o0 else b""
  else:
   sym=bytes(o0)
  payload=dictionary+sym;byte_pad=o0*8-data_bits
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
  jR=(f"-----begin {member_name}-----")
  jK=(f"-----end {member_name}-----")
 else:
  jR=(f"-----BEGIN {member_name}-----")
  jK=(f"-----END {member_name}-----")
 jQ=jR.encode()+eol;jJ=jK.encode()+eol
 so,lt,stats,lines=kP(payload,alphabet_mode,
  line_size,eol)
 (oc,nQ,jX,jA,oC,kK,
  max_line_len,mean_line_len,mQ,oX,rI,x_count,
  mJ)=stats
 oA=len(lines)
 q0=container_mode in("no_header_footer","header_footer_excluded")
 lO=b""if q0 else jQ
 lP=b""if q0 else jJ;body=so+(eol if lines else b"")
 text=lO+body+lP
 split={"header":0 if q0 else 8*len(jR),"header_crlf":0 if
  q0 else 8*len(eol),"backslash_chars":8*oc,"u_chars":8*
  nQ,"brace_chars":8*x_count,"hex_digit_chars":8*mQ,
  "other_body_chars":8*rI,"line_crlfs":8*len(eol)*oC,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if q0 else 8*
  len(jK),"footer_crlf":0 if q0 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iq=data_bits;jP=total-iq;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not q0:
   if not raw.startswith(jQ):
    ok=False
   raw=raw[len(jQ):]
   if not raw.endswith(jJ):
    ok=False
   raw=raw[:len(raw)-len(jJ)]if jJ else raw
  hV=raw
  if hV!=body:
   ok=False
  ip=d9(hV,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if ip is None:
   ok=False;ip=b""
  lC=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(ip)!=lC:
   ok=False
  if alphabet_mode=="check":
   if len(ip)<4:
    ok=False;ip=b""
   else:
    body,chk=(ip[:-4],ip[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    ip=body
  if ip!=payload:
   ok=False
  if len(ip)!=data_bytes:
   ok=False
  fork=ip
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fG=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fG-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lr=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lr+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lr))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jP/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jP\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oF=((0,n,"js",data_mode,n,8*len(jQ),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jR,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oA,len(jQ),lt,oC,byte_pad,len
  (text),lt,oA,jX,len(jJ),len(
  jJ),len(text),line_size,data_mode,len(jQ),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jR.encode()),tuple(jK.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jQ)),("data_bytes",data_bytes),("lines",
  oA),("encoded_chars",lt),("line_breaks",oC),(
  "escape_count",jX),("text_bytes",len(text)),("backslash_count"
  ,oc),("u_count",nQ),("first_escape_pos",jA),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",mQ),("hex_digit_distribution",oX),(
  "other_body_chars",rI),("brace_count",x_count),(
  "first_hex_digit_one_count",mJ),("body_chars",lt))
 return{"total":total,"header":jP,"preamble":jP,
  "payload":iq,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oF,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oC,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jP,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oC,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oC,"archive_pad_bytes":oC,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oA,lt,oC,lt),
  "trailer_hex":(tuple(jJ),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jQ),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jQ),"main_block":len
  (jQ),"file_block":len(jQ),"archive_block_bytes":len(
  jQ)+len(jJ),"dir_offset":len(jQ),
  "dir_length":oA,"offsets":(len(jQ),),"header_bytes":
  jQ,"js_text":text,"escape_chars":jX,"js_data":payload
  ,"js_encoded":so}
def f2(byte,mode):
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
def ej(data,mode):
 return"".join(f2(byte,mode)for byte in data).encode("ascii")
def ff(mode):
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
def iZ(raw,mode):
 dist=[0]*16;ent=0;first= -1;n0=0;nk=0;x_count=0;brace=0;nS=0
 pat=ff(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);nk+=token.count(92);x_count+=token.count(120)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    nS+=1
   for c in digits:
    n0+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-nk-x_count-brace-n0
 return(nk,x_count,ent,first,n0,tuple(dist),other,brace,
  nS)
def cK(data,mode,line_size,eol):
 raw=ej(data,mode)
 (nk,x_count,ent,first,n0,dist,other,brace,nS)=iZ(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 oC=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(nk,x_count,ent,first,oC,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,n0,
  dist,other,brace,nS)
 return body,encoded_chars,stats,lines
def f1(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cK(data,alphabet_mode,line_size,eol)
def ct(body,mode,line_size,eol,oa):
 if not body:
  return b""if not oa else None
 p4=[];pos=0
 for idx,ln in enumerate(oa):
  sc=body[pos:pos+ln]
  if len(sc)!=ln:
   return None
  pos+=ln;p4.append(sc)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in p4:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(p4)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=ff(mode)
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
 back=bytes(out);again,_c,_s,_l=cK(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def mG(seq,line_size=64,alphabet_mode="primary",io=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hd(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nq(v))if v else 0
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
  o0=(data_bits+7)//8;data_bytes=dict_bytes+o0
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(o0*8-data_bits)).to_bytes(o0,"big")if o0 else b""
  else:
   sym=bytes(o0)
  payload=dictionary+sym;byte_pad=o0*8-data_bits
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
  jR=(f"-----begin {member_name}-----")
  jK=(f"-----end {member_name}-----")
 else:
  jR=(f"-----BEGIN {member_name}-----")
  jK=(f"-----END {member_name}-----")
 jQ=jR.encode()+eol;jJ=jK.encode()+eol
 so,lt,stats,lines=f1(payload,alphabet_mode,
  line_size,eol)
 (oc,nQ,jX,jA,oC,kK,
  max_line_len,mean_line_len,mQ,oX,rI,x_count,
  mJ)=stats
 oA=len(lines)
 q0=container_mode in("no_header_footer","header_footer_excluded")
 lO=b""if q0 else jQ
 lP=b""if q0 else jJ;body=so+(eol if lines else b"")
 text=lO+body+lP
 split={"header":0 if q0 else 8*len(jR),"header_crlf":0 if
  q0 else 8*len(eol),"backslash_chars":8*oc,"x_chars":8*
  nQ,"brace_chars":8*x_count,"hex_digit_chars":8*mQ,
  "other_body_chars":8*rI,"line_crlfs":8*len(eol)*oC,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if q0 else 8*
  len(jK),"footer_crlf":0 if q0 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iq=data_bits;jP=total-iq;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not q0:
   if not raw.startswith(jQ):
    ok=False
   raw=raw[len(jQ):]
   if not raw.endswith(jJ):
    ok=False
   raw=raw[:len(raw)-len(jJ)]if jJ else raw
  hV=raw
  if hV!=body:
   ok=False
  ip=ct(hV,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if ip is None:
   ok=False;ip=b""
  lC=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(ip)!=lC:
   ok=False
  if alphabet_mode=="check":
   if len(ip)<4:
    ok=False;ip=b""
   else:
    body,chk=(ip[:-4],ip[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    ip=body
  if ip!=payload:
   ok=False
  if len(ip)!=data_bytes:
   ok=False
  fork=ip
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fG=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fG-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lr=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lr+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lr))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jP/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jP\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oF=((0,n,"regex",data_mode,n,8*len(jQ),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jR,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oA,len(jQ),lt,oC,byte_pad,len
  (text),lt,oA,jX,len(jJ),len(
  jJ),len(text),line_size,data_mode,len(jQ),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jR.encode()),tuple(jK.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jQ)),("data_bytes",data_bytes),("lines",
  oA),("encoded_chars",lt),("line_breaks",oC),(
  "escape_count",jX),("text_bytes",len(text)),("backslash_count"
  ,oc),("x_count",nQ),("first_escape_pos",jA),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",mQ),("hex_digit_distribution",oX),(
  "other_body_chars",rI),("brace_count",x_count),(
  "first_hex_digit_one_count",mJ),("body_chars",lt))
 return{"total":total,"header":jP,"preamble":jP,
  "payload":iq,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oF,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oC,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jP,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oC,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oC,"archive_pad_bytes":oC,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oA,lt,oC,lt),
  "trailer_hex":(tuple(jJ),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jQ),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jQ),"main_block":len
  (jQ),"file_block":len(jQ),"archive_block_bytes":len(
  jQ)+len(jJ),"dir_offset":len(jQ),
  "dir_length":oA,"offsets":(len(jQ),),"header_bytes":
  jQ,"regex_text":text,"escape_chars":jX,"regex_data":
  payload,"regex_encoded":so}
eS={}
def rV(n):
 if n<0x80:
  return 1
 if n<0x4000:
  return 2
 if n<0x200000:
  return 3
 if n<0x10000000:
  return 4
 return min(9,5+(max(0,n.bit_length()-28)+7)//8)
def gS(packed_bytes,n,coder="lzma2",oy="identifiers",bcj
 =False,jC=False,files=1,folders=None,gm=None,
 hY=None):
 if folders is None:
  folders=1;gm=[packed_bytes];hY=[n]
 pack=(1+rV(0)+rV(folders)+1+sum(rV(x)for x in
  gm)+1+1+4*folders+1)
 if coder=="lzma1":
  hJ=1+3+rV(5)+5
 elif coder=="copy":
  hJ=1+1
 else:
  hJ=1+1+rV(1)+1
 if bcj:
  hJ+=1+4
 unpack=(1+1+rV(folders)+1+folders*(rV(2 if bcj else 1)+
  hJ)+1+sum(rV(x)for x in hY)+(rV(n)if bcj
  else 0)+1+1+4*folders+1)
 if oy=="none":
  name_prop=0;name_bytes=0
 elif oy=="x":
  name_bytes=4;name_prop=1+rV(1+4*files)+1+4*files
 else:
  name_bytes=24;name_prop=1+rV(1+24*files)+1+24*files
 lJ=(1+rV(files)+name_prop+(32 if jC else 0)+1)
 total=1+1+pack+unpack+1+lJ+1
 return{"bytes":total,"pack":pack,"unpack":unpack,"files":lJ,
  "name_bytes":name_bytes,"name_prop":name_prop}
def kh(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,kp=False,rm=4,coder="lzma2",
 container_mode="primary",oy="identifiers",solid=None,bcj=False,
 jC=False):
 seq=list(seq);n=len(seq);distinct=hd(set(seq));v=len(distinct)
 wlit=max(1,nq(v))if v else 0
 nJ=chunk_size if coder=="lzma2"else max(1,n)
 le=[seq[i:i+nJ]for i in range(0,n,nJ)]if n else[];elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;dT=0
 lit_bits=rep_bits=exp_bits=0;uncomp_bits=0;eA=0;im=0
 packed_bits=0;lr=0;decoded=[];ok=True;gm=[]
 for ci,chunk in enumerate(le):
  base=ci*nJ;m=len(chunk)
  if coder=="copy":
   payload=m*wlit;pad=(-payload)%8;jP=0;counts["uncompressed_chunk"]+=1
   lr+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    lr))
   element_bases.append(payload)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   uncomp_bits+=payload;im+=pad;packed_bits+=payload+pad
   gm.append((payload+pad)//8)
   per_chunk.append((ci,m,"copy","copy",0,jP,payload,pad,0))
   decoded.extend(chunk)
   continue
  raw=[];i=0
  while i<m:
   ell,d=kS(chunk,i,window,max_len,overlap,kp)
   hT=ell<min_match
   if lazy and not hT and i+1<m:
    qi,_dn=kS(chunk,i+1,window,max_len,overlap,kp)
    if qi>=ell+1:
     hT=True
   if hT:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[1,1,1,1]if rm>0 else[];tokens=[];mR=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=2+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    qE=nq(ell)
    if rm>0 and arg in ring:
     slot=ring.index(arg);charge=4+qE;tkind="rep_match"
    else:
     slot= -1;charge=20+qE;tkind="explicit_match"
    if rm>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[rm:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   mR+=charge
  if coder=="lzma1":
   choice="lzma";jP=0;payload=mR+32;pad=(-payload)%8;tk=0
   reset="lzma1"
  else:
   ic=mR+32;qQ=(-ic)%8;fK=m*wlit
   mU=(-fK)%8
   if 48+ic+qQ<=24+fK+mU:
    choice="lzma"
   else:
    choice="uncompressed"
   tk=(24+fK+mU-(48+ic+qQ))
   if choice=="lzma":
    jP=48;payload=ic;pad=qQ;reset="dict+state+props"
   else:
    jP=24;payload=fK;pad=mU;reset="uncompressed"
    tk= -tk
  chunk_headers+=jP;im+=pad;packed_bits+=jP+payload+pad
  gm.append((jP+payload+pad+8)//8 if solid==
   "nonsolid"else 0)
  counts[choice+"_chunk"]+=1
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   jP,payload,pad,tk))
  if choice=="lzma":
   dT+=mR;eA+=32
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1
    if tkind=="literal":
     lit_bits+=charge
    elif tkind=="rep_match":
     rep_bits+=charge
    else:
     exp_bits+=charge
    lr+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,lr))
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
   uncomp_bits+=payload;lr+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    lr))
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
 if solid=="nonsolid"and len(le)>1:
  end_control=8*len(le)
 packed_bits+=end_control;packed_bytes=packed_bits//8;files=1
 if solid in("solid","nonsolid"):
  files=max(1,-(-n//4096))if n else 1
 if solid=="nonsolid":
  meta=gS(packed_bytes,n,coder=coder,oy=oy,bcj=
   bcj,jC=jC,files=files,folders=len(le)or 1,
   gm=gm or[0],hY=[len(c)for c in
   le]or[0])
 else:
  meta=gS(packed_bytes,n,coder=coder,oy=oy,bcj=
   bcj,jC=jC,files=files)
 signature=256;gx=8*meta["bytes"]
 if container_mode=="encoded_header":
  sy=meta["bytes"];gp=24+8*sy+8
  enc=gS(gp//8,sy);nM=1+enc["pack"]+enc["unpack"]+1
  gx=8*nM+gp
  meta=dict(meta,bytes=nM,encoded_header_packed=gp)
 elif container_mode=="no_signature":
  signature=0
 elif container_mode=="no_metadata":
  gx=0
 elif container_mode=="no_container":
  signature=0;gx=0
 gL=dT+uncomp_bits
 split={"signature":signature,"metadata":gx,"chunk_headers":
  chunk_headers,"tokens":gL,"end_marker":eA,
  "padding":im,"end_control":end_control}
 total=sum(split.values());payload=gL+eA;header=total-payload
 fixed=total-gL
 if n:
  per=fixed/n
  for t in range(n):
   allocated[t]+=per
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(le),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"packed_bits":packed_bits,"packed_bytes":
  packed_bytes,"metadata":meta,"lit_bits":lit_bits,"rep_bits":rep_bits,
  "exp_bits":exp_bits,"uncomp_bits":uncomp_bits,"files":files,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
eS={}
def f4(byte,mode):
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
def ek(data,mode):
 return"".join(f4(byte,mode)for byte in data).encode("ascii")
def fg(mode):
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
def i0(raw,mode):
 dist=[0]*16;ent=0;first= -1;n0=0;dollar=0;quote=0;nk=0;u_count=0
 zero=0;one=0;pat=fg(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);nk+=token.count(92);u_count+=token.count(117)
   rest=token.replace(digits,b"",1);zero+=rest.count(48);one+=rest.count(49)
   for c in digits:
    n0+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-nk-u_count-zero-one-n0
 return(dollar,quote,nk,u_count,zero,one,ent,first,n0,tuple
  (dist),other)
def cL(data,mode,line_size,eol):
 raw=ek(data,mode)
 (dollar,quote,nk,u_count,zero,one,ent,first,n0,dist,other)\
  =i0(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 oC=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,nk,u_count,zero,one,ent,first,oC,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,n0,dist,other)
 return body,encoded_chars,stats,lines
def f3(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cL(data,alphabet_mode,line_size,eol)
def cu(body,mode,line_size,eol,oa):
 if not body:
  return b""if not oa else None
 p4=[];pos=0
 for idx,ln in enumerate(oa):
  sc=body[pos:pos+ln]
  if len(sc)!=ln:
   return None
  pos+=ln;p4.append(sc)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in p4:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(p4)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=fg(mode)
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
 back=bytes(out);again,_c,_s,_l=cL(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def mL(seq,line_size=64,alphabet_mode="primary",io=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hd(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nq(v))if v else 0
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
  o0=(data_bits+7)//8;data_bytes=dict_bytes+o0
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(o0*8-data_bits)).to_bytes(o0,"big")if o0 else b""
  else:
   sym=bytes(o0)
  payload=dictionary+sym;byte_pad=o0*8-data_bits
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
  jR=(f"-----begin {member_name}-----")
  jK=(f"-----end {member_name}-----")
 else:
  jR=(f"-----BEGIN {member_name}-----")
  jK=(f"-----END {member_name}-----")
 jQ=jR.encode()+eol;jJ=jK.encode()+eol
 so,lt,stats,lines=f3(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,oc,u_count,zero_count,one_count,
  jX,jA,oC,kK,max_line_len,mean_line_len
  ,mQ,oX,rI)=stats
 oA=len(lines)
 q0=container_mode in("no_header_footer","header_footer_excluded")
 lO=b""if q0 else jQ
 lP=b""if q0 else jJ;body=so+(eol if lines else b"")
 text=lO+body+lP
 split={"header":0 if q0 else 8*len(jR),"header_crlf":0 if
  q0 else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*oc,"u_chars":8*u_count,
  "zero_chars":8*zero_count,"one_chars":8*one_count,"hex_digit_chars":8*
  mQ,"other_body_chars":8*rI,"line_crlfs":8*len(eol)*
  oC,"final_crlf":8*len(eol)if lines else 0,"footer":0 if q0
  else 8*len(jK),"footer_crlf":0 if q0 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iq=data_bits;jP=total-iq;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not q0:
   if not raw.startswith(jQ):
    ok=False
   raw=raw[len(jQ):]
   if not raw.endswith(jJ):
    ok=False
   raw=raw[:len(raw)-len(jJ)]if jJ else raw
  hV=raw
  if hV!=body:
   ok=False
  ip=cu(hV,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if ip is None:
   ok=False;ip=b""
  lC=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(ip)!=lC:
   ok=False
  if alphabet_mode=="check":
   if len(ip)<4:
    ok=False;ip=b""
   else:
    body,chk=(ip[:-4],ip[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    ip=body
  if ip!=payload:
   ok=False
  if len(ip)!=data_bytes:
   ok=False
  fork=ip
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fG=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fG-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lr=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lr+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lr))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jP/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jP\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oF=((0,n,"shell",data_mode,n,8*len(jQ),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jR,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oA,len(jQ),lt,oC,byte_pad,len
  (text),lt,oA,jX,len(jJ),len(
  jJ),len(text),line_size,data_mode,len(jQ),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jR.encode()),tuple(jK.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jQ)),("data_bytes",data_bytes),("lines",
  oA),("encoded_chars",lt),("line_breaks",oC),(
  "escape_count",jX),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",oc)
  ,("u_count",u_count),("zero_count",zero_count),("one_count",one_count),
  ("first_escape_pos",jA),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",mQ),(
  "hex_digit_distribution",oX),("other_body_chars",rI),(
  "body_chars",lt))
 return{"total":total,"header":jP,"preamble":jP,
  "payload":iq,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oF,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oC,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jP,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oC,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oC,"archive_pad_bytes":oC,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oA,lt,oC,lt),
  "trailer_hex":(tuple(jJ),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jQ),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jQ),"main_block":len
  (jQ),"file_block":len(jQ),"archive_block_bytes":len(
  jQ)+len(jJ),"dir_offset":len(jQ),
  "dir_length":oA,"offsets":(len(jQ),),"header_bytes":
  jQ,"shell_text":text,"escape_chars":jX,"shell_data":
  payload,"shell_encoded":so}
gV=("primary","boundary","check","minimal","twodigit",
 "chrprint")
def fZ(byte,mode):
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
def ea(data,mode):
 return"".join(fZ(byte,mode)for byte in data).encode("ascii")
def fb(mode):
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
def iW(raw,mode):
 mA=mode in gV;dist=[0]*(8 if mA else 16);ent=0;first= -1
 dollar=0;quote=0;nk=0;u_count=0;x_count=0;j2=0;n0=0
 pat=fb(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);nk+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if mA:
    j2+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    n0+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-nk-u_count-x_count-j2-n0
 return(dollar,quote,nk,u_count,x_count,j2,ent,first,
  n0,tuple(dist),other)
def cH(data,mode,line_size,eol):
 raw=ea(data,mode)
 (dollar,quote,nk,u_count,x_count,j2,ent,first,n0,
  dist,other)=iW(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=fZ(byte,mode).encode("ascii")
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
 oC=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,nk,u_count,x_count,j2,ent,first,
  oC,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,n0,dist,other)
 return body,encoded_chars,stats,lines
def fY(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cH(data,alphabet_mode,line_size,eol)
def cm(body,mode,line_size,eol,oa):
 if not body:
  return b""if not oa else None
 p4=[];pos=0
 for idx,ln in enumerate(oa):
  sc=body[pos:pos+ln]
  if len(sc)!=ln:
   return None
  pos+=ln;p4.append(sc)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in p4:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(p4)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=fb(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in gV:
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
 back=bytes(out);again,_c,_s,_l=cH(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def mz(seq,line_size=64,alphabet_mode="primary",io=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hd(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nq(v))if v else 0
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
  o0=(data_bits+7)//8;data_bytes=dict_bytes+o0
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(o0*8-data_bits)).to_bytes(o0,"big")if o0 else b""
  else:
   sym=bytes(o0)
  payload=dictionary+sym;byte_pad=o0*8-data_bits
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
  jR=(f"-----begin {member_name}-----")
  jK=(f"-----end {member_name}-----")
 else:
  jR=(f"-----BEGIN {member_name}-----")
  jK=(f"-----END {member_name}-----")
 jQ=jR.encode()+eol;jJ=jK.encode()+eol
 so,lt,stats,lines=fY(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,oc,u_count,x_count,octal_digit_count,
  jX,jA,oC,kK,max_line_len,mean_line_len
  ,mQ,oX,rI)=stats
 oA=len(lines)
 q0=container_mode in("no_header_footer","header_footer_excluded")
 lO=b""if q0 else jQ
 lP=b""if q0 else jJ;body=so+(eol if lines else b"")
 text=lO+body+lP
 split={"header":0 if q0 else 8*len(jR),"header_crlf":0 if
  q0 else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*oc,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  mQ,"other_body_chars":8*rI,"line_crlfs":8*len(eol)*
  oC,"final_crlf":8*len(eol)if lines else 0,"footer":0 if q0
  else 8*len(jK),"footer_crlf":0 if q0 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iq=data_bits;jP=total-iq;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not q0:
   if not raw.startswith(jQ):
    ok=False
   raw=raw[len(jQ):]
   if not raw.endswith(jJ):
    ok=False
   raw=raw[:len(raw)-len(jJ)]if jJ else raw
  hV=raw
  if hV!=body:
   ok=False
  ip=cm(hV,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if ip is None:
   ok=False;ip=b""
  lC=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(ip)!=lC:
   ok=False
  if alphabet_mode=="check":
   if len(ip)<4:
    ok=False;ip=b""
   else:
    body,chk=(ip[:-4],ip[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    ip=body
  if ip!=payload:
   ok=False
  if len(ip)!=data_bytes:
   ok=False
  fork=ip
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fG=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fG-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lr=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lr+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lr))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jP/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jP\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oF=((0,n,"octal",data_mode,n,8*len(jQ),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jR,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oA,len(jQ),lt,oC,byte_pad,len
  (text),lt,oA,jX,len(jJ),len(
  jJ),len(text),line_size,data_mode,len(jQ),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jR.encode()),tuple(jK.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jQ)),("data_bytes",data_bytes),("lines",
  oA),("encoded_chars",lt),("line_breaks",oC),(
  "escape_count",jX),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",oc)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",jA),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  mQ),("digit_distribution",oX),("other_body_chars",
  rI),("body_chars",lt))
 return{"total":total,"header":jP,"preamble":jP,
  "payload":iq,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oF,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oC,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jP,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oC,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oC,"archive_pad_bytes":oC,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oA,lt,oC,lt),
  "trailer_hex":(tuple(jJ),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jQ),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jQ),"main_block":len
  (jQ),"file_block":len(jQ),"archive_block_bytes":len(
  jQ)+len(jJ),"dir_offset":len(jQ),
  "dir_length":oA,"offsets":(len(jQ),),"header_bytes":
  jQ,"octal_text":text,"escape_chars":jX,"octal_data":
  payload,"octal_encoded":so}
dk=("octalesc",)
def iU(byte,mode):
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
def fW(data,mode):
 return"".join(iU(byte,mode)for byte in data).encode("ascii")
def g2(mode):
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
def nc(raw,mode):
 mA=mode in dk;dist=[0]*(8 if mA else 16);ent=0
 first= -1;dollar=0;quote=0;nk=0;u_count=0;x_count=0;j2=0;n0=0
 pat=g2(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);nk+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if mA:
    j2+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    n0+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-nk-u_count-x_count-j2-n0
 return(dollar,quote,nk,u_count,x_count,j2,ent,first,
  n0,tuple(dist),other)
def d7(data,mode,line_size,eol):
 raw=fW(data,mode)
 (dollar,quote,nk,u_count,x_count,j2,ent,first,n0,
  dist,other)=nc(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=iU(byte,mode).encode("ascii")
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
 oC=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,nk,u_count,x_count,j2,ent,first,
  oC,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,n0,dist,other)
 return body,encoded_chars,stats,lines
def iT(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return d7(data,alphabet_mode,line_size,eol)
def dt(body,mode,line_size,eol,oa):
 if not body:
  return b""if not oa else None
 p4=[];pos=0
 for idx,ln in enumerate(oa):
  sc=body[pos:pos+ln]
  if len(sc)!=ln:
   return None
  pos+=ln;p4.append(sc)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in p4:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(p4)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=g2(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in dk:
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
 back=bytes(out);again,_c,_s,_l=d7(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def qv(seq,line_size=64,alphabet_mode="primary",io=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hd(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nq(v))if v else 0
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
  o0=(data_bits+7)//8;data_bytes=dict_bytes+o0
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(o0*8-data_bits)).to_bytes(o0,"big")if o0 else b""
  else:
   sym=bytes(o0)
  payload=dictionary+sym;byte_pad=o0*8-data_bits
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
  jR=(f"-----begin {member_name}-----")
  jK=(f"-----end {member_name}-----")
 else:
  jR=(f"-----BEGIN {member_name}-----")
  jK=(f"-----END {member_name}-----")
 jQ=jR.encode()+eol;jJ=jK.encode()+eol
 so,lt,stats,lines=iT(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,oc,u_count,x_count,octal_digit_count,
  jX,jA,oC,kK,max_line_len,mean_line_len
  ,mQ,oX,rI)=stats
 oA=len(lines)
 q0=container_mode in("no_header_footer","header_footer_excluded")
 lO=b""if q0 else jQ
 lP=b""if q0 else jJ;body=so+(eol if lines else b"")
 text=lO+body+lP
 split={"header":0 if q0 else 8*len(jR),"header_crlf":0 if
  q0 else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*oc,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  mQ,"other_body_chars":8*rI,"line_crlfs":8*len(eol)*
  oC,"final_crlf":8*len(eol)if lines else 0,"footer":0 if q0
  else 8*len(jK),"footer_crlf":0 if q0 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iq=data_bits;jP=total-iq;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not q0:
   if not raw.startswith(jQ):
    ok=False
   raw=raw[len(jQ):]
   if not raw.endswith(jJ):
    ok=False
   raw=raw[:len(raw)-len(jJ)]if jJ else raw
  hV=raw
  if hV!=body:
   ok=False
  ip=dt(hV,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if ip is None:
   ok=False;ip=b""
  lC=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(ip)!=lC:
   ok=False
  if alphabet_mode=="check":
   if len(ip)<4:
    ok=False;ip=b""
   else:
    body,chk=(ip[:-4],ip[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    ip=body
  if ip!=payload:
   ok=False
  if len(ip)!=data_bytes:
   ok=False
  fork=ip
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fG=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fG-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lr=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lr+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lr))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jP/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jP\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oF=((0,n,"hex",data_mode,n,8*len(jQ),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jR,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oA,len(jQ),lt,oC,byte_pad,len
  (text),lt,oA,jX,len(jJ),len(
  jJ),len(text),line_size,data_mode,len(jQ),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jR.encode()),tuple(jK.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jQ)),("data_bytes",data_bytes),("lines",
  oA),("encoded_chars",lt),("line_breaks",oC),(
  "escape_count",jX),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",oc)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",jA),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  mQ),("digit_distribution",oX),("other_body_chars",
  rI),("body_chars",lt))
 return{"total":total,"header":jP,"preamble":jP,
  "payload":iq,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oF,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oC,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jP,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oC,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oC,"archive_pad_bytes":oC,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oA,lt,oC,lt),
  "trailer_hex":(tuple(jJ),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jQ),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jQ),"main_block":len
  (jQ),"file_block":len(jQ),"archive_block_bytes":len(
  jQ)+len(jJ),"dir_offset":len(jQ),
  "dir_length":oA,"offsets":(len(jQ),),"header_bytes":
  jQ,"hex_text":text,"escape_chars":jX,"hex_data":
  payload,"hex_encoded":so}
fN=("primary","boundary","check","minimal","prefix0b",
 "grouped","chrprint")
bZ=("octalesc",)
def e7(byte,mode):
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
def dn(data,mode):
 return"".join(e7(byte,mode)for byte in data).encode("ascii")
def dY(mode):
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
def e5(m,mode):
 if mode=="grouped":
  return m.group(1)+m.group(2)
 return m.group(1)
def gX(raw,mode):
 jj=mode in fN;mA=mode in bZ
 if jj:
  dist=[0]*2
 elif mA:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;b_count=0;one_count=0;nk=0;zero_count=0;x_count=0
 j2=0;n0=0;hC=0;pat=dY(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=e5(m,mode);b_count+=token.count(98)
   nk+=token.count(92);x_count+=token.count(120)
   if jj:
    hC+=len(digits);zero_count+=digits.count(48)
    one_count+=digits.count(49);dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif mA:
    j2+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    n0+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-b_count-one_count-nk-zero_count-x_count-j2\
  -n0
 return(b_count,one_count,nk,zero_count,x_count,j2,ent,
  first,n0,tuple(dist),other,hC)
def cj(data,mode,line_size,eol):
 raw=dn(data,mode)
 (b_count,one_count,nk,zero_count,x_count,j2,ent,first,
  n0,dist,other,hC)=gX(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=e7(byte,mode).encode("ascii")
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
 oC=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(b_count,one_count,nk,zero_count,x_count,j2,ent,
  first,oC,encoded_chars,max(phys)if phys else 0,round(sum(phys)/
  len(phys),12)if phys else 0.0,n0,dist,other,hC)
 return body,encoded_chars,stats,lines
def e6(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cj(data,alphabet_mode,line_size,eol)
def b0(body,mode,line_size,eol,oa):
 if not body:
  return b""if not oa else None
 p4=[];pos=0
 for idx,ln in enumerate(oa):
  sc=body[pos:pos+ln]
  if len(sc)!=ln:
   return None
  pos+=ln;p4.append(sc)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in p4:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(p4)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=dY(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=e5(m,mode)
   if mode in fN:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in bZ:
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
 back=bytes(out);again,_c,_s,_l=cj(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def ji(seq,line_size=64,alphabet_mode="primary",io=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hd(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nq(v))if v else 0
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
  o0=(data_bits+7)//8;data_bytes=dict_bytes+o0
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(o0*8-data_bits)).to_bytes(o0,"big")if o0 else b""
  else:
   sym=bytes(o0)
  payload=dictionary+sym;byte_pad=o0*8-data_bits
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
  jR=(f"-----begin {member_name}-----")
  jK=(f"-----end {member_name}-----")
 else:
  jR=(f"-----BEGIN {member_name}-----")
  jK=(f"-----END {member_name}-----")
 jQ=jR.encode()+eol;jJ=jK.encode()+eol
 so,lt,stats,lines=e6(payload,alphabet_mode,
  line_size,eol)
 (b_count,one_count,oc,zero_count,x_count,octal_digit_count,
  jX,jA,oC,kK,max_line_len,mean_line_len
  ,mQ,oX,rI,binary_digit_count)=stats
 oA=len(lines)
 q0=container_mode in("no_header_footer","header_footer_excluded")
 lO=b""if q0 else jQ
 lP=b""if q0 else jJ;body=so+(eol if lines else b"")
 text=lO+body+lP
 split={"header":0 if q0 else 8*len(jR),"header_crlf":0 if
  q0 else 8*len(eol),"b_chars":8*b_count,"one_bit_chars":8*
  one_count,"backslash_chars":8*oc,"zero_bit_chars":8*zero_count,
  "x_chars":8*x_count,"octal_digit_chars":8*octal_digit_count,
  "hex_digit_chars":8*mQ,"other_body_chars":8*rI,
  "line_crlfs":8*len(eol)*oC,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if q0 else 8*len(jK),"footer_crlf":0 if
  q0 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iq=data_bits;jP=total-iq;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not q0:
   if not raw.startswith(jQ):
    ok=False
   raw=raw[len(jQ):]
   if not raw.endswith(jJ):
    ok=False
   raw=raw[:len(raw)-len(jJ)]if jJ else raw
  hV=raw
  if hV!=body:
   ok=False
  ip=b0(hV,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if ip is None:
   ok=False;ip=b""
  lC=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(ip)!=lC:
   ok=False
  if alphabet_mode=="check":
   if len(ip)<4:
    ok=False;ip=b""
   else:
    body,chk=(ip[:-4],ip[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    ip=body
  if ip!=payload:
   ok=False
  if len(ip)!=data_bytes:
   ok=False
  fork=ip
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fG=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fG-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lr=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lr+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lr))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jP/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jP\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oF=((0,n,"binary",data_mode,n,8*len(jQ),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jR,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oA,len(jQ),lt,oC,byte_pad,len
  (text),lt,oA,jX,len(jJ),len(
  jJ),len(text),line_size,data_mode,len(jQ),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jR.encode()),tuple(jK.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jQ)),("data_bytes",data_bytes),("lines",
  oA),("encoded_chars",lt),("line_breaks",oC),(
  "escape_count",jX),("text_bytes",len(text)),("b_count",b_count
  ),("one_count",one_count),("backslash_count",oc),("zero_count",
  zero_count),("x_count",x_count),("octal_digit_count",octal_digit_count)
  ,("first_escape_pos",jA),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",mQ),(
  "digit_distribution",oX),("other_body_chars",rI),(
  "body_chars",lt),("binary_digit_count",binary_digit_count))
 return{"total":total,"header":jP,"preamble":jP,
  "payload":iq,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oF,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oC,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jP,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oC,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oC,"archive_pad_bytes":oC,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oA,lt,oC,lt),
  "trailer_hex":(tuple(jJ),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jQ),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jQ),"main_block":len
  (jQ),"file_block":len(jQ),"archive_block_bytes":len(
  jQ)+len(jJ),"dir_offset":len(jQ),
  "dir_length":oA,"offsets":(len(jQ),),"header_bytes":
  jQ,"binary_text":text,"escape_chars":jX,"binary_data"
  :payload,"binary_encoded":so}
eO=("primary","boundary","check","minimal","chrprint")
bL=("primary","boundary","check","minimal","chrprint",
 "dent")
bG=("binesc",)
bM=("octalesc",)
def d6(byte,mode):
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
def cE(data,mode):
 return"".join(d6(byte,mode)for byte in data).encode("ascii"
  )
def dp(mode):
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
def d4(m,mode):
 return m.group(1)
def fR(raw,mode):
 hP=mode in bL;jj=mode in bG
 mA=mode in bM
 if hP:
  dist=[0]*10
 elif jj:
  dist=[0]*2
 elif mA:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;d_count=0;decimal_digit_count=0;nk=0;binary_digit_count=0
 x_count=0;j2=0;n0=0;pat=dp(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=d4(m,mode);d_count+=token.count(100)
   nk+=token.count(92);x_count+=token.count(120)
   if hP:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif jj:
    binary_digit_count+=len(digits);dist[0]+=digits.count(48)
    dist[1]+=digits.count(49)
   elif mA:
    j2+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    n0+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-d_count-decimal_digit_count-nk-binary_digit_count-x_count\
  -j2-n0
 total_digit_count=decimal_digit_count+binary_digit_count+j2+n0
 return(d_count,decimal_digit_count,nk,binary_digit_count,x_count,
  j2,ent,first,n0,tuple(dist),other,total_digit_count)
def b1(data,mode,line_size,eol):
 raw=cE(data,mode)
 (d_count,decimal_digit_count,nk,binary_digit_count,x_count,
  j2,ent,first,n0,dist,other,total_digit_count)=fR(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=d6(byte,mode).encode("ascii")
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
 oC=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(d_count,decimal_digit_count,nk,binary_digit_count,x_count,
  j2,ent,first,oC,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,n0,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def d5(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return b1(data,alphabet_mode,line_size,eol)
def bR(body,mode,line_size,eol,oa):
 if not body:
  return b""if not oa else None
 p4=[];pos=0
 for idx,ln in enumerate(oa):
  sc=body[pos:pos+ln]
  if len(sc)!=ln:
   return None
  pos+=ln;p4.append(sc)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in p4:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(p4)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=dp(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=d4(m,mode)
   if mode in eO:
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in bG:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in bM:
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
 back=bytes(out);again,_c,_s,_l=b1(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def hO(seq,line_size=64,alphabet_mode="primary",io=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hd(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nq(v))if v else 0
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
  o0=(data_bits+7)//8;data_bytes=dict_bytes+o0
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(o0*8-data_bits)).to_bytes(o0,"big")if o0 else b""
  else:
   sym=bytes(o0)
  payload=dictionary+sym;byte_pad=o0*8-data_bits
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
  jR=(f"-----begin {member_name}-----")
  jK=(f"-----end {member_name}-----")
 else:
  jR=(f"-----BEGIN {member_name}-----")
  jK=(f"-----END {member_name}-----")
 jQ=jR.encode()+eol;jJ=jK.encode()+eol
 so,lt,stats,lines=d5(payload,alphabet_mode,
  line_size,eol)
 (d_count,decimal_digit_count,oc,binary_digit_count,x_count,
  octal_digit_count,jX,jA,oC,kK,
  max_line_len,mean_line_len,mQ,oX,rI,
  total_digit_count)=stats
 oA=len(lines)
 q0=container_mode in("no_header_footer","header_footer_excluded")
 lO=b""if q0 else jQ
 lP=b""if q0 else jJ;body=so+(eol if lines else b"")
 text=lO+body+lP
 split={"header":0 if q0 else 8*len(jR),"header_crlf":0 if
  q0 else 8*len(eol),"d_chars":8*d_count,"decimal_digit_chars":8*
  decimal_digit_count,"backslash_chars":8*oc,"binary_digit_chars":
  8*binary_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*mQ,"other_body_chars":8*
  rI,"line_crlfs":8*len(eol)*oC,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if q0 else 8*len(jK),
  "footer_crlf":0 if q0 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iq=data_bits;jP=total-iq;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not q0:
   if not raw.startswith(jQ):
    ok=False
   raw=raw[len(jQ):]
   if not raw.endswith(jJ):
    ok=False
   raw=raw[:len(raw)-len(jJ)]if jJ else raw
  hV=raw
  if hV!=body:
   ok=False
  ip=bR(hV,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if ip is None:
   ok=False;ip=b""
  lC=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(ip)!=lC:
   ok=False
  if alphabet_mode=="check":
   if len(ip)<4:
    ok=False;ip=b""
   else:
    body,chk=(ip[:-4],ip[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    ip=body
  if ip!=payload:
   ok=False
  if len(ip)!=data_bytes:
   ok=False
  fork=ip
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fG=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fG-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lr=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lr+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lr))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jP/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jP\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oF=((0,n,"decimal",data_mode,n,8*len(jQ),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jR,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oA,len(jQ),lt,oC,byte_pad,len
  (text),lt,oA,jX,len(jJ),len(
  jJ),len(text),line_size,data_mode,len(jQ),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jR.encode()),tuple(jK.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jQ)),("data_bytes",data_bytes),("lines",
  oA),("encoded_chars",lt),("line_breaks",oC),(
  "escape_count",jX),("text_bytes",len(text)),("d_count",d_count
  ),("decimal_digit_count",decimal_digit_count),("backslash_count",
  oc),("binary_digit_count",binary_digit_count),("x_count",x_count
  ),("octal_digit_count",octal_digit_count),("first_escape_pos",
  jA),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",mQ),("digit_distribution",
  oX),("other_body_chars",rI),("body_chars",lt),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":jP,"preamble":jP,
  "payload":iq,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oF,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oC,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jP,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oC,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oC,"archive_pad_bytes":oC,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oA,lt,oC,lt),
  "trailer_hex":(tuple(jJ),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jQ),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jQ),"main_block":len
  (jQ),"file_block":len(jQ),"archive_block_bytes":len(
  jQ)+len(jJ),"dir_offset":len(jQ),
  "dir_length":oA,"offsets":(len(jQ),),"header_bytes":
  jQ,"decimal_text":text,"escape_chars":jX,
  "decimal_data":payload,"decimal_encoded":so}
eV=("primary","boundary","check","minimal","chrprint")
bP=("primary","boundary","check","minimal","chrprint")
bs=("descesc","dent")
bJ=("binesc",)
bQ=("octalesc",)
def el(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def dz(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def en(byte,mode):
 if mode=="minimal":
  return"\\t"+dz(byte)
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
  return"\\t"+el(byte)
 return"\\t"+el(byte)
def cM(data,mode):
 return"".join(en(byte,mode)for byte in data).encode("ascii"
  )
def dA(mode):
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
def cv(m,mode):
 return m.group(1)
def f6(raw,mode):
 iF=mode in bP
 hP=mode in bs
 jj=mode in bJ;mA=mode in bQ
 if iF:
  dist=[0]*3
 elif hP:
  dist=[0]*10
 elif jj:
  dist=[0]*2
 elif mA:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;t_count=0;ternary_digit_count=0;nk=0;decimal_digit_count=0
 x_count=0;j2=0;n0=0;pat=dA(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=cv(m,mode)
   t_count+=token.count(116);nk+=token.count(92);x_count+=token.count(120)
   if iF:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif hP:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif jj:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif mA:
    j2+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    n0+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-t_count-ternary_digit_count-nk-decimal_digit_count\
  -x_count-j2-n0
 total_digit_count=ternary_digit_count+decimal_digit_count+j2+n0
 return(t_count,ternary_digit_count,nk,decimal_digit_count,x_count
  ,j2,ent,first,n0,tuple(dist),other,total_digit_count)
def b6(data,mode,line_size,eol):
 raw=cM(data,mode)
 (t_count,ternary_digit_count,nk,decimal_digit_count,x_count,
  j2,ent,first,n0,dist,other,total_digit_count)=f6(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=en(byte,mode).encode("ascii")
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
 oC=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(t_count,ternary_digit_count,nk,decimal_digit_count,x_count
  ,j2,ent,first,oC,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,n0,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def em(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return b6(data,alphabet_mode,line_size,eol)
def bV(body,mode,line_size,eol,oa):
 if not body:
  return b""if not oa else None
 p4=[];pos=0
 for idx,ln in enumerate(oa):
  sc=body[pos:pos+ln]
  if len(sc)!=ln:
   return None
  pos+=ln;p4.append(sc)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in p4:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(p4)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=dA(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=cv(m,mode)
   if mode in eV:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in bJ:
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
 back=bytes(out);again,_c,_s,_l=b6(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def iE(seq,line_size=64,alphabet_mode="primary",io=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hd(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nq(v))if v else 0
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
  o0=(data_bits+7)//8;data_bytes=dict_bytes+o0
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(o0*8-data_bits)).to_bytes(o0,"big")if o0 else b""
  else:
   sym=bytes(o0)
  payload=dictionary+sym;byte_pad=o0*8-data_bits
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
  jR=(f"-----begin {member_name}-----")
  jK=(f"-----end {member_name}-----")
 else:
  jR=(f"-----BEGIN {member_name}-----")
  jK=(f"-----END {member_name}-----")
 jQ=jR.encode()+eol;jJ=jK.encode()+eol
 so,lt,stats,lines=em(payload,alphabet_mode,
  line_size,eol)
 (t_count,ternary_digit_count,oc,decimal_digit_count,x_count,
  octal_digit_count,jX,jA,oC,kK,
  max_line_len,mean_line_len,mQ,oX,rI,
  total_digit_count)=stats
 oA=len(lines)
 q0=container_mode in("no_header_footer","header_footer_excluded")
 lO=b""if q0 else jQ
 lP=b""if q0 else jJ;body=so+(eol if lines else b"")
 text=lO+body+lP
 split={"header":0 if q0 else 8*len(jR),"header_crlf":0 if
  q0 else 8*len(eol),"t_chars":8*t_count,"ternary_digit_chars":8*
  ternary_digit_count,"backslash_chars":8*oc,"decimal_digit_chars"
  :8*decimal_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*mQ,"other_body_chars":8*
  rI,"line_crlfs":8*len(eol)*oC,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if q0 else 8*len(jK),
  "footer_crlf":0 if q0 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iq=data_bits;jP=total-iq;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not q0:
   if not raw.startswith(jQ):
    ok=False
   raw=raw[len(jQ):]
   if not raw.endswith(jJ):
    ok=False
   raw=raw[:len(raw)-len(jJ)]if jJ else raw
  hV=raw
  if hV!=body:
   ok=False
  ip=bV(hV,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if ip is None:
   ok=False;ip=b""
  lC=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(ip)!=lC:
   ok=False
  if alphabet_mode=="check":
   if len(ip)<4:
    ok=False;ip=b""
   else:
    body,chk=(ip[:-4],ip[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    ip=body
  if ip!=payload:
   ok=False
  if len(ip)!=data_bytes:
   ok=False
  fork=ip
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fG=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fG-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lr=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lr+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lr))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jP/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jP\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oF=((0,n,"ternary",data_mode,n,8*len(jQ),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jR,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oA,len(jQ),lt,oC,byte_pad,len
  (text),lt,oA,jX,len(jJ),len(
  jJ),len(text),line_size,data_mode,len(jQ),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jR.encode()),tuple(jK.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jQ)),("data_bytes",data_bytes),("lines",
  oA),("encoded_chars",lt),("line_breaks",oC),(
  "escape_count",jX),("text_bytes",len(text)),("t_count",t_count
  ),("ternary_digit_count",ternary_digit_count),("backslash_count",
  oc),("decimal_digit_count",decimal_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  jA),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",mQ),("digit_distribution",
  oX),("other_body_chars",rI),("body_chars",lt),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":jP,"preamble":jP,
  "payload":iq,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oF,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oC,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jP,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oC,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oC,"archive_pad_bytes":oC,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oA,lt,oC,lt),
  "trailer_hex":(tuple(jJ),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jQ),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jQ),"main_block":len
  (jQ),"file_block":len(jQ),"archive_block_bytes":len(
  jQ)+len(jJ),"dir_offset":len(jQ),
  "dir_length":oA,"offsets":(len(jQ),),"header_bytes":
  jQ,"ternary_text":text,"escape_chars":jX,
  "ternary_data":payload,"ternary_encoded":so}
cD=("primary","boundary","check","minimal","chrprint")
bk=("primary","boundary","check","minimal",
 "chrprint")
be=("ternesc",)
bc=("descesc","dent")
bh=("binesc",)
bl=("octalesc",)
def cn(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def b3(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def ba(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def cq(byte,mode):
 if mode=="minimal":
  return"\\q"+b3(byte)
 if mode=="ternesc":
  return"\\t"+ba(byte)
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
  return"\\q"+cn(byte)
 return"\\q"+cn(byte)
def bT(data,mode):
 return"".join(cq(byte,mode)for byte in data).encode(
  "ascii")
def b4(mode):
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
def dw(raw,mode):
 eI=mode in bk
 iF=mode in be
 hP=mode in bc
 jj=mode in bh
 mA=mode in bl
 if eI:
  dist=[0]*4
 elif iF:
  dist=[0]*3
 elif hP:
  dist=[0]*10
 elif jj:
  dist=[0]*2
 elif mA:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;q_count=0;quaternary_digit_count=0;nk=0;ternary_digit_count=0
 x_count=0;j2=0;n0=0;pat=b4(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=bK(m,mode)
   q_count+=token.count(113);nk+=token.count(92);x_count+=token.count(120)
   if eI:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif iF:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif hP:
    for c in digits:
     dist[c-48]+=1
   elif jj:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif mA:
    j2+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    n0+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-q_count-quaternary_digit_count-nk-ternary_digit_count\
  -x_count-j2-n0
 total_digit_count=quaternary_digit_count+ternary_digit_count+j2\
  +n0
 return(q_count,quaternary_digit_count,nk,ternary_digit_count,
  x_count,j2,ent,first,n0,tuple(dist),other,
  total_digit_count)
def bE(data,mode,line_size,eol):
 raw=bT(data,mode)
 (q_count,quaternary_digit_count,nk,ternary_digit_count,x_count,
  j2,ent,first,n0,dist,other,total_digit_count)=dw(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=cq(byte,mode).encode("ascii")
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
 oC=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(q_count,quaternary_digit_count,nk,ternary_digit_count,
  x_count,j2,ent,first,oC,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,n0,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def co(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bE(data,alphabet_mode,line_size,eol)
def bo(body,mode,line_size,eol,oa):
 if not body:
  return b""if not oa else None
 p4=[];pos=0
 for idx,ln in enumerate(oa):
  sc=body[pos:pos+ln]
  if len(sc)!=ln:
   return None
  pos+=ln;p4.append(sc)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in p4:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(p4)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=b4(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=bK(m,mode)
   if mode in cD:
    value=int(digits,4)
   elif mode in be:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in bh:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in bl:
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
 back=bytes(out);again,_c,_s,_l=bE(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def eH(seq,line_size=64,alphabet_mode="primary",io
 ="primary",line_mode="crlf",label_mode="primary",container_mode=
 "primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hd(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nq(v))if v else 0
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
  o0=(data_bits+7)//8;data_bytes=dict_bytes+o0
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(o0*8-data_bits)).to_bytes(o0,"big")if o0 else b""
  else:
   sym=bytes(o0)
  payload=dictionary+sym;byte_pad=o0*8-data_bits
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
  jR=(f"-----begin {member_name}-----")
  jK=(f"-----end {member_name}-----")
 else:
  jR=(f"-----BEGIN {member_name}-----")
  jK=(f"-----END {member_name}-----")
 jQ=jR.encode()+eol;jJ=jK.encode()+eol
 so,lt,stats,lines=co(payload,alphabet_mode,
  line_size,eol)
 (q_count,quaternary_digit_count,oc,ternary_digit_count,x_count,
  octal_digit_count,jX,jA,oC,kK,
  max_line_len,mean_line_len,mQ,oX,rI,
  total_digit_count)=stats
 oA=len(lines)
 q0=container_mode in("no_header_footer","header_footer_excluded")
 lO=b""if q0 else jQ
 lP=b""if q0 else jJ;body=so+(eol if lines else b"")
 text=lO+body+lP
 split={"header":0 if q0 else 8*len(jR),"header_crlf":0 if
  q0 else 8*len(eol),"q_chars":8*q_count,"quaternary_digit_chars":8
  *quaternary_digit_count,"backslash_chars":8*oc,
  "ternary_digit_chars":8*ternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*mQ,
  "other_body_chars":8*rI,"line_crlfs":8*len(eol)*oC,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if q0 else 8*
  len(jK),"footer_crlf":0 if q0 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iq=data_bits;jP=total-iq;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not q0:
   if not raw.startswith(jQ):
    ok=False
   raw=raw[len(jQ):]
   if not raw.endswith(jJ):
    ok=False
   raw=raw[:len(raw)-len(jJ)]if jJ else raw
  hV=raw
  if hV!=body:
   ok=False
  ip=bo(hV,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if ip is None:
   ok=False;ip=b""
  lC=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(ip)!=lC:
   ok=False
  if alphabet_mode=="check":
   if len(ip)<4:
    ok=False;ip=b""
   else:
    body,chk=(ip[:-4],ip[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    ip=body
  if ip!=payload:
   ok=False
  if len(ip)!=data_bytes:
   ok=False
  fork=ip
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fG=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fG-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lr=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lr+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lr))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jP/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jP\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oF=((0,n,"quaternary",data_mode,n,8*len(jQ),8*data_bytes
  ,byte_pad,data_bytes),)
 header_vals=(jR,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oA,len(jQ),lt,oC,byte_pad,len
  (text),lt,oA,jX,len(jJ),len(
  jJ),len(text),line_size,data_mode,len(jQ),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jR.encode()),tuple(jK.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jQ)),("data_bytes",data_bytes),("lines",
  oA),("encoded_chars",lt),("line_breaks",oC),(
  "escape_count",jX),("text_bytes",len(text)),("q_count",q_count
  ),("quaternary_digit_count",quaternary_digit_count),("backslash_count",
  oc),("ternary_digit_count",ternary_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  jA),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",mQ),("digit_distribution",
  oX),("other_body_chars",rI),("body_chars",lt),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":jP,"preamble":jP,
  "payload":iq,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oF,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oC,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jP,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oC,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oC,"archive_pad_bytes":oC,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oA,lt,oC,lt),
  "trailer_hex":(tuple(jJ),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jQ),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jQ),"main_block":len
  (jQ),"file_block":len(jQ),"archive_block_bytes":len(
  jQ)+len(jJ),"dir_offset":len(jQ),
  "dir_length":oA,"offsets":(len(jQ),),"header_bytes":
  jQ,"quaternary_text":text,"escape_chars":jX,
  "quaternary_data":payload,"quaternary_encoded":so}
eT=("primary","boundary","check","minimal","chrprint")
bN=("primary","boundary","check","minimal","chrprint")
bf=("quatesc",)
br=("ternesc",)
bq=("descesc","dent")
bI=("binesc",)
bO=("octalesc",)
def ed(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def dx(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def bb(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def bp(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def ef(byte,mode):
 if mode=="minimal":
  return"\\5"+dx(byte)
 if mode=="quatesc":
  return"\\q"+bb(byte)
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
  return"\\5"+ed(byte)
 return"\\5"+ed(byte)
def cJ(data,mode):
 return"".join(ef(byte,mode)for byte in data).encode("ascii"
  )
def dy(mode):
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
def cr(m,mode):
 return m.group(1)
def f0(raw,mode):
 iu=mode in bN
 eI=mode in bf
 iF=mode in br
 hP=mode in bq
 jj=mode in bI;mA=mode in bO
 if iu:
  dist=[0]*5
 elif eI:
  dist=[0]*4
 elif iF:
  dist=[0]*3
 elif hP:
  dist=[0]*10
 elif jj:
  dist=[0]*2
 elif mA:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;five_count=0;senary_digit_count=0;nk=0
 quaternary_digit_count=0;x_count=0;j2=0;n0=0
 pat=dy(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=cr(m,mode)
   if iu:
    five_count+=token.count(53)
   nk+=token.count(92);x_count+=token.count(120)
   if iu:
    senary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif eI:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif iF:
    for c in digits:
     dist[c-48]+=1
   elif hP:
    for c in digits:
     dist[c-48]+=1
   elif jj:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif mA:
    j2+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    n0+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-five_count-senary_digit_count-nk-quaternary_digit_count\
  -x_count-j2-n0
 total_digit_count=senary_digit_count+quaternary_digit_count+j2+n0
 return(five_count,senary_digit_count,nk,quaternary_digit_count,
  x_count,j2,ent,first,n0,tuple(dist),other,
  total_digit_count)
def b5(data,mode,line_size,eol):
 raw=cJ(data,mode)
 (five_count,senary_digit_count,nk,quaternary_digit_count,x_count,
  j2,ent,first,n0,dist,other,total_digit_count)=f0(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=ef(byte,mode).encode("ascii")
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
 oC=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(five_count,senary_digit_count,nk,quaternary_digit_count,
  x_count,j2,ent,first,oC,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,n0,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def ee(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return b5(data,alphabet_mode,line_size,eol)
def bU(body,mode,line_size,eol,oa):
 if not body:
  return b""if not oa else None
 p4=[];pos=0
 for idx,ln in enumerate(oa):
  sc=body[pos:pos+ln]
  if len(sc)!=ln:
   return None
  pos+=ln;p4.append(sc)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in p4:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(p4)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=dy(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=cr(m,mode)
   if mode in eT:
    value=int(digits,5)
   elif mode in bf:
    value=int(digits,4)
   elif mode in br:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in bI:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in bO:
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
 back=bytes(out);again,_c,_s,_l=b5(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def it(seq,line_size=64,alphabet_mode="primary",io=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hd(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nq(v))if v else 0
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
  o0=(data_bits+7)//8;data_bytes=dict_bytes+o0
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(o0*8-data_bits)).to_bytes(o0,"big")if o0 else b""
  else:
   sym=bytes(o0)
  payload=dictionary+sym;byte_pad=o0*8-data_bits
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
  jR=(f"-----begin {member_name}-----")
  jK=(f"-----end {member_name}-----")
 else:
  jR=(f"-----BEGIN {member_name}-----")
  jK=(f"-----END {member_name}-----")
 jQ=jR.encode()+eol;jJ=jK.encode()+eol
 so,lt,stats,lines=ee(payload,alphabet_mode,
  line_size,eol)
 (five_count,senary_digit_count,oc,quaternary_digit_count,x_count,
  octal_digit_count,jX,jA,oC,kK,
  max_line_len,mean_line_len,mQ,oX,rI,
  total_digit_count)=stats
 oA=len(lines)
 q0=container_mode in("no_header_footer","header_footer_excluded")
 lO=b""if q0 else jQ
 lP=b""if q0 else jJ;body=so+(eol if lines else b"")
 text=lO+body+lP
 split={"header":0 if q0 else 8*len(jR),"header_crlf":0 if
  q0 else 8*len(eol),"five_chars":8*five_count,"senary_digit_chars"
  :8*senary_digit_count,"backslash_chars":8*oc,
  "quaternary_digit_chars":8*quaternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*mQ,
  "other_body_chars":8*rI,"line_crlfs":8*len(eol)*oC,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if q0 else 8*
  len(jK),"footer_crlf":0 if q0 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iq=data_bits;jP=total-iq;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not q0:
   if not raw.startswith(jQ):
    ok=False
   raw=raw[len(jQ):]
   if not raw.endswith(jJ):
    ok=False
   raw=raw[:len(raw)-len(jJ)]if jJ else raw
  hV=raw
  if hV!=body:
   ok=False
  ip=bU(hV,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if ip is None:
   ok=False;ip=b""
  lC=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(ip)!=lC:
   ok=False
  if alphabet_mode=="check":
   if len(ip)<4:
    ok=False;ip=b""
   else:
    body,chk=(ip[:-4],ip[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    ip=body
  if ip!=payload:
   ok=False
  if len(ip)!=data_bytes:
   ok=False
  fork=ip
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fG=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fG-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lr=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lr+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lr))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jP/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jP\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oF=((0,n,"quinary",data_mode,n,8*len(jQ),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jR,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oA,len(jQ),lt,oC,byte_pad,len
  (text),lt,oA,jX,len(jJ),len(
  jJ),len(text),line_size,data_mode,len(jQ),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jR.encode()),tuple(jK.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jQ)),("data_bytes",data_bytes),("lines",
  oA),("encoded_chars",lt),("line_breaks",oC),(
  "escape_count",jX),("text_bytes",len(text)),("five_count",
  five_count),("senary_digit_count",senary_digit_count),(
  "backslash_count",oc),("quaternary_digit_count",
  quaternary_digit_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",jA),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  mQ),("digit_distribution",oX),("other_body_chars",
  rI),("body_chars",lt),("total_digit_count",
  total_digit_count))
 return{"total":total,"header":jP,"preamble":jP,
  "payload":iq,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oF,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oC,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jP,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oC,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oC,"archive_pad_bytes":oC,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oA,lt,oC,lt),
  "trailer_hex":(tuple(jJ),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jQ),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jQ),"main_block":len
  (jQ),"file_block":len(jQ),"archive_block_bytes":len(
  jQ)+len(jJ),"dir_offset":len(jQ),
  "dir_length":oA,"offsets":(len(jQ),),"header_bytes":
  jQ,"quinary_text":text,"escape_chars":jX,
  "quinary_data":payload,"quinary_encoded":so}
def cd(seq,line_size=64,alphabet_mode="primary",
 io="primary",line_mode="crlf",label_mode="primary",
 container_mode="primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hd(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nq(v))if v else 0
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
  o0=(data_bits+7)//8;data_bytes=dict_bytes+o0
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(o0*8-data_bits)).to_bytes(o0,"big")if o0 else b""
  else:
   sym=bytes(o0)
  payload=dictionary+sym;byte_pad=o0*8-data_bits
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
  jR=(f"-----begin {member_name}-----")
  jK=(f"-----end {member_name}-----")
 else:
  jR=(f"-----BEGIN {member_name}-----")
  jK=(f"-----END {member_name}-----")
 jQ=jR.encode()+eol;jJ=jK.encode()+eol
 so,lt,stats,lines=bC(payload,
  alphabet_mode,line_size,eol)
 (f_count,hentriacontary_digit_count,oc,triacontary_digit_count,
  x_count,octal_digit_count,jX,jA,oC,kK,
  max_line_len,mean_line_len,mQ,oX,rI,
  total_digit_count)=stats
 oA=len(lines)
 q0=container_mode in("no_header_footer","header_footer_excluded")
 lO=b""if q0 else jQ
 lP=b""if q0 else jJ;body=so+(eol if lines else b"")
 text=lO+body+lP
 split={"header":0 if q0 else 8*len(jR),"header_crlf":0 if
  q0 else 8*len(eol),"f_chars":8*f_count,
  "hentriacontary_digit_chars":8*hentriacontary_digit_count,
  "backslash_chars":8*oc,"triacontary_digit_chars":8*
  triacontary_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*mQ,"other_body_chars":8*
  rI,"line_crlfs":8*len(eol)*oC,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if q0 else 8*len(jK),
  "footer_crlf":0 if q0 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iq=data_bits;jP=total-iq;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not q0:
   if not raw.startswith(jQ):
    ok=False
   raw=raw[len(jQ):]
   if not raw.endswith(jJ):
    ok=False
   raw=raw[:len(raw)-len(jJ)]if jJ else raw
  hV=raw
  if hV!=body:
   ok=False
  ip=a8(hV,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if ip is None:
   ok=False;ip=b""
  lC=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(ip)!=lC:
   ok=False
  if alphabet_mode=="check":
   if len(ip)<4:
    ok=False;ip=b""
   else:
    body,chk=(ip[:-4],ip[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    ip=body
  if ip!=payload:
   ok=False
  if len(ip)!=data_bytes:
   ok=False
  fork=ip
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fG=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fG-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lr=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lr+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lr))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jP/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jP\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oF=((0,n,"icosididary",data_mode,n,8*len(jQ),8*
  data_bytes,byte_pad,data_bytes),)
 header_vals=(jR,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oA,len(jQ),lt,oC,byte_pad,len
  (text),lt,oA,jX,len(jJ),len(
  jJ),len(text),line_size,data_mode,len(jQ),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jR.encode()),tuple(jK.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jQ)),("data_bytes",data_bytes),("lines",
  oA),("encoded_chars",lt),("line_breaks",oC),(
  "escape_count",jX),("text_bytes",len(text)),("f_count",f_count
  ),("hentriacontary_digit_count",hentriacontary_digit_count),(
  "backslase_count",oc),("triacontary_digit_count",
  triacontary_digit_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",jA),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  mQ),("digit_distribution",oX),("other_body_chars",
  rI),("body_chars",lt),("total_digit_count",
  total_digit_count))
 return{"total":total,"header":jP,"preamble":jP,
  "payload":iq,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oF,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oC,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jP,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oC,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oC,"archive_pad_bytes":oC,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oA,lt,oC,lt),
  "trailer_hex":(tuple(jJ),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jQ),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jQ),"main_block":len
  (jQ),"file_block":len(jQ),"archive_block_bytes":len(
  jQ)+len(jJ),"dir_offset":len(jQ),
  "dir_length":oA,"offsets":(len(jQ),),"header_bytes":
  jQ,"hentriacontary_text":text,"escape_chars":jX,
  "hentriacontary_data":payload,"hentriacontary_encoded":so}
def bF(ids):
 key=tuple(ids)
 if key in eS:
  return eS[key]
 result=aK(list(ids));eS[key]=result
 return result
def aK(ids):
 freq=jL(ids);n,v=len(ids),len(freq);vk=vk_of(freq)
 freqs=list(freq.values());v1,v2=vk.get(1,0),vk.get(2,0)
 h=dQ(freq)if n else 0.0;h_bits=h/math.log(2)
 ln_v=math.log(v)if v>1 else 0.0;even=ratio(h,ln_v)
 plugin=(r12(h),r12(h_bits),r12(h/math.log(10)),r12(math.exp(h))if n else
  0.0,r12(even),r12(1-even)if ln_v>0 else 0.0,r12(ln_v-h)if v else 0.0)
 core=cd(ids)
 di=float(cd(ids,alphabet_mode=
  "triacontesc")["total"])
 cy=float(cd(ids,alphabet_mode=
  "enneaicosesc")["total"])
 dd=float(cd(ids,alphabet_mode=
  "octaicosesc")["total"])
 cA=float(cd(ids,alphabet_mode=
  "heptaicosesc")["total"])
 c8=float(cd(ids,alphabet_mode=
  "hexaicosesc")["total"])
 cC=float(cd(ids,alphabet_mode=
  "pentaicosesc")["total"])
 bY=float(cd(ids,alphabet_mode=
  "icositetresc")["total"])
 cB=float(cd(ids,alphabet_mode=
  "icositriesc")["total"])
 c9=float(cd(ids,alphabet_mode=
  "icosididesc")["total"])
 da=float(cd(ids,alphabet_mode=
  "icosihenesc")["total"])
 gq=float(cd(ids,alphabet_mode="icosaesc")[
  "total"])
 cU=float(cd(ids,alphabet_mode="enneaesc"
  )["total"])
 dO=float(cd(ids,alphabet_mode="octaesc")[
  "total"])
 c6=float(cd(ids,alphabet_mode="heptaesc"
  )["total"])
 dH=float(cd(ids,alphabet_mode="hexaesc")[
  "total"])
 de=float(cd(ids,alphabet_mode="pentaesc"
  )["total"])
 dh=float(cd(ids,alphabet_mode="tetraesc"
  )["total"])
 eK=float(cd(ids,alphabet_mode="triesc")[
  "total"])
 ew=float(cd(ids,alphabet_mode="duoesc")[
  "total"])
 fL=float(cd(ids,alphabet_mode="unesc")[
  "total"])
 ij=float(cd(ids,alphabet_mode="nonesc")[
  "total"])
 fy=float(cd(ids,alphabet_mode="octesc")[
  "total"])
 eJ=float(cd(ids,alphabet_mode="septesc")[
  "total"])
 iw=float(cd(ids,alphabet_mode="senesc")[
  "total"])
 gC=float(it(ids)["total"])
 dR=float(eH(ids)["total"])
 gK=float(iE(ids)["total"])
 gb=float(hO(ids)["total"])
 hD=float(ji(ids)["total"])
 n1=float(qv(ids)["total"]);j3=float(mz(ids)["total"])
 kj=float(mL(ids)["total"])
 j7=float(mG(ids)["total"]);qA=float(sE(ids)["total"])
 nB=float(p8(ids)["total"]);lX=float(nZ(ids)["total"])
 mT=float(o7(ids)["total"]);mX=float(o9(ids)["total"])
 mE=float(oI(ids)["total"]);oE=float(rc(ids)["total"])
 ri=float(s8(ids)["total"]);hA=float(jf(ids)["total"])
 pg=float(rS(ids)["total"])
 hv=float(ja(ids)["total"])
 hx=float(jc(ids)["total"])
 hw=float(jb(ids)["total"])
 hz=float(je(ids)["total"])
 ht=float(i8(ids)["total"])
 hu=float(i9(ids)["total"])
 hy=float(jd(ids)["total"])
 m3=float(pf(ids)["total"]);pe=float(rQ(ids)["total"])
 pa=float(rN(ids)["total"]);n3=float(qx(ids)["total"])
 n2=float(qw(ids)["total"]);nX=float(qt(ids)["total"])
 pb=float(rO(ids)["total"]);oD=float(rb(ids)["total"])
 pn=float(rU(ids)["total"]);ni=float(pS(ids)["total"])
 n9=float(qG(ids)["total"]);nj=float(pT(ids)["total"])
 np=float(pZ(ids)["total"]);oM=float(rj(ids)["total"])
 pR=float(r3(ids)["total"]);lq=float(nA(ids)["total"])
 o3=float(rH(ids)["total"])
 ix=float(kh(ids)["total"])
 pl=float(rT(ids)["total"]);m4=float(pm(ids)["total"])
 lR=float(nY(ids)["total"]);rR=float(tE(ids)["total"])
 jo=float(k6(ids)["total"]);oq=float(qT(ids)["total"])
 fj=float(f7(ids,0.5)[0])if n else 0.0
 jZ=float(me(ids)["total"])
 mf=float(oo(ids)["total"]);mc=float(ol(ids)["total"])
 oj=float(qP(ids)["total"]);md=float(om(ids)["total"])
 on=float(qR(ids)["total"])
 iA=float(kn(ids)["total"])
 oi=float(qM(ids)["total"]);m5=float(po(ids)["total"])
 hF=float(jn(ids)["total"])
 gc=float(hQ(ids)["total"]);b_lz=float(core["total"])
 per_token=ratio(b_lz,n);occ_lengths=core["allocated"];sm=lw(ids)
 pm_c=s3(ids);gol=jN(ids);rans_c=oL(ids);tans_c=o2(ids)
 n8,_,_=h3(freq)
 lY=float(sum(f*n8[x]for x,f in freq.items()))
 gH=float(sum(f*(0 if f==n else math.ceil(-math.log2(f/n)))for
  f in freq.values()))if n else 0.0
 sF=n*h_bits;_,qO=sJ(ids);bwt=pY(ids);ppm=rg(ids)
 ctw=p9(ids);rep=fC(ids);dmc=qf(ids)
 mg=float(op(ids)["total"])
 il=[("hentriacontary",b_lz),("triacontary",di),
  ("enneaicosary",cy),("octaicosary",dd),(
  "heptaicosary",cA),("hexaicosary",c8),(
  "pentaicosary",cC),("icositetradary",
  bY),("icositridary",cB),(
  "icosididary",c9),("icosihenary",da),(
  "icosary",gq),("enneadecary",cU),(
  "octodecary",dO),("heptadecary",c6),(
  "hexadecary",dH),("pentadecary",de),(
  "tetradecary",dh),("tridecary",eK),(
  "duodecary",ew),("undecary",fL),("nonary",
  ij),("octonary",fy),("septenary",eJ)
  ,("senary",iw),("quinary",gC),("quaternary",
  dR),("ternary",gK),("decimal",gb),(
  "binary",hD),("hex",n1),("octal",j3),("shell"
  ,kj),("regex",j7),("js",qA),("css",nB),(
  "hent",lX),("uesc",mT),("utf7",mX),("puny",
  mE),("pct",oE),("qp",ri),("base91",hA),(
  "z85",pg),("base45",hv),("base62",hx),(
  "base58",hw),("base85",hz),("base16",ht),
  ("base32",hu),("base64",hy),("yenc",m3),(
  "xxe",pe),("uue",pa),("hqx",n3),("hog",n2),
  ("grp",nX),("wad",pb),("pak",oD),("zoo",pn)
  ,("arc",ni),("lha",n9),("arj",nj),("cab",np
  ),("rar",oM),("ar",pR),("cpio",lq),("tar",
  o3),("7z",ix),("zip",pl),("zlib",m4),(
  "gzip",lR),("xz",rR),("bzip2",jo),("lzx",
  oq),("lznt1",jZ),("lzrw",mf),("lzjb",mc
  ),("lzf",oj),("lzma",md),("lzo",on),("snappy",
  iA),("lz4",oi),("zstd",m5),("brotli",
  hF),("deflate",gc),("lzss",mg),("lzw",
  float(qS(ids)["total"])),("lz77",mg),("adaptive_huffman",
  float(f8(ids))),("elias_delta",float(sm["totals"][
  "delta"])),("elias_gamma",float(sm["totals"]["gamma"])),(
  "elias_omega",float(sm["totals"]["omega"])),("package_merge",float
  (pm_c["total"])),("golomb",float(gol["total"])),("huffman",lY),
  ("shannon_length",gH),("fixed_length",float(n*nq(v))
  if v>1 else 0.0),("byte_8n",float(8*n)),("arithmetic_ideal",sF),(
  "arithmetic_terminated",sF+2 if n else 0.0),("adaptive_arithmetic"
  ,fj),("tans",tans_c["total_bits"]),("rans",rans_c[
  "total_bits"]),("dmc",dmc["total_bits"]),("repair",rep["b_fixed"]),(
  "ctw",ctw["total_bits"]),("ppm",ppm["total_bits"]),("bwt_mtf",bwt[
  "b_mtf"]),("lz78",qO)]
 jr=tuple((label,r12(other),r12(b_lz-other),r12(ratio(b_lz,other
  )),r12(other-b_lz),r12(ratio(other,b_lz)))for label,other in
  il)
 elems=core["elements"];counts=core["counts"];oe=counts.get("literal",0)
 rep_n=0;lD=0;tr=oe;ib=core["archive_blocks"]
 fJ=core["extra_n"];r8=core["chunks"]
 def oZ(vals):
  return(r12(sR(vals)),r12(ow(vals)),min(vals)if vals else 0,
   max(vals)if vals else 0,r12(s4(vals)))
 def nF(vals):
  cnts=Counter(vals)
  return tuple((x,cnts[x],r12(ratio(cnts[x],len(vals))))for x in sorted(
   cnts))
 def lg(pairs):
  tot=sum(c for _lab,c in pairs)
  return tuple((lab,c,r12(ratio(c,tot)))for lab,c in pairs)
 lit_freq=core["lit_freq"];qI=[(x,lit_freq.get(x,0))for x in core["distinct"]]
 sH=sorted(qI,key=lambda r:(-r[1],repr(r[0])))[:10]
 l8=sorted(qI,key=lambda r:(r[1],repr(r[0])))[:10]
 width_v=nq(v)if v>1 else 0;header=core["header"];payload=core["payload"]
 split=core["split"]
 mN=tuple((label,bits,r12(ratio(bits,b_lz)))for label,bits in((
  "header",split["header"]),("header_crlf",split["header_crlf"]),(
  "f_chars",split["f_chars"]),("hentriacontary_digit_chars",split[
  "hentriacontary_digit_chars"]),("backslash_chars",split[
  "backslash_chars"]),("triacontary_digit_chars",split[
  "triacontary_digit_chars"]),("x_chars",split["x_chars"]),(
  "octal_digit_chars",split["octal_digit_chars"]),("hex_digit_chars",
  split["hex_digit_chars"]),("other_body_chars",split["other_body_chars"]
  ),("line_crlfs",split["line_crlfs"]),("final_crlf",split["final_crlf"])
  ,("footer",split["footer"]),("footer_crlf",split["footer_crlf"]),))
 tk=tuple((label,r12(other),r12(other-b_lz),r12(ratio(other,b_lz)))
  for label,other in(("fixed_length",float(n*width_v)),("stored",float(8+
  8*n)),("byte_8n",float(8*n))))
 ml_vals=core["ml_vals"];of_vals=core["of_vals"];jp=[e[6]for e in elems]
 gB=(core["total"],r12(per_token),r12(ratio(payload,n)),r12(
  per_token-h_bits),r12(ratio(per_token,h_bits)),r12(ratio(h_bits,
  per_token)),r12(b_lz-sF),header,payload,r12(ratio(header,b_lz)),
  r12(ratio(payload,b_lz)),tr,oe,rep_n,lD,r8,
  ib,fJ,n,r12(ratio(tr,n)),r12(ratio(n,n)),r12
  (ratio(rep_n+lD,tr)),oZ(ml_vals),oZ(of_vals)
  ,oZ(jp),nF(ml_vals),nF(of_vals),nF
  (core["rep_slots"]),nF([e[2]for e in elems]),mN,(core[
  "wlit"],core["chunk_size"],core["window"]),(r8,ib,
  fJ),(tr,r8,n),tuple(sH),tuple(l8),(
  core["decode_ok"],core["covered"],core["consumed"],core["trailing"]),
  tk,lg((("ml_2",sum(1 for x in ml_vals if x==2)),("ml_3",
  sum(1 for x in ml_vals if x==3)),("ml_4_6",sum(1 for x in ml_vals if 4
  <=x<=6)),("ml_7_12",sum(1 for x in ml_vals if 7<=x<=12)),("ml_13_32",
  sum(1 for x in ml_vals if 13<=x<=32)),("ml_33_plus",sum(1 for x in
  ml_vals if x>=33)))),lg((("of_1",sum(1 for x in of_vals if x==1
  )),("of_2",sum(1 for x in of_vals if x==2)),("of_3_4",sum(1 for x in
  of_vals if 3<=x<=4)),("of_5_8",sum(1 for x in of_vals if 5<=x<=8)),(
  "of_9_32",sum(1 for x in of_vals if 9<=x<=32)),("of_33_plus",sum(1 for
  x in of_vals if x>=33)))),tuple((lab,c,r12(ratio(c,tot)))for lab,c,tot
  in(("entry",r8,r8),("header_block",ib,r8),(
  "extra_block",fJ,r8),("token",tr,tr),(
  "literal",oe,tr),("rep_match",rep_n,tr),(
  "explicit_match",lD,tr),("match",rep_n+lD,tr)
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
 kq=(list(elems[:10]),list(elems[max(0,len(elems)-10):]))
 ks=sorted({k for k in(1,2,4,8,16,32,64,128,256)if k<=n}|({n}if n else
  set()))
 j5,prev=[],None
 for k in ks:
  pc=cd(ids[:k]);pay_k=pc["total"];elem_k=len(pc["elements"])
  vals=(float(pay_k),ratio(pay_k,k),ratio(pay_k,k))
  if prev is None:
   si=(0.0,)*6
  else:
   si=(r12(vals[0]-prev[0]),r12(ratio(vals[0],prev[0])),r12(vals[1]-
    prev[1]),r12(ratio(vals[1],prev[1])),r12(vals[2]-prev[2]),r12(ratio(
    vals[2],prev[2])))
  j5.append((k,elem_k,pay_k,r12(vals[1]),r12(vals[2]))+si);prev=vals
 bX=(gB,jr,kq,tuple(
  j5))
 primary=per_token
 def kr(label,seq=None,**kw):
  if seq is None:
   seq=ids
  seq=list(seq);c=cd(seq,**kw);bpt=ratio(c["total"],len(seq))
  return(label,c["total"],r12(bpt),c["header"],c["payload"],len(c[
   "elements"]),c["counts"].get("rep_match",0)+c["counts"].get(
   "explicit_match",0),c["counts"].get("uncompressed_chunk",0),r12(bpt-
   per_token),r12(ratio(bpt,per_token)),c["decode_ok"])
 hapax={x for x,f in freq.items()if f==1};dis={x for x,f in freq.items()if f<2}
 def k7(cap_k):
  seen=Counter();out=[]
  for x in ids:
   seen[x]+=1;out.append(x if seen[x]<=cap_k else"__overflow__")
  return out
 iG=[kr("line_76",line_size=76),kr("line_72",
  line_size=72),kr("no_wrapping",line_size=0),kr(
  "escape_boundary_60",alphabet_mode="boundary",line_size=60),kr
  ("minimal_hentriacontary",alphabet_mode="minimal"),kr(
  "triacontary_escape",alphabet_mode="triacontesc"),kr(
  "enneaicosary_escape",alphabet_mode="enneaicosesc"),kr(
  "octaicosary_escape",alphabet_mode="octaicosesc"),kr(
  "heptaicosary_escape",alphabet_mode="heptaicosesc"),kr(
  "hexaicosary_escape",alphabet_mode="hexaicosesc"),kr(
  "pentaicosary_escape",alphabet_mode="pentaicosesc"),kr(
  "icositetradary_escape",alphabet_mode="icositetresc"),kr(
  "icositridary_escape",alphabet_mode="icositriesc"),kr(
  "icosididary_escape",alphabet_mode="icosididesc"),kr(
  "icosihenary_escape",alphabet_mode="icosihenesc"),kr(
  "icosary_escape",alphabet_mode="icosaesc"),kr(
  "enneadecary_escape",alphabet_mode="enneaesc"),kr(
  "octodecary_escape",alphabet_mode="octaesc"),kr(
  "heptadecary_escape",alphabet_mode="heptaesc"),kr(
  "hexadecary_escape",alphabet_mode="hexaesc"),kr(
  "pentadecary_escape",alphabet_mode="pentaesc"),kr(
  "tetradecary_escape",alphabet_mode="tetraesc"),kr(
  "tridecary_escape",alphabet_mode="triesc"),kr(
  "duodecary_escape",alphabet_mode="duoesc"),kr(
  "undecary_escape",alphabet_mode="unesc"),kr("nonary_escape",
  alphabet_mode="nonesc"),kr("octonary_escape",alphabet_mode=
  "octesc"),kr("septenary_escape",alphabet_mode="septesc"),
  kr("senary_escape",alphabet_mode="senesc"),kr(
  "quinary_escape",alphabet_mode="quinesc"),kr(
  "quaternary_escape",alphabet_mode="quatesc"),kr(
  "ternary_escape",alphabet_mode="ternesc"),kr("decimal_escape",
  alphabet_mode="descesc"),kr("decimal_entity",alphabet_mode=
  "dent"),kr("binary_escape",alphabet_mode="binesc"),kr
  ("hex_escape",alphabet_mode="hexesc"),kr("octal_escape",
  alphabet_mode="octalesc"),kr("shell_escape",alphabet_mode=
  "shellesc"),kr("regex_escape",alphabet_mode="regexesc"),
  kr("js_escape",alphabet_mode="jsesc"),kr("css_escape"
  ,alphabet_mode="cssesc"),kr("html_entity",alphabet_mode="hent"
  ),kr("chr_printable",alphabet_mode="chrprint"),kr(
  "checksum_double_sha256",alphabet_mode="check"),kr("lf",
  line_mode="lf"),kr("longer_label",label_mode="longer"),
  kr("no_header_footer",container_mode="no_header_footer"),
  kr("header_footer_excluded",container_mode=
  "header_footer_excluded"),kr("crlfs_excluded",container_mode=
  "crlfs_excluded"),kr("container_excluded",container_mode=
  "data_only"),kr("data_8bit",data_mode="byte8"),kr(
  "data_utf8_newline",data_mode="utf8"),kr("data_dictionary",
  data_mode="dictionary"),kr("reversed",list(reversed(ids))),
  kr("hapax_merged",["__hapax__"if x in hapax else x for x in
  ids]),kr("hapax_removed",[x for x in ids if x not in hapax]),
  kr("dis_merged",["__dis__"if x in dis else x for x in ids])]
 for cap_k in(2,3,5):
  iG.append(kr(f"cap_{cap_k}_overflow",k7(
   cap_k)))
 half=n//2
 sY=[kr("first_half",ids[:half]),kr("second_half",
  ids[half:]),kr("even_positions",ids[1::2]),kr(
  "odd_positions",ids[0::2])]
 if hapax:
  nI=hd(hapax)[0];qg=[x for x in ids if x!=nI]
 else:
  qg=list(ids)
 sk=[]
 for x in ids:
  sk.append(x)
  if x in hapax:
   sk.append(x)
 kf=[kr("drop_one_hapax_type",qg),kr(
  "duplicate_hapax",sk)]
 variants=(tuple(iG),tuple(sY),tuple(kf))
 sgt=tm(freq)if n else{"h":0.0,"p0":0.0}
 rA=(sgt["h"]-sgt["p0"]*math.log(sgt["p0"]/v1)if sgt["p0"]>0 and v1
  >0 else sgt["h"])
 sb_h=mI(freq)[0];katz_h=h5(freq)[0];jm_h=lz(jm_qs(freqs))
 kn_h,mkn_h,_=l5(freq);wb_h,pd,_=mZ(freq)
 sq,rr,sd_b=er(ids);huff_l=ratio(lY,n)
 oU=ratio(gH,n);su=float(nq(v))if v>1 else 0.0
 i3=(f7(ids,0.5)[0]/n if n else 0.0);lz_pt=ratio(qO,n)
 lz_c=len(mb(ids)["phrases"]);sL=lz_c*math.log2(n)/n if n>1 else 0.0
 ln2=math.log(2);ppm_pt=ratio(ppm["total_bits"],n)
 s5=ratio(sum(ppm["escape_counts"].values()),n)
 sq=[("hentriacontary",ratio(b_lz,n)*ln2),("triacontary",ratio(
  di,n)*ln2),("enneaicosary",ratio(cy,n)*
  ln2),("octaicosary",ratio(dd,n)*ln2),("heptaicosary",
  ratio(cA,n)*ln2),("hexaicosary",ratio(c8
  ,n)*ln2),("pentaicosary",ratio(cC,n)*ln2),(
  "icositetradary",ratio(bY,n)*ln2),("icositridary",
  ratio(cB,n)*ln2),("icosididary",ratio(c9
  ,n)*ln2),("icosihenary",ratio(da,n)*ln2),("icosary",
  ratio(gq,n)*ln2),("enneadecary",ratio(cU,n)*
  ln2),("octodecary",ratio(dO,n)*ln2),("heptadecary",ratio(
  c6,n)*ln2),("hexadecary",ratio(dH,n)*ln2),
  ("pentadecary",ratio(de,n)*ln2),("tetradecary",ratio(
  dh,n)*ln2),("tridecary",ratio(eK,n)*ln2),(
  "duodecary",ratio(ew,n)*ln2),("undecary",ratio(
  fL,n)*ln2),("nonary",ratio(ij,n)*ln2),("octonary"
  ,ratio(fy,n)*ln2),("septenary",ratio(eJ,n)*ln2
  ),("senary",ratio(iw,n)*ln2),("quinary",ratio(gC,n
  )*ln2),("quaternary",ratio(dR,n)*ln2),("ternary",ratio(
  gK,n)*ln2),("decimal",ratio(gb,n)*ln2),("binary",
  ratio(hD,n)*ln2),("hex",ratio(n1,n)*ln2),("octal",
  ratio(j3,n)*ln2),("shell",ratio(kj,n)*ln2),("regex",
  ratio(j7,n)*ln2),("js",ratio(qA,n)*ln2),("css",ratio(
  nB,n)*ln2),("hent",ratio(lX,n)*ln2),("uesc",ratio(
  mT,n)*ln2),("utf7",ratio(mX,n)*ln2),("puny",ratio(
  mE,n)*ln2),("pct",ratio(oE,n)*ln2),("qp",ratio(ri,
  n)*ln2),("base91",ratio(hA,n)*ln2),("z85",ratio(pg,n)*
  ln2),("base45",ratio(hv,n)*ln2),("base62",ratio(hx,
  n)*ln2),("base58",ratio(hw,n)*ln2),("base85",ratio(
  hz,n)*ln2),("base16",ratio(ht,n)*ln2),("base32",
  ratio(hu,n)*ln2),("base64",ratio(hy,n)*ln2),("yenc"
  ,ratio(m3,n)*ln2),("xxe",ratio(pe,n)*ln2),("uue",ratio(
  pa,n)*ln2),("hqx",ratio(n3,n)*ln2),("hog",ratio(n2
  ,n)*ln2),("grp",ratio(nX,n)*ln2),("wad",ratio(pb,n)*ln2),
  ("pak",ratio(oD,n)*ln2),("zoo",ratio(pn,n)*ln2),("arc",
  ratio(ni,n)*ln2),("lha",ratio(n9,n)*ln2),("arj",ratio(
  nj,n)*ln2),("cab",ratio(np,n)*ln2),("rar",ratio(oM
  ,n)*ln2),("ar",ratio(pR,n)*ln2),("cpio",ratio(lq,n)*ln2),
  ("tar",ratio(o3,n)*ln2),("7z",ratio(ix,n)*ln2),("zip",
  ratio(pl,n)*ln2),("zlib",ratio(m4,n)*ln2),("gzip",ratio(
  lR,n)*ln2),("xz",ratio(rR,n)*ln2),("bzip2",ratio(
  jo,n)*ln2),("lzx",ratio(oq,n)*ln2),("lznt1",ratio(
  jZ,n)*ln2),("lzrw",ratio(mf,n)*ln2),("lzjb",ratio(
  mc,n)*ln2),("lzf",ratio(oj,n)*ln2),("lzma",ratio(
  md,n)*ln2),("lzo",ratio(on,n)*ln2),("snappy",ratio(
  iA,n)*ln2),("lz4",ratio(oi,n)*ln2),("zstd",ratio(
  m5,n)*ln2),("brotli",ratio(hF,n)*ln2),("deflate",
  ratio(gc,n)*ln2),("lzss",ratio(mg,n)*ln2),("lzw",
  ratio(qS(ids)["total"],n)*ln2),("lz77",ratio(mg,n)*ln2),(
  "adaptive_huffman",ratio(f8(ids),n)*ln2),("elias_delta",
  ratio(sm["totals"]["delta"],n)*ln2),("elias_gamma",ratio(sm[
  "totals"]["gamma"],n)*ln2),("elias_omega",ratio(sm["totals"][
  "omega"],n)*ln2),("package_merge",ratio(pm_c["total"],n)*ln2),(
  "package_merge_l",10.0 if n else 0.0),("golomb",ratio(gol["total"],n)*
  ln2),("golomb_m",float(gol["m"])if n else 0.0),("tans",ratio(tans_c[
  "total_bits"],n)*ln2),("tans_e",float(tans_c["e"])if n else 0.0),(
  "rans",ratio(rans_c["total_bits"],n)*ln2),("rans_e",float(rans_c["e"])
  if n else 0.0),("dmc",ratio(dmc["total_bits"],n)*ln2),("dmc_states",
  float(len(dmc["states"]))if n else 0.0),("repair",rep["per_token"]*ln2)
  ,("repair_g_over_n",rep["g_over_n"]),("ctw",ratio(ctw["total_bits"],n)*
  ln2),("ppm",ppm_pt*ln2),("ppm_escapes_per_token",s5),("bwt_mtf",
  bwt["per_token"]*ln2),("bwt_run_count_share",ratio(bwt["run_count"],bwt
  ["m"])),("lz78",lz_pt*ln2),("lz78_normalized_complexity",sL),(
  "huffman",huff_l*ln2),("shannon_length",oU*ln2),("fixed_length",
  su*ln2),("arithmetic_ideal",h_bits*ln2),("arithmetic_terminated",
  ratio(sF+2,n)*ln2 if n else 0.0),("adaptive_arithmetic_alpha_0p5",
  i3*ln2),("simple_good_turing",sgt["h"]),(
  "simple_good_turing_full",rA),("stupid_backoff",sb_h),(
  "katz_backoff",katz_h),("jelinek_mercer",jm_h),("kneser_ney",kn_h),(
  "modified_kneser_ney",mkn_h),("witten_bell",wb_h),("witten_bell_full",
  pd),("perks",hR(freqs,ratio(1,v))[0]),("laplace",
  hR(freqs,1.0)[0]),("jeffreys",hR(freqs,0.5)[0]),(
  "wolpert_wolf",hR(freqs,1/math.sqrt(n)if n else 0.0)[0]),(
  "nsb",sW(freqs)["primary"])]+sq
 mF={"package_merge_l","golomb_m","tans_e","rans_e","simpson",
  "gini_simpson","berger_parker","lz78_normalized_complexity",
  "bwt_run_count_share","ppm_escapes_per_token","repair_g_over_n",
  "dmc_states"}
 tl=sd_b/ln2;entropy_comp=[]
 for label,val in sq:
  val_b=val if label in mF else val/ln2
  entropy_comp.append((label,r12(val_b),r12(val_b-h_bits),r12(ratio(val_b
   ,h_bits)),r12(val_b-per_token),r12(ratio(val_b,per_token)),r12(ratio(
   val_b-h_bits,tl)),r12(ratio(val_b-per_token,tl))))
 exp_h=math.exp(h)if n else 0.0;two_lz=2.0**min(per_token,1000.0)if n else 0.0
 richness_comp=[(label,r12(val),r12(val-exp_h),r12(ratio(val,exp_h)),r12(
  val-two_lz),r12(ratio(val,two_lz)))for label,val in rr]
 shares=(r12(ratio(v1,v)),r12(ratio(v2,v)),r12(ratio(v-v1,v)),r12(ratio(
  v1,n)),r12(ratio(2*v2,n)))
 first_pos={}
 for _i,_x in enumerate(ids,1):
  first_pos.setdefault(_x,_i)
 spectrum=[];qa=nC=sf=cum_lz=0.0
 for k in range(1,11):
  group=[x for x in freq if freq[x]==k];count=len(group);qa+=ratio(count,v)
  nC+=ratio(k*count,n)
  nV=(count*(k/n)*(-math.log(k/n))/h if n and h>0 else 0.0);sf+=nV
  idx=[i for i,x in enumerate(ids)if freq[x]==k]
  qN=ratio(sum(occ_lengths[i]for i in idx),b_lz);cum_lz+=qN
  spectrum.append((k,count,r12(ratio(count,v)),r12(ratio(k*count,n)),r12(
   qa),r12(nC),r12(nV),r12(sf),r12(qN),r12
   (cum_lz),r12(sR([occ_lengths[i]for i in idx])),r12(sR([
   first_pos[x]for x in group]))))
 gt=[x for x in freq if freq[x]>10]
 gt_ent=sum((freq[x]/n)*(-math.log(freq[x]/n))/h for x in gt)if n and h>0 else 0.0
 gt_idx=[i for i,x in enumerate(ids)if freq[x]>10]
 gt_lz=ratio(sum(occ_lengths[i]for i in gt_idx),b_lz)
 spectrum.append(("gt10",len(gt),r12(ratio(len(gt),v)),r12(ratio(sum(freq
  [x]for x in gt),n)),r12(ratio(v,v)),r12(ratio(n,n)),r12(gt_ent),r12(
  sf+gt_ent),r12(gt_lz),r12(cum_lz+gt_lz),r12(sR([occ_lengths[i
  ]for i in gt_idx])),r12(sR([first_pos[x]for x in gt]))))
 nz=(h_bits,per_token)
 hS=hd(x for x,f in freq.items()if f>=3);per_id=[]
 ta,s9={},{}
 for ident in hS:
  f=freq[ident];p=ratio(f,n);oS= -math.log2(p)if p>0 else 0.0
  term= -p*math.log(p)if p>0 else 0.0;sZ=list(ids);sZ.remove(ident)
  rL=[x for x in ids if x!=ident]
  def leave(seq):
   ry=jL(seq)
   hb=(dQ(ry)/math.log(2)if seq else 0.0)
   vals=(hb,ratio(cd(seq)["total"],len(seq)))
   out=[r12(x)for x in vals]
   for val,base in zip(vals,nz):
    out.append(r12(val-base));out.append(r12(ratio(val,base)))
   return tuple(out),vals
  occ,q5=leave(sZ);typ,rK=leave(rL)
  ta[ident]=rK[1]-nz[1];s9[ident]=q5[1]-nz[1]
  k1=sum(occ_lengths[i]for i,x in enumerate(ids)if x==ident)
  per_id.append((ident,f,r12(p),r12(oS),r12(term),r12(ratio(term,h
   )),core["covering_counts"].get(ident,0),core["covered_counts"].get(
   ident,0),r12(k1),r12(ratio(k1,b_lz)))+occ+typ)
 if hS:
  nl=[lambda d:d< -0.1,lambda d:-0.1<=d< -0.01,lambda d:-0.01<=d<0
   ,lambda d:0<=d<0.01,lambda d:0.01<=d<0.1,lambda d:d>=0.1]
  r4=[hd(x for x in hS if test(ta[x]))for
   test in nl]
  nL=sorted(hS,key=lambda x:(-freq[x],repr(x)))
  qh=sorted(hS,key=lambda x:(freq[x],repr(x)))
  def entry(x):
   p=ratio(freq[x],n)
   return(x,freq[x],r12(-math.log2(p))if p>0 else 0.0,r12(sum(occ_lengths
    [i]for i,y in enumerate(ids)if y==x)),r12(ta[x]),r12(s9[x])
    )
  eligible=(len(hS),stats4([ta[x]for x in hS]),
   stats4([s9[x]for x in hS]),[(len(bd),bd)for bd in
   r4],[entry(x)for x in nL[:10]],[entry(x)for x in qh[
   :10]],per_id)
 else:
  eligible=(0,(0.0,)*4,(0.0,)*4,[(0,[])]*6,[],[],[])
 if n and v:
  vals=list(freq.values())
  summary=[r12(v/n),r12(n/v),r12(ow(vals)),r12(s4(vals))]
  bands={"above_mean":hd(x for x,f in freq.items()if f*v>n),
   "at_mean":hd(x for x,f in freq.items()if f*v==n),
   "below_mean":hd(x for x,f in freq.items()if f*v<n)}
 else:
  summary=[0.0,0.0,0.0,0.0];bands={"above_mean":[],"at_mean":[],"below_mean":[]}
 return{"plugin":plugin,"hentriacontary":bX,"primary":
  r12(primary),"variants":variants,"entropy_comp":entropy_comp,
  "richness_comp":richness_comp,"shares":shares,"spectrum":spectrum,
  "eligible":eligible,"summary":summary,"bands":bands}
def mS(ids):
 freq=jL(ids);n=len(ids)
 if not n:
  return[0.0,0.0,0.0]
 desc=sorted(freq.values(),reverse=True)
 return[r12(sum(desc[:min(k,len(desc))])/n)for k in(1,5,10)]
def nG():
 return[p.read_text(errors="replace")for p in sorted(REPO.rglob("*.md"))]
def jw():
 out=[]
 for text in nG():
  out+=re.findall(r"analyze_results identifier-hentriacontary-escape",
   text,flags=re.IGNORECASE)
 return out
def ev():
 return sum(len(re.findall(r"identifier-hentriacontary-escape",t,flags=re
  .IGNORECASE))for t in nG())
def test_analyze_results_identifier_hentriacontary_escape_total():
 ids=dc();assert len(ids)==EXPECTED_TOTAL
 assert len(set(ids))==EXPECTED_DISTINCT
def test_analyze_results_identifier_hentriacontary_escape_maximum():
 ids=dc()
 assert max(jL(ids).values())==EXPECTED_MAX_FREQUENCY
 assert hs(ids,EXPECTED_MAX_FREQUENCY)==EXPECTED_MAX_SORTED
def test_analyze_results_identifier_hentriacontary_escape_minimum():
 ids=dc()
 assert min(jL(ids).values())==EXPECTED_MIN_FREQUENCY
 assert hs(ids,EXPECTED_MIN_FREQUENCY)==EXPECTED_MIN_SORTED
def test_analyze_results_identifier_hentriacontary_escape_plugin():
 s7=bF(dc())
 assert s7["plugin"]==EXPECTED_PLUGIN;h=EXPECTED_PLUGIN[0]
 assert abs(EXPECTED_PLUGIN[1]-h/math.log(2))<1e-9
 assert abs(EXPECTED_PLUGIN[3]-math.exp(h))<1e-9
def test_analyze_results_identifier_hentriacontary_escape_primary():
 s7=bF(dc())
 assert s7["hentriacontary"]==EXPECTED_HENTRIACONTARY
 assert s7["primary"]==EXPECTED_PRIMARY;prim=EXPECTED_HENTRIACONTARY[0]
 assert abs(prim[1]-EXPECTED_PRIMARY)<1e-9
 assert abs(prim[1]-prim[0]/EXPECTED_TOTAL)<1e-9;assert prim[7]+prim[8]==prim[0]
 assert abs(prim[9]+prim[10]-1.0)<1e-9
 assert abs(prim[3]-(prim[1]-EXPECTED_PLUGIN[1]))<1e-9
 assert prim[12]+prim[13]+prim[14]==prim[11];assert prim[15]==1 and prim[17]==0
 assert prim[18]==EXPECTED_TOTAL;assert sum(r[1]for r in prim[25])==prim[13]+prim[14]
 assert sum(r[1]for r in prim[26])==prim[13]+prim[14]
 assert sum(r[1]for r in prim[27])==prim[13]
 assert sum(r[1]for r in prim[29])==prim[0]
 assert[r[0]for r in prim[29]]==["header","header_crlf","f_chars",
  "hentriacontary_digit_chars","backslash_chars",
  "triacontary_digit_chars","x_chars","octal_digit_chars",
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
 assert sum(prim[42][22][17][1])==2*prim[42][23];assert len(prim[42][22][17][1])==31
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
 assert prim[42][39]==(0,11,0);assert len(EXPECTED_HENTRIACONTARY[1])==110
 assert EXPECTED_HENTRIACONTARY[1][0][0]=="hentriacontary"
 assert EXPECTED_HENTRIACONTARY[1][1][0]=="triacontary"
 assert EXPECTED_HENTRIACONTARY[1][2][0]=="enneaicosary"
 assert EXPECTED_HENTRIACONTARY[1][3][0]=="octaicosary"
 assert EXPECTED_HENTRIACONTARY[1][4][0]=="heptaicosary"
 assert EXPECTED_HENTRIACONTARY[1][5][0]=="hexaicosary"
 assert EXPECTED_HENTRIACONTARY[1][6][0]=="pentaicosary"
 assert EXPECTED_HENTRIACONTARY[1][7][0]=="icositetradary"
 assert EXPECTED_HENTRIACONTARY[1][8][0]=="icositridary"
 assert EXPECTED_HENTRIACONTARY[1][9][0]=="icosididary"
 assert EXPECTED_HENTRIACONTARY[1][10][0]=="icosihenary"
 assert EXPECTED_HENTRIACONTARY[1][11][0]=="icosary"
 assert EXPECTED_HENTRIACONTARY[1][12][0]=="enneadecary"
 assert EXPECTED_HENTRIACONTARY[1][13][0]=="octodecary"
 assert EXPECTED_HENTRIACONTARY[1][14][0]=="heptadecary"
 assert EXPECTED_HENTRIACONTARY[1][15][0]=="hexadecary"
 assert EXPECTED_HENTRIACONTARY[1][16][0]=="pentadecary"
 assert EXPECTED_HENTRIACONTARY[1][17][0]=="tetradecary"
 assert EXPECTED_HENTRIACONTARY[1][18][0]=="tridecary"
 assert EXPECTED_HENTRIACONTARY[1][19][0]=="duodecary"
 assert EXPECTED_HENTRIACONTARY[1][20][0]=="undecary"
 assert EXPECTED_HENTRIACONTARY[1][21][0]=="nonary"
 assert EXPECTED_HENTRIACONTARY[1][22][0]=="octonary"
 assert EXPECTED_HENTRIACONTARY[1][23][0]=="septenary"
 assert EXPECTED_HENTRIACONTARY[1][24][0]=="senary"
 assert EXPECTED_HENTRIACONTARY[1][25][0]=="quinary"
 assert EXPECTED_HENTRIACONTARY[1][26][0]=="quaternary"
 assert EXPECTED_HENTRIACONTARY[1][27][0]=="ternary"
 assert EXPECTED_HENTRIACONTARY[1][28][0]=="decimal"
 assert EXPECTED_HENTRIACONTARY[1][29][0]=="binary"
 assert EXPECTED_HENTRIACONTARY[1][30][0]=="hex"
 assert EXPECTED_HENTRIACONTARY[1][31][0]=="octal"
 assert EXPECTED_HENTRIACONTARY[1][32][0]=="shell"
 assert EXPECTED_HENTRIACONTARY[1][33][0]=="regex"
 assert EXPECTED_HENTRIACONTARY[1][34][0]=="js"
 assert EXPECTED_HENTRIACONTARY[1][35][0]=="css"
 assert EXPECTED_HENTRIACONTARY[1][36][0]=="hent"
 assert EXPECTED_HENTRIACONTARY[1][37][0]=="uesc"
 assert EXPECTED_HENTRIACONTARY[1][38][0]=="utf7"
 assert EXPECTED_HENTRIACONTARY[1][39][0]=="puny"
 assert EXPECTED_HENTRIACONTARY[1][40][0]=="pct"
 assert EXPECTED_HENTRIACONTARY[1][41][0]=="qp"
 assert EXPECTED_HENTRIACONTARY[1][42][0]=="base91"
 assert EXPECTED_HENTRIACONTARY[1][43][0]=="z85"
 assert EXPECTED_HENTRIACONTARY[1][44][0]=="base45"
 assert EXPECTED_HENTRIACONTARY[1][45][0]=="base62"
 assert EXPECTED_HENTRIACONTARY[1][46][0]=="base58"
 assert EXPECTED_HENTRIACONTARY[1][47][0]=="base85"
 assert EXPECTED_HENTRIACONTARY[1][48][0]=="base16"
 assert EXPECTED_HENTRIACONTARY[1][49][0]=="base32"
 assert EXPECTED_HENTRIACONTARY[1][50][0]=="base64"
 assert EXPECTED_HENTRIACONTARY[1][51][0]=="yenc"
 assert EXPECTED_HENTRIACONTARY[1][52][0]=="xxe"
 assert EXPECTED_HENTRIACONTARY[1][53][0]=="uue"
 assert EXPECTED_HENTRIACONTARY[1][54][0]=="hqx"
 assert EXPECTED_HENTRIACONTARY[1][55][0]=="hog"
 assert EXPECTED_HENTRIACONTARY[1][56][0]=="grp"
 assert EXPECTED_HENTRIACONTARY[1][57][0]=="wad"
 assert EXPECTED_HENTRIACONTARY[1][58][0]=="pak"
 assert EXPECTED_HENTRIACONTARY[1][59][0]=="zoo"
 assert EXPECTED_HENTRIACONTARY[1][60][0]=="arc"
 assert EXPECTED_HENTRIACONTARY[1][61][0]=="lha"
 assert EXPECTED_HENTRIACONTARY[1][62][0]=="arj"
 assert EXPECTED_HENTRIACONTARY[1][63][0]=="cab"
 assert EXPECTED_HENTRIACONTARY[1][64][0]=="rar"
 assert EXPECTED_HENTRIACONTARY[1][65][0]=="ar"
 assert EXPECTED_HENTRIACONTARY[1][66][0]=="cpio"
 assert EXPECTED_HENTRIACONTARY[1][67][0]=="tar"
 assert EXPECTED_HENTRIACONTARY[1][68][0]=="7z"
 assert EXPECTED_HENTRIACONTARY[1][69][0]=="zip"
 assert EXPECTED_HENTRIACONTARY[1][70][0]=="zlib"
 assert EXPECTED_HENTRIACONTARY[1][71][0]=="gzip"
 assert prim[42][22][7][0]=="f_count"
 assert prim[42][22][8][0]=="hentriacontary_digit_count"
 assert prim[42][22][9][0]=="backslase_count"
 assert prim[42][22][10][0]=="triacontary_digit_count"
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
 assert EXPECTED_HENTRIACONTARY[1][72][0]=="xz"
 for row in EXPECTED_HENTRIACONTARY[1]:
  assert abs(row[2]-(prim[0]-row[1]))<1e-9;assert abs(row[4]-(row[1]-prim[0]))<1e-9
 token=EXPECTED_HENTRIACONTARY[2];assert len(token[0])==min(10,prim[11]+prim[17])
 assert len(token[1])==min(10,prim[11]+prim[17])
 for elem in token[0]+token[1]:
  assert elem[2]in("literal","rep_match","explicit_match","uncompressed")
  assert elem[6]>0
  if elem[2]=="literal":
   assert elem[4]==1
  elif elem[2]in("rep_match","explicit_match"):
   assert elem[4]>=2;assert elem[5]>=1
def test_analyze_results_identifier_hentriacontary_escape_prefix():
 rows=EXPECTED_HENTRIACONTARY[3];prim=EXPECTED_HENTRIACONTARY[0]
 assert rows[-1][0]==EXPECTED_TOTAL;assert rows[-1][2]==prim[0]
 for row in rows:
  assert abs(row[3]-row[2]/row[0])<1e-9;assert abs(row[4]-row[2]/row[0])<1e-9
def test_analyze_results_identifier_hentriacontary_escape_variants():
 s7=bF(dc())
 assert s7["variants"]==EXPECTED_VARIANTS;rows=EXPECTED_VARIANTS[0]
 assert len(rows)==60
 for row in rows:
  assert row[3]+row[4]==row[1];assert row[5]>=row[7]
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
  assert row[10]is True or(row[0]=="data_8bit"and EXPECTED_DISTINCT>256),row[
   0]
def test_analyze_results_identifier_hentriacontary_escape_nv_sens():
 nv=EXPECTED_VARIANTS[1]
 assert[r[0]for r in nv]==["first_half","second_half","even_positions",
  "odd_positions"]
 for row in nv:
  assert row[3]+row[4]==row[1];assert row[10]is True
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
 sens=EXPECTED_VARIANTS[2];assert len(sens)==2
 for row in sens:
  assert row[10]is True;assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_hentriacontary_escape_comp():
 s7=bF(dc())
 assert s7["entropy_comp"]==EXPECTED_ENTROPY_COMP
 assert len(EXPECTED_ENTROPY_COMP)==143
 assert[r[0]for r in EXPECTED_ENTROPY_COMP[:6]]==["hentriacontary",
  "triacontary","enneaicosary","octaicosary","heptaicosary","hexaicosary"
  ]
 for row in EXPECTED_ENTROPY_COMP:
  assert abs(row[2]-(row[1]-EXPECTED_PLUGIN[1]))<1e-9
  assert abs(row[4]-(row[1]-EXPECTED_PRIMARY))<1e-9
 assert s7["richness_comp"]==EXPECTED_RICHNESS_COMP
 assert len(EXPECTED_RICHNESS_COMP)==14;assert s7["shares"]==EXPECTED_SHARES
 assert abs(EXPECTED_RICHNESS_COMP[-1][1]-EXPECTED_DISTINCT/
  EXPECTED_TOTAL)<1e-9
def test_analyze_results_identifier_hentriacontary_escape_spectrum():
 s7=bF(dc())
 assert s7["spectrum"]==EXPECTED_SPECTRUM
 assert[r[0]for r in EXPECTED_SPECTRUM]==list(range(1,11))+["gt10"]
 assert sum(r[1]for r in EXPECTED_SPECTRUM)==EXPECTED_DISTINCT
 assert EXPECTED_SPECTRUM[-1][4]==1.0;assert EXPECTED_SPECTRUM[-1][5]==1.0
 assert EXPECTED_SPECTRUM[-1][9]==1.0
def test_analyze_results_identifier_hentriacontary_escape_eligible():
 s7=bF(dc())
 assert s7["eligible"]==EXPECTED_ELIGIBLE
def test_analyze_results_identifier_hentriacontary_escape_elig_ids():
 pV=[]
 for count,band in EXPECTED_ELIGIBLE[3]:
  assert count==len(band);assert band==sorted(band);pV+=band
 assert len(EXPECTED_ELIGIBLE[3])==6;assert len(pV)==EXPECTED_ELIGIBLE[0]
 assert len(set(pV))==len(pV);per_id=EXPECTED_ELIGIBLE[6]
 assert[e[0]for e in per_id]==sorted(pV);assert all(e[1]>=3 for e in per_id)
 for entry in per_id:
  assert len(entry)==22;assert abs(entry[2]-entry[1]/EXPECTED_TOTAL)<1e-9
  assert abs(entry[3]+math.log2(entry[2]))<1e-9;assert entry[6]>=1
  assert entry[7]<=entry[1];assert entry[8]>=0.0;assert 0.0<=entry[9]<=1.0
  assert abs(entry[14]-(entry[11]-EXPECTED_PRIMARY))<1e-9
  assert abs(entry[20]-(entry[17]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_hentriacontary_escape_elig_order():
 top_f=[e[1]for e in EXPECTED_ELIGIBLE[4]]
 pX=[e[1]for e in EXPECTED_ELIGIBLE[5]]
 assert top_f==sorted(top_f,reverse=True);assert pX==sorted(pX)
 for stats in EXPECTED_ELIGIBLE[1:3]:
  assert stats[2]<=stats[1]<=stats[3];assert stats[2]<=stats[0]<=stats[3]
def test_analyze_results_identifier_hentriacontary_escape_summary():
 s7=bF(dc())
 assert s7["summary"]==EXPECTED_SUMMARY
 assert abs(EXPECTED_SUMMARY[0]-EXPECTED_DISTINCT/EXPECTED_TOTAL)<1e-9
 assert abs(EXPECTED_SUMMARY[1]-EXPECTED_TOTAL/EXPECTED_DISTINCT)<1e-9
def test_analyze_results_identifier_hentriacontary_escape_bands():
 s7=bF(dc())
 assert s7["bands"]==EXPECTED_BANDS
 counts={k:len(v)for k,v in EXPECTED_BANDS.items()}
 assert counts==EXPECTED_BAND_COUNTS;assert sum(counts.values())==EXPECTED_DISTINCT
def test_analyze_results_identifier_hentriacontary_escape_top_shares():
 ids=dc();assert mS(ids)==EXPECTED_TOP_SHARES
 assert EXPECTED_TOP_SHARES[0]<=EXPECTED_TOP_SHARES[1]
 assert EXPECTED_TOP_SHARES[1]<=EXPECTED_TOP_SHARES[2]
def test_analyze_results_identifier_hentriacontary_escape_top10():
 freq=jL(dc())
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_TOP10
def test_analyze_results_identifier_hentriacontary_escape_bottom10():
 freq=jL(dc())
 ranked=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_BOTTOM10
def test_analyze_results_identifier_hentriacontary_escape_dist():
 freq=jL(dc())
 dist=dict(sorted(Counter(freq.values()).items()));assert dist==EXPECTED_FOF
 assert sum(dist.values())==EXPECTED_DISTINCT
 assert sum(f*c for f,c in dist.items())==EXPECTED_TOTAL
def test_analyze_results_identifier_hentriacontary_escape_probes():
 gamma=0.5772156649015328606;assert abs(sj(1)+gamma)<1e-9
 assert abs(rJ(1)-math.pi**2/6)<1e-9;assert fv(5)=="00101"
 assert fq(5)=="01101";assert fz(4)=="101000"
 assert cl(1)==[0];assert cl(2)==[1]
 assert cl(3)==[0,0];assert cl(4)==[1,0]
 assert eo(0)==8
 assert bC(b"","primary",64,b"\r\n")==(b"",0,(0,0,0,0
  ,0,0,0,-1,0,0,0,0.0,0,(0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
  0,0,0,0,0,0,0),0,0),[])
 assert bC(b"\x00","primary",64,b"\r\n")[0]==b"\\f00"
 assert bC(b"Hello","primary",64,b"\r\n")[0]==b"\\f2A\\f38\\f3F"b"\\f3F\\f3I"
 assert bC(b"\x00\xff","primary",64,b"\r\n")[0]==b"\\f00\\f87"
 assert bC(b"\x00\x01\x0a\xff","minimal",64,b"\r\n")[
  0]==b"\\f0\\f1\\fA\\f87"
 assert bC(b"\x00\xff","heptaicosesc",64,b"\r\n")[0]\
  ==b"\\a00\\a9C"
 assert a8(b"\\a00\\a9C\r\n","heptaicosesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert a8(b"\\a9D\r\n","heptaicosesc",64,
  b"\r\n",[4])is None
 assert bC(b"\x00\xff","triacontesc",64,b"\r\n")[0]==b"\\m00\\m8F"
 assert a8(b"\\m00\\m8F\r\n","triacontesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert a8(b"\\m8G\r\n","triacontesc",64,b"\r\n"
  ,[4])is None
 assert bC(b"\x00\xff","enneaicosesc",64,b"\r\n")[0]\
  ==b"\\l00\\l8N"
 assert a8(b"\\l00\\l8N\r\n","enneaicosesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert a8(b"\\l8O\r\n","enneaicosesc",64,
  b"\r\n",[4])is None
 assert bC(b"\x00\xff","octaicosesc",64,b"\r\n")[0]==b"\\j00\\j93"
 assert a8(b"\\j00\\j93\r\n","octaicosesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert a8(b"\\j94\r\n","octaicosesc",64,b"\r\n"
  ,[4])is None
 assert bC(b"\x00\xff","hexaicosesc",64,b"\r\n")[0]==b"\\z00\\z9L"
 assert a8(b"\\z00\\z9L\r\n","hexaicosesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert a8(b"\\z9M\r\n","hexaicosesc",64,b"\r\n"
  ,[4])is None
 assert bC(b"\x00\xff","pentaicosesc",64,b"\r\n")[0]\
  ==b"\\y00\\yA5"
 assert a8(b"\\y00\\yA5\r\n","pentaicosesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert a8(b"\\yA6\r\n","pentaicosesc",64,
  b"\r\n",[4])is None
 assert bC(b"\x00\xff","icositetresc",64,b"\r\n")[0]\
  ==b"\\k00\\kAF"
 assert a8(b"\\k00\\kAF\r\n","icositetresc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert a8(b"\\kB0\r\n","icositetresc",64,
  b"\r\n",[4])is None
 assert bC(b"\x00\xff","icositriesc",64,b"\r\n")[0]==b"\\g00\\gB2"
 assert a8(b"\\g00\\gB2\r\n","icositriesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert a8(b"\\gB3\r\n","icositriesc",64,b"\r\n"
  ,[4])is None
 assert bC(b"\x00\xff","icosididesc",64,b"\r\n")[0]==b"\\v00\\vBD"
 assert a8(b"\\v00\\vBD\r\n","icosididesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert a8(b"\\vBE\r\n","icosididesc",64,b"\r\n"
  ,[4])is None
 assert bC(b"\x00\xff","icosihenesc",64,b"\r\n")[0]==b"\\w00\\wC3"
 assert a8(b"\\w00\\wC3\r\n","icosihenesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert a8(b"\\wC4\r\n","icosihenesc",64,b"\r\n"
  ,[4])is None
 assert bC(b"\x00\xff","icosaesc",64,b"\r\n")[0]==b"\\i00\\iCF"
 assert a8(b"\\i00\\iCF\r\n","icosaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert a8(b"\\iCG\r\n","icosaesc",64,b"\r\n",[4
  ])is None
 assert bC(b"\x00\xff","enneaesc",64,b"\r\n")[0]==b"\\n00\\nD8"
 assert a8(b"\\n00\\nD8\r\n","enneaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert a8(b"\\nD9\r\n","enneaesc",64,b"\r\n",[4
  ])is None
 assert bC(b"\x00\xff","octaesc",64,b"\r\n")[0]==b"\\o00\\oE3"
 assert a8(b"\\o00\\oE3\r\n","octaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert a8(b"\\oE4\r\n","octaesc",64,b"\r\n",[4]
  )is None
 assert bC(b"\x00\xff","heptaesc",64,b"\r\n")[0]==b"\\e00\\eF0"
 assert a8(b"\\e00\\eF0\r\n","heptaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert a8(b"\\eF1\r\n","heptaesc",64,b"\r\n",[4
  ])is None
 assert bC(b"\x00\xff","hexaesc",64,b"\r\n")[0]==b"\\h00\\hFF"
 assert a8(b"\\h00\\hFF\r\n","hexaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert a8(b"\\hff\r\n","hexaesc",64,b"\r\n",[4]
  )is None
 assert bC(b"\x00\xff","pentaesc",64,b"\r\n")[0]==b"\\p000\\p120"
 assert a8(b"\\p000\\p120\r\n","pentaesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert a8(b"\\p121\r\n","pentaesc",64,b"\r\n",[
  5])is None
 assert bC(b"\x00\xff","tetraesc",64,b"\r\n")[0]==b"\\q000\\q143"
 assert a8(b"\\q000\\q143\r\n","tetraesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert a8(b"\\q144\r\n","tetraesc",64,b"\r\n",[
  5])is None
 assert bC(b"\x00\xff","triesc",64,b"\r\n")[0]==b"\\t000\\t168"
 assert a8(b"\\t000\\t168\r\n","triesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert a8(b"\\t169\r\n","triesc",64,b"\r\n",[5]
  )is None
 assert bC(b"\x00\xff","duoesc",64,b"\r\n")[0]==b"\\d000\\d193"
 assert bC(b"\x00\xff","unesc",64,b"\r\n")[0]==b"\\u000\\u212"
 assert bC(b"\x00\xff","nonesc",64,b"\r\n")[0]==b"\\9000\\9313"
 assert bC(b"\x00\xff","octesc",64,b"\r\n")[0]==b"\\8000\\8377"
 assert bC(b"\x00\xff","septesc",64,b"\r\n")[0]==b"\\7000\\7513"
 assert bC(b"\x00\xff","ternesc",64,b"\r\n")[0]==b"\\t000000\\t100110"
 assert bC(b"Hi&<>$'\\\x00","chrprint",64,b"\r\n")[0]\
  ==b"Hi&<>$'\\f2U\\f00"
 assert a8(b"\\f00\r\n","primary",64,b"\r\n",[4]
  )==b"\x00"
 assert a8(b"\\f2A\\f38\r\n","primary",64,
  b"\r\n",[8])==b"He"
 assert a8(b"\\f87\r\n","primary",64,b"\r\n",[4]
  )==b"\xff"
 assert a8(b"\\f0a\r\n","primary",64,b"\r\n",[4]
  )is None
 assert a8(b"\\f0b\r\n","primary",64,b"\r\n",[4]
  )is None
 assert a8(b"\\f0c\r\n","primary",64,b"\r\n",[4]
  )is None
 assert a8(b"\\f0d\r\n","primary",64,b"\r\n",[4]
  )is None
 assert a8(b"\\f0e\r\n","primary",64,b"\r\n",[4]
  )is None
 assert a8(b"\\f0f\r\n","primary",64,b"\r\n",[4]
  )is None
 assert a8(b"\\f0g\r\n","primary",64,b"\r\n",[4]
  )is None
 assert a8(b"\\f0h\r\n","primary",64,b"\r\n",[4]
  )is None
 assert a8(b"\\f0i\r\n","primary",64,b"\r\n",[4]
  )is None
 assert a8(b"\\f0j\r\n","primary",64,b"\r\n",[4]
  )is None
 assert a8(b"\\f0k\r\n","primary",64,b"\r\n",[4]
  )is None
 assert a8(b"\\f0l\r\n","primary",64,b"\r\n",[4]
  )is None
 assert a8(b"\\f0m\r\n","primary",64,b"\r\n",[4]
  )is None
 assert a8(b"\\f0n\r\n","primary",64,b"\r\n",[4]
  )is None
 assert a8(b"\\f0o\r\n","primary",64,b"\r\n",[4]
  )is None
 assert a8(b"\\f0p\r\n","primary",64,b"\r\n",[4]
  )is None
 assert a8(b"\\f0q\r\n","primary",64,b"\r\n",[4]
  )is None
 assert a8(b"\\f0r\r\n","primary",64,b"\r\n",[4]
  )is None
 assert a8(b"\\f0s\r\n","primary",64,b"\r\n",[4]
  )is None
 assert a8(b"\\f0t\r\n","primary",64,b"\r\n",[4]
  )is None
 assert a8(b"\\f0u\r\n","primary",64,b"\r\n",[4]
  )is None
 assert a8(b"\\f88\r\n","primary",64,b"\r\n",[4]
  )is None
 assert a8(b"\\fUU\r\n","primary",64,b"\r\n",[4]
  )is None
 assert a8(b"\\f0V\r\n","primary",64,b"\r\n",[4]
  )is None
 assert a8(b"\\x00\r\n","primary",64,b"\r\n",[4]
  )is None
 assert a8(b"f00\r\n","primary",64,b"\r\n",[3])is None
 assert a8(b"\\f0\r\n","primary",64,b"\r\n",[3])is None
 assert a8(b"\\f0\\f1\\fA\\f87\r\n","minimal",64
  ,b"\r\n",[13])==b"\x00\x01\x0a\xff"
 assert a8(b"\\f00\r\n","minimal",64,b"\r\n",[4]
  )is None
 assert a8(b"\\d000\\d193\r\n","duoesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert a8(b"\\d194\r\n","duoesc",64,b"\r\n",[5]
  )is None
 assert a8(b"\\u000\\u212\r\n","unesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert a8(b"\\u213\r\n","unesc",64,b"\r\n",[5])is None
 assert a8(b"\\9000\\9313\r\n","nonesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert a8(b"\\9314\r\n","nonesc",64,b"\r\n",[5]
  )is None
 assert a8(b"\\8000\\8377\r\n","octesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert a8(b"\\8400\r\n","octesc",64,b"\r\n",[5]
  )is None
 assert a8(b"\\7000\\7513\r\n","septesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert a8(b"\\7514\r\n","septesc",64,b"\r\n",[5
  ])is None
 assert a8(b"\\t000000\\t100110\r\n","ternesc",
  64,b"\r\n",[16])==b"\x00\xff"
 assert a8(b"\\t100111\r\n","ternesc",64,b"\r\n"
  ,[8])is None
 assert bC(b"\x00\xff","quinesc",64,b"\r\n")[0]==b"\\50000\\52010"
 assert a8(b"\\50000\\52010\r\n","quinesc",64,
  b"\r\n",[12])==b"\x00\xff"
 assert bC(b"\x00\xff","quatesc",64,b"\r\n")[0]==b"\\q0000\\q3333"
 assert a8(b"\\q0000\\q3333\r\n","quatesc",64,
  b"\r\n",[12])==b"\x00\xff"
 assert a8(b"Hi&<>$'\\f2U\\f00\r\n","chrprint",
  64,b"\r\n",[15])==b"Hi&<>$'\\\x00"
 assert a8(b"\\f00 \r\n","primary",64,b"\r\n",[5
  ])is None
 assert a8(b"\\f00\t\r\n","primary",64,b"\r\n",[
  5])is None
 assert a8(b"\xff\\n00\r\n","primary",64,b"\r\n"
  ,[5])is None
 nr=bC(b"foob","check",64,b"\r\n")
 rk=a8(nr[0]+b"\r\n","check",64,
  b"\r\n",[len(r)for r in nr[3]])
 assert rk[:4]==b"foob";assert len(rk)==8
 single=cd(["a","a","a","a","a"]);assert single["decode_ok"]is True
 assert single["chunks"]==1;assert single["total"]==sum(single["split"].values())
 assert single["header"]+single["payload"]==single["total"]
 assert single["header_vals"][1]=="IDENTIFIERS";assert single["header_vals"][2]==64
 assert single["header_bytes"]==(b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["hentriacontary_text"].startswith(
  b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["hentriacontary_text"].endswith(
  b"-----END IDENTIFIERS-----\r\n")
 assert single["fields"][7]==("f_count",single["data_bytes"])
 assert single["fields"][8]==("hentriacontary_digit_count",2*single[
  "data_bytes"])
 assert single["fields"][9]==("backslase_count",single["data_bytes"])
 assert single["fields"][10]==("triacontary_digit_count",0)
 assert single["fields"][11]==("x_count",0)
 assert single["fields"][12]==("octal_digit_count",0)
 assert single["fields"][16]==("hex_digit_count",0)
 assert single["fields"][20]==("total_digit_count",2*single["data_bytes"]
  )
 assert single["fields"][5][1]==single["data_bytes"]
 assert single["fields"][13][1]==0;assert single["fields"][14][1]<=64
 pair=cd(["a","b","a","b","a","b"]);assert pair["decode_ok"]is True
 assert pair["wlit"]==1;seq=["_a"]*20+["B"]*5+["c","d","e"]
 core=cd(seq);assert core["decode_ok"]is True
 assert core["covered"]==len(seq);assert core["trailing"]==0
 assert core["header"]+core["payload"]==core["total"]
 qK=cd([f"x{i}"for i in range(70)])
 assert qK["chunks"]==1;assert qK["decode_ok"]is True
 for kw in({"line_size":76},{"line_size":72},{"line_size":0},{
  "alphabet_mode":"boundary","line_size":60},{"alphabet_mode":"minimal"},
  {"alphabet_mode":"triacontesc"},{"alphabet_mode":"enneaicosesc"},{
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
  assert cd(seq,**kw)["decode_ok"]is True,kw
 assert it(seq)["decode_ok"]is True
 assert eH(seq)["decode_ok"]is True
 assert iE(seq)["decode_ok"]is True
 assert mL(seq)["decode_ok"]is True
 assert mG(seq)["decode_ok"]is True;assert sE(seq)["decode_ok"]is True
 assert p8(seq)["decode_ok"]is True;assert nZ(seq)["decode_ok"]is True
 assert oI(seq)["decode_ok"]is True;assert rc(seq)["decode_ok"]is True
 assert jf(seq)["decode_ok"]is True;assert rS(seq)["decode_ok"]is True
 assert ja(seq)["decode_ok"]is True
 assert ja(seq)["decode_ok"]is True
 assert jc(seq)["decode_ok"]is True;assert rO(seq)["decode_ok"]is True
 assert rb(seq)["decode_ok"]is True;assert pS(seq)["decode_ok"]is True
 assert pT(seq)["decode_ok"]is True;assert pZ(seq)["decode_ok"]is True
 assert rj(seq)["decode_ok"]is True;assert r3(seq)["decode_ok"]is True
 assert nA(seq)["decode_ok"]is True
 assert kh(seq)["decode_ok"]is True;assert rT(seq)["decode_ok"]is True
 assert pm(seq)["decode_ok"]is True;assert nY(seq)["decode_ok"]is True
 assert tE(seq)["decode_ok"]is True;assert k6(seq)["decode_ok"]is True
 assert qT(seq)["decode_ok"]is True;assert me(seq)["decode_ok"]is True
 assert ol(seq)["decode_ok"]is True;assert qP(seq)["decode_ok"]is True
 assert om(seq)["decode_ok"]is True;assert qR(seq)["decode_ok"]is True
 assert kn(seq)["decode_ok"]is True;assert qM(seq)["decode_ok"]is True
 assert po(seq)["decode_ok"]is True
 assert jn(seq)["decode_ok"]is True
 assert hQ(seq)["decode_ok"]is True
 assert op(seq)["decode_ok"]is True;assert r1(seq)["decode_ok"]is True
 assert f8(seq)==r1(seq)["total"];empty=bF([])
 assert empty["primary"]==0.0;assert empty["eligible"][0]==0
 assert empty["summary"]==[0.0,0.0,0.0,0.0];assert empty["hentriacontary"][3]==()
 rn=bF(["a"]*20);assert rn["eligible"][0]==1
 assert rn["plugin"][0]==0.0;assert rn["primary"]>0.0
 ox=["a","b","a","c","a","b"];mixed=bF(ox)
 assert mixed["primary"]>0.0
 h_bits= -(0.5*math.log2(0.5)+(1/3)*math.log2(1/3)+(1/6)*math.log2(1/6))
 assert abs(mixed["plugin"][1]-h_bits)<1e-9;assert s3(seq)["decode_ok"]is True
 assert jN(seq)["decode_ok"]is True
 assert o2(seq)["decode_ok"]is True;assert oL(seq)["decode_ok"]is True
 assert lw(seq)["decode_ok"]is True;assert qS(seq)["decode_ok"]is True
def test_analyze_results_identifier_hentriacontary_escape_first_last():
 ids=dc();assert ids[:10]==EXPECTED_FIRST10
 assert ids[-10:]==EXPECTED_LAST10
 digest=hashlib.sha256(repr(ids).encode()).hexdigest();assert digest==EXPECTED_SHA256
 assert jw()==EXPECTED_DOC_ANCHORS
 assert ev()==EXPECTED_DOC_OCCURRENCES
