"""Static parity contract (#9794): scripts/analyze_results.py identifier-duoquadragesary-escape
item-sequence codelength profile vs documented
anchors (none invented); assumptions in PR body.
EXPECTED tables and comparator core segment live in
analyze_results_ident_duoquadragesary_expected.py (split to stay under the 1048576-byte
inventory threshold)."""
import ast
import hashlib
import heapq
import math
import re
from collections import Counter
from pathlib import Path
from analyze_results_ident_duoquadragesary_expected import (
    EXPECTED_TOTAL,
    EXPECTED_DISTINCT,
    EXPECTED_MAX_FREQUENCY,
    EXPECTED_MAX_SORTED,
    EXPECTED_MIN_FREQUENCY,
    EXPECTED_MIN_SORTED,
    EXPECTED_PLUGIN,
    EXPECTED_DUOQUADRAGESARY,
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
    bu,
    aD,
    aV,
    aC,
    aY,
    ar,
    aw,
    au,
    ag,
    aG,
    af,
    an,
    ah,
    am,
    ai,
    aj,
    aS,
    aF,
    at,
    aE,
    aT,
    aU,
    bm,
    aQ,
    a3,
    aR,
    a2,
    aW,
    aX,
    bb,
    a9,
    bg,
    bs,
    bf,
    ba,
    bt,
    bn,
    a4,
    bo,
    bl,
    br,
    bv,
    bK,
    bG,
    ab,
    aB,
    aa,
    al,
    ac,
    ak,
    ad,
    ay,
    aM,
    ax,
    aP,
    ao,
    av,
    aq,
    ae,
    aJ,
    aA,
    ap,
    az,
    aK,
    aL,
    bh,
    aH,
    a0,
    aI,
    aZ,
    aN,
    aO,
    a8,
    a5,
    be,
    bp,
    bc,
    a7,
    bq,
    bj,
    a1,
    bk,
    bM,
    bE,
    bH,
    by,
    cb,
    bx,
    bL,
    bw,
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
def dU():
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
def kx(ids):
 return Counter(ids)
def ic(ids,target):
 return sorted(x for x,f in kx(ids).items()if f==target)
def pf(vals):
 if not vals:
  return 0.0
 vals=sorted(vals);h=(len(vals)-1)*0.5;lo,hi=math.floor(h),math.ceil(h)
 return vals[lo]+(h-lo)*(vals[hi]-vals[lo])
def tA(vals):
 return sum(vals)/len(vals)if vals else 0.0
def tM(vals):
 if not vals:
  return 0.0
 mu=tA(vals)
 return math.sqrt(sum((v-mu)**2 for v in vals)/len(vals))
def stats4(vals):
 if not vals:
  return(0.0,0.0,0.0,0.0)
 return(r12(tA(vals)),r12(pf(vals)),r12(min(vals)),r12(max(
  vals)))
def vk_of(freq):
 return Counter(f for f in freq.values()if f>0)
def eC(freq):
 freq={x:f for x,f in freq.items()if f>0};n=sum(freq.values())
 if not n:
  return 0.0
 return-sum((f/n)*math.log(f/n)for f in freq.values())
def s4(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result-=1.0/x;x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(math.log(x)-0.5*inv-inv2/12.0+inv2**2/120.0-inv2**3/252.0)
 return result
def su(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result+=1.0/(x*x);x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(inv+0.5*inv2+inv*inv2/6.0-inv2**2*inv/30.0+inv2**3*inv/42.0)
 return result
ALPHAS=[10**(-3+0.25*j)for j in range(17)]
def tF(freqs,n=None,v=None,js=None,o0=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 if js is None:
  js=list(range(17))
 if o0 is None:
  o0=[0.0]*len(js)
 rows=[]
 for j,lp in zip(js,o0):
  a=ALPHAS[j];big_a=n+v*a
  if big_a>0 and v>0:
   e_val=s4(big_a+1)-sum(((f+a)/big_a)*s4(f+a+1)for f in freqs)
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
 primary=sum(r["w"]*r["e"]for r in rows);tw=rows[0]if rows else None
 for r in rows:
  if tw is None or r["w"]>tw["w"]:
   tw=r
 return{"rows":rows,"primary":primary,"map":tw,"n":n,"v":v}
jq=0.5772156649015328606
def er(k):
 rc=sum(1/j for j in range(1,k));psi_k= -jq+rc
 alt=sum(((-1)**(j-1))/j for j in range(1,k))
 rj=(math.log(2)-((-1)**(k-1))*(math.log(2)-alt))
 return-psi_k+((-1)**k)*rj
def ev(freq):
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
def e9(ids):
 freq=kx(ids);n,v=len(ids),len(freq)
 mj=("miller_madow","panzeri_treves","grassberger",
  "hausser_strimmer","chao_shen","basharin_sd","jackknife_entropy",
  "simpson","gini_simpson","renyi_2","berger_parker")
 kW=("chao1","chao1_bc","zelterman","chao_bunge10","chao_lee",
  "efron_thisted10","good_toulmin10","jackknife1","jackknife2",
  "bootstrap","good_turing_v_over_c","margalef","menhinick","ttr")
 if not n or not v:
  return([(label,0.0)for label in mj],[(label,0.0)for label in
   kW],0.0)
 vk=vk_of(freq);v1,v2=vk.get(1,0),vk.get(2,0);h=eC(freq)
 corr=(v-1)/(2*n);s_val=sum(n/f for f in freq.values())
 tJ=h+corr+(s_val-1)/(12*n*n)
 grassberger=sum((f/n)*(math.log(n)+er(f))for f in freq.
  values())
 qQ=1-v1/n;h_cs=0.0
 for f in freq.values():
  ph=qQ*f/n;denom=1-(1-ph)**n
  if ph>0 and denom>0:
   h_cs-=ph*math.log(ph)/denom
 m2=sum((f/n)*math.log(f/n)**2 for f in freq.values());q_var=max(m2-h*h,0.0)
 sd_b=math.sqrt(q_var/n+(v-1)/(2*n*n))
 if n>=2:
  rw=0.0
  for ident,f in freq.items():
   tU=dict(freq);tU[ident]-=1;rw+=(f/n)*eC(tU)
  oR=n*h-(n-1)*rw
 else:
  oR=h
 ps=[f/n for f in freq.values()];simpson=sum(p*p for p in ps)
 tc=[("miller_madow",h+corr),("panzeri_treves",tJ),(
  "grassberger",grassberger),("hausser_strimmer",ev(freq)),
  ("chao_shen",h_cs),("basharin_sd",sd_b),("jackknife_entropy",oR)
  ,("simpson",simpson),("gini_simpson",1-simpson),("renyi_2",-math.log(
  simpson)if simpson>0 else 0.0),("berger_parker",max(ps)),]
 chao1=(v+v1**2/(2*v2)if v2>0 else v+v1*(v1-1)/2);chao1_bc=v+v1*(v1-1)/(2*(v2+1))
 lam_z=2*v2/v1 if v1 else 0.0;q_z=1-math.exp(-lam_z)
 zelterman=v/q_z if q_z>0 else float(v);n_rare=sum(k*vk.get(k,0)for k in range(1,11))
 q_rare=sum(k*k*vk.get(k,0)for k in range(1,11))
 theta=(1-v1*q_rare/n_rare**2 if n_rare else 0.0)
 t1=sum(1 for f in freq.values()if f>10)
 s0=sum(1 for f in freq.values()if 2<=f<=10)
 lY=(t1+s0/theta if theta>0 else float(v))
 if qQ>0 and n>1:
  kk=sum(f*(f-1)for f in freq.values());gamma2=max(v/qQ*kk/(n*(n-1))-1.0,0.0)
  chao_lee=v/qQ+v1/qQ*gamma2
 else:
  chao_lee=float(v)
 s10=v+sum(((-1)**(k+1))*vk.get(k,0)for k in range(1,11));jack1=v+v1*(n-1)/n
 jack2=(v+v1*(2*n-3)/n-v2*(n-2)**2/(n*(n-1))if n>=2 else 0.0)
 bootstrap=v+sum((1-f/n)**n for f in freq.values())
 kA=(v/qQ if qQ>0 else float(v))
 sd=[("chao1",chao1),("chao1_bc",chao1_bc),("zelterman",zelterman),
  ("chao_bunge10",lY),("chao_lee",chao_lee),("efron_thisted10",
  float(s10)),("good_toulmin10",float(s10)),("jackknife1",jack1),(
  "jackknife2",jack2),("bootstrap",bootstrap),("good_turing_v_over_c",
  kA),("margalef",(v-1)/math.log(n)if n>1 else 0.0),("menhinick"
  ,v/math.sqrt(n)),("ttr",v/n),]
 return tc,sd,sd_b
def iF(freqs,beta,n=None,v=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 big_a=n+v*beta
 if big_a<=0 or not freqs:
  return 0.0,0.0,big_a
 h_val=s4(big_a+1)-sum(((f+beta)/big_a)*s4(f+beta+1)for f in
  freqs)
 hq= -sum(((f+beta)/big_a)*math.log((f+beta)/big_a)for f in freqs if f+
  beta>0)
 return h_val,hq,big_a
def hB(freqs,tV):
 freqs=[f for f in freqs if f>0];n=sum(freqs)
 if not n or tV>=1:
  return 0.0
 return-sum((1-tV)*(f/n)*math.log((1-tV)*(f/n))for f in freqs)
def uk(freqs,tV,split):
 base=hB(freqs,tV)
 if tV>0 and split>0:
  return base+tV*math.log(split/tV)
 return base
def nL(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values());n=sum(freqs)
 if not n:
  return 0.0,0.0,0.0
 v1=sum(1 for f in freqs if f==1);tV=v1/(n+v1)if n+v1>0 else 0.0
 return(hB(freqs,tV),uk(freqs,tV,v1),tV)
def mk(qs):
 return-sum(q*math.log(q)for q in qs if q>0)
def kd(ps,qs):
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
def kn_qs(freqs,qX=0.75,lam=None,lower=None):
 freqs=[f for f in freqs if f>0];n,v=sum(freqs),len(freqs)
 if not n or not v:
  return[],0.0
 if lam is None:
  lam=qX*v/n
 if lower is None:
  lower=[1/v]*v
 qs=[max(f-qX,0.0)/n+lam*u for f,u in zip(freqs,lower)]
 return qs,lam
def hh(freq):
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
 _,_,_,_,c1,c2,c3=hh(freq)
 def disc(f):
  return c1 if f==1 else c2 if f==2 else c3
 lam=sum(disc(f)for f in freqs)/n;qs=[max(f-disc(f),0.0)/n+lam/v for f in freqs]
 return qs,lam
def mS(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0,0.0
 qs,lam=kn_qs(freqs);qms,_=mkn_qs(freq)
 return mk(qs),mk(qms),lam
def iS(freq):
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
def mR(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0
 return(mk(jm_qs(freqs)),iS(freq))
def rl(freq,pQ=5,qX=0.75,lower=None,n_q=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"alpha":0.0,"r":0.0,"qs":[],"seen":[],"sum_seen":0.0}
 seen=[f>pQ for f in freqs];s1=n if n_q is None else n_q
 qs=[(f-qX)/s1 if s else 0.0 for f,s in zip(freqs,seen)]
 sum_seen=sum(q for q,s in zip(qs,seen)if s);tV=1.0-sum_seen
 if not any(not s for s in seen):
  alpha=0.0
  if sum_seen>0:
   qs=[q/sum_seen if s else 0.0 for q,s in zip(qs,seen)];sum_seen=sum(qs)
 else:
  if lower is None:
   u_val=1.0/(v if v_u is None else v_u)if(v if v_u is None else v_u)else 0.0
   lower=[u_val]*v
  t6=sum(u for u,s in zip(lower,seen)if not s)
  alpha=tV/t6 if t6 else 0.0
  qs=[q if s else alpha*u for q,s,u in zip(qs,seen,lower)]
 return{"h":mk(qs),"alpha":alpha,"r":tV,"qs":qs,"seen":seen,
  "sum_seen":sum_seen}
def iR(freq):
 raw=rl(freq)
 return raw["h"],raw["alpha"],raw["r"]
def sb_raw(freq,pQ=5,alpha=0.4,lower=None,n_s=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"z":0.0,"qs":[],"rs":[],"seen":[]}
 seen=[f>pQ for f in freqs];s1=n if n_s is None else n_s
 if lower is None:
  vv=v if v_u is None else v_u;u_val=1.0/vv if vv else 0.0;lower=[u_val]*v
 rs=[f/s1 if s and s1 else alpha*u if not s else 0.0 for f,s,u
  in zip(freqs,seen,lower)]
 z=sum(rs);qs=[r/z if z else 0.0 for r in rs]
 return{"h":mk(qs),"z":z,"qs":qs,"rs":rs,"seen":seen}
def nt(freq):
 raw=sb_raw(freq)
 return raw["h"],raw["z"]
def gn(freq,kmax=10,sB=False,use_z=True,k7=
 None):
 freq={x:f for x,f in freq.items()if f>0};vk=vk_of(freq)
 rP=sorted(k for k,c in vk.items()if c>0);z_of_k={}
 for idx,k in enumerate(rP):
  q=rP[idx-1]if idx else 0;t=(rP[idx+1]if idx+1<len(rP)else 2*k-q)
  z_of_k[k]=ratio(2*vk[k],t-q)
 ks=[k for k in rP if kmax is None or k<=kmax]
 if not ks:
  return ks,z_of_k,0.0,0.0,0.0,[]
 ys=[math.log(z_of_k[k])if use_z and z_of_k[k]>0 else math.log(vk[k])if
  not use_z else 0.0 for k in ks]
 xs=[math.log(k)for k in ks]
 if k7 is not None:
  b=k7;a=tA([y-b*x for x,y in zip(xs,ys)])
 elif len(ks)<2:
  b,a=0.0,ys[0]
 else:
  ws=[vk[k]if sB else 1.0 for k in ks];sw=sum(ws)
  mx=sum(w*x for w,x in zip(ws,xs))/sw;my=sum(w*y for w,y in zip(ws,ys))/sw
  denom=sum(w*(x-mx)**2 for w,x in zip(ws,xs))
  b=(sum(w*(x-mx)*(y-my)for w,x,y in zip(ws,xs,ys))/denom if denom else
   0.0)
  a=my-b*mx
 residuals=[y-(a+b*x)for x,y in zip(xs,ys)];my=tA(ys)
 ss_tot=sum((y-my)**2 for y in ys);ss_res=sum(r*r for r in residuals)
 r2=1-ss_res/ss_tot if ss_tot>0 else 0.0
 return ks,z_of_k,a,b,r2,residuals
def pF(k,b):
 if k<1:
  return 0.0
 return(k+1)*(1+1/k)**b
def t4(freq,kmax=10,sB=False,use_z=True,k7=None,
 tV=None,qX="smoothed"):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 ks,z_of_k,a,b,r2,residuals=gn(freq,kmax=kmax,sB=
  sB,use_z=use_z,k7=k7)
 if not n or not v:
  return{"h":0.0,"p0":0.0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":z_of_k,
   "residuals":residuals,"qs":[],"fstars":[],"sum_fstar":0.0}
 vk=vk_of(freq);v1=vk.get(1,0);p0=ratio(v1,n)if tV is None else tV
 def q9(k):
  if qX=="none":
   return float(k)
  if qX=="raw_turing"and vk.get(k+1,0)>0 and vk.get(k,0):
   return(k+1)*vk[k+1]/vk[k]
  return pF(k,b)
 fstars=[q9(f)for f in freqs];sum_fstar=sum(fstars)
 qs=[(1-p0)*fs/sum_fstar if sum_fstar else 0.0 for fs in fstars]
 return{"h":mk(qs),"p0":p0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":
  z_of_k,"residuals":residuals,"qs":qs,"fstars":fstars,"sum_fstar":
  sum_fstar}
def k4(freq):
 raw=t4(freq)
 return raw["h"],raw["p0"],raw["a"],raw["b"]
def ey(ids):
 left={x:set()for x in set(ids)};right={x:set()for x in set(ids)}
 for prev,cur in zip(ids,ids[1:]):
  left[cur].add(prev);right[prev].add(cur)
 return({x:len(s)for x,s in left.items()},{x:len(s)for x,s in right.items
  ()})
def iP(ul):
 items=sorted(ul.items())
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
def cS(lengths):
 out={};code,prev=0,0
 for ident,length in sorted(lengths.items(),key=lambda kv:(kv[1],kv[0])):
  code<<=(length-prev);out[ident]=format(code,"b").zfill(length);code+=1;prev=length
 return out
def jg(freq):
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
def fm(freq):
 freq={x:f for x,f in freq.items()if f>0};n,v=sum(freq.values()),len(freq)
 if not n or not v:
  return(0.0,0.0,0.0,0)
 lengths,_,_=iP(freq);h_bits=eC(freq)/math.log(2)
 length=sum(f*lengths[x]for x,f in freq.items())/n
 return(length,h_bits,length-h_bits,max(lengths.values()))
def gQ(ids,alpha,ks=()):
 v=len(set(ids));counts={};total=0.0;prefix={};wanted=set(ks)
 for t,ident in enumerate(ids,start=1):
  before=counts.get(ident,0.0)+alpha;denom=(t-1)+alpha*v
  if denom>0 and before>0:
   total-=math.log2(before/denom)
  counts[ident]=counts.get(ident,0.0)+1
  if t in wanted:
   prefix[t]=total
 return total,prefix
def n9(x):
 return math.ceil(math.log2(x))if x>1 else 0
def mY(seq):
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
def ts(seq,nK=None):
 parse=mY(seq);v=(len(set(seq))if nK is None else nK)
 literal=n9(max(v,1))
 bits=sum(n9(max(b,1))+literal for b in parse["bounds"])
 if parse["incomplete"]is not None:
  bits+=n9(max(parse["dict_size"],1))
 return parse,float(bits)
def tt(seq):
 n=len(seq);freq=kx(seq)
 h_bits=(eC(freq)/math.log(2)if n else 0.0);parse,bits=ts(seq)
 c=len(parse["phrases"]);norm=(c*math.log2(n)/n if n>1 else 0.0)
 return(h_bits,c,bits,ratio(bits,n),norm)
def nA(x):
 return(1,x)if isinstance(x,str)else(0,x)
def k2(seq):
 sent="__sentinel__";tO=set(seq)
 while sent in tO:
  sent+="_"
 return sent
def jl(ranks):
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
def df(ranks):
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
def nh(seq,alphabet):
 lst=list(alphabet);out=[]
 for x in seq:
  idx=lst.index(x);out.append(idx)
  if idx:
   lst.pop(idx);lst.insert(0,x)
 return out
def t0(seq):
 runs=[]
 for x in seq:
  if runs and runs[-1][0]==x:
   runs[-1]=(x,runs[-1][1]+1)
  else:
   runs.append((x,1))
 return runs
def cU(counts,total):
 if not total:
  return 0.0
 return-sum((c/total)*math.log2(c/total)for c in counts if c)
def qJ(seq,hr="first",rJ=None):
 seq=list(seq);n=len(seq);alphabet=sorted(set(seq),key=nA)
 if hr=="none":
  sent=None;ext=seq;rank={x:i for i,x in enumerate(alphabet)}
  order=df([rank[x]for x in ext])
  last=[ext[i-1]for i in order]if n else[];primary_index=order.index(0)if n else 0
 else:
  sent=k2(seq);ext=seq+[sent]
  if hr=="last":
   rank={x:i for i,x in enumerate(alphabet)};rank[sent]=len(alphabet)
  else:
   rank={sent:0};rank.update({x:i+1 for i,x in enumerate(alphabet)})
  order=jl([rank[x]for x in ext]);last=[ext[i-1]for i in order]
  primary_index=order.index(0)
 m=len(ext);runs=t0(last)
 if rJ is not None:
  i2=list(rJ)
 elif sent is not None:
  i2=[sent]+alphabet
 else:
  i2=alphabet
 mtf=nh(last,i2)
 h_mtf_bits=cU(Counter(mtf).values(),m);b_mtf=m*h_mtf_bits
 h_l_bits=cU(Counter(last).values(),m);starts={}
 for pos,x in enumerate(sorted(last,key=lambda y:rank[y])):
  starts.setdefault(x,pos)
 seen=Counter();lf=[]
 for x in last:
  lf.append(starts[x]+seen[x]);seen[x]+=1
 og=[];idx=primary_index
 for _ in range(m):
  og.append(last[idx]);idx=lf[idx]
 tT=og[::-1]
 return{"n":n,"m":m,"sentinel":sent,"primary_index":primary_index,"last":
  last,"runs":runs,"run_count":len(runs),"mtf":mtf,"zero_share":ratio(mtf
  .count(0),m),"h_mtf_bits":h_mtf_bits,"b_mtf":b_mtf,"per_token":ratio(
  b_mtf,n),"h_l_bits":h_l_bits,"b_bwt0":m*h_l_bits,"lf":lf,"inverse_ok":
  tT==ext,}
def rZ(seq,pe=2,method="C",nH=True,rH=None):
 seq=list(seq);n=len(seq);ug=len(set(seq))
 uh=(ug if rH is None else rH)
 contexts={o:{}for o in range(pe+1)};bits=[];probs=[];coded=[]
 escape_counts=Counter()
 for t,x in enumerate(seq):
  prob=1.0;kQ=None
  for order in range(pe,-1,-1):
   if order>t:
    escape_counts[order]+=1
    continue
   ctx=tuple(seq[t-order:t])if order else();sX=contexts[order].get(ctx)
   if not sX:
    escape_counts[order]+=1
    continue
   total=sum(sX.values());distinct=len(sX);c=sX.get(x,0)
   if c>0:
    if method=="A":
     factor=c/(total+1)
    elif method=="B":
     factor=(c-0.5)/total
    elif method=="D":
     factor=(2*c-1)/(2*total)
    else:
     factor=c/(total+distinct)
    prob*=factor;kQ=order
    break
   if method=="A":
    factor=1/(total+1)
   elif method in("B","D"):
    factor=distinct/(2*total)
   else:
    factor=distinct/(total+distinct)
   prob*=factor;escape_counts[order]+=1
  if kQ is None:
   kQ= -1;prob*=(1/uh if uh>0 else 1.0)
  probs.append(prob);bits.append(-math.log2(prob)if prob>0 else 0.0)
  coded.append(kQ)
  if nH or kQ<0:
   top=pe
  else:
   top=kQ
  for order in range(min(top,t)+1):
   ctx=tuple(seq[t-order:t])if order else()
   sX=contexts[order].setdefault(ctx,Counter());sX[x]+=1
 return{"bits":bits,"probs":probs,"coded":coded,"escape_counts":
  escape_counts,"contexts":contexts,"total_bits":sum(bits)}
def o1(a,b):
 m=max(a,b)
 return m+math.log(math.exp(a-m)+math.exp(b-m))
def qT(seq,pd=2,alpha=0.5,prior=0.5,lS=None):
 seq=list(seq);n=len(seq);ug=len(set(seq))
 uf=(ug if lS is None else lS);nodes={};bits=[];probs=[]
 kt_bits=[[],[],[]]
 def tE(ctx):
  node=nodes.get(ctx)
  if node is None:
   node={"counts":Counter(),"total":0,"log_pe":0.0,"log_pw":0.0,
    "sum_child":0.0}
   nodes[ctx]=node
  return node
 for t,x in enumerate(seq):
  path=[tuple(seq[t-d:t])if d else()for d in range(min(pd,t)+1)]
  for ctx in path:
   tE(ctx)
  for d in range(3):
   ctx=(tuple(seq[t-d:t])if d and t>=d else());node=nodes.get(ctx)
   c=node["counts"].get(x,0)if node else 0;total=node["total"]if node else 0
   q=((c+alpha)/(total+alpha*uf)if uf>0 else 1.0)
   kt_bits[d].append(-math.log2(q)if q>0 else 0.0)
  kX=nodes[()]["log_pw"]
  for ctx in path:
   node=nodes[ctx]
   if uf>0:
    node["log_pe"]+=math.log((node["counts"].get(x,0)+alpha)/(node[
     "total"]+alpha*uf))
  oc=None;ob=None
  for depth in range(len(path)-1,-1,-1):
   node=nodes[path[depth]];old_pw=node["log_pw"]
   if depth==pd:
    new_pw=node["log_pe"]
   else:
    if oc is not None:
     node["sum_child"]+=(ob-oc)
    new_pw=o1(math.log(prior)+node["log_pe"],math.log(1-prior)+
     node["sum_child"])
   node["log_pw"]=new_pw;oc,ob=old_pw,new_pw
  delta=nodes[()]["log_pw"]-kX;probs.append(math.exp(delta))
  bits.append(-delta/math.log(2))
  for ctx in path:
   node=nodes[ctx];node["counts"][x]+=1;node["total"]+=1
 return{"bits":bits,"probs":probs,"total_bits":sum(bits),"nodes":nodes,
  "kt_bits":kt_bits}
def rM(node,depth,pd=2,prior=0.5):
 if depth==pd:
  return 1.0
 return math.exp(math.log(prior)+node["log_pe"]-node["log_pw"])
def kU(seq,tie="min_repr",ma="overlap",pQ=2,cap=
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
  if ma=="nonoverlap":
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
  if best<pQ:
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
def gY(sym,rules):
 if sym[0]=="T":
  return[sym[1]]
 a,b=rules[sym[1]]
 return gY(a,rules)+gY(b,rules)
def gk(seq,**kw):
 seq=list(seq);n=len(seq);v=len(set(seq));core=kU(seq,**kw)
 r_count=len(core["rules"]);m=len(core["final"]);g=m+2*r_count;alphabet=v+r_count
 b_fixed=float(g*n9(alphabet))if alphabet>1 else 0.0
 return{"core":core,"n":n,"v":v,"r_count":r_count,"m":m,"g":g,"alphabet":
  alphabet,"b_fixed":b_fixed,"per_token":ratio(b_fixed,n),"g_over_n":
  ratio(g,n)}
def qZ(seq,alpha0=0.5,pQ=4,beta=0.5,guard=True,reset=True):
 seq=list(seq);v=len(set(seq))
 def pk(b,total):
  return{"b":b,"e":{},"C":total,"next":{},"default":0,"tc":{},"visits":0}
 states=[pk(alpha0,v*alpha0)];current=0;clones=0;bits=[];probs=[];coded_at=[]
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
  dg=states[dest]["visits"]-(1 if dest==current else 0);cloned=False
  if st["tc"][x]>=pQ and(not guard or dg>st["tc"][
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
def pv(vals,q):
 if not vals:
  return 0.0
 s=sorted(vals)
 if len(s)==1:
  return float(s[0])
 pos=q*(len(s)-1);lo=math.floor(pos);hi=math.ceil(pos)
 if lo==hi:
  return float(s[int(pos)])
 return s[lo]+(s[hi]-s[lo])*(pos-lo)
def hX(syms):
 try:
  return sorted(syms)
 except TypeError:
  return sorted(syms,key=repr)
def qj(freq,m,alloc="primary"):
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
def px(seq,m=None,alloc="primary",f4="asc",tg=
 False,lower=1<<23,flush=4):
 seq=list(seq);freq=kx(seq);n,v=len(seq),len(freq)
 if m is None:
  m=4096 if v<=4096 else 1
  while m<2*v:
   m<<=1
 elif m<v:
  m=1
  while m<2*v:
   m<<=1
 mbits=int(math.log2(m))if m>0 else 0
 if f4=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=hX(freq)
 q=qj(freq,m,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/m)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/m)*math.log2(q[x]/m)for x in alphabet)if v else 0.0)
 pm=(list(range(n))if tg else list(range(n-1,-1,-1)));state=lower
 emitted=[];rows=[]
 for pos in pm:
  x=seq[pos];before=state;qq,cc=q[x],cum[x];x_max=((lower>>mbits)<<8)*qq;cnt=0
  while state>=x_max:
   emitted.append(state&255);state>>=8;cnt+=1
  state=((state//qq)<<mbits)+(state%qq)+cc
  rows.append((pos+1,x,qq,cc,before,cnt,state))
 x_final=state;s6=len(emitted)
 if not n:
  total_bits=0.0
 elif flush is None:
  total_bits=8*s6+math.log2(x_final)
 else:
  total_bits=float(8*(s6+flush))
 stack=list(emitted);dstate=x_final;decoded=[];sm=[None]*m if v else[]
 for x in alphabet:
  for slot in range(cum[x],cum[x]+q[x]):
   sm[slot]=x
 ok=True
 for _ in range(n):
  slot=dstate&(m-1);x=sm[slot]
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
 q5=list(reversed(seq))if tg else list(seq)
 decode_ok=bool(ok and decoded==q5)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"m":m,"mbits":
  mbits,"lower":lower,"ideal":ideal,"cross":cross,"h_q":h_q,"x_final":
  x_final,"emitted":emitted,"e":s6,"total_bits":total_bits,"rows":
  rows,"decode_ok":decode_ok,"decode_final":dstate,"consumed":s6-len
  (stack),"decoded":decoded}
def hY(slot,table_l,r_bits,spread):
 if spread=="bitrev":
  rank=0;x=slot
  for _ in range(r_bits):
   rank=(rank<<1)|(x&1);x>>=1
  return rank
 return(slot*spread)%table_l
def pO(seq,table_l=None,alloc="primary",f4="asc",
 tg=False,end_state=None,jj=None,spread=2654435761):
 seq=list(seq);freq=kx(seq);n,v=len(seq),len(freq)
 if table_l is None:
  table_l=4096 if v<=4096 else 1
  while table_l<2*v:
   table_l<<=1
 elif table_l<v:
  table_l=1
  while table_l<2*v:
   table_l<<=1
 r_bits=int(math.log2(table_l))if table_l>0 else 0
 if f4=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=hX(freq)
 q=qj(freq,table_l,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/table_l)*math.log2(q[x]/table_l)for x in alphabet)if v
  else 0.0)
 ends=[cum[x]+q[x]for x in alphabet];slot_symbol=[];slot_rank=[]
 for slot in range(table_l):
  rank=hY(slot,table_l,r_bits,spread);slot_rank.append(rank)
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
 pm=(list(range(n))if tg else list(range(n-1,-1,-1)));cur=end_state
 emitted=[];rows=[];nb_by_pos=[0]*n
 for pos in pm:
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
 initial=cur;s6=sum(nb_by_pos)
 if jj is None:
  jj=r_bits
 total_bits=float(jj+s6)if n else 0.0;stack=list(emitted)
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
 q5=list(reversed(seq))if tg else list(seq)
 decode_ok=bool(ok and decoded==q5 and dstate==end_state and not
  stack)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"l":table_l,"r":
  r_bits,"ideal":ideal,"cross":cross,"h_q":h_q,"slot_symbol":slot_symbol,
  "slot_rank":slot_rank,"slots_of":slots_of,"slot_j":slot_j,"slot_t":
  slot_t,"slot_nb":slot_nb,"initial":initial,"end_state":end_state,
  "emitted":emitted,"e":s6,"total_bits":total_bits,"rows":rows,
  "nb_by_pos":nb_by_pos,"decode_ok":decode_ok,"decode_final":dstate,
  "consumed":s6 if decode_ok else 0,"decoded":decoded,"visits":
  visits,"spread":spread}
def g7(m):
 b=0 if m==1 else(m-1).bit_length()
 return b,(1<<b)-m
def g6(n,m):
 q,rem=divmod(n,m)
 if m==1:
  return q+1
 b,cutoff=g7(m)
 return q+1+(b-1 if rem<cutoff else b)
def fj(n,m,unary="zeros_one"):
 q,rem=divmod(n,m)
 if unary=="ones_zero":
  prefix="1"*q+"0"
 else:
  prefix="0"*q+"1"
 if m==1:
  return prefix
 b,cutoff=g7(m)
 if rem<cutoff:
  return prefix+(format(rem,f"0{b-1}b")if b>1 else"")
 return prefix+format(rem+cutoff,f"0{b}b")
def hn(ids,freq,mode="freq_desc"):
 if mode=="id_asc":
  return hX(freq)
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
def kz(ids,pw="freq_desc",tf=None,unary="zeros_one"):
 ids=list(ids);freq=kx(ids);order=hn(ids,freq,pw)
 ranks={x:i for i,x in enumerate(order)};occ_ranks=[ranks[x]for x in ids]
 if tf is not None:
  m_star=tf
 elif ids:
  m_star=min(range(1,65),key=lambda m:(sum(g6(r,m)for r in
   occ_ranks),m))
 else:
  m_star=1
 lengths=[g6(r,m_star)for r in occ_ranks]
 codewords={x:fj(ranks[x],m_star,unary)for x in order}
 bits="".join(codewords[x]for x in ids);decoded=[];pos=0
 b,cutoff=g7(m_star);ok=True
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
def fg(v):
 return 2*(v.bit_length()-1)+1
def ff(v):
 fl=v.bit_length()-1
 return fg(fl+1)+fl
def fh(v):
 total=1;k=v
 while k>1:
  bits=k.bit_length();total+=bits;k=bits-1
 return total
def g2(v):
 a,b=1,2;k=2
 while b<=v:
  a,b=b,a+b;k+=1
 return k
def gd(v):
 fl=v.bit_length()-1
 return"0"*fl+format(v,"b")
def f9(v):
 fl=v.bit_length()-1;suffix=(format(v-(1<<fl),f"0{fl}b")if fl else"")
 return gd(fl+1)+suffix
def gh(v):
 groups=[];k=v
 while k>1:
  groups.append(format(k,"b"));k=len(groups[-1])-1
 return"".join(reversed(groups))+"0"
def dj(v):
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
def gq(v):
 return"0"*(v-1)+"1"
jp=(("delta",f9,ff),("gamma",
 gd,fg),("omega",gh,fh)
 ,("fibonacci",dj,g2),("unary",gq,
 lambda v:v))
def gC(bits,pos):
 z=0
 while pos<len(bits)and bits[pos]=="0":
  z+=1;pos+=1
 if pos+z+1>len(bits):
  return None,pos
 return int(bits[pos:pos+z+1],2),pos+z+1
def gB(bits,pos):
 head,pos=gC(bits,pos)
 if head is None:
  return None,pos
 fl=head-1
 if pos+fl>len(bits):
  return None,pos
 suffix=int(bits[pos:pos+fl],2)if fl else 0
 return(1<<fl)+suffix,pos+fl
def gD(bits,pos):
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
fv={"delta":gB,"gamma":gC,"omega":
 gD}
def mg(ids,pw="freq_desc",offset=0):
 ids=list(ids);freq=kx(ids);order=hn(ids,freq,pw)
 ranks={x:i+1 for i,x in enumerate(order)};coded={x:ranks[x]+offset for x in order}
 totals,codewords,lengths={},{},{}
 for label,cw_fn,len_fn in jp:
  codewords[label]={x:cw_fn(coded[x])for x in order}
  lengths[label]={x:len_fn(coded[x])for x in order}
  totals[label]=sum(lengths[label][x]for x in ids)
 occ_lengths=[lengths["delta"][x]for x in ids];decode={}
 for label in("delta","gamma","omega"):
  bits="".join(codewords[label][x]for x in ids);inv={coded[x]:x for x in order}
  decoded,pos,ok=[],0,True
  for _ in ids:
   value,pos=fv[label](bits,pos)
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
def no(freq,limit=10,oS=False,sp=False,
 ge=False):
 freq={x:f for x,f in freq.items()if f>0};v=len(freq)
 if not v:
  return{},True,limit
 feasible=v<=(1<<limit);used=limit if feasible else n9(v)
 if v==1:
  return{next(iter(freq)):1},feasible,used
 asc=hX(freq);rank={x:i for i,x in enumerate(asc)}
 def t7(x):
  return-rank[x]if sp else rank[x]
 t8=[(freq[x],0,t7(x),x)for x in asc]
 t8.sort(key=lambda t:(t[0],t[1],t[2]))
 if ge:
  queue=sorted(t8,key=lambda t:(-t[0],repr(t[3])))
 else:
  queue=list(t8)
 for _level in range(used,1,-1):
  rU=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];rU.append((a[0]+b[0],1,len(rU),(a,b)))
  merged=t8+rU
  merged.sort(key=lambda t:(t[0],-t[1]if oS else t[1],t[2]));queue=merged
 lengths={x:0 for x in freq}
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*v-2]:
  count(item)
 return lengths,feasible,used
def tL(ids,limit=10,**kw):
 ids=list(ids);freq=kx(ids)
 lengths,feasible,used=no(freq,limit,**kw);codewords={}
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
p9="\uffffNYT"
def qi(counts,distinct,nj,kE,hc):
 rank={x:i for i,x in enumerate(distinct)};heap=[]
 for x in distinct:
  if x in counts or hc is not None:
   weight=counts.get(x,0)+(hc or 0.0)
   heap.append((weight,0,x,rank[x],("leaf",x)))
 if kE:
  heap.append((nj,0,p9,len(distinct),("leaf",p9)))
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
def lw(seq,bitstring,distinct,width,mP,nj,
 ns,hc):
 counts={};pos=0;decoded=[];v=len(distinct)
 for _ in range(len(seq)):
  tl=(ns or hc is not None or len(counts)<v)
  root,_paths,sL=qi(counts,distinct,nj,tl,
   hc)
  if root is None:
   return False,pos,len(bitstring)-pos
  node=root
  while node[0]!="leaf":
   if pos>=len(bitstring):
    return False,pos,0
   bit=bitstring[pos];pos+=1;node=node[1]if bit=="0"else node[2]
  if node[1]==p9:
   if width:
    chunk=bitstring[pos:pos+width]
    if len(chunk)<width:
     return False,pos,0
    pos+=width;idx=int(chunk,2)
   else:
    idx=0
   if idx>=len(mP):
    return False,pos,len(bitstring)-pos
   symbol=mP[idx]
  else:
   symbol=node[1]
  decoded.append(symbol);counts[symbol]=counts.get(symbol,0)+1
 ok=decoded==list(seq)and pos==len(bitstring)
 return ok,pos,len(bitstring)-pos
def sN(seq,nj=1.0,ns=False,kF="id_asc",
 le=False,hA=False,hc=None):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct)
 if le:
  width=n9(v+1)
 else:
  width=n9(v)
 if kF=="first":
  mP=[]
  for x in seq:
   if x not in mP:
    mP.append(x)
 else:
  mP=list(distinct)
 ri={x:i for i,x in enumerate(mP)};counts={};rows=[];n5=[]
 attributed={};first_pos={};first_bits={};split=[0,0,0];new_count=0;repeat_count=0
 cum=0
 for pos,x in enumerate(seq,1):
  kY=x in counts;iA=counts.get(x,0)
  if hA:
   counts[x]=iA+1
  tl=(ns or hc is not None or len(counts)<v)
  _root,paths,sL=qi(counts,distinct,nj,tl,
   hc)
  if kY:
   repeat_count+=1
  else:
   new_count+=1;first_pos[x]=pos
  if hc is not None or kY or hA:
   code=paths[x]
   if kY:
    split[2]+=len(code)
   else:
    split[0]+=len(code)
  else:
   rO=paths[p9];fixed=format(ri[x],"b").zfill(width)if width else""
   code=rO+fixed;split[0]+=len(rO);split[1]+=width
  if not kY:
   first_bits[x]=len(code)
  cum+=len(code);n5.append(code);attributed[x]=attributed.get(x,0)+len(code)
  rows.append((pos,x,kY,iA,code,len(code),cum))
  if not hA:
   counts[x]=iA+1
 bitstring="".join(n5)
 ha=(ns or hc is not None or len(counts)<v)
 _root,final_paths,final_depths=qi(counts,distinct,nj,
  ha,hc)
 if hA:
  decode_ok=False;consumed=0;trailing=len(bitstring)
 elif seq:
  decode_ok,consumed,trailing=lw(seq,bitstring,distinct,width,
   mP,nj,ns,hc)
 else:
  decode_ok,consumed,trailing=True,0,0
 return{"total":cum,"rows":rows,"bitstring":bitstring,"occ_lengths":[r[5]
  for r in rows],"attributed":attributed,"first_pos":first_pos,
  "first_bits":first_bits,"split":tuple(split),"new_count":new_count,
  "repeat_count":repeat_count,"final_paths":final_paths,"final_depths":
  final_depths,"decode_ok":decode_ok,"consumed":consumed,"trailing":
  trailing,"width":width,"distinct":distinct}
def gR(seq):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct);width=n9(v)
 rank={x:i for i,x in enumerate(distinct)};counts={};total=0;pop=heapq.heappop
 push=heapq.heappush;tj=heapq.heapify
 for x in seq:
  nyt=x not in counts;leaves=[(c,0,s,rank[s],s==x)for s,c in counts.items()]
  if len(counts)<v:
   leaves.append((1.0,0,p9,v,nyt))
  tj(leaves);seqn=v+1;depth=0
  while len(leaves)>1:
   w1,h1,m1,_a,c1=pop(leaves);w2,h2,m2,_b,c2=pop(leaves);qN=c1 or c2
   if qN:
    depth+=1
   push(leaves,(w1+w2,1+(h1 if h1>h2 else h2),m1 if m1<m2 else m2,seqn,
    qN))
   seqn+=1
  total+=depth+(width if nyt else 0);counts[x]=counts.get(x,0)+1
 return total
def lI(seq,i,window,max_len,overlap,la):
 n=len(seq);qH,best_d=0,0;ty=min(max_len,n-i)
 for d in range(1,min(window,i)+1):
  ell=0;limit=ty if overlap else min(ty,d)
  while ell<limit and seq[i+ell]==seq[i-d+ell]:
   ell+=1
  if ell>qH or(la and ell==qH and ell>0):
   qH,best_d=ell,d
   if qH==ty and not la:
    break
 return qH,best_d
def o8(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,la=False,iT=True,ne=True,hf=
 "sorted",width_v=None):
 seq=list(seq);n=len(seq);v=len(set(seq))if width_v is None else width_v
 width=n9(v)if v>1 else 0;mW=(1 if iT else 0)+width
 on=n9(window)if window>1 else 0
 rn=n9(max_len-min_match+1)if max_len>=min_match else 0;tokens=[]
 allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter();cum=0;i=0
 while i<n:
  ell,d=lI(seq,i,window,max_len,overlap,la)
  iH=ell<min_match
  if lazy and not iH and i+1<n:
   q2,sK=lI(seq,i+1,window,max_len,overlap,la
    )
   if q2>=ell+1:
    iH=True
  if iH:
   charge=mW;cum+=charge
   tokens.append((i+1,"literal",seq[i],1,charge,cum,(seq[i],)));allocated[i]+=charge
   lit_counts[seq[i]]+=1;i+=1
  else:
   charge=((1 if ne else 0)+on+rn);cum+=charge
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
def hR(seq,order):
 freq=kx(seq)
 if order=="freq_desc":
  return[x for x,_f in sorted(freq.items(),key=lambda kv:(-kv[1],repr(kv[
   0])))]
 if order=="first":
  seen=[]
  for x in seq:
   if x not in seen:
    seen.append(x)
  return seen
 return hX(freq)
def m6(codes,initial,offset=0,cap=None,qL=None,nf=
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
  out.extend(cur);skip=(nf is not None and len(prev)>=nf)
  if not skip:
   if cap is not None and qL=="freeze"and next_code>=cap:
    pass
   else:
    dictionary[next_code]=prev+(cur[0],);next_code+=1
    if cap is not None and qL=="reset"and next_code>=cap and cap>len(
     initial):
     dictionary={offset+i:(x,)for i,x in enumerate(initial)}
     next_code=offset+len(initial)
  prev=cur
 return{"ok":ok,"out":out,"kwkwk":kwkwk,"final_size":len(dictionary),
  "next_code":next_code}
def rD(seq,order="sorted",offset=0,cap=None,qL=None,
 nf=None,nM="primary",width_v=None):
 seq=list(seq);n=len(seq);initial=hR(seq,order);v=len(initial)
 dictionary={(x,):offset+i for i,x in enumerate(initial)};next_code=offset+v;raw=[]
 additions=[]
 if n:
  w=(seq[0],);start=1
  for i in range(1,n):
   c=seq[i]
   if nf is not None and len(w)>=nf:
    raw.append((start,dictionary[w],w,next_code));w=(c,);start=i+1
   elif w+(c,)in dictionary:
    w=w+(c,)
   else:
    raw.append((start,dictionary[w],w,next_code))
    if cap is not None and qL=="freeze"and next_code>=cap:
     pass
    else:
     phrase=w+(c,);dictionary[phrase]=next_code
     additions.append((next_code,phrase,len(phrase),len(raw)));next_code+=1
     if cap is not None and qL=="reset"and next_code>=cap and cap>v:
      dictionary={(x,):offset+j for j,x in enumerate(initial)};next_code=offset+v
    w=(c,);start=i+1
  raw.append((start,dictionary[w],w,next_code))
 final_size=len(dictionary);widths=[]
 for _start,code,sM,tD in raw:
  if nM=="fixed_final":
   width=n9(max(2,final_size))
  elif nM=="fixed_initial":
   vv=v if width_v is None else width_v;width=max(1,n9(vv))
  elif nM=="code_value":
   width=max(1,code.bit_length())
  elif v<=1:
   width=1
  elif offset:
   width=max(1,n9(tD+1))
  else:
   width=max(1,n9(tD))
  widths.append(width)
 emissions=[];allocated=[0.0]*n;contain_counts=Counter();multi_counts=Counter();cum=0
 for idx,((start,code,phrase,tD),width)in enumerate(zip(raw,widths),
  1):
  cum+=width;emissions.append((idx,start,code,phrase,len(phrase),width,cum,tD))
  for j,x in enumerate(phrase):
   allocated[start-1+j]+=width/len(phrase)
   if len(phrase)>1:
    multi_counts[x]+=1
  for x in set(phrase):
   contain_counts[x]+=1
 dec=m6([e[2]for e in emissions],initial,offset=offset,cap=cap,
  qL=qL,nf=nf)
 return{"total":cum,"emissions":emissions,"additions":additions,
  "allocated":allocated,"contain_counts":contain_counts,"multi_counts":
  multi_counts,"final_size":final_size,"final_next_code":next_code,
  "decode_ok":dec["ok"]and dec["out"]==seq,"covered":len(dec["out"]),
  "trailing":0,"kwkwk":dec["kwkwk"],"decoder_final_size":dec["final_size"
  ]}
def cL(freq,alphabet,limit=15):
 used=[x for x in alphabet if freq.get(x,0)>0];lengths={x:0 for x in alphabet}
 m=len(used)
 if not m:
  return lengths
 if m==1:
  lengths[used[0]]=1
  return lengths
 feasible=m<=(1<<limit);nI=limit if feasible else n9(m)
 order={x:i for i,x in enumerate(alphabet)}
 t8=sorted([(freq[x],0,order[x],x)for x in used],key=lambda t:(t[0],
  t[1],t[2]))
 queue=list(t8)
 for _level in range(nI,1,-1):
  rU=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];rU.append((a[0]+b[0],1,len(rU),(a,b)))
  queue=sorted(t8+rU,key=lambda t:(t[0],t[1],t[2]))
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*m-2]:
  count(item)
 return lengths
def lz(lengths,alphabet):
 codes={};code,prev=0,0
 for x in sorted((x for x in alphabet if lengths.get(x,0)>0),key=lambda x
  :(lengths[x],alphabet.index(x))):
  ln=lengths[x];code<<=(ln-prev);codes[x]=format(code,"b").zfill(ln);code+=1;prev=ln
 return codes
def iE(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,la=False,header_mode="primary",kg=4,rF=15,
 q8=False,mC=False,qM=False,iV=False,
 dM=None):
 seq=list(seq);n=len(seq);distinct=hX(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if iV:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lI(seq,i,window,max_len,overlap,la)
  iH=ell<min_match
  if lazy and not iH and i+1<n:
   q2,_dn=lI(seq,i+1,window,max_len,overlap,la)
   if q2>=ell+1:
    iH=True
  if iH:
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
 if qM:
  alphabet=(distinct+len_syms+[("dist",d)for d in dist_alphabet]+[("eob",
   )])
  freq=Counter(ll_freq)
  for d,c in dist_freq.items():
   freq[("dist",d)]+=c
  lengths=cL(freq,alphabet,rF)
  ll_lengths={x:lengths[x]for x in ll_alphabet}
  dist_lengths={d:lengths[("dist",d)]for d in dist_alphabet}
  codes=lz(lengths,alphabet)
  ru={x:codes[x]for x in ll_alphabet if x in codes}
  mf={d:codes[("dist",d)]for d in dist_alphabet if("dist",d)in
   codes}
 else:
  if q8:
   w_ll=n9(v+16)if v+16>1 else 1;ll_lengths={x:w_ll for x in ll_alphabet}
  else:
   ll_lengths=cL(ll_freq,ll_alphabet,rF)
  if mC:
   dist_lengths={d:6 for d in dist_alphabet}
  else:
   dist_lengths=cL(dist_freq,dist_alphabet,rF)
  ru=lz(ll_lengths,ll_alphabet)
  mf=lz(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 elif header_mode=="three_only":
  header=3
 elif qM:
  header=3+kg*len(alphabet)
 else:
  mX=(len(ll_alphabet)if dM is None else
   dM)
  header=(3+kg*mX+kg*window)
 tokens=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;lT=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   ll_len=ll_lengths[arg];d_len=0;charge=ll_len;shown=arg
   lT.append(ru[arg]);lit_counts[arg]+=1;covering_counts[arg]+=1
  else:
   ll_len=ll_lengths[("len",ell)];d_len=dist_lengths[arg];charge=ll_len+d_len
   shown=(ell,arg);lT.append(ru[("len",ell)])
   lT.append(mf[arg])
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
 lT.append(ru[("eob",)]);bits="".join(lT)
 rev_ll={c:x for x,c in ru.items()}
 sb={c:x for x,c in mf.items()}
 max_ll=max((len(c)for c in rev_ll),default=0)
 max_d=max((len(c)for c in sb),default=0);decoded=[];pos=0;ok=True;trailing=0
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
    if bits[pos:end]in sb:
     hit_d=bits[pos:end]
     break
   if hit_d is None:
    ok=False
    break
   pos+=len(hit_d);d=sb[hit_d]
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
def eL(seq,pos,g3,mode):
 if mode=="single":
  return 0
 if g3:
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
  if g3:
   return 0
  return 1 if base in(1,2)else 2
 if mode=="eight":
  return 2*base+(pos%2)
 raise ValueError(mode)
def c5(mode):
 return{"primary":4,"single":1,"two":3,"eight":8}[mode]
def j6(seq,window=128,max_len=24,min_match=2,overlap=True,lazy=
 False,la=False,iz="primary",pB=4,kg=4
 ,header_mode="primary",rF=15,iV=False):
 seq=list(seq);n=len(seq);distinct=hX(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if iV:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lI(seq,i,window,max_len,overlap,la)
  iH=ell<min_match
  if lazy and not iH and i+1<n:
   q2,_dn=lI(seq,i+1,window,max_len,overlap,la)
   if q2>=ell+1:
    iH=True
  if iH:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 iy=[];tK=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   tK.append((start,arg))
  else:
   pI=tK[0][0]if tK else start
   iy.append((pI,list(tK),ell,arg));tK=[]
 if tK:
  iy.append((tK[0][0],list(tK),0,0))
 n_ctx=c5(iz);lit_freq=[Counter()for _ in range(n_ctx)]
 lit_contexts={};g3=True
 for _start,lits,_ell,_d in iy:
  for pos1,sym in lits:
   ctx=eL(seq,pos1-1,g3,iz);g3=False
   lit_contexts[pos1]=ctx;lit_freq[ctx][sym]+=1
 lit_lengths=[cL(lit_freq[c],distinct,64 if rF is
  None else rF)for c in range(n_ctx)]
 oW=[lz(lit_lengths[c],distinct)for c in range(n_ctx)]
 oe=sorted({(len(lits),ell)for _s,lits,ell,_d in iy})
 cmd_alphabet=oe+[("eob",)];cmd_freq=Counter()
 for _s,lits,ell,_d in iy:
  cmd_freq[(len(lits),ell)]+=1
 cmd_freq[("eob",)]+=1
 cmd_lengths=cL(cmd_freq,cmd_alphabet,64 if rF is
  None else rF)
 od=lz(cmd_lengths,cmd_alphabet)
 dist_alphabet=([("short",k)for k in range(pB)]+[("dist",d)for d
  in range(1,window+1)])
 dist_freq=Counter();ring=[];ring_hits=[0]*pB;explicit=0;iw=[]
 for _s,_lits,ell,d in iy:
  if not ell:
   iw.append(None)
   continue
  if pB and d in ring:
   slot=ring.index(d);sym=("short",slot);ring_hits[slot]+=1
  else:
   sym=("dist",d);explicit+=1
  dist_freq[sym]+=1;iw.append(sym)
  if pB:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:pB]
 dist_lengths=cL(dist_freq,dist_alphabet,64 if rF
  is None else rF)
 mf=lz(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 else:
  header=(6+2+kg*(n_ctx*v+len(cmd_alphabet)+len(dist_alphabet))+
   10*(len(cmd_alphabet)-1))
 commands=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;lT=[]
 for idx,(start,lits,ell,d)in enumerate(iy,1):
  pair=(len(lits),ell);sV=cmd_lengths[pair];lT.append(od[pair])
  rr=[];contexts=[]
  for pos1,sym in lits:
   ctx=lit_contexts[pos1];contexts.append(ctx);ln=lit_lengths[ctx][sym]
   rr.append(ln);lT.append(oW[ctx][sym]);allocated[pos1-1]+=ln
   lit_counts[sym]+=1
  qY=0
  if ell:
   sym_d=iw[idx-1];qY=dist_lengths[sym_d]
   lT.append(mf[sym_d]);l9=start+len(lits)
   for j in range(ell):
    allocated[l9-1+j]+=(sV+qY)/ell
    covered_counts[seq[l9-1+j]]+=1
  charge=sV+sum(rr)+qY;payload+=charge
  commands.append((idx,start,len(lits),ell,d,tuple(contexts),sV,
   qY,tuple(rr),sum(rr),charge,payload))
  iB=[sym for _p,sym in lits]
  if ell:
   cs=start+len(lits);iB+=seq[cs-1:cs-1+ell]
  for x in set(iB):
   covering_counts[x]+=1
 eob_len=cmd_lengths[("eob",)];payload+=eob_len
 lT.append(od[("eob",)]);bits="".join(lT)
 tW={c:x for x,c in od.items()}
 tX=[{c:x for x,c in codes.items()}for codes in oW]
 sb={c:x for x,c in mf.items()}
 tx=max((len(c)for c in tW),default=0)
 tz=[max((len(c)for c in rev),default=0)for rev in tX]
 rG=max((len(c)for c in sb),default=0)
 def r5(rev,pos,maxlen):
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];pos=0;ok=True;trailing=0;qW=[];dF=True
 while True:
  sym,pos2=r5(tW,pos,tx)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   trailing=len(bits)-pos
   break
  ins,ell=sym
  for _ in range(ins):
   if iz=="single":
    ctx=0
   elif dF:
    base=0;ctx=(2*base+(len(decoded)%2)if iz=="eight"else base)
   else:
    prev=decoded[-1]
    if isinstance(prev,str)and prev.startswith("_"):
     base=1
    elif isinstance(prev,str)and prev[:1].isupper():
     base=2
    else:
     base=3
    if iz=="primary":
     ctx=base
    elif iz=="two":
     ctx=1 if base in(1,2)else 2
    else:
     ctx=2*base+(len(decoded)%2)
   dF=False;lit,pos2=r5(tX[ctx],pos,tz[ctx])
   if lit is None:
    ok=False
    break
   pos=pos2;decoded.append(lit)
  if not ok:
   break
  if ell:
   dsym,pos2=r5(sb,pos,rG)
   if dsym is None:
    ok=False
    break
   pos=pos2
   if dsym[0]=="short":
    if dsym[1]>=len(qW):
     ok=False
     break
    d=qW[dsym[1]]
   else:
    d=dsym[1]
   if d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
   if pB:
    qW=[d]+[x for x in qW if x!=d];qW=qW[:pB]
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
def lB(ul,alphabet,table_l):
 v=len(alphabet)
 if not v:
  return{}
 q={x:1 for x in alphabet};rest=table_l-v
 ub=sum(ul.get(x,0)for x in alphabet)
 if rest<=0 or ub<=0:
  return q
 raw={x:rest*ul.get(x,0)/ub for x in alphabet}
 base={x:math.floor(raw[x])for x in alphabet}
 for x in alphabet:
  q[x]+=base[x]
 rem=rest-sum(base.values())
 order=sorted(alphabet,key=lambda x:(-(raw[x]-base[x]),-ul.get(x,0),
  repr(x)))
 for x in order[:rem]:
  q[x]+=1
 return q
def p8(seq,window=128,max_len=24,min_match=3,overlap=True,lazy=
 False,la=False,pB=3,fse_l=4096,iU="fse",
 kg=4,header_mode="primary",rF=15,iV=False):
 seq=list(seq);n=len(seq);distinct=hX(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if iV:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lI(seq,i,window,max_len,overlap,la)
  iH=ell<min_match
  if lazy and not iH and i+1<n:
   q2,_dn=lI(seq,i+1,window,max_len,overlap,la)
   if q2>=ell+1:
    iH=True
  if iH:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 sj=[];tK=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   tK.append((start,arg))
  else:
   pK=tK[0][0]if tK else start
   sj.append((pK,list(tK),ell,arg));tK=[]
 if tK:
  sj.append((tK[0][0],list(tK),0,0))
 hd=[];kI=[]
 for _s,lits,_ell,_d in sj:
  for pos1,sym in lits:
   hd.append(pos1);kI.append(sym)
 lit_n=len(kI);lit_freq=Counter(kI);table_l=fse_l
 while table_l<max(2,v):
  table_l<<=1
 r_bits=int(math.log2(table_l));q=lB(lit_freq,distinct,table_l);cum={};run=0
 for x in distinct:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in distinct};nb_by_pos={}
 if iU=="huffman":
  lit_lengths=cL(lit_freq,distinct,64 if rF is
   None else rF)
  for pos1,sym in zip(hd,kI):
   nb_by_pos[pos1]=lit_lengths[sym]
  renorm_bits=sum(nb_by_pos.values());final_bits=0;lit_bits=renorm_bits
  ky=list(kI);fse_ok=True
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
   x=kI[idx];found=None
   for nb in range(r_bits+1):
    t=cur>>nb
    if q[x]<=t<2*q[x]and nb==r_bits-(t.bit_length()-1):
     found=(t-q[x],nb,t)
     break
   if found is None:
    raise ValueError("FSE encode state")
   j,nb,t=found;emitted.append(cur-(t<<nb));nb_by_pos[hd[idx]]=nb
   cur=table_l+slots_of[x][j]
  initial=cur;renorm_bits=sum(nb_by_pos.values());final_bits=r_bits if lit_n else 0
  lit_bits=renorm_bits+final_bits;stack=list(emitted);dstate=initial;ky=[]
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
   ky.append(x);t=slot_t[slot];nb=slot_nb[slot]
   value=stack.pop()if stack else 0;dstate=(t<<nb)+value
  fse_ok=bool(fse_ok and ky==kI and dstate==table_l and
   not stack)
 ll_values=sorted({len(lits)for _s,lits,_e,_d in sj})
 ll_alphabet=ll_values+[("eob",)]
 ll_freq=Counter(len(lits)for _s,lits,_e,_d in sj);ll_freq[("eob",)]+=1
 ml_alphabet=sorted({ell for _s,_l,ell,_d in sj if ell})
 ml_freq=Counter(ell for _s,_l,ell,_d in sj if ell);ring=[]
 ring_hits=[0]*pB;explicit=0;repeat_n=0;nw=[]
 for _s,_lits,ell,d in sj:
  if not ell:
   nw.append(None)
   continue
  if pB and d in ring:
   slot=ring.index(d);sym=("R",slot+1);ring_hits[slot]+=1;repeat_n+=1
  else:
   sym=("OF",d);explicit+=1
  nw.append(sym)
  if pB:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:pB]
 nm={s for s in nw if s}
 of_alphabet=([("R",k+1)for k in range(pB)if("R",k+1)in nm
  ]+sorted((s for s in nm if s[0]=="OF"),key=lambda s:s[1]))
 of_freq=Counter(s for s in nw if s)
 limit=64 if rF is None else rF
 ll_lengths=cL(ll_freq,ll_alphabet,limit)
 ml_lengths=cL(ml_freq,ml_alphabet,limit)
 of_lengths=cL(of_freq,of_alphabet,limit)
 ru=lz(ll_lengths,ll_alphabet)
 rI=lz(ml_lengths,ml_alphabet)
 rR=lz(of_lengths,of_alphabet)
 dJ=sum(1 for s in of_alphabet if s[0]=="OF")
 if header_mode=="excluded":
  header=0
 else:
  header=(8+kg*(v+len(ll_alphabet)+len(ml_alphabet)+len(
   of_alphabet))+6*(len(ll_values)+len(ml_alphabet))+8*dJ)
 sequences=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 sh=0;mc=0;lT=[];kn=ratio(final_bits,lit_n)
 for idx,(start,lits,ell,d)in enumerate(sj,1):
  ll=len(lits);ll_len=ll_lengths[ll];ml_len=ml_lengths[ell]if ell else 0
  of_sym=nw[idx-1];of_len=of_lengths[of_sym]if ell else 0
  lit_nb=sum(nb_by_pos[pos1]for pos1,_sym in lits)
  for pos1,_sym in lits:
   allocated[pos1-1]+=nb_by_pos[pos1]+kn
  if ell:
   l9=start+ll
   for j in range(ell):
    allocated[l9-1+j]+=(ll_len+ml_len+of_len)/ell
    covered_counts[seq[l9-1+j]]+=1
  charge=lit_nb+ll_len+ml_len+of_len;mc+=charge
  sh+=ll_len+ml_len+of_len;lT.append(ru[ll])
  if ell:
   lT.append(rI[ell]);lT.append(rR[of_sym])
  l7=(of_sym[0]+str(of_sym[1])if of_sym and of_sym[0]=="R"else d)
  sequences.append((idx,start,ll,ell,d,l7,lit_nb,ll_len,ml_len,
   of_len,charge,mc))
  iB=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;iB+=seq[cs-1:cs-1+ell]
  for x in set(iB):
   covering_counts[x]+=1
 eob_len=ll_lengths[("eob",)];sh+=eob_len;lT.append(ru[("eob",)])
 bits="".join(lT);payload=lit_bits+sh
 rev_ll={c:x for x,c in ru.items()};rev_ml={c:x for x,c in rI.items()}
 rev_of={c:x for x,c in rR.items()}
 def r5(rev,pos):
  maxlen=max((len(c)for c in rev),default=0)
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];oY=list(ky);pos=0;ok=fse_ok;qW=[]
 while ok:
  sym,pos2=r5(rev_ll,pos)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   break
  ll=sym
  if ll>len(oY):
   ok=False
   break
  decoded.extend(oY[:ll]);oY=oY[ll:]
  if len(decoded)==n:
   continue
  if len(decoded)>n:
   ok=False
   break
  ml,pos2=r5(rev_ml,pos)
  if ml is None:
   ok=False
   break
  pos=pos2;of_sym,pos2=r5(rev_of,pos)
  if of_sym is None:
   ok=False
   break
  pos=pos2
  if of_sym[0]=="R":
   if of_sym[1]-1>=len(qW):
    ok=False
    break
   d=qW[of_sym[1]-1]
  else:
   d=of_sym[1]
  if d>len(decoded)or not d:
   ok=False
   break
  for _ in range(ml):
   decoded.append(decoded[-d])
  if pB:
   qW=[d]+[x for x in qW if x!=d];qW=qW[:pB]
 trailing=len(bits)-pos;consumed=lit_bits+pos
 ok=bool(ok and decoded==seq and not oY and pos==sh==len(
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
def rx(seq,window=256,max_len=64,min_match=4,overlap=True,lazy=
 False,la=False,i4=16,iU="fixed",nD=
 8,header_mode="primary",iV=False):
 seq=list(seq);n=len(seq);distinct=hX(set(seq));v=len(distinct)
 width_v=max(1,n9(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if iV:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lI(seq,i,window,max_len,overlap,la)
  iH=ell<min_match
  if lazy and not iH and i+1<n:
   q2,_dn=lI(seq,i+1,window,max_len,overlap,la)
   if q2>=ell+1:
    iH=True
  if iH:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 sj=[];tK=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   tK.append((start,arg))
  else:
   pK=tK[0][0]if tK else start
   sj.append((pK,list(tK),ell,arg));tK=[]
 if tK:
  sj.append((tK[0][0],list(tK),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in sj for _p,sym in lits)
 if iU=="huffman":
  lit_lengths=cL(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def oC(x):
  return 0 if x<15 else(x-15)//255+1
 header=0 if header_mode=="excluded"else 64;sequences=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();mc=0
 split={"token":0,"ll_ext":0,"ml_ext":0,"offset":0,"literal":0}
 for idx,(start,lits,ell,d)in enumerate(sj,1):
  ll=len(lits);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
  ll_ext=8*oC(ll);ml_ext=8*oC(ell-4)if ell else 0
  rS=i4 if ell else 0
  charge=(nD+ll_ext+ml_ext+rS+lit_bits);mc+=charge
  split["token"]+=nD;split["ll_ext"]+=ll_ext;split["ml_ext"]+=ml_ext
  split["offset"]+=rS;split["literal"]+=lit_bits
  for pos1,sym in lits:
   allocated[pos1-1]+=lit_lengths[sym]
  if ell:
   l9=start+ll;per=(nD+ll_ext+ml_ext+rS)/ell
   for j in range(ell):
    allocated[l9-1+j]+=per;covered_counts[seq[l9-1+j]]+=1
  sequences.append((idx,start,ll,ell,d,nD,lit_bits,ll_ext,ml_ext,
   rS,charge,mc))
  iB=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;iB+=seq[cs-1:cs-1+ell]
  for x in set(iB):
   covering_counts[x]+=1
 payload=mc;decoded=[]
 oY=[sym for _s,lits,_e,_d in sj for _p,sym in lits];ok=True
 for _start,lits,ell,d in sj:
  ll=len(lits)
  if ll>len(oY):
   ok=False
   break
  decoded.extend(oY[:ll]);oY=oY[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=header+payload;ok=bool(ok and decoded==seq and not oY)
 return{"total":total,"header":header,"payload":payload,"sequences":
  sequences,"raw":raw,"allocated":allocated,"lit_freq":lit_freq,
  "lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def k8(seq,window=65536,max_len=64,min_match=4,overlap=True,lazy
 =False,la=False,oh="cheapest",iU="fixed",
 hk="primary",sq="primary",iV=False):
 seq=list(seq);n=len(seq);distinct=hX(set(seq));v=len(distinct)
 width_v=max(1,n9(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if iV:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lI(seq,i,window,max_len,overlap,la)
  iH=ell<min_match
  if lazy and not iH and i+1<n:
   q2,_dn=lI(seq,i+1,window,max_len,overlap,la)
   if q2>=ell+1:
    iH=True
  if iH:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 ov=[];tK=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   tK.append((start,arg))
  else:
   if tK:
    ov.append((tK[0][0],list(tK),0,0));tK=[]
   ov.append((start,[],ell,arg))
 if tK:
  ov.append((tK[0][0],list(tK),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in ov for _p,sym in lits)
 if iU=="huffman":
  lit_lengths=cL(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def pN(ll):
  if sq=="extended":
   return 2
  if ll-1<60:
   return 1
  return min(5,1+max(1,(ll-1).bit_length()//8+(1 if(ll-1).bit_length()%8
   else 0)))
 def kb(ell,d):
  if oh=="copy2":
   return 24,"copy_2"
  if oh=="copy4":
   return 40,"copy_4"
  if 4<=ell<=11 and d<2048:
   return 16,"copy_1"
  if d<65536:
   return 24,"copy_2"
  return 40,"copy_4"
 preamble=0
 if hk!="excluded":
  varint=max(1,(n.bit_length()+6)//7 if n else 1);preamble=8*varint
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 mc=0
 split={"preamble":preamble,"literal_tag":0,"literal_payload":0,"copy_1":
  0,"copy_2":0,"copy_4":0}
 for idx,(start,lits,ell,d)in enumerate(ov,1):
  if lits:
   ll=len(lits);tag=8*pN(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;mc+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    mc))
   iB=[sym for _p,sym in lits]
  else:
   charge,label=kb(ell,d);mc+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,mc))
   iB=seq[start-1:start-1+ell]
  for x in set(iB):
   covering_counts[x]+=1
 payload=mc;decoded=[]
 oY=[sym for _s,lits,_e,_d in ov for _p,sym in lits];ok=True
 for _start,lits,ell,d in ov:
  ll=len(lits)
  if ll>len(oY):
   ok=False
   break
  decoded.extend(oY[:ll]);oY=oY[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=preamble+payload;ok=bool(ok and decoded==seq and not oY)
 return{"total":total,"header":preamble,"preamble":preamble,"payload":
  payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq":
  lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def rC(seq,window=65536,max_len=64,min_match=3,overlap=True,lazy=
 False,la=False,oh="cheapest",iU="fixed",
 header_mode="primary",sq="primary",iV=False):
 seq=list(seq);n=len(seq);distinct=hX(set(seq));v=len(distinct)
 width_v=max(1,n9(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if iV:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lI(seq,i,window,max_len,overlap,la)
  iH=ell<min_match
  if lazy and not iH and i+1<n:
   q2,_dn=lI(seq,i+1,window,max_len,overlap,la)
   if q2>=ell+1:
    iH=True
  if iH:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 ov=[];tK=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   tK.append((start,arg))
  else:
   if tK:
    ov.append((tK[0][0],list(tK),0,0));tK=[]
   ov.append((start,[],ell,arg))
 if tK:
  ov.append((tK[0][0],list(tK),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in ov for _p,sym in lits)
 if iU=="huffman":
  lit_lengths=cL(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def pN(ll):
  if sq=="extended":
   return 2
  if ll<=18:
   return 1
  return 1+(ll-18+254)//255
 def kb(ell,d):
  if oh=="medium":
   return 24,"medium_copy"
  if oh=="long":
   extra=(max(0,ell-33)+254)//255
   return 24+8*extra,"long_copy"
  if ell<=8 and d<=16384:
   return 16,"short_copy"
  if ell<=33 and d<=49151:
   return 24,"medium_copy"
  extra=(max(0,ell-33)+254)//255
  return 24+8*extra,"long_copy"
 mJ=0
 if header_mode!="excluded":
  mJ=48
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 mc=0
 split={"header":mJ//2,"literal_tag":0,"literal_payload":0,
  "short_copy":0,"medium_copy":0,"long_copy":0,"eos":mJ//2}
 for idx,(start,lits,ell,d)in enumerate(ov,1):
  if lits:
   ll=len(lits);tag=8*pN(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;mc+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    mc))
   iB=[sym for _p,sym in lits]
  else:
   charge,label=kb(ell,d);mc+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,mc))
   iB=seq[start-1:start-1+ell]
  for x in set(iB):
   covering_counts[x]+=1
 payload=mc;decoded=[]
 oY=[sym for _s,lits,_e,_d in ov for _p,sym in lits];ok=True
 for _start,lits,ell,d in ov:
  ll=len(lits)
  if ll>len(oY):
   ok=False
   break
  decoded.extend(oY[:ll]);oY=oY[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=mJ+payload;ok=bool(ok and decoded==seq and not oY)
 return{"total":total,"header":mJ,"preamble":mJ,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def o5(seq,window=4096,max_len=273,min_match=2,overlap=True,lazy=
 False,la=False,r6=4,iU="fixed",header_mode=
 "primary",iV=False):
 seq=list(seq);n=len(seq);distinct=hX(set(seq));v=len(distinct)
 width_v=max(1,n9(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if iV:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lI(seq,i,window,max_len,overlap,la)
  iH=ell<min_match
  if lazy and not iH and i+1<n:
   q2,_dn=lI(seq,i+1,window,max_len,overlap,la)
   if q2>=ell+1:
    iH=True
  if iH:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 lit_freq=Counter(arg for _s,kind,arg,_e in raw if kind=="literal")
 if iU=="huffman":
  lit_lengths=cL(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 104
 end_marker=0 if header_mode=="excluded"else 32;mI=header+end_marker
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 mc=0
 split={"header":header,"literal":0,"rep_match":0,"explicit_match":0,
  "end_marker":end_marker}
 ring=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   charge=2+lit_lengths[arg];pA= -1;d=0;split["literal"]+=charge
   allocated[start-1]+=charge;iB=[arg]
  else:
   d=arg;ro=n9(ell)
   if r6>0 and d in ring:
    pA=ring.index(d);charge=4+ro;split["rep_match"]+=charge
   else:
    pA= -1;charge=20+ro;split["explicit_match"]+=charge
   if r6>0:
    if d in ring:
     ring.remove(d)
    ring.insert(0,d);del ring[r6:]
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   iB=seq[start-1:start-1+ell]
  mc+=charge
  elements.append((idx,kind,start,ell,d,pA,charge,mc))
  for x in set(iB):
   covering_counts[x]+=1
 payload=mc;decoded=[];ok=True
 for _s,kind,arg,ell in raw:
  if kind=="literal":
   decoded.append(arg)
  else:
   if not arg or arg>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-arg])
 total=mI+payload;ok=bool(ok and decoded==seq)
 return{"total":total,"header":mI,"preamble":mI,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "ring":list(ring),"covered_counts":covered_counts,"covering_counts":
  covering_counts,"distinct":distinct,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0}
def rA(seq,window=8192,max_len=262,min_match=3,overlap=True,lazy=
 False,la=False,tY=32,iU="fixed",header_mode=
 "primary",pQ=8,iV=False):
 seq=list(seq);n=len(seq);distinct=hX(set(seq));v=len(distinct)
 width_v=max(1,n9(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if iV:
   raw.append(("literal",i));i+=1
   continue
  ell,d=lI(seq,i,window,max_len,overlap,la)
  iH=ell<min_match
  if lazy and not iH and i+1<n:
   q2,_dn=lI(seq,i+1,window,max_len,overlap,la)
   if q2>=ell+1:
    iH=True
  if iH:
   raw.append(("literal",i));i+=1
  else:
   raw.append(("match",i,d,ell));i+=ell
 grouped=[];j=0
 while j<len(raw):
  if raw[j][0]=="match":
   grouped.append(raw[j]);j+=1
   continue
  start=raw[j][1];run=0
  while(j<len(raw)and raw[j][0]=="literal"and run<tY):
   run+=1;j+=1
  grouped.append(("literal",start,run))
 lit_freq=Counter()
 for item in grouped:
  if item[0]=="literal":
   for x in seq[item[1]:item[1]+item[2]]:
    lit_freq[x]+=1
 if iU=="huffman":
  lit_lengths=cL(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;elements=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();mc=0
 split={"control":0,"literal_payload":0,"short_match":0,"long_match":0}
 for idx,item in enumerate(grouped,1):
  if item[0]=="literal":
   _k,start,ll=item;i9=sum(lit_lengths[x]for x in seq[start:start+ll])
   charge=8+i9;split["control"]+=8;split["literal_payload"]+=i9
   per=charge/ll
   for t in range(ll):
    allocated[start+t]+=per
   iB=seq[start:start+ll]
   elements.append((idx,"literal",start+1,ll,0,charge,mc+charge))
  else:
   _k,start,d,ell=item
   if ell<=pQ:
    charge=16;split["short_match"]+=charge
   else:
    charge=24;split["long_match"]+=charge
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   iB=seq[start:start+ell]
   elements.append((idx,"match",start+1,ell,d,charge,mc+charge))
  mc+=charge
  for x in set(iB):
   covering_counts[x]+=1
 payload=mc;decoded=[];ok=True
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
def o4(seq,window=1024,max_len=10,min_match=3,overlap=True,lazy=
 False,la=False,block=8,iU="fixed",header_mode=
 "primary",match_charge=16,iV=False):
 seq=list(seq);n=len(seq);distinct=hX(set(seq));v=len(distinct)
 width_v=max(1,n9(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if iV:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=lI(seq,i,window,max_len,overlap,la)
  iH=ell<min_match
  if lazy and not iH and i+1<n:
   q2,_dn=lI(seq,i+1,window,max_len,overlap,la)
   if q2>=ell+1:
    iH=True
  if iH:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if iU=="huffman":
  lit_lengths=cL(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;tm=len(raw)
 blocks=(tm+block-1)//block if tm else 0;full_blocks=tm//block
 partial_items=tm%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();mc=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  j4=block if idx<=full_blocks*block else partial_items
  nd=8.0/j4 if j4 else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+nd
   allocated[start]+=charge;iB=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+nd;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   iB=seq[start:start+ell]
  mc+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),mc if mc!=int(mc)else int(
   mc)))
  for x in set(iB):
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
def o7(seq,window=4096,max_len=18,min_match=3,overlap=True,lazy=
 False,la=False,block=8,iU="fixed",header_mode=
 "primary",match_charge=16,iV=False):
 seq=list(seq);n=len(seq);distinct=hX(set(seq));v=len(distinct)
 width_v=max(1,n9(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if iV:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=lI(seq,i,window,max_len,overlap,la)
  iH=ell<min_match
  if lazy and not iH and i+1<n:
   q2,_dn=lI(seq,i+1,window,max_len,overlap,la)
   if q2>=ell+1:
    iH=True
  if iH:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if iU=="huffman":
  lit_lengths=cL(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;tm=len(raw)
 blocks=(tm+block-1)//block if tm else 0;full_blocks=tm//block
 partial_items=tm%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();mc=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  j4=block if idx<=full_blocks*block else partial_items
  nd=8.0/j4 if j4 else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+nd
   allocated[start]+=charge;iB=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+nd;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   iB=seq[start:start+ell]
  mc+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),mc if mc!=int(mc)else int(
   mc)))
  for x in set(iB):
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
def hQ(pos):
 for limit,bits in((16,12),(32,11),(64,10),(128,9),(256,8),(512,7),(1024,
  6),(2048,5)):
  if pos<limit:
   return bits
 return 4
def m3(seq,window=4096,chunk_size=4096,min_match=3,overlap=True,
 lazy=False,la=False,block=8,iU="fixed",header_mode=
 "primary",match_charge=16,iV=False,dK=None):
 seq=list(seq);n=len(seq);distinct=hX(set(seq));v=len(distinct)
 width_v=max(1,n9(v))if v>1 else 1
 chunks=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[];raw=[]
 for ci,chunk in enumerate(chunks):
  base=ci*chunk_size;i=0
  while i<len(chunk):
   if iV:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
    continue
   lb=dK if dK else hQ(i);cap=(1<<lb)+2
   eff_w=min(window,i,1<<(16-lb))
   ell,d=lI(chunk,i,eff_w,cap,overlap,la);iH=ell<min_match
   if lazy and not iH and i+1<len(chunk):
    lb2=dK if dK else hQ(i+1)
    q2,_dn=lI(chunk,i+1,min(window,i+1,1<<(16-lb2)),(1<<lb2
     )+2,overlap,la)
    if q2>=ell+1:
     iH=True
   if iH:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
   else:
    raw.append((ci,"match",base+i,i,ell,d,lb));i+=ell
 lit_freq=Counter()
 for _ci,kind,start,_pos,_ell,_d,_lb in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if iU=="huffman":
  lit_lengths=cL(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 16*len(chunks)
 fp=[0]*len(chunks)
 for item in raw:
  fp[item[0]]+=1
 blocks=sum((c+block-1)//block for c in fp)
 full_blocks=sum(c//block for c in fp)
 partial_blocks=sum(1 for c in fp if c%block)
 partial_items=fp[-1]%block if fp else 0;qP=Counter()
 j5=[];mQ=[]
 for item in raw:
  ci=item[0];ja=qP[ci];qP[ci]+=1;bi=ja//block
  mQ.append((ci,bi))
 j3=Counter(mQ);block_starts=[];kZ=set()
 for item,key in zip(raw,mQ):
  if key not in kZ:
   kZ.add(key);block_starts.append(item[2]+1)
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 mc=0.0
 split={"chunk_header":header,"flag_mask":8*blocks,"literal":0,"match":0}
 gj=[0]*len(chunks)
 for idx,(ci,kind,start,pos,ell,d,lb)in enumerate(raw,1):
  nd=8.0/j3[mQ[idx-1]]
  iO=(16.0/fp[ci]if header else 0.0)
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base
   charge=base+nd+iO;allocated[start]+=charge
   iB=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+nd+iO
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   iB=seq[start:start+ell]
  gj[ci]+=base;mc+=charge
  elements.append((idx,ci,kind,start+1,pos,ell,d,lb,charge if charge!=int
   (charge)else int(charge),mc if mc!=int(mc)else
   int(mc)))
  for x in set(iB):
   covering_counts[x]+=1
 for ci in range(len(chunks)):
  sQ=(fp[ci]+block-1)//block
  gj[ci]+=8*sQ+(16 if header else 0)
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
 per_chunk=tuple((ci,min(chunk_size,n-ci*chunk_size),fp[ci],
  sum(1 for r in raw if r[0]==ci and r[1]=="literal"),sum(1 for r in raw
  if r[0]==ci and r[1]=="match"),gj[ci])for ci in range(len(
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
def nW(of,ring,kV):
 if kV and of in ring:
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
 if kV:
  ring[:]=[of,ring[0],ring[1]]
 return slot,extra,value
def rE(seq,window=32768,block_size=32768,min_match=2,max_len=257,
 overlap=True,lazy=False,la=False,kV=True,iU=
 "huffman",header_mode="primary",mr=0,iV=False):
 seq=list(seq);n=len(seq);distinct=hX(set(seq));v=len(distinct)
 ri={x:i for i,x in enumerate(distinct)}
 width_v=max(1,n9(v))if v>1 else 1
 lV=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 raw=[]
 for bi,block in enumerate(lV):
  base=bi*block_size;ring=[1,1,1];i=0
  while i<len(block):
   if iV:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,ri[block[i]],None
     ))
    i+=1
    continue
   ell,d=lI(block,i,window,max_len,overlap,la)
   iH=ell<min_match
   if lazy and not iH and i+1<len(block):
    q2,_dn=lI(block,i+1,window,max_len,overlap,la)
    if q2>=ell+1:
     iH=True
   if iH:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,ri[block[i]],None
     ))
    i+=1
   else:
    slot,extra,value=nW(d,ring,kV);lh=min(ell-2,7)
    ls=ell-10 if ell>=10 else None
    raw.append((bi,"match",base+i,ell,d,slot,lh,extra,value,v+slot*8+lh,
     ls))
    i+=ell
 lit_freq=Counter()
 for item in raw:
  if item[1]=="literal":
   lit_freq[seq[item[2]]]+=1
 fo=[0]*len(lV)
 for item in raw:
  fo[item[0]]+=1
 iZ=[];gf=[];block_headers=[]
 for bi in range(len(lV)):
  items=[r for r in raw if r[0]==bi];pb=Counter(r[9]for r in items)
  rp=Counter(r[10]for r in items if r[10]is not None)
  ml,_,_=iP(pb);ll,_,_=iP(rp)
  iZ.append(ml);gf.append(ll)
  block_headers.append(0 if header_mode=="excluded"else 24+4*len(
   pb)+4*len(rp))
 header=sum(block_headers);elements=[];element_bases=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();mc=0.0
 split={"block_header":header,"main_tree":0,"length_tree":0,
  "extra_offset":0}
 gi=list(block_headers)
 for idx,(bi,kind,start,ell,d,slot,lh,extra,_value,sym,ls)in enumerate(
  raw,1):
  if kind=="literal"and iU=="fixed":
   pa=width_v
  else:
   pa=iZ[bi][sym]
  kG=gf[bi][ls]if ls is not None else 0
  mq=extra+(mr if kind=="match"and slot>=3 else 0)
  split["main_tree"]+=pa;split["length_tree"]+=kG
  split["extra_offset"]+=mq;jZ=pa+kG+mq
  element_bases.append(jZ)
  iO=(block_headers[bi]/fo[bi]if fo[
   bi]else 0.0)
  charge=jZ+iO
  if kind=="literal":
   allocated[start]+=charge;iB=seq[start:start+1]
  else:
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   iB=seq[start:start+ell]
  gi[bi]+=jZ;mc+=charge
  elements.append((idx,bi,kind,start+1,ell,d,slot,lh,extra,charge if
   charge!=int(charge)else int(charge),mc if mc!=int(
   mc)else int(mc)))
  for x in set(iB):
   covering_counts[x]+=1
 payload=split["main_tree"]+split["length_tree"]+split["extra_offset"];decoded=[]
 ok=True
 for bi,block in enumerate(lV):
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
     if kV:
      ring[:]=[of,ring[0],ring[1]]
    else:
     e=slot-3;of=(1<<e)+value
     if kV:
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
 per_block=tuple((bi,min(block_size,n-bi*block_size),fo[bi],
  sum(1 for r in raw if r[0]==bi and r[1]=="literal"),sum(1 for r in raw
  if r[0]==bi and r[1]=="match"),gi[bi])for bi in range(len(
  lV)))
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"raw":raw,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"width_v":width_v,"split":
  split,"blocks":len(lV),"block_size":block_size,"window":window,
  "min_match":min_match,"max_len":max_len,"block_headers":block_headers,
  "main_distinct":sum(len(x)for x in iZ),"length_distinct":sum(
  len(x)for x in gf),"covered_counts":covered_counts,
  "covering_counts":covering_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "per_block":per_block}
def c6(tZ):
 bits=bin(tZ+1)[3:]
 return[int(ch)for ch in reversed(bits)]
def lW(seq,block_size=4096,uc=True,ud=True,ue=True
 ,gl=False,group_size=50,header_mode="primary",kq=
 False):
 seq=list(seq);n=len(seq);distinct=hX(set(seq))
 lV=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 elements=[];element_bases=[];element_ends=[];allocated=[0.0]*n
 covering_counts=Counter();covered_counts=Counter()
 split={"block_header":0,"selector":0,"table_header":0,"coded":0};block_headers=[]
 block_overheads=[];per_block=[];tB=[];zero_runs=[];huff_lengths=[]
 counts=Counter();a_sizes=[];iN=0;mc=0.0;decoded=[];ok=True
 for bi,block in enumerate(lV):
  base=bi*block_size;f6=hX(set(block));sent=k2(block)
  if gl:
   alphabet=[sent]+f6
  else:
   alphabet=f6+[sent]
  a_size=len(alphabet);a_sizes.append(a_size)
  rank={x:i for i,x in enumerate(alphabet)}
  if uc:
   ext=block+[sent];order=df([rank[x]for x in ext])
   last=[ext[i-1]for i in order];primary_index=order.index(0)
   kc=[base+i-1 if i else None for i in order]
  else:
   ext=list(block);last=list(block);primary_index=0
   kc=[base+j for j in range(len(block))]
  if ud:
   mtf=nh(last,alphabet)
  else:
   mtf=[]
  tB.extend(mtf)
  e8=([ln for val,ln in t0(mtf)if val==0]if ud
   else[])
  zero_runs.extend(e8);coded=[]
  if ud:
   j=0
   while j<len(mtf):
    if mtf[j]==0 and ue:
     tZ=1
     while j+tZ<len(mtf)and mtf[j+tZ]==0:
      tZ+=1
     cover=tuple(range(j,j+tZ))
     for sym in c6(tZ):
      coded.append((sym,"runa"if sym==0 else"runb",cover))
     j+=tZ
    elif mtf[j]==0:
     coded.append((0,"zero",(j,)));j+=1
    else:
     coded.append((mtf[j]+1,"nonzero",(j,)));j+=1
   eob=a_size+1;j9=a_size+2
  else:
   for j,x in enumerate(last):
    coded.append((rank[x],"bwt",(j,)))
   eob=a_size;j9=a_size+1
  coded.append((eob,"eob",()));freq=Counter(sym for sym,_k,_c in coded)
  if kq:
   width=max(1,n9(j9))if j9>1 else 1
   lengths={sym:(width if freq.get(sym)else 0)for sym in range(
    j9)}
   nB=0
  else:
   lengths=cL(freq,list(range(j9)),20);nB=5
   r0=lengths[0]
   for sym in range(j9):
    nB+=1+2*abs(lengths[sym]-r0);r0=lengths[sym]
  huff_lengths.extend(lengths[sym]for sym in range(j9))
  groups= -(-len(coded)//group_size);iN+=groups;hp=3+15+groups
  kB=0 if header_mode=="excluded"else 48+16+16*(-(-a_size//16))
  l8=sum(lengths[sym]for sym,_k,_c in coded)
  rT=(kB+hp+nB);block_headers.append(kB)
  block_overheads.append(rT);split["block_header"]+=kB
  split["selector"]+=hp;split["table_header"]+=nB
  split["coded"]+=l8
  per_block.append((bi,len(block),a_size,primary_index,len(
   e8),len(coded),groups,rT+l8))
  spread=(rT+lengths[eob])/len(block)
  for t in range(len(block)):
   allocated[base+t]+=spread
  for sym,kind,cover in coded:
   counts[kind]+=1;element_bases.append(lengths[sym])
   if kind=="eob":
    element_ends.append(len(block))
   else:
    element_ends.append(max(cover)+1)
   charge=lengths[sym]+rT/len(coded);mc+=charge
   elements.append((len(elements)+1,bi,sym,kind,charge if charge!=int(
    charge)else int(charge),mc if mc!=int(mc)else
    int(mc)))
   if kind=="eob":
    continue
   share=lengths[sym]/len(cover);pD=set()
   for j in cover:
    pos=kc[j]
    if pos is None:
     for t in range(len(block)):
      allocated[base+t]+=share/len(block)
    else:
     allocated[pos]+=share;pD.add(seq[pos])
   for x in pD:
    covering_counts[x]+=1
  if ud:
   for j,v in enumerate(mtf):
    if v==0 and kc[j]is not None:
     covered_counts[seq[kc[j]]]+=1
  t8=[sym for sym,_k,_c in coded]
  if kq:
   bitstr="".join(format(sym,"b").zfill(width)for sym in t8)
   got=[int(bitstr[i:i+width],2)for i in range(0,len(bitstr),width)]
   consumed=len(bitstr)
  else:
   codes=lz(lengths,list(range(j9)))
   bitstr="".join(codes[sym]for sym in t8)
   rev={c:sym for sym,c in codes.items()};got=[];cur=""
   for ch in bitstr:
    cur+=ch
    if cur in rev:
     got.append(rev[cur]);cur=""
   consumed=len(bitstr)-len(cur)
   if cur:
    ok=False
  if got!=t8 or consumed!=l8:
   ok=False
  if ud:
   tC=[];tK=[]
   for sym in got:
    if sym==eob:
     break
    if ue and sym in(0,1):
     tK.append(sym)
     continue
    if tK:
     tZ=sum((d+1)*(1<<k)for k,d in enumerate(tK))
     tC.extend([0]*tZ);tK=[]
    tC.append(0 if sym==0 else sym-1)
   if tK:
    tZ=sum((d+1)*(1<<k)for k,d in enumerate(tK))
    tC.extend([0]*tZ)
   lst=list(alphabet);rm=[]
   for idx in tC:
    x=lst[idx];rm.append(x)
    if idx:
     lst.pop(idx);lst.insert(0,x)
  else:
   rm=[alphabet[sym]for sym in got if sym!=eob]
  if uc:
   starts={}
   for pos,x in enumerate(sorted(rm,key=lambda y:rank[y])):
    starts.setdefault(x,pos)
   seen=Counter();lf=[]
   for x in rm:
    lf.append(starts[x]+seen[x]);seen[x]+=1
   og=[];idx=primary_index
   for _ in range(len(rm)):
    og.append(rm[idx]);idx=lf[idx]
   tT=og[::-1];n6=tT[:-1]
   if tT!=ext:
    ok=False
  else:
   n6=rm
  if n6!=block:
   ok=False
  decoded.extend(n6)
 header=split["block_header"];total=sum(split.values());payload=total-header
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"element_ends":
  element_ends,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"blocks":len(lV),"block_size":block_size,"group_size":
  group_size,"block_headers":block_headers,"block_overheads":
  block_overheads,"per_block":tuple(per_block),"mtf":tB,"zero_runs":
  zero_runs,"huff_lengths":huff_lengths,"counts":counts,"a_sizes":a_sizes
  ,"groups":iN,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def e6(value):
 return 8*(-(-max(1,value.bit_length())//7))
def um(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,la=False,r6=4,ep=
 False,dZ=True,l3="choice",container_mode=
 "primary",he=2):
 seq=list(seq);n=len(seq);distinct=hX(set(seq));v=len(distinct)
 wlit=max(1,n9(v))if v else 0
 l5=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[
  ]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;chunk_payloads=0;mc=0;decoded=[]
 ok=True
 for ci,chunk in enumerate(l5):
  base=ci*chunk_size;m=len(chunk);raw=[];i=0
  while i<m:
   ell,d=lI(chunk,i,window,max_len,overlap,la)
   iH=ell<min_match
   if lazy and not iH and i+1<m:
    q2,_dn=lI(chunk,i+1,window,max_len,overlap,la)
    if q2>=ell+1:
     iH=True
   if iH:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[];tokens=[];nD=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=he+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    ro=n9(ell)
    if r6>0 and arg in ring:
     slot=ring.index(arg);charge=4+ro;tkind="rep_match"
    else:
     slot= -1;charge=20+ro;tkind="explicit_match"
    if r6>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[r6:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   nD+=charge
  props=8 if(dZ or ci==0)else 0;kK=40+props
  iY=nD+32;hy=24;gs=m*wlit
  if l3=="uncompressed":
   choice="uncompressed"
  elif l3=="lzma":
   choice="lzma"
  else:
   choice=("lzma"if kK+iY<=hy+
    gs else"uncompressed")
  if ep or ci==0:
   reset="dict+state+props"
  elif dZ:
   reset="state+props"
  else:
   reset="none"
  if choice=="lzma":
   kB=kK;i9=iY
  else:
   kB=hy;i9=gs;reset="uncompressed"
  chunk_headers+=kB;chunk_payloads+=i9
  t2=(hy+gs-kB-i9)
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   kB,i9,t2))
  counts[choice+"_chunk"]+=1;spread=kB/m
  for t in range(m):
   allocated[base+t]+=spread
  if choice=="lzma":
   mh=32/m
   for t in range(m):
    allocated[base+t]+=mh
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1;mc+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,mc))
    element_bases.append(charge);iB=chunk[start:start+ell];per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    for x in set(iB):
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
   mc+=i9
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,
    i9,mc))
   element_bases.append(i9)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   out=list(chunk)
  if out!=chunk:
   ok=False
  decoded.extend(out)
 end_control=8;block_padding=(-(64+chunk_headers+chunk_payloads+end_control))%32
 lZ=64
 unpadded= -(-(64+chunk_headers+chunk_payloads+end_control+lZ)//8
  )
 varints=(e6(1),e6(unpadded),e6(n)
  )
 oQ=8+sum(varints);mO=oQ+(-oQ)%32+32
 split={"stream_header":96,"block_header":64,"chunk_headers":
  chunk_headers,"chunk_payloads":chunk_payloads,"end_control":end_control
  ,"block_padding":block_padding,"check":lZ,"index":mO,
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
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(l5),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"unpadded":unpadded,"varints":varints,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
fA=(3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,
 83,99,115,131,163,195,227,258)
eI=(0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,
 0)
eH=(1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,
 769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577)
d5=(0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11
 ,12,12,13,13)
def ec(ml):
 if ml<=3:
  return 257,3,0
 if ml>=258:
  return 285,258,0
 for idx in range(len(fA)-1):
  if fA[idx]<=ml<fA[idx+1]:
   return(257+idx,fA[idx],eI[idx])
 return 285,258,0
def dq(of):
 of=min(max(of,1),32768)
 for idx in range(len(eH)-1):
  if eH[idx]<=of<eH[idx+1]:
   return(idx,eH[idx],d5[idx])
 return(29,eH[29],d5[29])
def nU(lengths):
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
def oJ(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,la=False,lU="dynamic",container_mode="primary",
 kM=None,dL=0):
 seq=list(seq);n=len(seq);distinct=hX(set(seq));v=len(distinct)
 wlit=max(1,n9(v))if v else 0
 if kM:
  chunks=[seq[i:i+kM]for i in range(0,n,kM)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"gzip_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 mc=0;decoded=[];ok=True;q7=tuple(0 for _ in range(286))
 mz=tuple(0 for _ in range(30));q6=tuple(0 for _ in range(19))
 oE=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*kM if kM else 0);m=len(chunk)
  f8=hX(set(chunk))
  sym_of={x:i for i,x in enumerate(f8)};raw=[]
  if lU=="stored":
   raw=[]
  elif lU=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=lI(chunk,i,window,max_len,overlap,la);emit=ell<min_match
    if lazy and not emit and i+1<m:
     q2,_dn=lI(chunk,i+1,window,max_len,overlap,la
      )
     if q2>=ell+1:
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
    ll_freq[ec(ell)[0]]+=1;dist_freq[dq(arg)[0]]+=1
  if lU!="stored":
   ll_freq[256]+=1
  if lU in("dynamic","static"):
   iW=cL(ll_freq,list(range(286)),15)
   ga=cL(dist_freq,list(range(30)),15)
  elif lU=="fixed":
   iW={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   ga={x:5 for x in range(30)}
  else:
   iW={x:0 for x in range(286)};ga={x:0 for x in range(30)}
  tr=[iW[x]for x in range(286)]
  oo=[ga[x]for x in range(30)]
  if lU in("dynamic","static"):
   rle=nU(tr+oo);sU=Counter(sym for sym,_t,_e in rle)
   iv=cL(sU,list(range(19)),7)
   table=sum(iv[sym]+extra for sym,_t,extra in rle);block_header=74
  elif lU=="fixed":
   rle=[];iv={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];iv={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   q7=tuple(tr);mz=tuple(oo)
   q6=tuple(iv[x]for x in range(19));oE=list(rle)
  nD=0;ng=0;i0=0
  if lU=="stored":
   nD=m*wlit;mc+=nD
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,nD,
    mc))
   element_bases.append(nD)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=iW[sym_of[arg]];ng+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=ec(ell);dsym,_db,dextra=dq(arg)
     charge=(iW[lsym]+lextra+ga[dsym]+dextra);i0+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     iB=chunk[start:start+ell]
     for x in set(iB):
      covering_counts[x]+=1
     for x in iB:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    nD+=charge;mc+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     mc))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  q4=(0 if lU=="stored"else iW[256])
  if lU!="stored":
   mc+=q4
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,q4,
    mc))
   element_bases.append(q4);counts["eob"]+=1
  if lU=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+nD+q4))%8
  gzip_header=80+dL;trailer=64;hu=table
  if container_mode=="no_container":
   gzip_header=0;trailer=0
  elif container_mode=="no_header":
   gzip_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   hu=0
  i1=(gzip_header+block_header+hu+nD+
   q4+padding+trailer)
  split["gzip_header"]+=gzip_header;split["block_header"]+=block_header
  split["table"]+=hu;split["tokens"]+=nD;split["eob"]+=q4
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,ng+i0,ng,i0
   ,gzip_header,block_header,hu,nD,q4,padding,
   trailer,i1))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":q7
  ,"dist_lengths":mz,"cl_lengths":q6,"rle":oE,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def p6(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,la=False,lU="dynamic",container_mode="primary",
 kM=None,dL=0,cinfo=7,flevel=2,fdict=False):
 seq=list(seq);n=len(seq);distinct=hX(set(seq));v=len(distinct)
 wlit=max(1,n9(v))if v else 0
 if kM:
  chunks=[seq[i:i+kM]for i in range(0,n,kM)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"zlib_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 mc=0;decoded=[];ok=True;q7=tuple(0 for _ in range(286))
 mz=tuple(0 for _ in range(30));q6=tuple(0 for _ in range(19))
 oE=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*kM if kM else 0);m=len(chunk)
  f8=hX(set(chunk))
  sym_of={x:i for i,x in enumerate(f8)};raw=[]
  if lU=="stored":
   raw=[]
  elif lU=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=lI(chunk,i,window,max_len,overlap,la);emit=ell<min_match
    if lazy and not emit and i+1<m:
     q2,_dn=lI(chunk,i+1,window,max_len,overlap,la
      )
     if q2>=ell+1:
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
    ll_freq[ec(ell)[0]]+=1;dist_freq[dq(arg)[0]]+=1
  if lU!="stored":
   ll_freq[256]+=1
  if lU in("dynamic","static"):
   iW=cL(ll_freq,list(range(286)),15)
   ga=cL(dist_freq,list(range(30)),15)
  elif lU=="fixed":
   iW={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   ga={x:5 for x in range(30)}
  else:
   iW={x:0 for x in range(286)};ga={x:0 for x in range(30)}
  tr=[iW[x]for x in range(286)]
  oo=[ga[x]for x in range(30)]
  if lU in("dynamic","static"):
   rle=nU(tr+oo);sU=Counter(sym for sym,_t,_e in rle)
   iv=cL(sU,list(range(19)),7)
   table=sum(iv[sym]+extra for sym,_t,extra in rle);block_header=74
  elif lU=="fixed":
   rle=[];iv={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];iv={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   q7=tuple(tr);mz=tuple(oo)
   q6=tuple(iv[x]for x in range(19));oE=list(rle)
  nD=0;ng=0;i0=0
  if lU=="stored":
   nD=m*wlit;mc+=nD
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,nD,
    mc))
   element_bases.append(nD)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=iW[sym_of[arg]];ng+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=ec(ell);dsym,_db,dextra=dq(arg)
     charge=(iW[lsym]+lextra+ga[dsym]+dextra);i0+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     iB=chunk[start:start+ell]
     for x in set(iB):
      covering_counts[x]+=1
     for x in iB:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    nD+=charge;mc+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     mc))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  q4=(0 if lU=="stored"else iW[256])
  if lU!="stored":
   mc+=q4
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,q4,
    mc))
   element_bases.append(q4);counts["eob"]+=1
  if lU=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+nD+q4))%8
  zlib_header=16+dL;trailer=32;hu=table
  if container_mode=="no_container":
   zlib_header=0;trailer=0
  elif container_mode=="no_header":
   zlib_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   hu=0
  i1=(zlib_header+block_header+hu+nD+
   q4+padding+trailer)
  split["zlib_header"]+=zlib_header;split["block_header"]+=block_header
  split["table"]+=hu;split["tokens"]+=nD;split["eob"]+=q4
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,ng+i0,ng,i0
   ,zlib_header,block_header,hu,nD,q4,padding,
   trailer,i1))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":q7
  ,"dist_lengths":mz,"cl_lengths":q6,"rle":oE,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,"cmf"
  :(cinfo<<4)|8,"flg":((flevel<<6)|(32 if fdict else 0)|((-(((cinfo<<4)|8
  )*256+(flevel<<6)+(32 if fdict else 0)))%31))}
def sF(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,la=False,lU="dynamic",container_mode="primary",
 kM=None,dL=0):
 seq=list(seq);n=len(seq);distinct=hX(set(seq));v=len(distinct)
 wlit=max(1,n9(v))if v else 0
 if kM:
  chunks=[seq[i:i+kM]for i in range(0,n,kM)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"local_header":0,"central_directory":0,"eocd":0,"extra":0,
  "block_header":0,"table":0,"tokens":0,"eob":0,"padding":0}
 mc=0;decoded=[];ok=True;q7=tuple(0 for _ in range(286))
 mz=tuple(0 for _ in range(30));q6=tuple(0 for _ in range(19))
 oE=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*kM if kM else 0);m=len(chunk)
  f8=hX(set(chunk))
  sym_of={x:i for i,x in enumerate(f8)};raw=[]
  if lU=="stored":
   raw=[]
  elif lU=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=lI(chunk,i,window,max_len,overlap,la);emit=ell<min_match
    if lazy and not emit and i+1<m:
     q2,_dn=lI(chunk,i+1,window,max_len,overlap,la
      )
     if q2>=ell+1:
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
    ll_freq[ec(ell)[0]]+=1;dist_freq[dq(arg)[0]]+=1
  if lU!="stored":
   ll_freq[256]+=1
  if lU in("dynamic","static"):
   iW=cL(ll_freq,list(range(286)),15)
   ga=cL(dist_freq,list(range(30)),15)
  elif lU=="fixed":
   iW={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   ga={x:5 for x in range(30)}
  else:
   iW={x:0 for x in range(286)};ga={x:0 for x in range(30)}
  tr=[iW[x]for x in range(286)]
  oo=[ga[x]for x in range(30)]
  if lU in("dynamic","static"):
   rle=nU(tr+oo);sU=Counter(sym for sym,_t,_e in rle)
   iv=cL(sU,list(range(19)),7)
   table=sum(iv[sym]+extra for sym,_t,extra in rle);block_header=74
  elif lU=="fixed":
   rle=[];iv={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];iv={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   q7=tuple(tr);mz=tuple(oo)
   q6=tuple(iv[x]for x in range(19));oE=list(rle)
  nD=0;ng=0;i0=0
  if lU=="stored":
   nD=m*wlit;mc+=nD
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,nD,
    mc))
   element_bases.append(nD)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=iW[sym_of[arg]];ng+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=ec(ell);dsym,_db,dextra=dq(arg)
     charge=(iW[lsym]+lextra+ga[dsym]+dextra);i0+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     iB=chunk[start:start+ell]
     for x in set(iB):
      covering_counts[x]+=1
     for x in iB:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    nD+=charge;mc+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     mc))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  q4=(0 if lU=="stored"else iW[256])
  if lU!="stored":
   mc+=q4
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,q4,
    mc))
   element_bases.append(q4);counts["eob"]+=1
  if lU=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+nD+q4))%8
  local_header=328;central_directory=456;eocd=176 if mi==0 else 0
  extra=dL if mi==0 else 0;hu=table
  if container_mode=="no_container":
   local_header=0;central_directory=0;eocd=0;extra=0
  elif container_mode=="no_local":
   local_header=0
  elif container_mode=="no_cd":
   central_directory=0
  elif container_mode=="no_eocd":
   eocd=0
  elif container_mode=="no_table":
   hu=0
  i1=(local_header+central_directory+eocd+extra+block_header+
   hu+nD+q4+padding)
  split["local_header"]+=local_header;split["central_directory"]+=central_directory
  split["eocd"]+=eocd;split["extra"]+=extra;split["block_header"]+=block_header
  split["table"]+=hu;split["tokens"]+=nD;split["eob"]+=q4
  split["padding"]+=padding;counts["member"]+=1;counts["rle"]+=len(rle)
  per_member.append((mi,m,ng+i0,ng,i0
   ,local_header,block_header,hu,nD,q4,padding,
   central_directory,eocd,extra,i1))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":q7
  ,"dist_lengths":mz,"cl_lengths":q6,"rle":oE,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "container":(split["local_header"]+split["central_directory"]+split[
  "eocd"]+split["extra"]),"filename_len":11,"entries":len(chunks),
  "method":(0 if lU=="stored"else 8)}
jy=(("name",100),("mode",8),("uid",8),("gid",8),("size",12),(
 "mtime",12),("chksum",8),("typeflag",1),("linkname",100),("magic",6),(
 "version",2),("uname",32),("gname",32),("devmajor",8),("devminor",8),(
 "prefix",155),("padding",12))
def jK(name,size,fmt="ustar",typeflag=b"0",prefix=b""):
 magic=b"ustar "if fmt=="gnu"else b"ustar\x00"
 version=b" \x00"if fmt=="gnu"else b"00"
 parts=[name,b"0000644\x00",b"0000000\x00",b"0000000\x00",("%011o\x00"%
  size).encode(),b"00000000000\x00",b"        ",typeflag,b"",magic,
  version,b"",b"",b"0000000\x00",b"0000000\x00",prefix,b""]
 out=b""
 for(_label,width),val in zip(jy,parts):
  out+=val[:width].ljust(width,b"\x00")
 assert len(out)==512
 return out
def gO(header):
 return sum(header)
def sr(seq,blocking=20,end_blocks=2,record_padding=True,fmt="ustar"
 ,container_mode="primary",data_mode="wlit",mn=None):
 seq=list(seq);n=len(seq);distinct=hX(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n9(v))if v else 0
 if mn:
  chunks=[seq[i:i+mn]for i in range(0,n,mn)]or[[]]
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
 g0=0;kj=0
 if fmt in("pax","longname"):
  g0=1;kj=1024
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pq=[]
 fb=0;gT=0;f7=0;kB=0;fc=0
 mc=0;decoded=[];ok=True;iK=None;mA=0;rY=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m
  elif data_mode=="utf8":
   data_bytes=sum(len(str(x).encode())+1 for x in chunk);data_bits=8*data_bytes
  elif data_mode=="dictionary":
   so=m*wlit;data_bytes=dict_bytes+(so+7)//8;data_bits=so
  else:
   data_bits=m*wlit;data_bytes=(data_bits+7)//8
  byte_pad=data_bytes*8-data_bits if data_mode in("wlit","dictionary")else 0
  if data_mode=="dictionary":
   byte_pad=(data_bytes-dict_bytes)*8-data_bits
  ir=((data_bytes+511)//512)*512 if data_bytes else 0
  n7=ir-data_bytes
  hdr=jK(name if fmt!="longname"else b"identifiers",data_bytes,
   fmt="gnu"if fmt=="gnu"else"ustar",prefix=prefix)
  if ei==0:
   iK=hdr;mA=data_bytes
  kB+=4096;fc+=8*ir;fb+=data_bits
  gT+=byte_pad;f7+=n7;counts["entry"]+=1
  counts["literal"]+=m;counts["data_block"]+=ir//512
  pq.append((ei,m,fmt,data_mode,m,4096,8*ir,8*n7+
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   mc+=wlit if data_mode in("wlit","dictionary")else 8
   charge=wlit if data_mode in("wlit","dictionary")else 8
   elements.append((len(elements)+1,ei,"literal",rY+t+1,1,(x,index[
    x]),charge,mc))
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
  rY+=m
 q3=8*512*end_blocks
 subtotal_bytes=512*g0+(512 if g0 else 0)+sum(512+(
  (r[8]+511)//512)*512 if r[8]else 512 for r in pq)+512*end_blocks
 if record_padding and blocking:
  record_bytes=(-subtotal_bytes)%(512*blocking)
 else:
  record_bytes=0
 kS=8*record_bytes;mq=8*kj;oA=len(chunks)
 split={"header_name":800*oA,"header_rest":3296*oA,
  "extra_entry":mq,"data_bits":fb,"dictionary":8*
  dict_bytes*oA if data_mode=="dictionary"else 0,"byte_padding":
  gT,"block_padding":8*(sum((((r[8]+511)//512)*512-r[8])if r[8
  ]else 0 for r in pq)),"end_blocks":q3,"record_padding":
  kS}
 if data_mode in("byte8","utf8"):
  pass
 total=sum(split.values());payload=fb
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
 checksum=gO(iK)if iK else 0;total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":oA,
  "chunk_size":mn or 0,"window":blocking,"per_chunk":tuple(
  pq),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":fc,"packed_bytes":
  fc//8,"metadata":{"bytes":total_bytes,"pack":oA,
  "unpack":end_blocks,"files":oA+g0,"name_bytes":len(
  name)},"lit_bits":fb,"rep_bits":gT,"exp_bits":
  split["block_padding"],"uncomp_bits":kS,"files":oA+
  g0,"fixed":fixed,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"checksum":checksum
  ,"checksum_octal":"%06o"%checksum,"data_bytes":mA,
  "data_blocks_bytes":((mA+511)//512)*512 if mA else 0,
  "total_bytes":total_bytes,"blocking":blocking,"end_blocks":end_blocks,
  "record_bytes":record_bytes,"subtotal_bytes":subtotal_bytes,
  "dict_bytes":dict_bytes,"decode_ok":ok,"covered":len(decoded),
  "consumed":total if ok else 0,"trailing":0}
hF=(("magic",6),("ino",8),("mode",8),("uid",8),("gid",8),(
 "nlink",8),("mtime",8),("filesize",8),("devMajor",8),("devMinor",8),(
 "rdevMajor",8),("rdevMinor",8),("namesize",8),("check",8))
def hJ(name,size,fmt="newc",ino=1,mode=0o100644,nlink=1,check=0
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
def nS(fmt,mK,rK):
 total=mK+rK+1
 if fmt in("newc","newc_crc"):
  return(-total)%4
 if fmt=="binary":
  return total%2
 return 0
def fS(fmt,data_bytes):
 if fmt in("newc","newc_crc"):
  return(-data_bytes)%4
 if fmt=="binary":
  return data_bytes%2
 return 0
def oj(seq,fmt="newc",trailer=True,archive_block=512,pj=
 "primary",extra_entry=None,container_mode="primary",data_mode="wlit",
 mn=None):
 seq=list(seq);n=len(seq);distinct=hX(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n9(v))if v else 0
 if mn:
  chunks=[seq[i:i+mn]for i in range(0,n,mn)]or[[]]
 else:
  chunks=[seq]
 if pj=="short":
  name=b"x"
 elif pj=="long":
  name=b"a"*101
 else:
  name=b"identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pq=[]
 fb=0;gT=0;mc=0;decoded=[];ok=True;rY=0
 split={"header_magic":0,"header_fields":0,"name":0,"name_padding":0,
  "extra_entry":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0,"trailer_header":0,"trailer_name":0,"trailer_padding":
  0,"archive_padding":0}
 mB=();mA=0;ko=0;gc=0;subtotal_bytes=0
 def kj(kind):
  if kind=="directory":
   return(b"d",0o040755,b"",2)
  if kind=="symlink":
   return(b"link",0o120777,b"identifiers",2)
  return(name,0o100644,b"",1)
 def nZ(kind):
  nonlocal subtotal_bytes;ename,emode,edata,eino=kj(kind)
  hdr,_vals=hJ(ename,len(edata),fmt=fmt,ino=eino,mode=emode)
  npad=nS(fmt,len(hdr),len(ename));dpad=fS(fmt,len(edata))
  ua=len(hdr)+len(ename)+1+npad+len(edata)+dpad;split["extra_entry"]+=8*ua
  subtotal_bytes+=ua;counts["extra_entry"]+=1
 if extra_entry in("directory","symlink"):
  nZ(extra_entry)
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pM=(data_bits+7)//8;data_bytes=dict_bytes+pM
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
  hdr,vals=hJ(name,data_bytes,fmt=fmt,check=check)
  npad=nS(fmt,len(hdr),len(name));dpad=fS(fmt,data_bytes)
  if ei==0:
   mB=vals;mA=data_bytes;ko=check;gc=dpad
  tv=6 if fmt!="binary"else 2;split["header_magic"]+=8*tv
  split["header_fields"]+=8*(len(hdr)-tv);split["name"]+=8*(len(name)+1)
  split["name_padding"]+=8*npad;split["data_bits"]+=data_bits
  split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
  split["byte_padding"]+=byte_pad;split["data_padding"]+=8*dpad
  kf=len(hdr)+len(name)+1+npad+data_bytes+dpad;subtotal_bytes+=kf
  fb+=data_bits;gT+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  pq.append((ei,m,fmt,data_mode,m,8*(len(hdr)+len(name)+1+npad),8*
   (data_bytes+dpad),byte_pad+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mc+=charge
   elements.append((len(elements)+1,ei,"literal",rY+t+1,1,(x,index[
    x]),charge,mc))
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
  rY+=m
 if extra_entry=="hardlink":
  nZ("hardlink")
 trailer_vals=()
 if trailer:
  thdr,trailer_vals=hJ(b"TRAILER!!!",0,fmt=fmt,ino=0,mode=0)
  tpad=nS(fmt,len(thdr),10);split["trailer_header"]=8*len(thdr)
  split["trailer_name"]=8*11;split["trailer_padding"]=8*tpad
  subtotal_bytes+=len(thdr)+11+tpad
 if archive_block:
  jN=(-subtotal_bytes)%archive_block
 else:
  jN=0
 split["archive_padding"]=8*jN;total=sum(split.values())
 i9=fb
 if container_mode=="data_only":
  total=i9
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
 header=total-i9
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);oA=len(chunks)
 extra_n=counts.get("extra_entry",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  i9,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  oA,"chunk_size":mn or 0,"window":archive_block,
  "per_chunk":tuple(pq),"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*(mA+gc),
  "packed_bytes":mA+gc,"metadata":{"bytes":
  total_bytes,"pack":oA,"unpack":1 if trailer else 0,"files":
  oA+extra_n+(1 if trailer else 0),"name_bytes":len(name)},
  "lit_bits":fb,"rep_bits":gT,"exp_bits":split[
  "data_padding"],"uncomp_bits":split["archive_padding"],"files":
  oA+extra_n,"extra_n":extra_n,"archive_blocks":total_bytes//512
  if archive_block==512 else(total_bytes+511)//512,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":ko,"check_hex":"%08x"%ko,
  "data_bytes":mA,"data_padded_bytes":mA+gc,
  "total_bytes":total_bytes,"archive_block":archive_block,"trailer":1 if
  trailer else 0,"archive_pad_bytes":jN,"subtotal_bytes":
  subtotal_bytes,"dict_bytes":dict_bytes,"header_vals":mB,
  "header_hex":tuple("%08x"%x for x in mB),"trailer_vals":
  trailer_vals,"trailer_hex":tuple("%08x"%x for x in trailer_vals),
  "magic":"070702"if fmt=="newc_crc"else"070707"if fmt in("odc","binary")
  else"070701","namesize":len(name)+1,"mode":0o100644,
  "header_name_padded":pq[0][5]//8 if pq else 0,
  "trailer_padded":(split["trailer_header"]+split["trailer_name"]+split[
  "trailer_padding"])//8,"decode_ok":ok,"covered":len(decoded),"consumed"
  :total if ok else 0,"trailing":0}
li=(("name",16),("mtime",12),("uid",6),("gid",6),("mode",8),(
 "size",10),("end_magic",2))
nQ=b"!<arch>\n"
fw=b"!<thin>\n"
def lx(name_field,size,mtime=0,uid=0,gid=0,mode="100644"):
 vals=(name_field,mtime,uid,gid,mode,size,"`\n")
 renders=(name_field.ljust(16),str(mtime).ljust(12),str(uid).ljust(6),str
  (gid).ljust(6),mode.ljust(8),str(size).ljust(10),"`\n")
 hdr="".join(renders).encode();assert len(hdr)==60,renders
 return hdr,vals,renders
def hH(data_bytes):
 return data_bytes%2
def sO(seq,fmt="primary",pj="primary",extra_member=None,
 container_mode="primary",data_mode="wlit",mn=None,nonzero=False):
 seq=list(seq);n=len(seq);distinct=hX(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n9(v))if v else 0
 if mn:
  chunks=[seq[i:i+mn]for i in range(0,n,mn)]or[[]]
 else:
  chunks=[seq]
 if pj=="short":
  member_name="x/"
 elif pj=="no_slash":
  member_name="identifiers"
 elif pj=="long":
  member_name="a"*101
 else:
  member_name="identifiers/"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pq=[]
 fb=0;gT=0;mc=0;decoded=[];ok=True;rY=0
 split={"global_magic":64,"header_name":0,"header_mtime":0,"header_uid":0
  ,"header_gid":0,"header_mode":0,"header_size":0,"header_end_magic":0,
  "extra_member":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0}
 mB=();g4=();mA=0;gc=0;ms=()
 g1=();mtime,uid,gid=(1,1000,1000)if nonzero else(0,0,0)
 def n0(k9):
  nonlocal ms,g1
  hdr,vals,renders=lx("//",len(k9),mtime=mtime,uid=uid,
   gid=gid)
  dpad=hH(len(k9));ua=60+len(k9)+dpad
  split["extra_member"]+=8*ua;counts["extra_member"]+=1;ms=vals
  g1=renders
 if fmt=="gnu"or pj=="long":
  n0((member_name+"\n").encode())
 if extra_member=="symbol_table":
  hdr,vals,renders=lx("/",4,mtime=mtime,uid=uid,gid=gid)
  split["extra_member"]+=8*(60+4);counts["extra_member"]+=1;ms=vals
  g1=renders
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pM=(data_bits+7)//8;data_bytes=dict_bytes+pM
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
   name_field="#1/11";ny=data_bytes+11;split["extra_member"]+=88
   dpad=hH(ny)
  elif fmt=="gnu"or pj=="long":
   name_field="/0";ny=data_bytes;dpad=hH(data_bytes)
  else:
   name_field=member_name;ny=data_bytes;dpad=hH(data_bytes)
  if fmt=="thin":
   dpad=0
  hdr,vals,renders=lx(name_field,ny,mtime=mtime,uid=uid,
   gid=gid)
  if ei==0:
   mB=vals;g4=renders;mA=data_bytes;gc=dpad
  split["header_name"]+=128;split["header_mtime"]+=96;split["header_uid"]+=48
  split["header_gid"]+=48;split["header_mode"]+=64;split["header_size"]+=80
  split["header_end_magic"]+=16
  if fmt=="thin":
   split["data_bits"]+=0;split["byte_padding"]+=0
  else:
   split["data_bits"]+=data_bits
   split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
   split["byte_padding"]+=byte_pad
  split["data_padding"]+=8*dpad;fb+=data_bits
  gT+=byte_pad if fmt!="thin"else 0;counts["entry"]+=1
  counts["literal"]+=m;stored=0 if fmt=="thin"else data_bytes
  pq.append((ei,m,fmt,data_mode,m,480,8*(stored+dpad),(byte_pad if
   fmt!="thin"else 0)+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mc+=charge
   elements.append((len(elements)+1,ei,"literal",rY+t+1,1,(x,index[
    x]),charge,mc))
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
  rY+=m
 total=sum(split.values());i9=0 if fmt=="thin"else fb
 if container_mode=="data_only":
  total=i9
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
 header=total-i9
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);oA=len(chunks)
 extra_n=counts.get("extra_member",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  i9,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  oA,"chunk_size":mn or 0,"window":68,"per_chunk":tuple(
  pq),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*((0 if fmt=="thin"else mA)+
  gc),"packed_bytes":(0 if fmt=="thin"else mA)+
  gc,"metadata":{"bytes":total_bytes,"pack":oA,
  "unpack":extra_n,"files":oA+extra_n,"name_bytes":len(member_name
  )},"lit_bits":fb,"rep_bits":gT,"exp_bits":split
  ["data_padding"],"uncomp_bits":split["extra_member"],"files":oA+
  extra_n,"extra_n":extra_n,"archive_blocks":oA+extra_n,"fixed":
  header,"covering_counts":covering_counts,"covered_counts":
  covered_counts,"distinct":distinct,"check":mA,"check_hex":str(
  mA).ljust(10),"data_bytes":mA,"data_padded_bytes":
  mA+gc,"total_bytes":total_bytes,"archive_block":2,
  "trailer":0,"archive_pad_bytes":gc,"subtotal_bytes":
  total_bytes,"dict_bytes":dict_bytes,"header_vals":mB,
  "header_hex":g4,"trailer_vals":ms,"trailer_hex":
  g1,"magic":"!<thin>"if fmt=="thin"else"!<arch>","namesize":
  len(member_name),"mode":"100644","header_name_padded":60,
  "trailer_padded":8,"member_name":member_name,"end_magic":(0x60,0x0A),
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
fE=(0x52,0x61,0x72,0x21,0x1A,0x07,0x01,0x00)
eJ=(0x52,0x61,0x72,0x21,0x1A,0x07,0x00)
def nY(value):
 out=[];value=int(value)
 while True:
  byte=value&0x7F;value>>=7
  if value:
   out.append(byte|0x80)
  else:
   out.append(byte)
   return bytes(out)
def hW(value):
 return len(nY(value))
def lM(data):
 crc=0xFFFFFFFF
 for byte in data:
  crc^=byte
  for _ in range(8):
   crc=(crc>>1)^(0xEDB88320 if crc&1 else 0)
 return crc^0xFFFFFFFF
def lL(fields):
 size=len(fields);body=nY(size)+fields;crc=lM(body)
 return crc.to_bytes(4,"little")+body,crc,size
def e0(solid=False):
 fields=(nY(1)+nY(0)+nY(1 if solid else 0))
 return lL(fields)
def fY():
 fields=(nY(5)+nY(0)+nY(0))
 return lL(fields)
def eZ(name,data_bytes,sy=None):
 if sy is None:
  sy=data_bytes
 name_b=name.encode();vals=(2,2,data_bytes,0,sy,32,0,2,len(name_b))
 fields=b"".join(nY(x)for x in vals)+name_b;block,crc,size=lL(fields)
 renders=tuple(tuple(nY(x))for x in vals)+(tuple(name_b),)
 widths=(("crc32",4),("header_size",hW(size)),("type",1),(
  "header_flags",1),("data_size",hW(data_bytes)),("file_flags",
  1),("unpacked_size",hW(sy)),("attributes",1),(
  "compression_info",1),("host_os",1),("name_length",hW(len(
  name_b))),("name",len(name_b)))
 return block,crc,size,vals,renders,widths
def r3(seq,rar4=False,solid=False,extra_block=None,pj=
 "primary",container_mode="primary",data_mode="wlit",mn=None,
 ht=False):
 seq=list(seq);n=len(seq);distinct=hX(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n9(v))if v else 0
 if mn or ht:
  size=mn or 4096;chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pj=="short":
  member_name="x"
 elif pj=="long":
  member_name="a"*101
 elif pj=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pq=[]
 fb=0;gT=0;mc=0;decoded=[];ok=True;rY=0
 split={"signature":0,"main_header":0,"file_crc":0,"file_header_size":0,
  "file_type":0,"file_header_flags":0,"file_data_size":0,"file_flags":0,
  "file_unpacked":0,"file_attributes":0,"file_compression":0,"file_host":
  0,"file_name_length":0,"file_name":0,"extra_block":0,"data_bits":0,
  "dictionary":0,"byte_padding":0,"end_header":0}
 km={"recovery":24,"encryption":32,"comment":16}
 extra_n=1 if extra_block else 0
 if extra_block:
  split["extra_block"]+=8*km[extra_block];counts["extra_member"]+=1
 first={};uj=len(chunks)if ht else 1;pH=7 if rar4 else 8
 m9=13 if rar4 else 8;split["signature"]+=8*pH*uj
 split["main_header"]+=8*m9*uj;split["end_header"]+=64*uj
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pM=(data_bits+7)//8;data_bytes=dict_bytes+pM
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
  directory=pj=="directory";stored=0 if directory else data_bytes
  sy=0 if directory else data_bytes
  block,crc,hsize,vals,renders,widths=eZ(member_name,stored,
   sy)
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
  fb+=data_bits;gT+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  pq.append((ei,m,"rar4"if rar4 else"rar5",data_mode,m,8*len(block
   ),8*stored,byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mc+=charge
   elements.append((len(elements)+1,ei,"literal",rY+t+1,1,(x,index[
    x]),charge,mc))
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
  rY+=m
 total=sum(split.values())
 i9=0 if pj=="directory"else fb
 if container_mode=="data_only":
  total=i9
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_signature":
  total-=split["signature"];split["signature"]=0
 elif container_mode=="no_headers":
  os=("main_header","file_crc","file_header_size","file_type",
   "file_header_flags","file_data_size","file_flags","file_unpacked",
   "file_attributes","file_compression","file_host","file_name_length",
   "file_name","extra_block","end_header")
  total-=sum(split[k]for k in os)
  for k in os:
   split[k]=0
 elif container_mode=="no_end":
  total-=split["end_header"];split["end_header"]=0
 header=total-i9
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);oA=len(chunks);total_bytes=total//8
 main_block,main_crc,nc=e0(solid)
 oy,ta,oz=fY()
 return{"total":total,"header":header,"preamble":header,"payload":
  i9,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  oA,"chunk_size":(mn or 4096)if(mn or
  ht)else 0,"window":51,"per_chunk":tuple(pq),"counts":
  counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*first["stored"],"packed_bytes":first["stored"],
  "metadata":{"bytes":total_bytes,"pack":oA,"unpack":extra_n,
  "files":oA+extra_n,"name_bytes":len(member_name)},"lit_bits":
  fb,"rep_bits":gT,"exp_bits":split["extra_block"
  ],"uncomp_bits":split["dictionary"],"files":oA+extra_n,"extra_n"
  :extra_n,"archive_blocks":oA+extra_n,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":first["data_bytes"],"check_hex":tuple(
  nY(first["data_bytes"])),"data_bytes":first["data_bytes"],
  "data_padded_bytes":first["stored"],"total_bytes":total_bytes,
  "archive_block":2+oA+extra_n+(2*(uj-1)if ht else
  0),"trailer":8,"archive_pad_bytes":0,"subtotal_bytes":total_bytes,
  "dict_bytes":dict_bytes,"header_vals":first["vals"]+(first["hsize"],
  first["crc"],1 if solid else 0,main_crc,nc,ta,oz),
  "header_hex":first["renders"],"trailer_vals":(5,0,0,oz,ta),
  "trailer_hex":tuple(tuple(nY(x))for x in(5,0,0)),"magic":
  eJ if rar4 else fE,"namesize":len(member_name)
  ,"mode":32,"header_name_padded":first["block_bytes"],"trailer_padded":8
  ,"member_name":member_name,"end_magic":(5,0,0),"fields":first["widths"]
  ,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
fx=tuple(b"MSCF")
def qp(value):
 return int(value).to_bytes(2,"little")
def qr(value):
 return int(value).to_bytes(4,"little")
def qK(seq,hx=0,reserved_area=False,pt=False,
 set_id=0,oP=0,pj="primary",container_mode="primary",
 data_mode="wlit",mn=None,kr=None,block_size=32768):
 seq=list(seq);n=len(seq);distinct=hX(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n9(v))if v else 0
 size=mn or kr
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pj=="short":
  member_name="x"
 elif pj=="long":
  member_name="a"*101
 elif pj=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 directory=pj=="directory";files=len(chunks)
 folders=files if kr else 1
 kj=12 if reserved_area else 24 if pt else 0
 extra_n=1 if reserved_area else 2 if pt else 0
 flags=0x0004 if reserved_area else 0x0003 if pt else 0
 coff_files=36+kj+8*folders;iu=16+len(member_name)+1
 data_start=coff_files+iu*files;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();pq=[];l4=[];fb=0
 gT=0;mc=0;decoded=[];ok=True;rY=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pM=(data_bits+7)//8;data_bytes=dict_bytes+pM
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
  l4.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"blocks":blocks,"byte_pad":byte_pad,"payload":payload}
   )
  fb+=data_bits;gT+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  pq.append((ei,m,"cab",data_mode,m,8*iu,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mc+=charge
   elements.append((len(elements)+1,ei,"literal",rY+t+1,1,(x,index[
    x]),charge,mc))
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
  rY+=m
 total_blocks=sum(r["blocks"]for r in l4)
 jk=sum(r["stored"]for r in l4)
 total_bytes=data_start+jk+8*total_blocks;folder_starts=[]
 cursor=data_start
 if kr:
  for row in l4:
   folder_starts.append(cursor);cursor+=8*row["blocks"]+row["stored"]
 else:
  folder_starts=[data_start]
 cV=[r["blocks"]for r in l4]if kr else[
  total_blocks]
 split={"cfheader_signature":32,"cfheader_reserved1":32,
  "cfheader_cb_cabinet":32,"cfheader_reserved2":32,"cfheader_coff_files":
  32,"cfheader_reserved3":32,"cfheader_version_minor":8,
  "cfheader_version_major":8,"cfheader_c_folders":16,"cfheader_c_files":
  16,"cfheader_flags":16,"cfheader_set_id":16,"cfheader_i_cabinet":16,
  "reserved_area":8*12 if reserved_area else 0,"prev_next_strings":8*24
  if pt else 0,"cffolder_coff_cab_start":32*folders,
  "cffolder_c_cf_data":16*folders,"cffolder_type_compress":16*folders,
  "cffile_cb_file":32*files,"cffile_uoff_folder_start":32*files,
  "cffile_i_folder":16*files,"cffile_date":16*files,"cffile_time":16*
  files,"cffile_attribs":16*files,"cffile_name":8*len(member_name)*files,
  "cffile_nul":8*files,"extra_entry":0,"cfdata_headers":64*total_blocks,
  "data_bits":0 if directory else fb,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":gT}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());i9=0 if directory else fb
 if container_mode=="data_only":
  total=i9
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
 header=total-i9
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=l4[0]
 kp=min(block_size,first["stored"])
 archive_blocks=1+folders+files+total_blocks
 header_vals=(0,total_bytes,0,coff_files,0,3,1,folders,files,flags,set_id
  ,oP,folder_starts[0],total_blocks,hx,first["stored"],
  0,0,0x0021,0,0x20)
 header_hex=(tuple(b"MSCF"),tuple(qr(total_bytes)),tuple(qr(
  coff_files)),tuple(qr(folder_starts[0])),tuple(qp(
  total_blocks)),tuple(qp(hx)),tuple(qr(first[
  "stored"])),tuple(member_name.encode()),(0,))
 fields=(("cfheader",36),("cffolder",8),("cffile_fixed",16),("name",len(
  member_name)),("nul",1),("cfdata_header",8))
 return{"total":total,"header":header,"preamble":header,"payload":
  i9,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":block_size,"per_chunk":tuple(pq)
  ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jk,"packed_bytes":jk,"metadata":{
  "bytes":total_bytes,"pack":folders,"unpack":total_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":fb,"rep_bits":
  gT,"exp_bits":split["reserved_area"]+split[
  "prev_next_strings"],"uncomp_bits":split["dictionary"],"files":files,
  "extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(qr(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  jk,"total_bytes":total//8,"trailer":8,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0,kp,kp,first["blocks"]),
  "trailer_hex":(tuple(qr(0)),tuple(qp(kp)),tuple(
  qp(kp))),"magic":fx,"namesize":len(
  member_name),"mode":0x20,"header_name_padded":iu,
  "trailer_padded":8,"member_name":member_name,"end_magic":(hx
  ,flags,coff_files),"fields":fields,"decode_ok":ok,"covered":len(decoded
  ),"consumed":total if ok else 0,"trailing":0,"folders":folders,
  "folder_starts":tuple(folder_starts),"folder_blocks":tuple(
  cV),"data_start":data_start,"coff_files":coff_files,
  "total_blocks":total_blocks}
sI=(0x60,0xEA)
def qn(value):
 return int(value).to_bytes(2,"little")
def qo(value):
 return int(value).to_bytes(4,"little")
def qm(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def qE(seq,method=0,oF=None,extended=False,e7=0
 ,file_comment=0,pj="primary",container_mode="primary",data_mode=
 "wlit",mn=None):
 seq=list(seq);n=len(seq);distinct=hX(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n9(v))if v else 0
 size=mn
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pj=="short":
  member_name="x"
 elif pj=="long":
  member_name="a"*101
 elif pj=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 ib="identifiers.arj";directory=pj=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);na={"volume":0x04,"chapter":0x08}.get(oF,0)
 file_flags=0x01 if oF=="garble"else 0
 extra_n=((1 if extended else 0)+(1 if e7 else 0)+(1 if
  file_comment else 0))
 main_block=(34+len(ib)+1+e7+1+4+2+(16 if extended
  else 0))
 file_block=(34+len(member_name)+1+file_comment+1+4+2);elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();pq=[];l4=[];fb=0
 gT=0;mc=0;decoded=[];ok=True;rY=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pM=(data_bits+7)//8;data_bytes=dict_bytes+pM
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
  l4.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  fb+=data_bits;gT+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  pq.append((ei,m,"arj",data_mode,m,8*file_block,8*stored,byte_pad
   if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mc+=charge
   elements.append((len(elements)+1,ei,"literal",rY+t+1,1,(x,index[
    x]),charge,mc))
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
  rY+=m
 jk=sum(r["stored"]for r in l4)
 total_bytes=main_block+files*file_block+jk+4
 split={"main_header_id":16,"main_basic_size":16,"main_first_size":8,
  "main_archiver_version":8,"main_min_version":8,"main_host_os":8,
  "main_arj_flags":8,"main_security_version":8,"main_file_type":8,
  "main_reserved":8,"main_time_created":32,"main_time_modified":32,
  "main_archive_size":32,"main_security_offset":32,"main_filespec_pos":16
  ,"main_security_length":16,"main_encryption_version":8,
  "main_last_chapter":8,"main_name":8*len(ib),"main_name_nul":8
  ,"main_comment":8*e7,"main_comment_nul":8,"main_crc":32,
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
  directory else fb,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":gT,
  "end_marker_id":16,"end_marker_size":16}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());i9=0 if directory else fb
 if container_mode=="data_only":
  total=i9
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
 header=total-i9
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=l4[0];archive_blocks=files+2
 m8=(qn(0xEA60)+qn(30)+bytes([30,11,1,2,na,0,
  2,0])+qo(0)+qo(0)+qo(total_bytes)+qo(0)+
  qn(0)+qn(0)+bytes([0,0]))
 assert len(m8)==34
 main_crc=qm(m8+ib.encode()+b"\x00"+b"c"*
  e7+b"\x00")
 mv=(qn(0xEA60)+qn(30)+bytes([30,11,1,2,file_flags,
  method,1 if directory else 0,0])+qo(0)+qo(first["stored"])+
  qo(first["stored"])+qo(qm(first["payload"]))+qn
  (0)+qn(0x20)+qn(0))
 assert len(mv)==34
 file_crc=qm(mv+member_name.encode()+b"\x00"+b"c"*
  file_comment+b"\x00")
 header_vals=(0xEA60,30,30,11,1,2,na,0,2,0,0,0,total_bytes,0,0,0,
  0,0,main_crc,16 if extended else 0,0xEA60,30,30,11,1,2,file_flags,
  method,1 if directory else 0,0,0,first["stored"],first["stored"],
  qm(first["payload"]),0,0x20,0,file_crc,0)
 header_hex=(tuple(m8),tuple(ib.encode()),(0,),tuple(
  qo(main_crc)),tuple(mv),tuple(member_name.encode()),(0,),
  tuple(qo(file_crc)),tuple(qn(0xEA60)+qn(0)))
 fields=(("main_header",main_block),("file_header",file_block),(
  "end_marker",4))
 return{"total":total,"header":header,"preamble":header,"payload":
  i9,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":114,"per_chunk":tuple(pq),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jk,"packed_bytes":jk,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":fb,"rep_bits":
  gT,"exp_bits":split["main_comment"]+split["file_comment"]+
  split["main_extended_data"],"uncomp_bits":split["dictionary"],"files":
  files,"extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(qo(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  jk,"total_bytes":total//8,"trailer":4,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0xEA60,0,method,na,file_flags),"trailer_hex":(
  tuple(qn(0xEA60)),tuple(qn(0)),tuple(qo(main_crc))),
  "magic":sI,"namesize":len(member_name),"mode":0x20,
  "header_name_padded":file_block,"trailer_padded":4,"member_name":
  member_name,"end_magic":(method,na,file_flags),"fields":fields,
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0,"main_block":main_block,"file_block":file_block,"main_crc"
  :main_crc,"file_crc":file_crc}
jx="-lh0-"
def qw(value):
 return int(value).to_bytes(2,"little")
def qx(value):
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
def gG(mode):
 if mode=="extended16":
  return bytes(16)
 if mode=="directory":
  return b"\x02identifiers/\x00"
 if mode=="comment16":
  return b"\x3f"+b"c"*16+b"\x00"
 return b""
def rq(seq,method="-lh0-",level=1,gZ=None,pj=
 "primary",container_mode="primary",data_mode="wlit",mn=None):
 seq=list(seq);n=len(seq);distinct=hX(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n9(v))if v else 0
 size=mn
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pj=="short":
  member_name="x"
 elif pj=="long":
  member_name="a"*101
 elif pj=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 directory=pj=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extended_data=gG(gZ)
 extra_n=1 if gZ else 0
 if level==0:
  header_block=22+len(member_name)
 elif level==2:
  header_block=28+len(member_name)
 else:
  header_block=27+len(member_name)
 header_block+=len(extended_data)
 dN=(20+len(member_name)if level==0 else 25+len(
  member_name))
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pq=[]
 l4=[];fb=0;gT=0;mc=0;decoded=[];ok=True
 rY=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pM=(data_bits+7)//8;data_bytes=dict_bytes+pM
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
  l4.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  fb+=data_bits;gT+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  pq.append((ei,m,"lha",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mc+=charge
   elements.append((len(elements)+1,ei,"literal",rY+t+1,1,(x,index[
    x]),charge,mc))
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
  rY+=m
 jk=sum(r["stored"]for r in l4)
 total_bytes=files*header_block+jk+1;ti=0 if level==0 else 1
 split={"header_size":(16 if level==2 else 8)*files,"header_checksum":8*
  files,"method_id":40*files,"compressed_size":32*files,"original_size":
  32*files,"timestamp":32*files,"file_attribute":8*files,"level":8*files,
  "filename_length":8*files,"filename":8*len(member_name)*files,"crc16":
  16*ti*files,"os_id":8*ti*files,"extended_size":16*ti*
  files,"extended_data":8*len(extended_data)*files,"extra_entry":0,
  "data_bits":0 if directory else fb,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":gT,"end_marker":8}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());i9=0 if directory else fb
 if container_mode=="data_only":
  total=i9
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
 header=total-i9
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=l4[0];archive_blocks=files+1
 crc16=lH(first["payload"])
 body=(method.encode()+qx(first["stored"])+qx(first["stored"]
  )+qx(0)+bytes([0x20,level,len(member_name)])+member_name.encode()
  )
 if level:
  body+=(qw(crc16)+b"U"+qw(len(extended_data)))
 assert len(body)==dN;checksum=sum(body)%256
 ny=(qw(dN)if level==2 else bytes([
  dN]))
 header_bytes=(ny+bytes([checksum])+body+extended_data)
 assert len(header_bytes)==header_block
 header_vals=(dN,checksum,method,first["stored"],first[
  "stored"],0,0x20,level,len(member_name),crc16 if level else 0,0x55 if
  level else 0,len(extended_data)if level else 0,total_bytes,files,
  header_block,1)
 header_hex=(tuple(ny),(checksum,),tuple(method.encode()),tuple(
  qx(first["stored"])),tuple(member_name.encode()),tuple(qw(
  crc16)),(0x55,)if level else(),tuple(qw(len(extended_data))),(0,)
  )
 fields=(("header",header_block),("end_marker",1))
 return{"total":total,"header":header,"preamble":header,"payload":
  i9,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":39,"per_chunk":tuple(pq),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jk,"packed_bytes":jk,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":fb,"rep_bits":
  gT,"exp_bits":split["extended_data"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(method.encode()),"data_bytes":first["data_bytes"],
  "data_padded_bytes":jk,"total_bytes":total//8,"trailer":1,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,level,len(
  extended_data),files),"trailer_hex":((0,),tuple(method.encode()),tuple(
  qw(crc16))),"magic":tuple(method.encode()),"namesize":len(
  member_name),"mode":0x20,"header_name_padded":header_block,
  "trailer_padded":1,"member_name":member_name,"end_magic":(method,level,
  len(extended_data)),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "header_checksum":checksum,"crc16":crc16,"header_bytes":header_bytes}
jt=2
jr=0x1A
def qk(value):
 return int(value).to_bytes(2,"little")
def ql(value):
 return int(value).to_bytes(4,"little")
def ly(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def qD(seq,method=2,pj="primary",container_mode="primary",
 data_mode="wlit",mn=None):
 seq=list(seq);n=len(seq);distinct=hX(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n9(v))if v else 0
 size=mn
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pj=="short":
  member_name="x"
 elif pj=="long13":
  member_name="a"*13
 elif pj=="truncated":
  member_name=("a"*101)[:13]
 elif pj=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 mt=member_name[:13];tG=13-len(mt)
 directory=pj=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=29;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();pq=[];l4=[];fb=0
 gT=0;mc=0;decoded=[];ok=True;rY=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pM=(data_bits+7)//8;data_bytes=dict_bytes+pM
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
  l4.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  fb+=data_bits;gT+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  pq.append((ei,m,"arc",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mc+=charge
   elements.append((len(elements)+1,ei,"literal",rY+t+1,1,(x,index[
    x]),charge,mc))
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
  rY+=m
 jk=sum(r["stored"]for r in l4)
 total_bytes=files*header_block+jk+2
 split={"marker":8*files,"method":8*files,"filename":8*len(mt)*
  files,"nul_padding":8*tG*files,"compressed_size":32*files,
  "dos_date":16*files,"dos_time":16*files,"crc16":16*files,
  "original_size":32*files,"extra_entry":0,"data_bits":0 if directory
  else fb,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":gT,
  "end_marker":16}
 total=sum(split.values());i9=0 if directory else fb
 if container_mode=="data_only":
  total=i9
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
 header=total-i9
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=l4[0];archive_blocks=files+1
 crc16=ly(first["payload"]);field=mt.encode()+bytes(tG)
 assert len(field)==13
 header_bytes=(bytes([0x1A,method])+field+ql(first["stored"])+
  qk(0x0021)+qk(0)+qk(crc16)+ql(first["stored"]))
 assert len(header_bytes)==header_block;checksum=crc16
 header_vals=(0x1A,method,mt,first["stored"],0x0021,0,crc16,first
  ["stored"],total_bytes,files,header_block,2,len(mt),tG,13,
  method)
 header_hex=((0x1A,),(method,),tuple(field),tuple(ql(first["stored"
  ])),tuple(qk(0x0021)),tuple(qk(crc16)),tuple(ql(first
  ["stored"])),(0x1A,0),(13,))
 fields=(("header",header_block),("end_marker",2))
 return{"total":total,"header":header,"preamble":header,"payload":
  i9,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":31,"per_chunk":tuple(pq),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jk,"packed_bytes":jk,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":fb,"rep_bits":
  gT,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":jk,"total_bytes":total//8,"trailer":2,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0x1A,0,method,tG,files),
  "trailer_hex":((0x1A,0),tuple(field),tuple(qk(crc16))),"magic":(
  0x1A,method),"namesize":len(mt),"mode":method,
  "header_name_padded":header_block,"trailer_padded":2,"member_name":
  member_name,"end_magic":(method,len(mt),tG),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc16":
  crc16,"header_bytes":header_bytes}
jz=0
qh=0xFDC4A7DC
def qA(value):
 return int(value).to_bytes(2,"little")
def qB(value):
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
def lQ(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def sG(seq,method=0,pj="primary",container_mode="primary",
 data_mode="wlit",mn=None,e7=0,gX=0,
 ui=0,deleted=0):
 seq=list(seq);n=len(seq);distinct=hX(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n9(v))if v else 0
 size=mn
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pj=="short":
  member_name="x"
 elif pj=="long13":
  member_name="a"*13
 elif pj=="truncated":
  member_name=("a"*101)[:13]
 else:
  member_name="identifiers"
 mt=member_name[:13];tG=13-len(mt);directory=False;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks)
 extra_n=((1 if e7 else 0)+(1 if gX else 0)+(1 if
  ui else 0))
 header_block=56;archive_block_bytes=34;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();pq=[];l4=[];fb=0
 gT=0;mc=0;decoded=[];ok=True;rY=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pM=(data_bits+7)//8;data_bytes=dict_bytes+pM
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
  l4.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  fb+=data_bits;gT+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  pq.append((ei,m,"zoo",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mc+=charge
   elements.append((len(elements)+1,ei,"literal",rY+t+1,1,(x,index[
    x]),charge,mc))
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
  rY+=m
 jk=sum(r["stored"]for r in l4)
 kj=e7+files*(gX+ui)
 total_bytes=archive_block_bytes+e7+files*header_block+kj\
  -e7+jk
 split={"archive_tag":32,"first_offset":32,"zero":32,"major_version":8,
  "minor_version":8,"archive_comment_offset":32,"archive_comment_length":
  16,"reserved":96,"archive_padding":16,"entry_tag":32*files,
  "next_offset":32*files,"entry_offset":32*files,"dos_date":16*files,
  "dos_time":16*files,"crc16":16*files,"original_size":32*files,
  "compressed_size":32*files,"entry_major":8*files,"entry_minor":8*files,
  "deleted":8*files,"structure":8*files,"entry_comment_offset":32*files,
  "entry_comment_length":16*files,"filename":8*len(mt)*files,
  "nul_padding":8*tG*files,"variable_dir_length":8*files,"timezone":
  8*files,"crc32":32*files,"entry_padding":8*files,"extra_entry":8*
  kj,"data_bits":0 if directory else fb,
  "dictionary":8*dict_bytes if data_mode=="dictionary"and not directory
  else 0,"byte_padding":gT}
 total=sum(split.values());i9=0 if directory else fb
 ia=tuple(k for k in split if k in("archive_tag","first_offset"
  ,"zero","major_version","minor_version","archive_comment_offset",
  "archive_comment_length","reserved","archive_padding"))
 mm=tuple(k for k in split if k not in ia and k not in(
  "extra_entry","data_bits","dictionary","byte_padding"))
 if container_mode=="data_only":
  total=i9
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in ia)
  for k in ia:
   split[k]=0
 elif container_mode=="no_entry_header":
  total-=sum(split[k]for k in mm)
  for k in mm:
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
 header=total-i9
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=l4[0];archive_blocks=files+1
 crc16=lP(first["payload"]);field=mt.encode()+bytes(tG)
 assert len(field)==13;first_offset=archive_block_bytes+e7;offsets=[]
 pos=first_offset
 for r in l4:
  offsets.append(pos);pos+=header_block+ui+gX+r["stored"]
 assert pos==total_bytes,(pos,total_bytes);crc16=lP(first["payload"])
 crc32=lQ(first["payload"])
 cR=archive_block_bytes if e7 else 0
 dI=(offsets[0]+header_block+ui if gX else
  0)
 next_offset=offsets[1]if files>1 else 0
 gS=(qB(qh)+qB(first_offset)+qB(0)+
  bytes([2,10])+qB(cR)+qA(e7)+
  bytes(12)+bytes(2))
 assert len(gS)==34
 kf=(qB(qh)+qB(next_offset)+qB(offsets[0
  ])+qA(0x0021)+qA(0)+qA(crc16)+qB(first["stored"
  ])+qB(first["stored"])+bytes([2,10,deleted,0])+qB(
  dI)+qA(gX)+field+bytes([ui,0])+
  qB(crc32)+bytes(1))
 assert len(kf)==header_block;header_bytes=gS+kf
 checksum=crc16
 header_vals=(qh,first_offset,0,2,10,cR,
  e7,12,qh,next_offset,offsets[0],0x0021,0,crc16,first
  ["stored"],first["stored"],2,10,deleted,0,dI,
  gX,mt,ui,0,crc32,total_bytes,files,
  archive_block_bytes,header_block,len(mt),tG,13,method)
 header_hex=(tuple(qB(qh)),tuple(qB(first_offset)),
  tuple(qB(0)),(2,),(10,),tuple(qB(cR)),
  tuple(qA(e7)),tuple(bytes(12)),tuple(bytes(2)),tuple
  (qB(qh)),tuple(qB(next_offset)),tuple(qB(
  offsets[0])),tuple(qA(0x0021)),tuple(qA(0)),tuple(qA(
  crc16)),tuple(qB(first["stored"])),tuple(qB(first["stored"]
  )),(2,),(10,),(deleted,),(0,),tuple(qB(dI)),tuple(
  qA(gX)),tuple(field),(ui,),(0,),tuple(qB(
  crc32)),tuple(bytes(1)))
 fields=(("archive_header",archive_block_bytes),("entry_header",
  header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  i9,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":90,"per_chunk":tuple(pq),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jk,"packed_bytes":jk,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":fb,"rep_bits":
  gT,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":jk,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,deleted,tG,files)
  ,"trailer_hex":((0,),tuple(field),tuple(qA(crc16))),"magic":(
  qh,),"namesize":len(mt),"mode":method,
  "header_name_padded":header_block,"trailer_padded":0,"member_name":
  member_name,"end_magic":(method,len(mt),tG),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc32":
  crc32,"archive_block_bytes":archive_block_bytes,"first_offset":
  first_offset,"offsets":tuple(offsets),"crc16":crc16,"header_bytes":
  header_bytes}
lr=b"PACK"
def qy(value):
 return int(value).to_bytes(4,"little")
def rW(seq,pj="primary",container_mode="primary",data_mode=
 "wlit",mn=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=hX(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n9(v))if v else 0
 size=mn
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pj=="short":
  member_name="x"
 elif pj=="long56":
  member_name="a"*56
 elif pj=="truncated":
  member_name=("a"*101)[:56]
 else:
  member_name="identifiers"
 mt=member_name[:56];tG=56-len(mt);dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=64;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pq=[]
 l4=[];fb=0;gT=0;mc=0;decoded=[];ok=True
 rY=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pM=(data_bits+7)//8;data_bytes=dict_bytes+pM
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
  l4.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  fb+=data_bits;gT+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  pq.append((ei,m,"pak",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mc+=charge
   elements.append((len(elements)+1,ei,"literal",rY+t+1,1,(x,index[
    x]),charge,mc))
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
  rY+=m
 jk=sum(r["stored"]for r in l4);kj=0
 total_bytes=archive_block_bytes+jk+files*header_block
 split={"magic":32,"directory_offset":32,"directory_length":32,"filename"
  :8*len(mt)*files,"nul_padding":8*tG*files,"file_offset":32
  *files,"file_length":32*files,"extra_entry":0,"data_bits":
  fb,"dictionary":8*dict_bytes if data_mode=="dictionary"
  else 0,"byte_padding":gT}
 total=sum(split.values());i9=fb
 ia=("magic","directory_offset","directory_length")
 mm=("filename","nul_padding","file_offset","file_length")
 if container_mode=="data_only":
  total=i9
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in ia)
  for k in ia:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in mm)
  for k in mm:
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
 header=total-i9
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=l4[0];archive_blocks=files+1
 field=mt.encode()+bytes(tG);assert len(field)==56
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in l4:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in l4:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 gS=(lr+qy(dir_offset)+qy(dir_length))
 assert len(gS)==12
 kf=(field+qy(offsets[0])+qy(first["stored"]))
 assert len(kf)==header_block;header_bytes=gS+kf
 header_vals=("PACK",dir_offset,dir_length,mt,offsets[0],first[
  "stored"],total_bytes,files,archive_block_bytes,header_block,len(
  mt),tG,56,0,layout,data_mode)
 header_hex=(tuple(lr),tuple(qy(dir_offset)),tuple(qy
  (dir_length)),tuple(field),tuple(qy(offsets[0])),tuple(qy(
  first["stored"])))
 fields=(("archive_header",archive_block_bytes),("directory",header_block
  ))
 return{"total":total,"header":header,"preamble":header,"payload":
  i9,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":76,"per_chunk":tuple(pq),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jk,"packed_bytes":jk,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":fb,"rep_bits":
  gT,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":jk,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,tG,files),
  "trailer_hex":((0,),tuple(field)),"magic":("PACK",),"namesize":len(
  mt),"mode":0,"header_name_padded":header_block,"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(mt),tG),
  "fields":fields,"decode_ok":ok,"covered":len(decoded),"consumed":total
  if ok else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"crc32":0,"archive_block_bytes":
  archive_block_bytes,"dir_offset":dir_offset,"dir_length":dir_length,
  "offsets":tuple(offsets),"header_bytes":header_bytes}
lu=b"PWAD"
def qz(value):
 return int(value).to_bytes(4,"little")
def sA(seq,pj="primary",m7="primary",container_mode=
 "primary",data_mode="wlit",mn=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=hX(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n9(v))if v else 0
 size=mn
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pj=="short":
  member_name="X"
 elif pj=="lower":
  member_name="identifi"
 elif pj=="truncated":
  member_name="identifiers".upper()[:8]
 else:
  member_name="IDENTIFI"
 mt=member_name[:8];tG=8-len(mt)
 magic=b"IWAD"if m7=="iwad"else lu;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pq=[]
 l4=[];fb=0;gT=0;mc=0;decoded=[];ok=True
 rY=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pM=(data_bits+7)//8;data_bytes=dict_bytes+pM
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
  l4.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  fb+=data_bits;gT+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  pq.append((ei,m,"wad",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mc+=charge
   elements.append((len(elements)+1,ei,"literal",rY+t+1,1,(x,index[
    x]),charge,mc))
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
  rY+=m
 jk=sum(r["stored"]for r in l4);kj=0
 total_bytes=archive_block_bytes+jk+files*header_block
 split={"magic":32,"numlumps":32,"infotableofs":32,"filepos":32*files,
  "size":32*files,"name_field":8*len(mt)*files,"nul_padding":8*
  tG*files,"extra_entry":0,"data_bits":fb,"dictionary":
  8*dict_bytes if data_mode=="dictionary"else 0,"byte_padding":
  gT}
 total=sum(split.values());i9=fb
 ia=("magic","numlumps","infotableofs")
 mm=("filepos","size","name_field","nul_padding")
 if container_mode=="data_only":
  total=i9
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in ia)
  for k in ia:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in mm)
  for k in mm:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_filepos_size":
  drop=("filepos","size");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-i9
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=l4[0];archive_blocks=files+1
 field=mt.encode()+bytes(tG);assert len(field)==8
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in l4:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in l4:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 gS=(magic+qz(files)+qz(dir_offset))
 assert len(gS)==12
 kf=(qz(offsets[0])+qz(first["stored"])+field)
 assert len(kf)==header_block;header_bytes=gS+kf
 header_vals=(magic.decode(),files,dir_offset,mt,offsets[0],first
  ["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  mt),tG,8,0,layout,data_mode)
 header_hex=(tuple(magic),tuple(qz(files)),tuple(qz(
  dir_offset)),tuple(qz(offsets[0])),tuple(qz(first["stored"]
  )),tuple(field))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  i9,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":28,"per_chunk":tuple(pq),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jk,"packed_bytes":jk,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":fb,"rep_bits":
  gT,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":jk,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,tG,files),
  "trailer_hex":((0,),tuple(field)),"magic":(magic.decode(),),"namesize":
  len(mt),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  mt),tG),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
fz=b"KenSilverman"
def qt(value):
 return int(value).to_bytes(4,"little")
def rb(seq,pj="primary",sl="primary",container_mode=
 "primary",data_mode="wlit",mn=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=hX(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n9(v))if v else 0
 size=mn
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pj=="short":
  member_name="X.DAT"
 elif pj=="lower":
  member_name="identifi.dat"
 elif pj=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFI.DAT"
 mt=member_name[:12];tG=12-len(mt)
 signature=b"kensilverman"if sl=="lower_sig"else fz;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=16;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pq=[]
 l4=[];fb=0;gT=0;mc=0;decoded=[];ok=True
 rY=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pM=(data_bits+7)//8;data_bytes=dict_bytes+pM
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
  l4.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  fb+=data_bits;gT+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  pq.append((ei,m,"grp",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mc+=charge
   elements.append((len(elements)+1,ei,"literal",rY+t+1,1,(x,index[
    x]),charge,mc))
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
  rY+=m
 jk=sum(r["stored"]for r in l4);kj=0
 total_bytes=archive_block_bytes+jk+files*header_block
 split={"signature":96,"numfiles":32,"name_field":8*len(mt)*files
  ,"nul_padding":8*tG*files,"size":32*files,"extra_entry":0,
  "data_bits":fb,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":gT}
 total=sum(split.values());i9=fb
 ia=("signature","numfiles");mm=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=i9
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in ia)
  for k in ia:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in mm)
  for k in mm:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-i9
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=l4[0];archive_blocks=files+1
 field=mt.encode()+bytes(tG);assert len(field)==12
 if layout=="dir_after":
  offsets=[];pos=16
  for r in l4:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=16;offsets=[];pos=16+files*header_block
  for r in l4:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 gS=(signature+qt(files));assert len(gS)==16
 kf=(field+qt(first["stored"]));assert len(kf)==header_block
 header_bytes=gS+kf
 header_vals=(signature.decode(),files,dir_offset,mt,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  mt),tG,12,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(qt(files)),tuple(qt(
  dir_offset)),tuple(field),tuple(qt(first["stored"])),tuple(
  qt(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  i9,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":32,"per_chunk":tuple(pq),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jk,"packed_bytes":jk,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":fb,"rep_bits":
  gT,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":jk,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,tG,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(mt),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  mt),tG),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
fB=b"DHF"
def qu(value):
 return int(value).to_bytes(4,"little")
def rg(seq,pj="primary",sl="primary",container_mode=
 "primary",data_mode="wlit",mn=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=hX(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n9(v))if v else 0
 size=mn
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pj=="short":
  member_name="X.DAT"
 elif pj=="lower":
  member_name="identifiers.d"
 elif pj=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFIERS.D"
 mt=member_name[:13];tG=13-len(mt)
 signature=b"dhf"if sl=="lower_sig"else fB;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=17;archive_block_bytes=7;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pq=[]
 l4=[];fb=0;gT=0;mc=0;decoded=[];ok=True
 rY=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pM=(data_bits+7)//8;data_bytes=dict_bytes+pM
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
  l4.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  fb+=data_bits;gT+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  pq.append((ei,m,"hog",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mc+=charge
   elements.append((len(elements)+1,ei,"literal",rY+t+1,1,(x,index[
    x]),charge,mc))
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
  rY+=m
 jk=sum(r["stored"]for r in l4);kj=0
 total_bytes=archive_block_bytes+jk+files*header_block
 split={"signature":24,"numfiles":32,"name_field":8*len(mt)*files
  ,"nul_padding":8*tG*files,"size":32*files,"extra_entry":0,
  "data_bits":fb,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":gT}
 total=sum(split.values());i9=fb
 ia=("signature","numfiles");mm=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=i9
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in ia)
  for k in ia:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in mm)
  for k in mm:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-i9
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=l4[0];archive_blocks=files+1
 field=mt.encode()+bytes(tG);assert len(field)==13
 if layout=="dir_after":
  offsets=[];pos=7
  for r in l4:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=7;offsets=[];pos=7+files*header_block
  for r in l4:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 gS=(signature+qu(files));assert len(gS)==7
 kf=(field+qu(first["stored"]));assert len(kf)==header_block
 header_bytes=gS+kf
 header_vals=(signature.decode(),files,dir_offset,mt,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  mt),tG,13,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(qu(files)),tuple(qu(
  dir_offset)),tuple(field),tuple(qu(first["stored"])),tuple(
  qu(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  i9,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":24,"per_chunk":tuple(pq),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jk,"packed_bytes":jk,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":fb,"rep_bits":
  gT,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":jk,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,tG,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(mt),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  mt),tG),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
jw=b"(This file must be converted with BinHex 4.0)"
gx=("!\"#$%&'()*+,-012345689@ABCDEFGHIJKLMN"
 "PQRSTUVXYZ[`abcdefhijklmpqr")
assert len(gx)==64
assert len(jw)==45
def lD(data):
 crc=0
 for byte in data:
  crc^=byte<<8
  for _ in range(8):
   crc=((crc<<1)^0x1021)&0xFFFF if crc&0x8000 else(crc<<1)&0xFFFF
 return crc
def eR(data):
 out=bytearray();escaped=0
 for byte in data:
  out.append(byte)
  if byte==0x90:
   out.append(0);escaped+=1
 return bytes(out),escaped
def hO(data):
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
def lE(data,sg):
 out=bytearray();i=0
 while i<len(data):
  byte=data[i]
  if byte==0x90:
   if i+1>=len(data):
    return None
   nxt=data[i+1]
   if nxt==0:
    out.append(0x90);i+=2
   elif sg and out:
    out.extend([out[-1]]*nxt);i+=2
   else:
    return None
  else:
   out.append(byte);i+=1
 return bytes(out)
def rh(seq,jP="primary",line_mode="lf",wrap=64,pj=
 "primary",pS="primary",ho="empty",sf="escape",
 container_mode="primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hX(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n9(v))if v else 0
 if pj=="short":
  member_name="X.DAT"
 elif pj=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 pR="BINA"if pS=="bina_muse"else"TEXT"
 sY="MUSE"if pS=="bina_muse"else"????";dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pM=(data_bits+7)//8;data_bytes=dict_bytes+pM
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pM*8-data_bits)).to_bytes(pM,"big")if pM else b""
  else:
   sym=bytes(pM)
  payload=dictionary+sym;byte_pad=pM*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 r8=payload if ho=="copy"else b"";name_bytes=member_name.encode()
 mL=(bytes([len(name_bytes)])+name_bytes+bytes([0])+pR.
  encode()+sY.encode()+(0).to_bytes(2,"big")+data_bytes.to_bytes(4,
  "big")+len(r8).to_bytes(4,"big"))
 mH=lD(mL);qV=lD(payload)
 jd=lD(r8);header=mL+mH.to_bytes(2,"big")
 assert len(header)==22+len(name_bytes)
 if container_mode=="no_header":
  binary=(payload+qV.to_bytes(2,"big")+r8+jd.
   to_bytes(2,"big"))
 elif container_mode=="no_crcs":
  binary=mL+payload+r8
 else:
  binary=(header+payload+qV.to_bytes(2,"big")+r8+jd
   .to_bytes(2,"big"))
 io=len(binary)
 if sf=="run":
  rle,escaped=hO(binary)
 else:
  rle,escaped=eR(binary)
 pC=len(rle);encoded_chars=(8*pC+5)//6
 rV=encoded_chars*6-8*pC
 acc=int.from_bytes(rle,"big")<<rV if pC else 0;chars=[]
 for pos in range(encoded_chars):
  shift=6*(encoded_chars-1-pos);chars.append(gx[(acc>>shift)&63])
 s9="".join(chars).encode();assert len(s9)==encoded_chars
 width=wrap if wrap else max(1,encoded_chars)
 lines=[s9[i:i+width]for i in range(0,encoded_chars,width)]or[b""]
 mT=len(lines)if encoded_chars else 0
 if not encoded_chars:
  lines=[]
 eol=b"\r\n"if line_mode=="crlf"else b"\n";banner=jw
 if jP in("no_banner","banner_excluded"):
  jQ=b"";jO=0;f5=0
 elif jP=="banner_no_lf":
  jQ=banner;jO=8*len(banner);f5=0
 else:
  jQ=banner+eol;jO=8*len(banner);f5=8*len(eol)
 if jP=="colons_lfs_excluded":
  text=banner+s9
  split={"banner":jO,"banner_lf":0,"opening_colon":0,
   "encoded_chars":8*encoded_chars,"line_lfs":0,"closing_colon":0,
   "final_lf":0}
 else:
  body=eol.join(lines)
  if lines:
   body+=eol
  text=(jQ+b":"+body+b":"+eol)
  split={"banner":jO,"banner_lf":f5,"opening_colon":
   8,"encoded_chars":8*encoded_chars,"line_lfs":8*len(eol)*mT,
   "closing_colon":8,"final_lf":8*len(eol)}
 total=sum(split.values());assert total==8*len(text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split};split["encoded_chars"]=0
 i9=data_bits;kB=total-i9;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if jP not in("no_banner","banner_excluded",
   "colons_lfs_excluded"):
   if jP=="banner_no_lf":
    assert raw.startswith(banner);raw=raw[len(banner):]
   else:
    assert raw.startswith(banner+eol);raw=raw[len(banner)+len(eol):]
  elif jP=="colons_lfs_excluded":
   assert raw.startswith(banner);raw=raw[len(banner):]
  if jP!="colons_lfs_excluded":
   assert raw.startswith(b":");assert raw.endswith(b":"+eol);raw=raw[1:-1-len(eol)]
   raw=raw.replace(eol,b"")
  if raw!=s9:
   ok=False
  rev={c:i for i,c in enumerate(gx)};value=0
  for byte in raw:
   value=(value<<6)|rev[chr(byte)]
  if rV and value&((1<<rV)-1):
   ok=False
  se=(value>>rV).to_bytes(pC,"big")if pC else b""
  if se!=rle:
   ok=False
  j0=lE(se,sf=="run")
  if j0!=binary:
   ok=False
  if container_mode=="no_header":
   fork=j0[:data_bytes]if j0 else b""
   rest=j0[data_bytes:]if j0 else b""
   if len(rest)!=4+len(r8):
    ok=False
   elif int.from_bytes(rest[:2],"big")!=qV:
    ok=False
   elif rest[2:2+len(r8)]!=r8:
    ok=False
   elif int.from_bytes(rest[2+len(r8):],"big")!=jd:
    ok=False
  elif container_mode=="no_crcs":
   fork=j0[len(mL):len(mL)+data_bytes]if j0 else b""
   if j0[:len(mL)]!=mL:
    ok=False
  else:
   if j0[:len(header)]!=header:
    ok=False
   fork=j0[len(header):len(header)+data_bytes]if j0 else b""
   tail=j0[len(header)+data_bytes:]if j0 else b""
   if len(tail)!=4+len(r8):
    ok=False
   elif int.from_bytes(tail[:2],"big")!=qV:
    ok=False
   elif tail[2:2+len(r8)]!=r8:
    ok=False
   elif int.from_bytes(tail[2+len(r8):],"big")!=jd:
    ok=False
   if lD(mL)!=mH:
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
    packed=int.from_bytes(sym,"big");go=len(sym)*8;decoded=[]
    for t in range(n):
     shift=go-wlit*(t+1)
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
 elements=[];element_bases=[];mc=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mc+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mc))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kB/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kB\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pq=((0,n,"hqx",data_mode,n,8*len(header),8*data_bytes,byte_pad,
  data_bytes),)
 header_vals=(jw.decode(),member_name,0,pR,sY,0,
  data_bytes,len(r8),mH,qV,jd,io,
  pC,escaped,encoded_chars,mT,rV,len(text),wrap,
  data_mode,len(header),byte_pad)
 header_hex=(tuple(name_bytes),tuple(pR.encode()),tuple(sY.
  encode()),tuple(mH.to_bytes(2,"big")),tuple(qV.to_bytes(2
  ,"big")),tuple(jd.to_bytes(2,"big")))
 fields=(("banner",45),("header",len(header)),("data_fork",data_bytes),(
  "resource_fork",len(r8)),("encoded_chars",encoded_chars),("lines"
  ,mT))
 return{"total":total,"header":kB,"preamble":kB,
  "payload":i9,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":0,"window":wrap,"per_chunk":pq,
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*pC,"packed_bytes":pC,"metadata":{"bytes":
  len(text),"pack":1,"unpack":2,"files":1,"name_bytes":len(member_name)},
  "lit_bits":data_bits,"rep_bits":byte_pad,"exp_bits":8*escaped,
  "uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,"archive_blocks":2,
  "fixed":kB,"covering_counts":Counter(seq),"covered_counts":
  Counter(),"distinct":distinct,"check":io,"check_hex":tuple(
  name_bytes),"data_bytes":data_bytes,"data_padded_bytes":data_bytes,
  "total_bytes":total//8 if container_mode!="data_only"else data_bytes,
  "trailer":0,"subtotal_bytes":io,"archive_pad_bytes":rV,
  "archive_block":2,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(mH,qV,
  jd,escaped),"trailer_hex":(tuple(mH.to_bytes(2,"big")
  ),tuple(name_bytes)),"magic":(jw.decode(),),"namesize":len(
  member_name),"mode":0,"header_name_padded":len(header),"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(member_name),0),
  "fields":fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,
  "consumed":total if ok else 0,"trailing":0,"header_block":len(header),
  "main_block":len(header),"file_block":len(header),"crc32":0,
  "archive_block_bytes":41,"dir_offset":len(header),"dir_length":
  mT,"offsets":(len(header),),"header_bytes":header,"hqx_text":
  text,"hqx_binary":binary,"hqx_rle":rle,"hqx_encoded":s9}
def dC(data,p4):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];spaces=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    spaces+=1;out.append(96 if p4=="backtick"else 32)
   else:
    out.append(32+group)
 return bytes(out),pad,spaces
def dB(chars,p4):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if byte==32 or byte==96:
    group=0;want=96 if p4=="backtick"else 32
    if byte!=want:
     return None
   else:
    group=byte-32
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def sz(seq,pr="644",pj="primary",line_mode="lf",
 p4="space",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=hX(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n9(v))if v else 0
 if pj=="short":
  member_name="X.DAT"
 elif pj=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=pr;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pM=(data_bits+7)//8;data_bytes=dict_bytes+pM
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pM*8-data_bits)).to_bytes(pM,"big")if pM else b""
  else:
   sym=bytes(pM)
  payload=dictionary+sym;byte_pad=pM*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
 kD=f"begin {perm} {member_name}";kC=kD.encode()+eol
 p3=b"`"if p4=="backtick"else b" ";zero_line=p3+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 ni=len(chunks);gW=[];oH=0;space_count=0;me=[]
 for chunk in chunks:
  enc,pad,spaces=dC(chunk,p4);oH+=pad
  space_count+=spaces;gW.append(enc)
  if container_mode=="length_excluded":
   me.append(enc)
  else:
   me.append(bytes([32+len(chunk)])+enc)
 s9=b"".join(gW);encoded_chars=len(s9)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 rL=container_mode in("no_header_end","header_end_excluded")
 mD=b""if rL else kC;mE=b""if rL else end_line
 body=b"".join(line+eol for line in me)
 text=mD+body+zero_line+mE
 split={"header":0 if rL else 8*len(kD),"header_lf":0 if
  rL else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*ni,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*ni,"zero_line":8*len(zero_line),
  "end_line":0 if rL else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i9=data_bits;kB=total-i9;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rL:
   if not raw.startswith(kC):
    ok=False
   raw=raw[len(kC):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  i8=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=p3:
    length=raw[0]-32;s8=4*((length+2)//3)
    l0=dB(raw[1:1+s8],p4)
    if l0 is None or length<1:
     ok=False
     break
    parts.append(l0[:length]);raw=raw[1+s8:]
   if raw!=p3:
    ok=False
   i8=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=p3:
    ok=False;fa=lines
   else:
    fa=lines[:-1]
   if len(fa)!=ni:
    ok=False
   parts=[]
   for line in fa:
    if container_mode=="length_excluded":
     l0=dB(line,p4)
     if l0 is None:
      ok=False;l0=b""
     parts.append(l0)
    else:
     if not line:
      ok=False
      continue
     length=line[0]-32
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     l0=dB(line[1:],p4)
     if l0 is None:
      ok=False;l0=b""
     parts.append(l0[:length])
   i8=b"".join(parts)
   if container_mode=="length_excluded":
    i8=i8[:data_bytes]
  if i8!=payload:
   ok=False
  fork=i8
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");go=len(sym)*8;decoded=[]
    for t in range(n):
     shift=go-wlit*(t+1)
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
 elements=[];element_bases=[];mc=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mc+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mc))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kB/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kB\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pq=((0,n,"uue",data_mode,n,8*len(kC),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kD,member_name,int(perm),p4,chunk_size,
  data_bytes,ni,len(kC),encoded_chars,oH,byte_pad
  ,len(text),ni,ni,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(kC),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(kD.encode()),tuple(p3),tuple(b"end"))
 fields=(("header",len(kC)),("data_bytes",data_bytes),("chunks",
  ni),("encoded_chars",encoded_chars),("length_chars",ni)
  ,("text_bytes",len(text)))
 return{"total":total,"header":kB,"preamble":kB,
  "payload":i9,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":pq,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oH,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kB,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oH,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oH,"archive_pad_bytes":oH,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(ni,encoded_chars,oH,
  space_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode()
  )),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(kC),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kC),"main_block":len
  (kC),"file_block":len(kC),"crc32":0,
  "archive_block_bytes":len(kC)+len(zero_line)+len(end_line),
  "dir_offset":len(kC),"dir_length":ni,"offsets":(len(
  kC),),"header_bytes":kC,"uue_text":text,"uue_data":
  payload,"uue_encoded":s9}
hC=(b"+-0123456789ABCDEFGHIJKLMNOPQR"
 b"STUVWXYZabcdefghijklmnopqrstuv"b"wxyz")
def dE(data,alphabet_mode):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];lg=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    lg+=1
   if alphabet_mode=="uue":
    out.append(32+group)
   else:
    out.append(hC[group])
 return bytes(out),pad,lg
def dD(chars,alphabet_mode):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if alphabet_mode=="uue":
    group=byte-32
   elif byte in hC:
    group=hC.index(byte)
   else:
    return None
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def sC(seq,pr="644",pj="primary",line_mode="lf",
 alphabet_mode="xxe",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=hX(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n9(v))if v else 0
 if pj=="short":
  member_name="X.DAT"
 elif pj=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=pr;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pM=(data_bits+7)//8;data_bytes=dict_bytes+pM
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pM*8-data_bits)).to_bytes(pM,"big")if pM else b""
  else:
   sym=bytes(pM)
  payload=dictionary+sym;byte_pad=pM*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
 kD=f"begin {perm} {member_name}";kC=kD.encode()+eol
 p3=b" "if alphabet_mode=="uue"else b"+";zero_line=p3+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 ni=len(chunks);gW=[];oH=0;zero_count=0;me=[]
 for chunk in chunks:
  enc,pad,zeros=dE(chunk,alphabet_mode);oH+=pad
  zero_count+=zeros;gW.append(enc)
  if container_mode=="length_excluded":
   me.append(enc)
  else:
   if alphabet_mode=="uue":
    kH=bytes([32+len(chunk)])
   else:
    kH=hC[len(chunk):len(chunk)+1]
   me.append(kH+enc)
 s9=b"".join(gW);encoded_chars=len(s9)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 rL=container_mode in("no_header_end","header_end_excluded")
 mD=b""if rL else kC;mE=b""if rL else end_line
 body=b"".join(line+eol for line in me)
 text=mD+body+zero_line+mE
 split={"header":0 if rL else 8*len(kD),"header_lf":0 if
  rL else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*ni,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*ni,"zero_line":8*len(zero_line),
  "end_line":0 if rL else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i9=data_bits;kB=total-i9;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rL:
   if not raw.startswith(kC):
    ok=False
   raw=raw[len(kC):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  i8=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=p3:
    if alphabet_mode=="uue":
     length=raw[0]-32
    elif raw[0]in hC:
     length=hC.index(raw[0])
    else:
     length= -1
    s8=4*((length+2)//3)
    l0=dD(raw[1:1+s8],alphabet_mode)
    if l0 is None or length<1:
     ok=False
     break
    parts.append(l0[:length]);raw=raw[1+s8:]
   if raw!=p3:
    ok=False
   i8=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=p3:
    ok=False;fa=lines
   else:
    fa=lines[:-1]
   if len(fa)!=ni:
    ok=False
   parts=[]
   for line in fa:
    if container_mode=="length_excluded":
     l0=dD(line,alphabet_mode)
     if l0 is None:
      ok=False;l0=b""
     parts.append(l0)
    else:
     if not line:
      ok=False
      continue
     if alphabet_mode=="uue":
      length=line[0]-32
     elif line[0]in hC:
      length=hC.index(line[0])
     else:
      length= -1
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     l0=dD(line[1:],alphabet_mode)
     if l0 is None:
      ok=False;l0=b""
     parts.append(l0[:length])
   i8=b"".join(parts)
   if container_mode=="length_excluded":
    i8=i8[:data_bytes]
  if i8!=payload:
   ok=False
  fork=i8
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");go=len(sym)*8;decoded=[]
    for t in range(n):
     shift=go-wlit*(t+1)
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
 elements=[];element_bases=[];mc=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mc+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mc))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kB/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kB\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pq=((0,n,"xxe",data_mode,n,8*len(kC),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kD,member_name,int(perm),alphabet_mode,chunk_size,
  data_bytes,ni,len(kC),encoded_chars,oH,byte_pad
  ,len(text),ni,ni,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(kC),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(kD.encode()),tuple(p3),tuple(b"end"))
 fields=(("header",len(kC)),("data_bytes",data_bytes),("chunks",
  ni),("encoded_chars",encoded_chars),("length_chars",ni)
  ,("text_bytes",len(text)))
 return{"total":total,"header":kB,"preamble":kB,
  "payload":i9,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":pq,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oH,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kB,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oH,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oH,"archive_pad_bytes":oH,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(ni,encoded_chars,oH,
  zero_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode())
  ),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(kC),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kC),"main_block":len
  (kC),"file_block":len(kC),"crc32":0,
  "archive_block_bytes":len(kC)+len(zero_line)+len(end_line),
  "dir_offset":len(kC),"dir_length":ni,"offsets":(len(
  kC),),"header_bytes":kC,"xxe_text":text,"xxe_data":
  payload,"xxe_encoded":s9,"xxe_alphabet":hC}
def h9(payload,line_size,kh,container_mode):
 qR={0,10,13,61}
 if kh=="tab":
  qR=qR|{9}
 emitted=bytearray();pU=0;td=0;line_start_escapes=0
 for byte in payload:
  c=(byte+42)%256;qF=len(emitted)%line_size==0
  mU=(qF and c in(32,46)and kh!="no_line_start")
  if container_mode=="escapes_excluded":
   emitted.append(c);pU+=1
  elif c in qR or mU:
   emitted.append(61);emitted.append((c+64)%256);td+=1
   if mU and c not in qR:
    line_start_escapes+=1
  else:
   emitted.append(c);pU+=1
 return(bytes(emitted),pU,td,line_start_escapes)
def cA(emitted,container_mode):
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
def p1(seq,line_size=128,pj="primary",line_mode="crlf",
 kh="primary",header_mode="primary",container_mode="primary",
 data_mode="wlit"):
 import binascii;seq=list(seq);n=len(seq);distinct=hX(set(seq))
 v=len(distinct);index={x:i for i,x in enumerate(distinct)}
 wlit=max(1,n9(v))if v else 0
 if pj=="short":
  member_name="X.DAT"
 elif pj=="lower":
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
  pM=(data_bits+7)//8;data_bytes=dict_bytes+pM
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pM*8-data_bits)).to_bytes(pM,"big")if pM else b""
  else:
   sym=bytes(pM)
  payload=dictionary+sym;byte_pad=pM*8-data_bits
 else:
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
  kD=(f"=ybegin part=1 total=1 "f"line={line_size} size={
   data_bytes} "f"name={member_name}")
 else:
  kD=(f"=ybegin line={line_size} "f"size={data_bytes} "f"name={
   member_name}")
 ku=(f"=yend size={data_bytes} "f"crc32={crc32:08x}")
 if header_mode=="pcrc32":
  ku+=f" pcrc32={crc32:08x}"
 kC=kD.encode()+eol;kt=ku.encode()+eol
 emitted,pU,td,line_start_escapes=h9(payload,
  line_size,kh,container_mode)
 lines=[emitted[i:i+line_size]for i in range(0,len(emitted),line_size)]
 pl=len(lines)
 rL=container_mode in("no_header_footer","header_footer_excluded")
 mD=b""if rL else kC
 mE=b""if rL else kt;body=b"".join(line+eol for line in lines)
 text=mD+body+mE
 split={"header":0 if rL else 8*len(kD),"header_crlf":0 if
  rL else 8*len(eol),"unescaped_bytes":8*pU,
  "escape_introducers":8*(td-line_start_escapes),"escaped_bytes":8*(
  td-line_start_escapes),"line_start_escapes":16*line_start_escapes,
  "encoded_line_crlfs":8*len(eol)*pl,"footer":0 if rL else 8
  *len(ku),"footer_crlf":0 if rL else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i9=data_bits;kB=total-i9;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rL:
   if not raw.startswith(kC):
    ok=False
   if f"size={data_bytes}"not in kD:
    ok=False
   raw=raw[len(kC):]
   if not raw.endswith(kt):
    ok=False
   if f"crc32={crc32:08x}"not in ku:
    ok=False
   raw=raw[:len(raw)-len(kt)]if kt else raw
  if container_mode=="escapes_excluded":
   parts=[];pos=0;pz=len(emitted)
   while pz>0:
    take=min(line_size,pz);parts.append(raw[pos:pos+take]);pos+=take
    if raw[pos:pos+len(eol)]!=eol:
     ok=False
    pos+=len(eol);pz-=take
   if pos!=len(raw):
    ok=False
   iI=b"".join(parts)
  elif not eol:
   iI=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pl:
    ok=False
   iI=b"".join(rows)
  if iI!=emitted:
   ok=False
  i8=cA(iI,container_mode)
  if i8 is None:
   ok=False;i8=b""
  if i8!=payload:
   ok=False
  if binascii.crc32(i8)&0xFFFFFFFF!=crc32:
   ok=False
  fork=i8
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");go=len(sym)*8;decoded=[]
    for t in range(n):
     shift=go-wlit*(t+1)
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
 elements=[];element_bases=[];mc=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mc+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mc))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kB/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kB\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pq=((0,n,"yenc",data_mode,n,8*len(kC),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kD,member_name,line_size,kh,line_size,
  data_bytes,pl,len(kC),len(emitted),td,byte_pad,len
  (text),pU,pl,len(emitted),len(kt),len(
  kt),len(text),line_size,data_mode,len(kC),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"=ybegin"),tuple(str(
  line_size).encode()),tuple(kD.encode()),tuple(ku.
  encode()),tuple(b"=yend"))
 fields=(("header",len(kC)),("data_bytes",data_bytes),("lines",
  pl),("emitted_bytes",len(emitted)),("escape_count",td),(
  "text_bytes",len(text)))
 return{"total":total,"header":kB,"preamble":kB,
  "payload":i9,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pq,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*td,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,
  "archive_blocks":2,"fixed":kB,"covering_counts":Counter(seq),
  "covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+td,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+td,"archive_pad_bytes":td,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pl,len(emitted),td,
  line_start_escapes),"trailer_hex":(tuple(kt),tuple(member_name
  .encode())),"magic":("=ybegin",),"namesize":len(member_name),"mode":
  line_size,"header_name_padded":len(kC),"trailer_padded":0,
  "member_name":member_name,"end_magic":(0,len(member_name),0),"fields":
  fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":
  total if ok else 0,"trailing":0,"header_block":len(kC),
  "main_block":len(kC),"file_block":len(kC),"crc32":
  crc32,"archive_block_bytes":len(kC)+len(kt),
  "dir_offset":len(kC),"dir_length":pl,"offsets":(len(
  kC),),"header_bytes":kC,"yenc_text":text,"yenc_data":
  payload,"yenc_emitted":emitted,"yenc_crc32":crc32}
qe=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789+/")
qf=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789-_")
def fL(payload,alphabet_mode,i7,container_mode):
 alphabet=qf if alphabet_mode=="urlsafe"else qe;chars=[]
 for i in range(0,len(payload),3):
  group=payload[i:i+3];value=int.from_bytes(group.ljust(3,b"\x00"),"big")
  take=len(group)+1
  for shift in(18,12,6,0)[:take]:
   chars.append(alphabet[(value>>shift)&63])
 md=len(chars);nn=(-md)%4
 if i7=="none"or container_mode=="padding_excluded":
  pn=0
 else:
  pn=nn
 s9=("".join(chars)+"="*pn).encode()
 return s9,md,pn
def bZ(s9,alphabet_mode):
 alphabet=qf if alphabet_mode=="urlsafe"else qe
 try:
  text=s9.decode("ascii")
 except Exception:
  return None
 sn=text.rstrip("=");pn=len(text)-len(sn)
 if pn>2 or"="in sn:
  return None
 if pn and len(text)%4:
  return None
 if len(sn)%4==1:
  return None
 if any(c not in alphabet for c in sn):
  return None
 padded=sn+"="*((-len(sn))%4);out=bytearray()
 for i in range(0,len(padded),4):
  group=padded[i:i+4];value=0
  for c in group:
   value=(value<<6)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(3,"big");take=3-group.count("=");out+=raw[:take]
 return bytes(out)
def jW(seq,line_size=64,alphabet_mode="primary",i7=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hX(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n9(v))if v else 0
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
  pM=(data_bits+7)//8;data_bytes=dict_bytes+pM
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pM*8-data_bits)).to_bytes(pM,"big")if pM else b""
  else:
   sym=bytes(pM)
  payload=dictionary+sym;byte_pad=pM*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
  kD=(f"-----begin {member_name}-----")
  ku=(f"-----end {member_name}-----")
 else:
  kD=(f"-----BEGIN {member_name}-----")
  ku=(f"-----END {member_name}-----")
 kC=kD.encode()+eol;kt=ku.encode()+eol
 s9,md,pn=fL(payload,alphabet_mode,
  i7,container_mode)
 if line_size:
  lines=[s9[i:i+line_size]for i in range(0,len(s9),line_size)]
 else:
  lines=[s9]if s9 else[]
 pl=len(lines)
 rL=container_mode in("no_header_footer","header_footer_excluded")
 mD=b""if rL else kC
 mE=b""if rL else kt;body=b"".join(line+eol for line in lines)
 text=mD+body+mE
 split={"header":0 if rL else 8*len(kD),"header_crlf":0 if
  rL else 8*len(eol),"encoded_data_chars":8*md,
  "padding_chars":8*pn,"encoded_line_crlfs":8*len(eol)*pl,
  "footer":0 if rL else 8*len(ku),"footer_crlf":0 if
  rL else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i9=data_bits;kB=total-i9;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rL:
   if not raw.startswith(kC):
    ok=False
   raw=raw[len(kC):]
   if not raw.endswith(kt):
    ok=False
   raw=raw[:len(raw)-len(kt)]if kt else raw
  if not eol:
   iJ=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pl:
    ok=False
   iJ=b"".join(rows)
  if iJ!=s9:
   ok=False
  i8=bZ(iJ,alphabet_mode)
  if i8 is None:
   ok=False;i8=b""
  if i8!=payload:
   ok=False
  if len(i8)!=data_bytes:
   ok=False
  fork=i8
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");go=len(sym)*8;decoded=[]
    for t in range(n):
     shift=go-wlit*(t+1)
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
 elements=[];element_bases=[];mc=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mc+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mc))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kB/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kB\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pq=((0,n,"base64",data_mode,n,8*len(kC),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kD,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pl,len(kC),len(s9),pn,byte_pad,
  len(text),md,pl,len(s9),len(kt),len(
  kt),len(text),line_size,data_mode,len(kC),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kD.encode()),tuple(ku.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kC)),("data_bytes",data_bytes),("lines",
  pl),("encoded_chars",len(s9)),("padding_count",pn),(
  "text_bytes",len(text)))
 return{"total":total,"header":kB,"preamble":kB,
  "payload":i9,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pq,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pn,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kB,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pn,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pn,"archive_pad_bytes":pn,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pl,len(s9),pn,md)
  ,"trailer_hex":(tuple(kt),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kC),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kC),"main_block":len
  (kC),"file_block":len(kC),"archive_block_bytes":len(
  kC)+len(kt),"dir_offset":len(kC),
  "dir_length":pl,"offsets":(len(kC),),"header_bytes":
  kC,"base64_text":text,"base64_data":payload,"base64_encoded":
  s9}
qc=("ABCDEFGHIJKLMNOPQRSTUVWXYZ234567")
qa=("0123456789ABCDEFGHIJKLMNOPQRSTUV")
nR={0:0,1:2,2:4,3:5,4:7,5:8}
qb={0:0,2:6,4:4,5:3,7:1}
def fH(payload,alphabet_mode,i7,container_mode):
 alphabet=qa if alphabet_mode=="hex"else qc;chars=[]
 for i in range(0,len(payload),5):
  group=payload[i:i+5];value=int.from_bytes(group.ljust(5,b"\x00"),"big")
  take=nR[len(group)]
  for shift in(35,30,25,20,15,10,5,0)[:take]:
   chars.append(alphabet[(value>>shift)&31])
 md=len(chars);nn=(-md)%8
 if i7=="none"or container_mode=="padding_excluded":
  pn=0
 else:
  pn=nn
 s9=("".join(chars)+"="*pn).encode()
 return s9,md,pn
def bV(s9,alphabet_mode):
 alphabet=qa if alphabet_mode=="hex"else qc
 try:
  text=s9.decode("ascii").upper()
 except Exception:
  return None
 sn=text.rstrip("=");pn=len(text)-len(sn)
 if"="in sn:
  return None
 rem=len(sn)%8
 if rem not in qb:
  return None
 if pn and(len(text)%8 or pn!=qb[rem]):
  return None
 if any(c not in alphabet for c in sn):
  return None
 padded=sn+"="*((-len(sn))%8);out=bytearray()
 for i in range(0,len(padded),8):
  group=padded[i:i+8];value=0
  for c in group:
   value=(value<<5)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(5,"big");take=(8-group.count("="))*5//8;out+=raw[:take]
 return bytes(out)
def jS(seq,line_size=64,alphabet_mode="primary",i7=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hX(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n9(v))if v else 0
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
  pM=(data_bits+7)//8;data_bytes=dict_bytes+pM
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pM*8-data_bits)).to_bytes(pM,"big")if pM else b""
  else:
   sym=bytes(pM)
  payload=dictionary+sym;byte_pad=pM*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
  kD=(f"-----begin {member_name}-----")
  ku=(f"-----end {member_name}-----")
 else:
  kD=(f"-----BEGIN {member_name}-----")
  ku=(f"-----END {member_name}-----")
 kC=kD.encode()+eol;kt=ku.encode()+eol
 s9,md,pn=fH(payload,alphabet_mode,
  i7,container_mode)
 if label_mode=="lower_encoded":
  s9=s9.lower()
 if line_size:
  lines=[s9[i:i+line_size]for i in range(0,len(s9),line_size)]
 else:
  lines=[s9]if s9 else[]
 pl=len(lines)
 rL=container_mode in("no_header_footer","header_footer_excluded")
 mD=b""if rL else kC
 mE=b""if rL else kt;body=b"".join(line+eol for line in lines)
 text=mD+body+mE
 split={"header":0 if rL else 8*len(kD),"header_crlf":0 if
  rL else 8*len(eol),"encoded_data_chars":8*md,
  "padding_chars":8*pn,"encoded_line_crlfs":8*len(eol)*pl,
  "footer":0 if rL else 8*len(ku),"footer_crlf":0 if
  rL else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i9=data_bits;kB=total-i9;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rL:
   if not raw.startswith(kC):
    ok=False
   raw=raw[len(kC):]
   if not raw.endswith(kt):
    ok=False
   raw=raw[:len(raw)-len(kt)]if kt else raw
  if not eol:
   iJ=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pl:
    ok=False
   iJ=b"".join(rows)
  if iJ!=s9:
   ok=False
  i8=bV(iJ,alphabet_mode)
  if i8 is None:
   ok=False;i8=b""
  if i8!=payload:
   ok=False
  if len(i8)!=data_bytes:
   ok=False
  fork=i8
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");go=len(sym)*8;decoded=[]
    for t in range(n):
     shift=go-wlit*(t+1)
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
 elements=[];element_bases=[];mc=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mc+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mc))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kB/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kB\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pq=((0,n,"base32",data_mode,n,8*len(kC),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kD,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pl,len(kC),len(s9),pn,byte_pad,
  len(text),md,pl,len(s9),len(kt),len(
  kt),len(text),line_size,data_mode,len(kC),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kD.encode()),tuple(ku.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kC)),("data_bytes",data_bytes),("lines",
  pl),("encoded_chars",len(s9)),("padding_count",pn),(
  "text_bytes",len(text)))
 return{"total":total,"header":kB,"preamble":kB,
  "payload":i9,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pq,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pn,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kB,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pn,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pn,"archive_pad_bytes":pn,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pl,len(s9),pn,md)
  ,"trailer_hex":(tuple(kt),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kC),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kC),"main_block":len
  (kC),"file_block":len(kC),"archive_block_bytes":len(
  kC)+len(kt),"dir_offset":len(kC),
  "dir_length":pl,"offsets":(len(kC),),"header_bytes":
  kC,"base32_text":text,"base32_data":payload,"base32_encoded":
  s9}
_B16="0123456789ABCDEF"
lj="0123456789abcdef"
def fG(payload,alphabet_mode,i7,container_mode):
 pairs=[_B16[b>>4]+_B16[b&15]for b in payload]
 if alphabet_mode=="lower":
  s9="".join(p.lower()for p in pairs)
 elif alphabet_mode=="space":
  s9=" ".join(pairs)
 elif alphabet_mode=="colon":
  s9=":".join(pairs)
 elif alphabet_mode=="0x":
  s9="".join("0x"+p for p in pairs)
 else:
  s9="".join(pairs)
 raw=s9.encode()
 return raw,len(raw),0
def bU(s9,alphabet_mode):
 try:
  text=s9.decode("ascii")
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
 alphabet=lj if alphabet_mode=="lower"else _B16
 if len(text)%2:
  return None
 if any(c not in alphabet for c in text):
  return None
 return bytes(int(text[i:i+2],16)for i in range(0,len(text),2))
def jR(seq,line_size=64,alphabet_mode="primary",i7=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hX(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n9(v))if v else 0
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
  pM=(data_bits+7)//8;data_bytes=dict_bytes+pM
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pM*8-data_bits)).to_bytes(pM,"big")if pM else b""
  else:
   sym=bytes(pM)
  payload=dictionary+sym;byte_pad=pM*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
  kD=(f"-----begin {member_name}-----")
  ku=(f"-----end {member_name}-----")
 else:
  kD=(f"-----BEGIN {member_name}-----")
  ku=(f"-----END {member_name}-----")
 kC=kD.encode()+eol;kt=ku.encode()+eol
 s9,md,pn=fG(payload,alphabet_mode,
  i7,container_mode)
 if line_size:
  lines=[s9[i:i+line_size]for i in range(0,len(s9),line_size)]
 else:
  lines=[s9]if s9 else[]
 pl=len(lines)
 rL=container_mode in("no_header_footer","header_footer_excluded")
 mD=b""if rL else kC
 mE=b""if rL else kt;body=b"".join(line+eol for line in lines)
 text=mD+body+mE
 split={"header":0 if rL else 8*len(kD),"header_crlf":0 if
  rL else 8*len(eol),"encoded_data_chars":8*md,
  "padding_chars":8*pn,"encoded_line_crlfs":8*len(eol)*pl,
  "footer":0 if rL else 8*len(ku),"footer_crlf":0 if
  rL else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i9=data_bits;kB=total-i9;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rL:
   if not raw.startswith(kC):
    ok=False
   raw=raw[len(kC):]
   if not raw.endswith(kt):
    ok=False
   raw=raw[:len(raw)-len(kt)]if kt else raw
  if not eol:
   iJ=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pl:
    ok=False
   iJ=b"".join(rows)
  if iJ!=s9:
   ok=False
  i8=bU(iJ,alphabet_mode)
  if i8 is None:
   ok=False;i8=b""
  if i8!=payload:
   ok=False
  if len(i8)!=data_bytes:
   ok=False
  fork=i8
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");go=len(sym)*8;decoded=[]
    for t in range(n):
     shift=go-wlit*(t+1)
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
 elements=[];element_bases=[];mc=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mc+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mc))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kB/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kB\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pq=((0,n,"base16",data_mode,n,8*len(kC),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kD,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pl,len(kC),len(s9),pn,byte_pad,
  len(text),md,pl,len(s9),len(kt),len(
  kt),len(text),line_size,data_mode,len(kC),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kD.encode()),tuple(ku.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kC)),("data_bytes",data_bytes),("lines",
  pl),("encoded_chars",len(s9)),("padding_count",pn),(
  "text_bytes",len(text)))
 return{"total":total,"header":kB,"preamble":kB,
  "payload":i9,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pq,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pn,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kB,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pn,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pn,"archive_pad_bytes":pn,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pl,len(s9),pn,md)
  ,"trailer_hex":(tuple(kt),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kC),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kC),"main_block":len
  (kC),"file_block":len(kC),"archive_block_bytes":len(
  kC)+len(kt),"dir_offset":len(kC),
  "dir_length":pl,"offsets":(len(kC),),"header_bytes":
  kC,"base16_text":text,"base16_data":payload,"base16_encoded":
  s9}
def fN(payload,alphabet_mode):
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
def fM(payload,alphabet_mode,i7,container_mode):
 groups=fN(payload,alphabet_mode)
 if alphabet_mode=="space":
  s9=b" ".join(groups)
 else:
  s9=b"".join(groups)
 return s9,len(s9),0
def b0(s9,alphabet_mode):
 try:
  text=s9.decode("ascii")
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
   if fN(raw,"primary")[0].decode()!=group:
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
def jX(seq,line_size=64,alphabet_mode="primary",i7=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hX(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n9(v))if v else 0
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
  pM=(data_bits+7)//8;data_bytes=dict_bytes+pM
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pM*8-data_bits)).to_bytes(pM,"big")if pM else b""
  else:
   sym=bytes(pM)
  payload=dictionary+sym;byte_pad=pM*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
  kD=(f"-----begin {member_name}-----")
  ku=(f"-----end {member_name}-----")
 else:
  kD=(f"-----BEGIN {member_name}-----")
  ku=(f"-----END {member_name}-----")
 if alphabet_mode=="adobe":
  kD="<~";ku="~>"
 kC=kD.encode()+eol;kt=ku.encode()+eol
 s9,md,pn=fM(payload,alphabet_mode,
  i7,container_mode)
 if line_size:
  lines=[s9[i:i+line_size]for i in range(0,len(s9),line_size)]
 else:
  lines=[s9]if s9 else[]
 pl=len(lines)
 rL=container_mode in("no_header_footer","header_footer_excluded")
 mD=b""if rL else kC
 mE=b""if rL else kt;body=b"".join(line+eol for line in lines)
 text=mD+body+mE
 split={"header":0 if rL else 8*len(kD),"header_crlf":0 if
  rL else 8*len(eol),"encoded_data_chars":8*md,
  "padding_chars":8*pn,"encoded_line_crlfs":8*len(eol)*pl,
  "footer":0 if rL else 8*len(ku),"footer_crlf":0 if
  rL else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i9=data_bits;kB=total-i9;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rL:
   if not raw.startswith(kC):
    ok=False
   raw=raw[len(kC):]
   if not raw.endswith(kt):
    ok=False
   raw=raw[:len(raw)-len(kt)]if kt else raw
  if not eol:
   iJ=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pl:
    ok=False
   iJ=b"".join(rows)
  if iJ!=s9:
   ok=False
  i8=b0(iJ,alphabet_mode)
  if i8 is None:
   ok=False;i8=b""
  if i8!=payload:
   ok=False
  if len(i8)!=data_bytes:
   ok=False
  fork=i8
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");go=len(sym)*8;decoded=[]
    for t in range(n):
     shift=go-wlit*(t+1)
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
 elements=[];element_bases=[];mc=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mc+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mc))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kB/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kB\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pq=((0,n,"base85",data_mode,n,8*len(kC),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kD,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pl,len(kC),len(s9),pn,byte_pad,
  len(text),md,pl,len(s9),len(kt),len(
  kt),len(text),line_size,data_mode,len(kC),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kD.encode()),tuple(ku.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kC)),("data_bytes",data_bytes),("lines",
  pl),("encoded_chars",len(s9)),("padding_count",pn),(
  "text_bytes",len(text)))
 return{"total":total,"header":kB,"preamble":kB,
  "payload":i9,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pq,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pn,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kB,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pn,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pn,"archive_pad_bytes":pn,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pl,len(s9),pn,md)
  ,"trailer_hex":(tuple(kt),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kC),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kC),"main_block":len
  (kC),"file_block":len(kC),"archive_block_bytes":len(
  kC)+len(kt),"dir_offset":len(kC),
  "dir_length":pl,"offsets":(len(kC),),"header_bytes":
  kC,"base85_text":text,"base85_data":payload,"base85_encoded":
  s9}
qd=("123456789ABCDEFGHJKLMNPQRSTUVWXYZ""abcdefghijkmnopqrstuvwxyz")
ju=("123456789abcdefghijkmnopqrstuvwxyz"
 "ABCDEFGHJKLMNPQRSTUVWXYZ")
jv=("rpshnaf39wBUDNEGHJKLM4PQRST7VWXYZ2bcde"
 "Cg65jkm8oFqi1tuvAxyz")
def d7(alphabet_mode):
 if alphabet_mode=="flickr":
  return ju
 if alphabet_mode=="ripple":
  return jv
 return qd
def fJ(payload,alphabet_mode,i7,container_mode):
 alpha=d7(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,58);digits.append(alpha[rem])
 k6="".join(reversed(digits));s9=alpha[0]*zeros+k6
 if alphabet_mode=="space":
  groups=[s9[i:i+8]for i in range(0,len(s9),8)];s9=" ".join(groups)
 raw=s9.encode()
 return raw,len(raw)-zeros,zeros
def bX(s9,alphabet_mode):
 try:
  text=s9.decode("ascii")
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
 alpha=d7(alphabet_mode)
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
def jU(seq,line_size=64,alphabet_mode="primary",i7=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hX(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n9(v))if v else 0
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
  pM=(data_bits+7)//8;data_bytes=dict_bytes+pM
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pM*8-data_bits)).to_bytes(pM,"big")if pM else b""
  else:
   sym=bytes(pM)
  payload=dictionary+sym;byte_pad=pM*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
  kD=(f"-----begin {member_name}-----")
  ku=(f"-----end {member_name}-----")
 else:
  kD=(f"-----BEGIN {member_name}-----")
  ku=(f"-----END {member_name}-----")
 kC=kD.encode()+eol;kt=ku.encode()+eol
 s9,md,pn=fJ(payload,alphabet_mode,
  i7,container_mode)
 if line_size:
  lines=[s9[i:i+line_size]for i in range(0,len(s9),line_size)]
 else:
  lines=[s9]if s9 else[]
 pl=len(lines)
 rL=container_mode in("no_header_footer","header_footer_excluded")
 mD=b""if rL else kC
 mE=b""if rL else kt;body=b"".join(line+eol for line in lines)
 text=mD+body+mE
 split={"header":0 if rL else 8*len(kD),"header_crlf":0 if
  rL else 8*len(eol),"encoded_data_chars":8*md,
  "padding_chars":8*pn,"encoded_line_crlfs":8*len(eol)*pl,
  "footer":0 if rL else 8*len(ku),"footer_crlf":0 if
  rL else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i9=data_bits;kB=total-i9;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rL:
   if not raw.startswith(kC):
    ok=False
   raw=raw[len(kC):]
   if not raw.endswith(kt):
    ok=False
   raw=raw[:len(raw)-len(kt)]if kt else raw
  if not eol:
   iJ=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pl:
    ok=False
   iJ=b"".join(rows)
  if iJ!=s9:
   ok=False
  i8=bX(iJ,alphabet_mode)
  if i8 is None:
   ok=False;i8=b""
  if i8!=payload:
   ok=False
  if len(i8)!=data_bytes:
   ok=False
  fork=i8
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");go=len(sym)*8;decoded=[]
    for t in range(n):
     shift=go-wlit*(t+1)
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
 elements=[];element_bases=[];mc=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mc+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mc))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kB/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kB\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pq=((0,n,"base58",data_mode,n,8*len(kC),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kD,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pl,len(kC),len(s9),pn,byte_pad,
  len(text),md,pl,len(s9),len(kt),len(
  kt),len(text),line_size,data_mode,len(kC),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kD.encode()),tuple(ku.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kC)),("data_bytes",data_bytes),("lines",
  pl),("encoded_chars",len(s9)),("padding_count",pn),(
  "text_bytes",len(text)))
 return{"total":total,"header":kB,"preamble":kB,
  "payload":i9,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pq,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pn,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kB,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pn,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pn,"archive_pad_bytes":pn,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pl,len(s9),pn,md)
  ,"trailer_hex":(tuple(kt),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kC),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kC),"main_block":len
  (kC),"file_block":len(kC),"archive_block_bytes":len(
  kC)+len(kt),"dir_offset":len(kC),
  "dir_length":pl,"offsets":(len(kC),),"header_bytes":
  kC,"base58_text":text,"base58_data":payload,"base58_encoded":
  s9}
hE=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz")
lq=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789")
lm=("abcdefghijklmnopqrstuvwxyz"
 "ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789")
def d8(alphabet_mode):
 if alphabet_mode=="upper":
  return lq
 if alphabet_mode=="lower":
  return lm
 return hE
def fK(payload,alphabet_mode,i7,container_mode):
 alpha=d8(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,62);digits.append(alpha[rem])
 k6="".join(reversed(digits));s9=alpha[0]*zeros+k6
 if alphabet_mode=="space":
  groups=[s9[i:i+8]for i in range(0,len(s9),8)];s9=" ".join(groups)
 raw=s9.encode()
 return raw,len(raw)-zeros,zeros
def bY(s9,alphabet_mode):
 try:
  text=s9.decode("ascii")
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
 alpha=d8(alphabet_mode)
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
def jV(seq,line_size=64,alphabet_mode="primary",i7=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hX(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n9(v))if v else 0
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
  pM=(data_bits+7)//8;data_bytes=dict_bytes+pM
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pM*8-data_bits)).to_bytes(pM,"big")if pM else b""
  else:
   sym=bytes(pM)
  payload=dictionary+sym;byte_pad=pM*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
  kD=(f"-----begin {member_name}-----")
  ku=(f"-----end {member_name}-----")
 else:
  kD=(f"-----BEGIN {member_name}-----")
  ku=(f"-----END {member_name}-----")
 kC=kD.encode()+eol;kt=ku.encode()+eol
 s9,md,pn=fK(payload,alphabet_mode,
  i7,container_mode)
 if line_size:
  lines=[s9[i:i+line_size]for i in range(0,len(s9),line_size)]
 else:
  lines=[s9]if s9 else[]
 pl=len(lines)
 rL=container_mode in("no_header_footer","header_footer_excluded")
 mD=b""if rL else kC
 mE=b""if rL else kt;body=b"".join(line+eol for line in lines)
 text=mD+body+mE
 split={"header":0 if rL else 8*len(kD),"header_crlf":0 if
  rL else 8*len(eol),"encoded_data_chars":8*md,
  "padding_chars":8*pn,"encoded_line_crlfs":8*len(eol)*pl,
  "footer":0 if rL else 8*len(ku),"footer_crlf":0 if
  rL else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i9=data_bits;kB=total-i9;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rL:
   if not raw.startswith(kC):
    ok=False
   raw=raw[len(kC):]
   if not raw.endswith(kt):
    ok=False
   raw=raw[:len(raw)-len(kt)]if kt else raw
  if not eol:
   iJ=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pl:
    ok=False
   iJ=b"".join(rows)
  if iJ!=s9:
   ok=False
  i8=bY(iJ,alphabet_mode)
  if i8 is None:
   ok=False;i8=b""
  if i8!=payload:
   ok=False
  if len(i8)!=data_bytes:
   ok=False
  fork=i8
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");go=len(sym)*8;decoded=[]
    for t in range(n):
     shift=go-wlit*(t+1)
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
 elements=[];element_bases=[];mc=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mc+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mc))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kB/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kB\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pq=((0,n,"base62",data_mode,n,8*len(kC),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kD,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pl,len(kC),len(s9),pn,byte_pad,
  len(text),md,pl,len(s9),len(kt),len(
  kt),len(text),line_size,data_mode,len(kC),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kD.encode()),tuple(ku.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kC)),("data_bytes",data_bytes),("lines",
  pl),("encoded_chars",len(s9)),("padding_count",pn),(
  "text_bytes",len(text)))
 return{"total":total,"header":kB,"preamble":kB,
  "payload":i9,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pq,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pn,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kB,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pn,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pn,"archive_pad_bytes":pn,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pl,len(s9),pn,md)
  ,"trailer_hex":(tuple(kt),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kC),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kC),"main_block":len
  (kC),"file_block":len(kC),"archive_block_bytes":len(
  kC)+len(kt),"dir_offset":len(kC),
  "dir_length":pl,"offsets":(len(kC),),"header_bytes":
  kC,"base62_text":text,"base62_data":payload,"base62_encoded":
  s9}
lk=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"" $%*+-./:")
def fI(payload,alphabet_mode,i7,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 chars=[];i=0
 while i+1<len(data):
  value=data[i]*256+data[i+1];digits=[value%45,(value//45)%45,value//2025]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(lk[d]for d in digits);i+=2
 mF=len(chars);jh=0
 if i<len(data):
  digits=[data[i]%45,data[i]//45]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(lk[d]for d in digits);jh=2
 s9="".join(chars)
 if alphabet_mode=="space":
  groups=[s9[j:j+8]for j in range(0,len(s9),8)];s9=" ".join(groups)
  if groups:
   mF+=len(groups)-1
 raw=s9.encode()
 return raw,mF,jh
def bW(s9,alphabet_mode):
 try:
  text=s9.decode("ascii")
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
 if any(c not in lk for c in text):
  return None
 if len(text)%3==1:
  return None
 idx=[lk.index(c)for c in text];raw=bytearray()
 ra=len(idx)-(2 if len(idx)%3==2 else 0)
 for j in range(0,ra,3):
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
def jT(seq,line_size=64,alphabet_mode="primary",i7=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hX(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n9(v))if v else 0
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
  pM=(data_bits+7)//8;data_bytes=dict_bytes+pM
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pM*8-data_bits)).to_bytes(pM,"big")if pM else b""
  else:
   sym=bytes(pM)
  payload=dictionary+sym;byte_pad=pM*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
  kD=(f"-----begin {member_name}-----")
  ku=(f"-----end {member_name}-----")
 else:
  kD=(f"-----BEGIN {member_name}-----")
  ku=(f"-----END {member_name}-----")
 kC=kD.encode()+eol;kt=ku.encode()+eol
 s9,md,pn=fI(payload,alphabet_mode,
  i7,container_mode)
 if line_size:
  lines=[s9[i:i+line_size]for i in range(0,len(s9),line_size)]
 else:
  lines=[s9]if s9 else[]
 pl=len(lines)
 rL=container_mode in("no_header_footer","header_footer_excluded")
 mD=b""if rL else kC
 mE=b""if rL else kt;body=b"".join(line+eol for line in lines)
 text=mD+body+mE
 split={"header":0 if rL else 8*len(kD),"header_crlf":0 if
  rL else 8*len(eol),"full_pair_chars":8*md,
  "final_single_byte_chars":8*pn,"encoded_line_crlfs":8*len(eol)*
  pl,"footer":0 if rL else 8*len(ku),"footer_crlf":
  0 if rL else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i9=data_bits;kB=total-i9;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rL:
   if not raw.startswith(kC):
    ok=False
   raw=raw[len(kC):]
   if not raw.endswith(kt):
    ok=False
   raw=raw[:len(raw)-len(kt)]if kt else raw
  if not eol:
   iJ=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pl:
    ok=False
   iJ=b"".join(rows)
  if iJ!=s9:
   ok=False
  i8=bW(iJ,alphabet_mode)
  if i8 is None:
   ok=False;i8=b""
  if i8!=payload:
   ok=False
  if len(i8)!=data_bytes:
   ok=False
  fork=i8
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");go=len(sym)*8;decoded=[]
    for t in range(n):
     shift=go-wlit*(t+1)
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
 elements=[];element_bases=[];mc=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mc+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mc))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kB/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kB\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pq=((0,n,"base45",data_mode,n,8*len(kC),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kD,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pl,len(kC),len(s9),pn,byte_pad,
  len(text),md,pl,s9.count(b" "),len(kt),len
  (kt),len(text),line_size,data_mode,len(kC),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kD.encode()),tuple(ku.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kC)),("data_bytes",data_bytes),("lines",
  pl),("encoded_chars",len(s9)),("final_single_byte_chars",
  pn),("space_chars",s9.count(b" ")),("text_bytes",len(text))
  )
 return{"total":total,"header":kB,"preamble":kB,
  "payload":i9,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pq,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pn,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kB,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pn,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pn,"archive_pad_bytes":pn,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pl,len(s9),pn,md)
  ,"trailer_hex":(tuple(kt),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kC),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kC),"main_block":len
  (kC),"file_block":len(kC),"archive_block_bytes":len(
  kC)+len(kt),"dir_offset":len(kC),
  "dir_length":pl,"offsets":(len(kC),),"header_bytes":
  kC,"base45_text":text,"space_chars":s9.count(b" "),
  "base45_data":payload,"base45_encoded":s9}
lv=("0123456789abcdefghijklmnopqrstu"
 "vwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ"".-:+=^!/*?&<>()[]{}@%$#")
def jL(payload,alphabet_mode,i7,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 pn=(-len(data))%4;padded=data+bytes(pn);chars=[]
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
  chars.extend(lv[d]for d in digits)
 s9="".join(chars)
 if alphabet_mode=="space":
  groups=[s9[j:j+8]for j in range(0,len(s9),8)];s9=" ".join(groups)
 raw=s9.encode()
 return raw,len(raw),pn
def cQ(s9,alphabet_mode):
 try:
  text=s9.decode("ascii")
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
 if any(c not in lv for c in text):
  return None
 if len(text)%5!=0:
  return None
 idx=[lv.index(c)for c in text];raw=bytearray()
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
def sE(seq,line_size=64,alphabet_mode="primary",i7=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hX(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n9(v))if v else 0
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
  pM=(data_bits+7)//8;data_bytes=dict_bytes+pM
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pM*8-data_bits)).to_bytes(pM,"big")if pM else b""
  else:
   sym=bytes(pM)
  payload=dictionary+sym;byte_pad=pM*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
  kD=(f"-----begin {member_name}-----")
  ku=(f"-----end {member_name}-----")
 else:
  kD=(f"-----BEGIN {member_name}-----")
  ku=(f"-----END {member_name}-----")
 kC=kD.encode()+eol;kt=ku.encode()+eol
 s9,md,pn=jL(payload,alphabet_mode,
  i7,container_mode)
 if line_size:
  lines=[s9[i:i+line_size]for i in range(0,len(s9),line_size)]
 else:
  lines=[s9]if s9 else[]
 pl=len(lines)
 rL=container_mode in("no_header_footer","header_footer_excluded")
 mD=b""if rL else kC
 mE=b""if rL else kt;body=b"".join(line+eol for line in lines)
 text=mD+body+mE
 split={"header":0 if rL else 8*len(kD),"header_crlf":0 if
  rL else 8*len(eol),"encoded_chars":8*md,
  "encoded_line_crlfs":8*len(eol)*pl,"footer":0 if rL else 8
  *len(ku),"footer_crlf":0 if rL else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i9=data_bits;kB=total-i9;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rL:
   if not raw.startswith(kC):
    ok=False
   raw=raw[len(kC):]
   if not raw.endswith(kt):
    ok=False
   raw=raw[:len(raw)-len(kt)]if kt else raw
  if not eol:
   iJ=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pl:
    ok=False
   iJ=b"".join(rows)
  if iJ!=s9:
   ok=False
  i8=cQ(iJ,alphabet_mode)
  if i8 is None:
   ok=False;i8=b""
  mo=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(i8)<mo:
   ok=False
  if any(i8[mo:]):
   ok=False
  i8=i8[:mo]
  if alphabet_mode=="check":
   if len(i8)<4:
    ok=False;i8=b""
   else:
    body,chk=(i8[:-4],i8[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    i8=body
  if i8!=payload:
   ok=False
  if len(i8)!=data_bytes:
   ok=False
  fork=i8
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");go=len(sym)*8;decoded=[]
    for t in range(n):
     shift=go-wlit*(t+1)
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
 elements=[];element_bases=[];mc=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mc+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mc))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kB/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kB\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pq=((0,n,"z85",data_mode,n,8*len(kC),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kD,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pl,len(kC),len(s9),pn,byte_pad,
  len(text),md,pl,s9.count(b" "),len(kt),len
  (kt),len(text),line_size,data_mode,len(kC),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kD.encode()),tuple(ku.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kC)),("data_bytes",data_bytes),("lines",
  pl),("encoded_chars",len(s9)),("zero_pad_bytes",pn),
  ("space_chars",s9.count(b" ")),("text_bytes",len(text)))
 return{"total":total,"header":kB,"preamble":kB,
  "payload":i9,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pq,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pn,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kB,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pn,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pn,"archive_pad_bytes":pn,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pl,len(s9),pn,md)
  ,"trailer_hex":(tuple(kt),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kC),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kC),"main_block":len
  (kC),"file_block":len(kC),"archive_block_bytes":len(
  kC)+len(kt),"dir_offset":len(kC),
  "dir_length":pl,"offsets":(len(kC),),"header_bytes":
  kC,"z85_text":text,"space_chars":s9.count(b" "),
  "z85_data":payload,"z85_encoded":s9}
gv=("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789!#$%&()*+,./:;<=>?""@[]^_`{|}~\"")
def gy(mode):
 if mode=="rev_alpha":
  return gv[::-1]
 return gv
def cZ(data,mode):
 alpha=gy(mode);b=0;n=0;c13=0;c14=0;pairs=0;chars=[]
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
def fO(payload,alphabet_mode,i7,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 s9,stats=cZ(data,alphabet_mode)
 if alphabet_mode=="space":
  groups=[s9[j:j+8]for j in range(0,len(s9),8)];s9=" ".join(groups)
 raw=s9.encode()
 return raw,len(raw),stats
def b1(s9,alphabet_mode):
 try:
  text=s9.decode("ascii")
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
 alpha=gy(alphabet_mode)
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
 back=bytes(raw);again,_stats=cZ(back,alphabet_mode)
 if again!=text:
  return None
 return back
def jY(seq,line_size=64,alphabet_mode="primary",i7=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hX(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n9(v))if v else 0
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
  pM=(data_bits+7)//8;data_bytes=dict_bytes+pM
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pM*8-data_bits)).to_bytes(pM,"big")if pM else b""
  else:
   sym=bytes(pM)
  payload=dictionary+sym;byte_pad=pM*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
  kD=(f"-----begin {member_name}-----")
  ku=(f"-----end {member_name}-----")
 else:
  kD=(f"-----BEGIN {member_name}-----")
  ku=(f"-----END {member_name}-----")
 kC=kD.encode()+eol;kt=ku.encode()+eol
 s9,md,stats=fO(payload,alphabet_mode,
  i7,container_mode)
 (sR,sS,pair_count,final_n,final_b,pn)=stats
 if line_size:
  lines=[s9[i:i+line_size]for i in range(0,len(s9),line_size)]
 else:
  lines=[s9]if s9 else[]
 pl=len(lines)
 rL=container_mode in("no_header_footer","header_footer_excluded")
 mD=b""if rL else kC
 mE=b""if rL else kt;body=b"".join(line+eol for line in lines)
 text=mD+body+mE
 split={"header":0 if rL else 8*len(kD),"header_crlf":0 if
  rL else 8*len(eol),"encoded_chars":8*md,
  "encoded_line_crlfs":8*len(eol)*pl,"footer":0 if rL else 8
  *len(ku),"footer_crlf":0 if rL else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i9=data_bits;kB=total-i9;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rL:
   if not raw.startswith(kC):
    ok=False
   raw=raw[len(kC):]
   if not raw.endswith(kt):
    ok=False
   raw=raw[:len(raw)-len(kt)]if kt else raw
  if not eol:
   iJ=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pl:
    ok=False
   iJ=b"".join(rows)
  if iJ!=s9:
   ok=False
  i8=b1(iJ,alphabet_mode)
  if i8 is None:
   ok=False;i8=b""
  mo=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(i8)!=mo:
   ok=False
  if alphabet_mode=="check":
   if len(i8)<4:
    ok=False;i8=b""
   else:
    body,chk=(i8[:-4],i8[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    i8=body
  if i8!=payload:
   ok=False
  if len(i8)!=data_bytes:
   ok=False
  fork=i8
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");go=len(sym)*8;decoded=[]
    for t in range(n):
     shift=go-wlit*(t+1)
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
 elements=[];element_bases=[];mc=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mc+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mc))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kB/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kB\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pq=((0,n,"base91",data_mode,n,8*len(kC),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kD,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pl,len(kC),len(s9),pn,byte_pad,
  len(text),md,pl,s9.count(b" "),len(kt),len
  (kt),len(text),line_size,data_mode,len(kC),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kD.encode()),tuple(ku.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kC)),("data_bytes",data_bytes),("lines",
  pl),("encoded_chars",len(s9)),("final_flush_chars",
  pn),("space_chars",s9.count(b" ")),("text_bytes",len(text))
  ,("chunk13_count",sR),("chunk14_count",sS),("pair_count",
  pair_count),("final_n",final_n),("final_b",final_b))
 return{"total":total,"header":kB,"preamble":kB,
  "payload":i9,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pq,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pn,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kB,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pn,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pn,"archive_pad_bytes":pn,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pl,len(s9),pn,md)
  ,"trailer_hex":(tuple(kt),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kC),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kC),"main_block":len
  (kC),"file_block":len(kC),"archive_block_bytes":len(
  kC)+len(kt),"dir_offset":len(kC),
  "dir_length":pl,"offsets":(len(kC),),"header_bytes":
  kC,"base91_text":text,"space_chars":s9.count(b" "),
  "base91_data":payload,"base91_encoded":s9}
def jH(data,i,cur,limit,mode):
 b=data[i]
 if b in(32,9):
  if mode=="escape_ws"or i==len(data)-1:
   return 3
  nxt=jH(data,i+1,cur+1,limit,mode)
  return 3 if cur+1+nxt>limit else 1
 if(33<=b<=60 or 62<=b<=126)and not(mode=="escape_dot_dash"and b in(46,45
  )):
  return 1
 return 3
def nX(data,i,cur,limit,mode):
 b=data[i];ln=jH(data,i,cur,limit,mode)
 if ln==1:
  kind="litws"if b in(32,9)else"literal"
  return bytes([b]),kind
 fmt="=%02x"if mode=="lower_hex"else"=%02X";kind="escws"if b in(32,9)else"escaped"
 return(fmt%b).encode(),kind
def fX(data,mode,line_size,eol):
 limit=line_size-1 if line_size else 10**9;lines=[];cur=bytearray()
 counts={"literal":0,"escaped":0,"litws":0,"escws":0}
 for i in range(len(data)):
  while True:
   tok,kind=nX(data,i,len(cur),limit,mode)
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
def lK(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return fX(data,alphabet_mode,line_size,eol)
def eV(body,mode,line_size,eol,oV):
 if not body:
  return b""if not oV else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(oV):
   return None
  qO=[]
  for j,row in enumerate(rows):
   if line_size and len(row)>line_size:
    return None
   if j<len(rows)-1:
    if not row.endswith(b"="):
     return None
    sW=row[:-1]
   else:
    sW=row
   if sW[-1:]in(b" ",b"\t"):
    return None
   qO.append(sW)
 else:
  qO=[];pos=0
  for j,ln in enumerate(oV):
   sW=body[pos:pos+ln]
   if len(sW)!=ln:
    return None
   pos+=ln
   if j<len(oV)-1:
    if body[pos:pos+1]!=b"=":
     return None
    pos+=1
   if sW[-1:]in(b" ",b"\t"):
    return None
   qO.append(sW)
  if pos!=len(body):
   return None
 if[len(c)for c in qO]!=oV:
  return None
 text=b"".join(qO)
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
 back=bytes(out);again,_c,_s,_l=fX(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def tQ(seq,line_size=76,alphabet_mode="primary",i7=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hX(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n9(v))if v else 0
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
  pM=(data_bits+7)//8;data_bytes=dict_bytes+pM
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pM*8-data_bits)).to_bytes(pM,"big")if pM else b""
  else:
   sym=bytes(pM)
  payload=dictionary+sym;byte_pad=pM*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
  kD=(f"-----begin {member_name}-----")
  ku=(f"-----end {member_name}-----")
 else:
  kD=(f"-----BEGIN {member_name}-----")
  ku=(f"-----END {member_name}-----")
 kC=kD.encode()+eol;kt=ku.encode()+eol
 s9,md,stats,lines=lK(payload,alphabet_mode,
  line_size,eol)
 (oX,oB,kJ,ki,pn,lA,
  max_line_len,mean_line_len)=stats
 pl=len(lines)
 rL=container_mode in("no_header_footer","header_footer_excluded")
 mD=b""if rL else kC
 mE=b""if rL else kt;body=s9+(eol if lines else b"")
 text=mD+body+mE
 split={"header":0 if rL else 8*len(kD),"header_crlf":0 if
  rL else 8*len(eol),"literal_chars":8*oX,"escaped_triplets"
  :24*oB,"literal_space_tab":8*kJ,"escaped_space_tab":24*
  ki,"soft_breaks":8*pn,"soft_break_crlfs":8*len(eol)*
  pn,"final_crlf":8*len(eol)if lines else 0,"footer":0 if rL
  else 8*len(ku),"footer_crlf":0 if rL else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i9=data_bits;kB=total-i9;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rL:
   if not raw.startswith(kC):
    ok=False
   raw=raw[len(kC):]
   if not raw.endswith(kt):
    ok=False
   raw=raw[:len(raw)-len(kt)]if kt else raw
  iJ=raw
  if iJ!=body:
   ok=False
  i8=eV(iJ,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if i8 is None:
   ok=False;i8=b""
  mo=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(i8)!=mo:
   ok=False
  if alphabet_mode=="check":
   if len(i8)<4:
    ok=False;i8=b""
   else:
    body,chk=(i8[:-4],i8[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    i8=body
  if i8!=payload:
   ok=False
  if len(i8)!=data_bytes:
   ok=False
  fork=i8
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");go=len(sym)*8;decoded=[]
    for t in range(n):
     shift=go-wlit*(t+1)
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
 elements=[];element_bases=[];mc=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mc+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mc))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kB/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kB\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pq=((0,n,"qp",data_mode,n,8*len(kC),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kD,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pl,len(kC),md,pn,byte_pad,len
  (text),md,pl,kJ,len(kt),len(
  kt),len(text),line_size,data_mode,len(kC),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kD.encode()),tuple(ku.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kC)),("data_bytes",data_bytes),("lines",
  pl),("encoded_chars",md),("soft_breaks",pn),(
  "literal_space_tab",kJ),("text_bytes",len(text)),(
  "literal_count",oX),("escaped_count",oB),(
  "escaped_space_tab",ki),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":kB,"preamble":kB,
  "payload":i9,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pq,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pn,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kB,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pn,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pn,"archive_pad_bytes":pn,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pl,md,pn,md),
  "trailer_hex":(tuple(kt),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kC),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kC),"main_block":len
  (kC),"file_block":len(kC),"archive_block_bytes":len(
  kC)+len(kt),"dir_offset":len(kC),
  "dir_length":pl,"offsets":(len(kC),),"header_bytes":
  kC,"qp_text":text,"space_chars":kJ,"qp_data":payload,
  "qp_encoded":s9}
lt=set(b"ABCDEFGHIJKLMNOPQRSTUVWXYZ"b"abcdefghijklmnopqrstuvwxyz"
 b"0123456789-._~")
qg=set(b"!$&'()*+,;=")
def hS(byte,mode):
 if mode=="escape_tilde"and byte==126:
  return False
 if byte in lt:
  return True
 if mode=="subdelims"and byte in qg:
  return True
 if mode=="path"and byte in(47,58):
  return True
 return False
def lJ(byte,mode):
 if mode=="form_plus"and byte==32:
  return b"+","plus"
 if hS(byte,mode):
  return bytes([byte]),"literal"
 fmt="%%%02x"if mode=="lower_hex"else"%%%02X"
 return(fmt%byte).encode(),"escaped"
def eU(data,mode,line_size,eol):
 lines=[];cur=bytearray();counts={"literal":0,"escaped":0,"space":0,"plus":0}
 for byte in data:
  tok,kind=lJ(byte,mode)
  if line_size and cur and len(cur)+len(tok)>line_size:
   lines.append(bytes(cur));cur=bytearray()
  cur+=tok;counts[kind]+=1
  if kind=="plus":
   counts["literal"]+=1
  if byte==32:
   counts["space"]+=1
 if cur:
  lines.append(bytes(cur))
 pn=len(lines)-1 if lines else 0;body=eol.join(lines)
 encoded_chars=sum(len(r)for r in lines);phys=[len(r)for r in lines]
 stats=(counts["literal"],counts["escaped"],counts["space"],counts["plus"
  ],pn,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def jG(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return eU(data,alphabet_mode,line_size,eol)
def ef(body,mode,line_size,eol,oV):
 if not body:
  return b""if not oV else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(oV):
   return None
  qO=rows
 else:
  qO=[];pos=0
  for ln in oV:
   sW=body[pos:pos+ln]
   if len(sW)!=ln:
    return None
   pos+=ln;qO.append(sW)
  if pos!=len(body):
   return None
 if[len(c)for c in qO]!=oV:
  return None
 for row in qO:
  if line_size and len(row)>line_size:
   return None
  if row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qO)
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
  elif hS(c,mode):
   out.append(c);i+=1
  else:
   return None
 back=bytes(out);again,_c,_s,_l=eU(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def rX(seq,line_size=64,alphabet_mode="primary",i7=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hX(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n9(v))if v else 0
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
  pM=(data_bits+7)//8;data_bytes=dict_bytes+pM
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pM*8-data_bits)).to_bytes(pM,"big")if pM else b""
  else:
   sym=bytes(pM)
  payload=dictionary+sym;byte_pad=pM*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
  kD=(f"-----begin {member_name}-----")
  ku=(f"-----end {member_name}-----")
 else:
  kD=(f"-----BEGIN {member_name}-----")
  ku=(f"-----END {member_name}-----")
 kC=kD.encode()+eol;kt=ku.encode()+eol
 s9,md,stats,lines=jG(payload,alphabet_mode,
  line_size,eol)
 (oX,oB,kJ,ki,pn,lA,
  max_line_len,mean_line_len)=stats
 pl=len(lines)
 rL=container_mode in("no_header_footer","header_footer_excluded")
 mD=b""if rL else kC
 mE=b""if rL else kt;body=s9+(eol if lines else b"")
 text=mD+body+mE
 split={"header":0 if rL else 8*len(kD),"header_crlf":0 if
  rL else 8*len(eol),"literal_chars":8*oX,"percent_triplets"
  :24*oB,"line_crlfs":8*len(eol)*pn,"final_crlf":8*len(eol)
  if lines else 0,"footer":0 if rL else 8*len(ku),
  "footer_crlf":0 if rL else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i9=data_bits;kB=total-i9;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rL:
   if not raw.startswith(kC):
    ok=False
   raw=raw[len(kC):]
   if not raw.endswith(kt):
    ok=False
   raw=raw[:len(raw)-len(kt)]if kt else raw
  iJ=raw
  if iJ!=body:
   ok=False
  i8=ef(iJ,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if i8 is None:
   ok=False;i8=b""
  mo=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(i8)!=mo:
   ok=False
  if alphabet_mode=="check":
   if len(i8)<4:
    ok=False;i8=b""
   else:
    body,chk=(i8[:-4],i8[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    i8=body
  if i8!=payload:
   ok=False
  if len(i8)!=data_bytes:
   ok=False
  fork=i8
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");go=len(sym)*8;decoded=[]
    for t in range(n):
     shift=go-wlit*(t+1)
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
 elements=[];element_bases=[];mc=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mc+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mc))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kB/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kB\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pq=((0,n,"pct",data_mode,n,8*len(kC),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kD,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pl,len(kC),md,pn,byte_pad,len
  (text),md,pl,kJ,len(kt),len(
  kt),len(text),line_size,data_mode,len(kC),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kD.encode()),tuple(ku.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kC)),("data_bytes",data_bytes),("lines",
  pl),("encoded_chars",md),("line_breaks",pn),(
  "space_count",kJ),("text_bytes",len(text)),("literal_count",
  oX),("escaped_count",oB),("plus_count",ki),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len))
 return{"total":total,"header":kB,"preamble":kB,
  "payload":i9,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pq,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pn,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kB,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pn,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pn,"archive_pad_bytes":pn,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pl,md,pn,md),
  "trailer_hex":(tuple(kt),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kC),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kC),"main_block":len
  (kC),"file_block":len(kC),"archive_block_bytes":len(
  kC)+len(kt),"dir_offset":len(kC),
  "dir_length":pl,"offsets":(len(kC),),"header_bytes":
  kC,"pct_text":text,"space_chars":kJ,"pct_data":
  payload,"pct_encoded":s9}
def hV(mode):
 if mode=="offset0200":
  return 0x200
 if mode=="basic":
  return 0
 return 0x100
def hU(data,mode):
 offset=hV(mode)
 return"".join(chr(offset+byte)for byte in data)
def fW(data,mode):
 mapped=hU(data,mode)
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
def eg(data,mode,line_size,eol):
 raw=fW(data,mode);mapped=hU(data,mode)
 basic=sum(1 for ch in mapped if ord(ch)<128);rN=len(mapped)-basic
 tk=raw.count(b"-");iL=raw.find(b"-")
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pn=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(basic,rN,tk,iL,pn,encoded_chars,max(
  phys)if phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def hT(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return eg(data,alphabet_mode,line_size,eol)
def du(body,mode,line_size,eol,oV):
 if not body:
  return b""if not oV else None
 qO=[];pos=0
 for idx,ln in enumerate(oV):
  sW=body[pos:pos+ln]
  if len(sW)!=ln:
   return None
  pos+=ln;qO.append(sW)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qO:
  if line_size and len(row)>line_size:
   return None
  if mode!="basic"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qO)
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
 offset=hV(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=eg(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def pu(seq,line_size=64,alphabet_mode="primary",i7=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hX(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n9(v))if v else 0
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
  pM=(data_bits+7)//8;data_bytes=dict_bytes+pM
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pM*8-data_bits)).to_bytes(pM,"big")if pM else b""
  else:
   sym=bytes(pM)
  payload=dictionary+sym;byte_pad=pM*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
  kD=(f"-----begin {member_name}-----")
  ku=(f"-----end {member_name}-----")
 else:
  kD=(f"-----BEGIN {member_name}-----")
  ku=(f"-----END {member_name}-----")
 kC=kD.encode()+eol;kt=ku.encode()+eol
 s9,md,stats,lines=hT(payload,alphabet_mode,
  line_size,eol)
 (oX,oB,kJ,ki,pn,lA,
  max_line_len,mean_line_len)=stats
 pl=len(lines)
 rL=container_mode in("no_header_footer","header_footer_excluded")
 mD=b""if rL else kC
 mE=b""if rL else kt;body=s9+(eol if lines else b"")
 text=mD+body+mE
 split={"header":0 if rL else 8*len(kD),"header_crlf":0 if
  rL else 8*len(eol),"punycode_body_chars":8*(md-
  kJ),"delimiter_hyphens":8*kJ,"line_crlfs":8*len(eol)*
  pn,"final_crlf":8*len(eol)if lines else 0,"footer":0 if rL
  else 8*len(ku),"footer_crlf":0 if rL else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i9=data_bits;kB=total-i9;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rL:
   if not raw.startswith(kC):
    ok=False
   raw=raw[len(kC):]
   if not raw.endswith(kt):
    ok=False
   raw=raw[:len(raw)-len(kt)]if kt else raw
  iJ=raw
  if iJ!=body:
   ok=False
  i8=du(iJ,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if i8 is None:
   ok=False;i8=b""
  mo=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(i8)!=mo:
   ok=False
  if alphabet_mode=="check":
   if len(i8)<4:
    ok=False;i8=b""
   else:
    body,chk=(i8[:-4],i8[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    i8=body
  if i8!=payload:
   ok=False
  if len(i8)!=data_bytes:
   ok=False
  fork=i8
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");go=len(sym)*8;decoded=[]
    for t in range(n):
     shift=go-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mc=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mc+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mc))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kB/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kB\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pq=((0,n,"puny",data_mode,n,8*len(kC),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kD,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pl,len(kC),md,pn,byte_pad,len
  (text),md,pl,kJ,len(kt),len(
  kt),len(text),line_size,data_mode,len(kC),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kD.encode()),tuple(ku.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kC)),("data_bytes",data_bytes),("lines",
  pl),("encoded_chars",md),("line_breaks",pn),(
  "delimiter_hyphens",kJ),("text_bytes",len(text)),(
  "basic_count",oX),("nonbasic_count",oB),(
  "first_hyphen_pos",ki),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":kB,"preamble":kB,
  "payload":i9,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pq,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pn,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kB,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pn,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pn,"archive_pad_bytes":pn,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pl,md,pn,md),
  "trailer_hex":(tuple(kt),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kC),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kC),"main_block":len
  (kC),"file_block":len(kC),"archive_block_bytes":len(
  kC)+len(kt),"dir_offset":len(kC),
  "dir_length":pl,"offsets":(len(kC),),"header_bytes":
  kC,"puny_text":text,"hyphen_chars":kJ,"puny_data":
  payload,"puny_encoded":s9}
def h8(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("basic","optional"):
  return 0
 return 0x100
def h7(data,mode):
 offset=h8(mode)
 return"".join(chr(offset+byte)for byte in data)
sJ=set("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789'(),-./:? \t\r\n")
def h4(ch,mode):
 if mode=="optional":
  return ch in sJ
 return ch.encode("utf-7")==ch.encode("ascii","ignore")and ord(ch)<128
def h6(mapped):
 import base64 as _b64;out=bytearray();i=0
 while i<len(mapped):
  ch=mapped[i]
  if ch=="+":
   out+=b"+-";i+=1
  elif ch in sJ:
   out+=ch.encode();i+=1
  else:
   j=i
   while j<len(mapped)and mapped[j]not in sJ and mapped[j]!="+":
    j+=1
   raw=mapped[i:j].encode("utf-16-be")
   out+=b"+"+_b64.b64encode(raw).rstrip(b"=")+b"-";i=j
 return bytes(out)
def f2(data,mode):
 mapped=h7(data,mode)
 if mode=="optional":
  return h6(mapped)
 raw=mapped.encode("utf-7")
 if mode=="imap":
  raw=raw.replace(b"/",b",")
 return raw
def lO(raw,mode):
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
def eo(data,mode,line_size,eol):
 raw=f2(data,mode);mapped=h7(data,mode)
 direct=sum(1 for ch in mapped if h4(ch,mode));t5=len(mapped)-direct
 starts,terms=lO(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pn=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(direct,t5,len(starts),starts[0]if starts else-1,pn,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,len(terms),tuple(starts),tuple(terms))
 return body,encoded_chars,stats,lines
def h5(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return eo(data,alphabet_mode,line_size,eol)
def dA(body,mode,line_size,eol,oV):
 if not body:
  return b""if not oV else None
 qO=[];pos=0
 for idx,ln in enumerate(oV):
  sW=body[pos:pos+ln]
  if len(sW)!=ln:
   return None
  pos+=ln;qO.append(sW)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qO:
  if line_size and len(row)>line_size:
   return None
  if mode not in("basic","optional")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qO)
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
 offset=h8(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=eo(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def pV(seq,line_size=64,alphabet_mode="primary",i7=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hX(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n9(v))if v else 0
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
  pM=(data_bits+7)//8;data_bytes=dict_bytes+pM
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pM*8-data_bits)).to_bytes(pM,"big")if pM else b""
  else:
   sym=bytes(pM)
  payload=dictionary+sym;byte_pad=pM*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
  kD=(f"-----begin {member_name}-----")
  ku=(f"-----end {member_name}-----")
 else:
  kD=(f"-----BEGIN {member_name}-----")
  ku=(f"-----END {member_name}-----")
 kC=kD.encode()+eol;kt=ku.encode()+eol
 s9,md,stats,lines=h5(payload,alphabet_mode,
  line_size,eol)
 (oX,oB,kJ,ki,pn,lA,
  max_line_len,mean_line_len,nC,pJ,ss)=stats
 pl=len(lines)
 rL=container_mode in("no_header_footer","header_footer_excluded")
 mD=b""if rL else kC
 mE=b""if rL else kt;body=s9+(eol if lines else b"")
 text=mD+body+mE
 split={"header":0 if rL else 8*len(kD),"header_crlf":0 if
  rL else 8*len(eol),"utf7_body_chars":8*(md-kJ-
  nC),"shift_starts":8*kJ,"shift_terminators":8*
  nC,"line_crlfs":8*len(eol)*pn,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if rL else 8*len(ku),
  "footer_crlf":0 if rL else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i9=data_bits;kB=total-i9;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rL:
   if not raw.startswith(kC):
    ok=False
   raw=raw[len(kC):]
   if not raw.endswith(kt):
    ok=False
   raw=raw[:len(raw)-len(kt)]if kt else raw
  iJ=raw
  if iJ!=body:
   ok=False
  i8=dA(iJ,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if i8 is None:
   ok=False;i8=b""
  mo=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(i8)!=mo:
   ok=False
  if alphabet_mode=="check":
   if len(i8)<4:
    ok=False;i8=b""
   else:
    body,chk=(i8[:-4],i8[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    i8=body
  if i8!=payload:
   ok=False
  if len(i8)!=data_bytes:
   ok=False
  fork=i8
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");go=len(sym)*8;decoded=[]
    for t in range(n):
     shift=go-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mc=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mc+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mc))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kB/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kB\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pq=((0,n,"utf7",data_mode,n,8*len(kC),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kD,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pl,len(kC),md,pn,byte_pad,len
  (text),md,pl,kJ,len(kt),len(
  kt),len(text),line_size,data_mode,len(kC),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kD.encode()),tuple(ku.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kC)),("data_bytes",data_bytes),("lines",
  pl),("encoded_chars",md),("line_breaks",pn),(
  "shift_starts",kJ),("text_bytes",len(text)),("direct_count",
  oX),("shifted_count",oB),("first_shift_pos",ki),
  ("max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "shift_terminators",nC),("shift_start_positions",pJ),(
  "shift_terminator_positions",ss))
 return{"total":total,"header":kB,"preamble":kB,
  "payload":i9,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pq,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pn,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kB,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pn,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pn,"archive_pad_bytes":pn,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pl,md,pn,md),
  "trailer_hex":(tuple(kt),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kC),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kC),"main_block":len
  (kC),"file_block":len(kC),"archive_block_bytes":len(
  kC)+len(kt),"dir_offset":len(kC),
  "dir_length":pl,"offsets":(len(kC),),"header_bytes":
  kC,"utf7_text":text,"shift_chars":kJ,"utf7_data":
  payload,"utf7_encoded":s9}
def h3(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("xesc","chrprint"):
  return 0
 return 0x100
def h0(byte,mode):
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
def f1(data,mode):
 return"".join(h0(byte,mode)for byte in data).encode("ascii")
def lN(raw,mode):
 hexset=set(b"0123456789ABCDEFabcdef");dist=[0]*16;esc=0;first= -1;oL=0;i=0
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
    oL+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 n3=raw.count(92);u_count=raw.count(117)+raw.count(85)
 if mode=="chrprint":
  u_count=esc
 elif mode in("xesc","html"):
  u_count=0
 other=len(raw)-n3-u_count-oL
 return(n3,u_count,esc,first,oL,tuple(dist),other)
def en(data,mode,line_size,eol):
 raw=f1(data,mode)
 (n3,u_count,esc,first,oL,dist,other)=lN(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pn=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(n3,u_count,esc,first,pn,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oL,
  dist,other)
 return body,encoded_chars,stats,lines
def hZ(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return en(data,alphabet_mode,line_size,eol)
def dz(body,mode,line_size,eol,oV):
 if not body:
  return b""if not oV else None
 qO=[];pos=0
 for idx,ln in enumerate(oV):
  sW=body[pos:pos+ln]
  if len(sW)!=ln:
   return None
  pos+=ln;qO.append(sW)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qO:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qO)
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
 back=bytes(out);again,_c,_s,_l=en(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def pT(seq,line_size=64,alphabet_mode="primary",i7=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hX(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n9(v))if v else 0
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
  pM=(data_bits+7)//8;data_bytes=dict_bytes+pM
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pM*8-data_bits)).to_bytes(pM,"big")if pM else b""
  else:
   sym=bytes(pM)
  payload=dictionary+sym;byte_pad=pM*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
  kD=(f"-----begin {member_name}-----")
  ku=(f"-----end {member_name}-----")
 else:
  kD=(f"-----BEGIN {member_name}-----")
  ku=(f"-----END {member_name}-----")
 kC=kD.encode()+eol;kt=ku.encode()+eol
 s9,md,stats,lines=hZ(payload,alphabet_mode,
  line_size,eol)
 (oX,oB,kJ,ki,pn,lA,
  max_line_len,mean_line_len,nC,pJ,ss)=stats
 pl=len(lines)
 rL=container_mode in("no_header_footer","header_footer_excluded")
 mD=b""if rL else kC
 mE=b""if rL else kt;body=s9+(eol if lines else b"")
 text=mD+body+mE
 split={"header":0 if rL else 8*len(kD),"header_crlf":0 if
  rL else 8*len(eol),"backslash_chars":8*oX,"u_chars":8*
  oB,"hex_digit_chars":8*nC,"other_body_chars":8*ss,
  "line_crlfs":8*len(eol)*pn,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if rL else 8*len(ku),"footer_crlf":0 if
  rL else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i9=data_bits;kB=total-i9;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rL:
   if not raw.startswith(kC):
    ok=False
   raw=raw[len(kC):]
   if not raw.endswith(kt):
    ok=False
   raw=raw[:len(raw)-len(kt)]if kt else raw
  iJ=raw
  if iJ!=body:
   ok=False
  i8=dz(iJ,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if i8 is None:
   ok=False;i8=b""
  mo=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(i8)!=mo:
   ok=False
  if alphabet_mode=="check":
   if len(i8)<4:
    ok=False;i8=b""
   else:
    body,chk=(i8[:-4],i8[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    i8=body
  if i8!=payload:
   ok=False
  if len(i8)!=data_bytes:
   ok=False
  fork=i8
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");go=len(sym)*8;decoded=[]
    for t in range(n):
     shift=go-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mc=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mc+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mc))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kB/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kB\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pq=((0,n,"uesc",data_mode,n,8*len(kC),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kD,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pl,len(kC),md,pn,byte_pad,len
  (text),md,pl,kJ,len(kt),len(
  kt),len(text),line_size,data_mode,len(kC),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kD.encode()),tuple(ku.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kC)),("data_bytes",data_bytes),("lines",
  pl),("encoded_chars",md),("line_breaks",pn),(
  "escape_count",kJ),("text_bytes",len(text)),("backslash_count"
  ,oX),("u_count",oB),("first_escape_pos",ki),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",nC),("hex_digit_distribution",pJ),(
  "other_body_chars",ss))
 return{"total":total,"header":kB,"preamble":kB,
  "payload":i9,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pq,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pn,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kB,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pn,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pn,"archive_pad_bytes":pn,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pl,md,pn,md),
  "trailer_hex":(tuple(kt),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kC),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kC),"main_block":len
  (kC),"file_block":len(kC),"archive_block_bytes":len(
  kC)+len(kt),"dir_offset":len(kC),
  "dir_length":pl,"offsets":(len(kC),),"header_bytes":
  kC,"uesc_text":text,"escape_chars":kJ,"uesc_data":
  payload,"uesc_encoded":s9}
def hM(byte,mode):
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
def fT(data,mode):
 return"".join(hM(byte,mode)for byte in data).encode("ascii")
def gE(mode):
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
def lC(raw,mode):
 dist=[0]*16;ent=0;first= -1;oL=0;amp=0;hash_count=0;x_count=0;semi=0
 pat=gE(mode);i=0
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
     oL+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-amp-hash_count-x_count-oL-semi
 return(amp,hash_count,ent,first,oL,tuple(dist),other,x_count,semi
  )
def ed(data,mode,line_size,eol):
 raw=fT(data,mode)
 (amp,hash_count,ent,first,oL,dist,other,x_count,semi)=lC(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pn=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(amp,hash_count,ent,first,pn,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oL,dist,
  other,x_count,semi)
 return body,encoded_chars,stats,lines
def hL(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return ed(data,alphabet_mode,line_size,eol)
def dr(body,mode,line_size,eol,oV):
 if not body:
  return b""if not oV else None
 qO=[];pos=0
 for idx,ln in enumerate(oV):
  sW=body[pos:pos+ln]
  if len(sW)!=ln:
   return None
  pos+=ln;qO.append(sW)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qO:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","css")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qO)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=gE(mode)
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
 back=bytes(out);again,_c,_s,_l=ed(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def oK(seq,line_size=64,alphabet_mode="primary",i7=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hX(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n9(v))if v else 0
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
  pM=(data_bits+7)//8;data_bytes=dict_bytes+pM
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pM*8-data_bits)).to_bytes(pM,"big")if pM else b""
  else:
   sym=bytes(pM)
  payload=dictionary+sym;byte_pad=pM*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
  kD=(f"-----begin {member_name}-----")
  ku=(f"-----end {member_name}-----")
 else:
  kD=(f"-----BEGIN {member_name}-----")
  ku=(f"-----END {member_name}-----")
 kC=kD.encode()+eol;kt=ku.encode()+eol
 s9,md,stats,lines=hL(payload,alphabet_mode,
  line_size,eol)
 (oX,oB,kJ,ki,pn,lA,
  max_line_len,mean_line_len,nC,pJ,ss,x_count,
  nu)=stats
 pl=len(lines)
 rL=container_mode in("no_header_footer","header_footer_excluded")
 mD=b""if rL else kC
 mE=b""if rL else kt;body=s9+(eol if lines else b"")
 text=mD+body+mE
 split={"header":0 if rL else 8*len(kD),"header_crlf":0 if
  rL else 8*len(eol),"ampersand_chars":8*oX,"hash_chars":8*
  oB,"x_chars":8*x_count,"hex_digit_chars":8*nC,
  "semicolon_chars":8*nu,"other_body_chars":8*ss,
  "line_crlfs":8*len(eol)*pn,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if rL else 8*len(ku),"footer_crlf":0 if
  rL else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i9=data_bits;kB=total-i9;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rL:
   if not raw.startswith(kC):
    ok=False
   raw=raw[len(kC):]
   if not raw.endswith(kt):
    ok=False
   raw=raw[:len(raw)-len(kt)]if kt else raw
  iJ=raw
  if iJ!=body:
   ok=False
  i8=dr(iJ,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if i8 is None:
   ok=False;i8=b""
  mo=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(i8)!=mo:
   ok=False
  if alphabet_mode=="check":
   if len(i8)<4:
    ok=False;i8=b""
   else:
    body,chk=(i8[:-4],i8[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    i8=body
  if i8!=payload:
   ok=False
  if len(i8)!=data_bytes:
   ok=False
  fork=i8
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");go=len(sym)*8;decoded=[]
    for t in range(n):
     shift=go-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mc=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mc+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mc))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kB/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kB\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pq=((0,n,"hent",data_mode,n,8*len(kC),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kD,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pl,len(kC),md,pn,byte_pad,len
  (text),md,pl,kJ,len(kt),len(
  kt),len(text),line_size,data_mode,len(kC),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kD.encode()),tuple(ku.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kC)),("data_bytes",data_bytes),("lines",
  pl),("encoded_chars",md),("line_breaks",pn),(
  "entity_count",kJ),("text_bytes",len(text)),("ampersand_count"
  ,oX),("hash_count",oB),("first_entity_pos",ki),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",nC),("hex_digit_distribution",pJ),(
  "other_body_chars",ss),("x_count",x_count),("semicolon_count",
  nu),("body_chars",md))
 return{"total":total,"header":kB,"preamble":kB,
  "payload":i9,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pq,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pn,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kB,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pn,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pn,"archive_pad_bytes":pn,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pl,md,pn,md),
  "trailer_hex":(tuple(kt),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kC),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kC),"main_block":len
  (kC),"file_block":len(kC),"archive_block_bytes":len(
  kC)+len(kt),"dir_offset":len(kC),
  "dir_length":pl,"offsets":(len(kC),),"header_bytes":
  kC,"hent_text":text,"entity_chars":kJ,"hent_data":
  payload,"hent_encoded":s9}
def jB(byte,mode):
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
def gz(data,mode):
 return"".join(jB(byte,mode)for byte in data).encode("ascii")
def hK(mode):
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
def nT(raw,mode):
 dist=[0]*16;ent=0;first= -1;oL=0;n3=0;tp=0;space=0
 pat=hK(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);n3+=token.count(92);space+=token.count(32)
   digits=m.group(1);lead=len(digits)-len(digits.lstrip(b"0"));tp+=lead
   for c in digits:
    oL+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-n3-oL-space
 return(n3,tp,ent,first,oL,tuple(dist),other,space,
  oL-tp)
def eM(data,mode,line_size,eol):
 raw=gz(data,mode)
 (n3,tp,ent,first,oL,dist,other,space,r9)=nT(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pn=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(n3,tp,ent,first,pn,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oL,
  dist,other,space,r9)
 return body,encoded_chars,stats,lines
def jA(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return eM(data,alphabet_mode,line_size,eol)
def ea(body,mode,line_size,eol,oV):
 if not body:
  return b""if not oV else None
 qO=[];pos=0
 for idx,ln in enumerate(oV):
  sW=body[pos:pos+ln]
  if len(sW)!=ln:
   return None
  pos+=ln;qO.append(sW)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qO:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","minimal","hex4","hex5","hex6space")and row[-
   1:]in(b" ",b"\t"):
   return None
 text=b"".join(qO)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=hK(mode)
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
 back=bytes(out);again,_c,_s,_l=eM(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def qS(seq,line_size=64,alphabet_mode="primary",i7=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hX(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n9(v))if v else 0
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
  pM=(data_bits+7)//8;data_bytes=dict_bytes+pM
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pM*8-data_bits)).to_bytes(pM,"big")if pM else b""
  else:
   sym=bytes(pM)
  payload=dictionary+sym;byte_pad=pM*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
  kD=(f"-----begin {member_name}-----")
  ku=(f"-----end {member_name}-----")
 else:
  kD=(f"-----BEGIN {member_name}-----")
  ku=(f"-----END {member_name}-----")
 kC=kD.encode()+eol;kt=ku.encode()+eol
 s9,md,stats,lines=jA(payload,alphabet_mode,
  line_size,eol)
 (oX,oB,kJ,ki,pn,lA,
  max_line_len,mean_line_len,nC,pJ,ss,x_count,
  nu)=stats
 pl=len(lines)
 rL=container_mode in("no_header_footer","header_footer_excluded")
 mD=b""if rL else kC
 mE=b""if rL else kt;body=s9+(eol if lines else b"")
 text=mD+body+mE
 split={"header":0 if rL else 8*len(kD),"header_crlf":0 if
  rL else 8*len(eol),"backslash_chars":8*oX,
  "leading_zero_hex_digit_chars":8*oB,"other_hex_digit_chars":8*
  nu,"space_chars":8*x_count,"other_body_chars":8*ss,
  "line_crlfs":8*len(eol)*pn,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if rL else 8*len(ku),"footer_crlf":0 if
  rL else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i9=data_bits;kB=total-i9;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rL:
   if not raw.startswith(kC):
    ok=False
   raw=raw[len(kC):]
   if not raw.endswith(kt):
    ok=False
   raw=raw[:len(raw)-len(kt)]if kt else raw
  iJ=raw
  if iJ!=body:
   ok=False
  i8=ea(iJ,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if i8 is None:
   ok=False;i8=b""
  mo=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(i8)!=mo:
   ok=False
  if alphabet_mode=="check":
   if len(i8)<4:
    ok=False;i8=b""
   else:
    body,chk=(i8[:-4],i8[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    i8=body
  if i8!=payload:
   ok=False
  if len(i8)!=data_bytes:
   ok=False
  fork=i8
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");go=len(sym)*8;decoded=[]
    for t in range(n):
     shift=go-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mc=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mc+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mc))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kB/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kB\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pq=((0,n,"css",data_mode,n,8*len(kC),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kD,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pl,len(kC),md,pn,byte_pad,len
  (text),md,pl,kJ,len(kt),len(
  kt),len(text),line_size,data_mode,len(kC),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kD.encode()),tuple(ku.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kC)),("data_bytes",data_bytes),("lines",
  pl),("encoded_chars",md),("line_breaks",pn),(
  "escape_count",kJ),("text_bytes",len(text)),("backslash_count"
  ,oX),("leading_zero_hex_digit_count",oB),(
  "first_escape_pos",ki),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",nC),(
  "hex_digit_distribution",pJ),("other_body_chars",ss),(
  "space_count",x_count),("other_hex_digit_count",nu),(
  "body_chars",md))
 return{"total":total,"header":kB,"preamble":kB,
  "payload":i9,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pq,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pn,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kB,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pn,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pn,"archive_pad_bytes":pn,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pl,md,pn,md),
  "trailer_hex":(tuple(kt),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kC),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kC),"main_block":len
  (kC),"file_block":len(kC),"archive_block_bytes":len(
  kC)+len(kt),"dir_offset":len(kC),
  "dir_length":pl,"offsets":(len(kC),),"header_bytes":
  kC,"css_text":text,"escape_chars":kJ,"css_data":
  payload,"css_encoded":s9}
def lG(byte,mode):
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
def hP(data,mode):
 return"".join(lG(byte,mode)for byte in data).encode("ascii")
def jE(mode):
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
def qv(raw,mode):
 dist=[0]*16;ent=0;first= -1;oL=0;n3=0;u_count=0;brace=0;oD=0
 pat=jE(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);n3+=token.count(92);u_count+=token.count(117)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    oD+=1
   for c in digits:
    oL+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-n3-u_count-brace-oL
 return(n3,u_count,ent,first,oL,tuple(dist),other,brace,
  oD)
def fU(data,mode,line_size,eol):
 raw=hP(data,mode)
 (n3,u_count,ent,first,oL,dist,other,brace,oD)=qv(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pn=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(n3,u_count,ent,first,pn,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oL,
  dist,other,brace,oD)
 return body,encoded_chars,stats,lines
def lF(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return fU(data,alphabet_mode,line_size,eol)
def eS(body,mode,line_size,eol,oV):
 if not body:
  return b""if not oV else None
 qO=[];pos=0
 for idx,ln in enumerate(oV):
  sW=body[pos:pos+ln]
  if len(sW)!=ln:
   return None
  pos+=ln;qO.append(sW)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qO:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qO)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=jE(mode)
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
 back=bytes(out);again,_c,_s,_l=fU(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def tn(seq,line_size=64,alphabet_mode="primary",i7=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hX(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n9(v))if v else 0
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
  pM=(data_bits+7)//8;data_bytes=dict_bytes+pM
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pM*8-data_bits)).to_bytes(pM,"big")if pM else b""
  else:
   sym=bytes(pM)
  payload=dictionary+sym;byte_pad=pM*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
  kD=(f"-----begin {member_name}-----")
  ku=(f"-----end {member_name}-----")
 else:
  kD=(f"-----BEGIN {member_name}-----")
  ku=(f"-----END {member_name}-----")
 kC=kD.encode()+eol;kt=ku.encode()+eol
 s9,md,stats,lines=lF(payload,alphabet_mode,
  line_size,eol)
 (oX,oB,kJ,ki,pn,lA,
  max_line_len,mean_line_len,nC,pJ,ss,x_count,
  nu)=stats
 pl=len(lines)
 rL=container_mode in("no_header_footer","header_footer_excluded")
 mD=b""if rL else kC
 mE=b""if rL else kt;body=s9+(eol if lines else b"")
 text=mD+body+mE
 split={"header":0 if rL else 8*len(kD),"header_crlf":0 if
  rL else 8*len(eol),"backslash_chars":8*oX,"u_chars":8*
  oB,"brace_chars":8*x_count,"hex_digit_chars":8*nC,
  "other_body_chars":8*ss,"line_crlfs":8*len(eol)*pn,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if rL else 8*
  len(ku),"footer_crlf":0 if rL else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i9=data_bits;kB=total-i9;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rL:
   if not raw.startswith(kC):
    ok=False
   raw=raw[len(kC):]
   if not raw.endswith(kt):
    ok=False
   raw=raw[:len(raw)-len(kt)]if kt else raw
  iJ=raw
  if iJ!=body:
   ok=False
  i8=eS(iJ,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if i8 is None:
   ok=False;i8=b""
  mo=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(i8)!=mo:
   ok=False
  if alphabet_mode=="check":
   if len(i8)<4:
    ok=False;i8=b""
   else:
    body,chk=(i8[:-4],i8[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    i8=body
  if i8!=payload:
   ok=False
  if len(i8)!=data_bytes:
   ok=False
  fork=i8
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");go=len(sym)*8;decoded=[]
    for t in range(n):
     shift=go-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mc=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mc+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mc))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kB/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kB\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pq=((0,n,"js",data_mode,n,8*len(kC),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kD,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pl,len(kC),md,pn,byte_pad,len
  (text),md,pl,kJ,len(kt),len(
  kt),len(text),line_size,data_mode,len(kC),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kD.encode()),tuple(ku.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kC)),("data_bytes",data_bytes),("lines",
  pl),("encoded_chars",md),("line_breaks",pn),(
  "escape_count",kJ),("text_bytes",len(text)),("backslash_count"
  ,oX),("u_count",oB),("first_escape_pos",ki),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",nC),("hex_digit_distribution",pJ),(
  "other_body_chars",ss),("brace_count",x_count),(
  "first_hex_digit_one_count",nu),("body_chars",md))
 return{"total":total,"header":kB,"preamble":kB,
  "payload":i9,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pq,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pn,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kB,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pn,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pn,"archive_pad_bytes":pn,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pl,md,pn,md),
  "trailer_hex":(tuple(kt),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kC),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kC),"main_block":len
  (kC),"file_block":len(kC),"archive_block_bytes":len(
  kC)+len(kt),"dir_offset":len(kC),
  "dir_length":pl,"offsets":(len(kC),),"header_bytes":
  kC,"js_text":text,"escape_chars":kJ,"js_data":payload
  ,"js_encoded":s9}
def gL(byte,mode):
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
def e1(data,mode):
 return"".join(gL(byte,mode)for byte in data).encode("ascii")
def fZ(mode):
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
def jI(raw,mode):
 dist=[0]*16;ent=0;first= -1;oL=0;n3=0;x_count=0;brace=0;oD=0
 pat=fZ(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);n3+=token.count(92);x_count+=token.count(120)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    oD+=1
   for c in digits:
    oL+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-n3-x_count-brace-oL
 return(n3,x_count,ent,first,oL,tuple(dist),other,brace,
  oD)
def dw(data,mode,line_size,eol):
 raw=e1(data,mode)
 (n3,x_count,ent,first,oL,dist,other,brace,oD)=jI(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pn=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(n3,x_count,ent,first,pn,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oL,
  dist,other,brace,oD)
 return body,encoded_chars,stats,lines
def gK(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dw(data,alphabet_mode,line_size,eol)
def dc(body,mode,line_size,eol,oV):
 if not body:
  return b""if not oV else None
 qO=[];pos=0
 for idx,ln in enumerate(oV):
  sW=body[pos:pos+ln]
  if len(sW)!=ln:
   return None
  pos+=ln;qO.append(sW)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qO:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qO)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=fZ(mode)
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
 back=bytes(out);again,_c,_s,_l=dw(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def nr(seq,line_size=64,alphabet_mode="primary",i7=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hX(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n9(v))if v else 0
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
  pM=(data_bits+7)//8;data_bytes=dict_bytes+pM
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pM*8-data_bits)).to_bytes(pM,"big")if pM else b""
  else:
   sym=bytes(pM)
  payload=dictionary+sym;byte_pad=pM*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
  kD=(f"-----begin {member_name}-----")
  ku=(f"-----end {member_name}-----")
 else:
  kD=(f"-----BEGIN {member_name}-----")
  ku=(f"-----END {member_name}-----")
 kC=kD.encode()+eol;kt=ku.encode()+eol
 s9,md,stats,lines=gK(payload,alphabet_mode,
  line_size,eol)
 (oX,oB,kJ,ki,pn,lA,
  max_line_len,mean_line_len,nC,pJ,ss,x_count,
  nu)=stats
 pl=len(lines)
 rL=container_mode in("no_header_footer","header_footer_excluded")
 mD=b""if rL else kC
 mE=b""if rL else kt;body=s9+(eol if lines else b"")
 text=mD+body+mE
 split={"header":0 if rL else 8*len(kD),"header_crlf":0 if
  rL else 8*len(eol),"backslash_chars":8*oX,"x_chars":8*
  oB,"brace_chars":8*x_count,"hex_digit_chars":8*nC,
  "other_body_chars":8*ss,"line_crlfs":8*len(eol)*pn,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if rL else 8*
  len(ku),"footer_crlf":0 if rL else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i9=data_bits;kB=total-i9;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rL:
   if not raw.startswith(kC):
    ok=False
   raw=raw[len(kC):]
   if not raw.endswith(kt):
    ok=False
   raw=raw[:len(raw)-len(kt)]if kt else raw
  iJ=raw
  if iJ!=body:
   ok=False
  i8=dc(iJ,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if i8 is None:
   ok=False;i8=b""
  mo=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(i8)!=mo:
   ok=False
  if alphabet_mode=="check":
   if len(i8)<4:
    ok=False;i8=b""
   else:
    body,chk=(i8[:-4],i8[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    i8=body
  if i8!=payload:
   ok=False
  if len(i8)!=data_bytes:
   ok=False
  fork=i8
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");go=len(sym)*8;decoded=[]
    for t in range(n):
     shift=go-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mc=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mc+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mc))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kB/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kB\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pq=((0,n,"regex",data_mode,n,8*len(kC),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kD,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pl,len(kC),md,pn,byte_pad,len
  (text),md,pl,kJ,len(kt),len(
  kt),len(text),line_size,data_mode,len(kC),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kD.encode()),tuple(ku.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kC)),("data_bytes",data_bytes),("lines",
  pl),("encoded_chars",md),("line_breaks",pn),(
  "escape_count",kJ),("text_bytes",len(text)),("backslash_count"
  ,oX),("x_count",oB),("first_escape_pos",ki),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",nC),("hex_digit_distribution",pJ),(
  "other_body_chars",ss),("brace_count",x_count),(
  "first_hex_digit_one_count",nu),("body_chars",md))
 return{"total":total,"header":kB,"preamble":kB,
  "payload":i9,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pq,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pn,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kB,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pn,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pn,"archive_pad_bytes":pn,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pl,md,pn,md),
  "trailer_hex":(tuple(kt),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kC),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kC),"main_block":len
  (kC),"file_block":len(kC),"archive_block_bytes":len(
  kC)+len(kt),"dir_offset":len(kC),
  "dir_length":pl,"offsets":(len(kC),),"header_bytes":
  kC,"regex_text":text,"escape_chars":kJ,"regex_data":
  payload,"regex_encoded":s9}
fC={}
def sH(n):
 if n<0x80:
  return 1
 if n<0x4000:
  return 2
 if n<0x200000:
  return 3
 if n<0x10000000:
  return 4
 return min(9,5+(max(0,n.bit_length()-28)+7)//8)
def hD(packed_bytes,n,coder="lzma2",pj="identifiers",bcj
 =False,kl=False,files=1,folders=None,g5=None,
 iM=None):
 if folders is None:
  folders=1;g5=[packed_bytes];iM=[n]
 pack=(1+sH(0)+sH(folders)+1+sum(sH(x)for x in
  g5)+1+1+4*folders+1)
 if coder=="lzma1":
  ix=1+3+sH(5)+5
 elif coder=="copy":
  ix=1+1
 else:
  ix=1+1+sH(1)+1
 if bcj:
  ix+=1+4
 unpack=(1+1+sH(folders)+1+folders*(sH(2 if bcj else 1)+
  ix)+1+sum(sH(x)for x in iM)+(sH(n)if bcj
  else 0)+1+1+4*folders+1)
 if pj=="none":
  name_prop=0;name_bytes=0
 elif pj=="x":
  name_bytes=4;name_prop=1+sH(1+4*files)+1+4*files
 else:
  name_bytes=24;name_prop=1+sH(1+24*files)+1+24*files
 mw=(1+sH(files)+name_prop+(32 if kl else 0)+1)
 total=1+1+pack+unpack+1+mw+1
 return{"bytes":total,"pack":pack,"unpack":unpack,"files":mw,
  "name_bytes":name_bytes,"name_prop":name_prop}
def k3(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,la=False,r6=4,coder="lzma2",
 container_mode="primary",pj="identifiers",solid=None,bcj=False,
 kl=False):
 seq=list(seq);n=len(seq);distinct=hX(set(seq));v=len(distinct)
 wlit=max(1,n9(v))if v else 0
 ou=chunk_size if coder=="lzma2"else max(1,n)
 l5=[seq[i:i+ou]for i in range(0,n,ou)]if n else[];elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;eF=0
 lit_bits=rep_bits=exp_bits=0;uncomp_bits=0;fi=0;i6=0
 packed_bits=0;mc=0;decoded=[];ok=True;g5=[]
 for ci,chunk in enumerate(l5):
  base=ci*ou;m=len(chunk)
  if coder=="copy":
   payload=m*wlit;pad=(-payload)%8;kB=0;counts["uncompressed_chunk"]+=1
   mc+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    mc))
   element_bases.append(payload)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   uncomp_bits+=payload;i6+=pad;packed_bits+=payload+pad
   g5.append((payload+pad)//8)
   per_chunk.append((ci,m,"copy","copy",0,kB,payload,pad,0))
   decoded.extend(chunk)
   continue
  raw=[];i=0
  while i<m:
   ell,d=lI(chunk,i,window,max_len,overlap,la)
   iH=ell<min_match
   if lazy and not iH and i+1<m:
    q2,_dn=lI(chunk,i+1,window,max_len,overlap,la)
    if q2>=ell+1:
     iH=True
   if iH:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[1,1,1,1]if r6>0 else[];tokens=[];nD=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=2+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    ro=n9(ell)
    if r6>0 and arg in ring:
     slot=ring.index(arg);charge=4+ro;tkind="rep_match"
    else:
     slot= -1;charge=20+ro;tkind="explicit_match"
    if r6>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[r6:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   nD+=charge
  if coder=="lzma1":
   choice="lzma";kB=0;payload=nD+32;pad=(-payload)%8;t2=0
   reset="lzma1"
  else:
   iY=nD+32;rB=(-iY)%8;gs=m*wlit
   nG=(-gs)%8
   if 48+iY+rB<=24+gs+nG:
    choice="lzma"
   else:
    choice="uncompressed"
   t2=(24+gs+nG-(48+iY+rB))
   if choice=="lzma":
    kB=48;payload=iY;pad=rB;reset="dict+state+props"
   else:
    kB=24;payload=gs;pad=nG;reset="uncompressed"
    t2= -t2
  chunk_headers+=kB;i6+=pad;packed_bits+=kB+payload+pad
  g5.append((kB+payload+pad+8)//8 if solid==
   "nonsolid"else 0)
  counts[choice+"_chunk"]+=1
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   kB,payload,pad,t2))
  if choice=="lzma":
   eF+=nD;fi+=32
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1
    if tkind=="literal":
     lit_bits+=charge
    elif tkind=="rep_match":
     rep_bits+=charge
    else:
     exp_bits+=charge
    mc+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,mc))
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
   uncomp_bits+=payload;mc+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    mc))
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
 if solid=="nonsolid"and len(l5)>1:
  end_control=8*len(l5)
 packed_bits+=end_control;packed_bytes=packed_bits//8;files=1
 if solid in("solid","nonsolid"):
  files=max(1,-(-n//4096))if n else 1
 if solid=="nonsolid":
  meta=hD(packed_bytes,n,coder=coder,pj=pj,bcj=
   bcj,kl=kl,files=files,folders=len(l5)or 1,
   g5=g5 or[0],iM=[len(c)for c in
   l5]or[0])
 else:
  meta=hD(packed_bytes,n,coder=coder,pj=pj,bcj=
   bcj,kl=kl,files=files)
 signature=256;hg=8*meta["bytes"]
 if container_mode=="encoded_header":
  th=meta["bytes"];g8=24+8*th+8
  enc=hD(g8//8,th);ox=1+enc["pack"]+enc["unpack"]+1
  hg=8*ox+g8
  meta=dict(meta,bytes=ox,encoded_header_packed=g8)
 elif container_mode=="no_signature":
  signature=0
 elif container_mode=="no_metadata":
  hg=0
 elif container_mode=="no_container":
  signature=0;hg=0
 hw=eF+uncomp_bits
 split={"signature":signature,"metadata":hg,"chunk_headers":
  chunk_headers,"tokens":hw,"end_marker":fi,
  "padding":i6,"end_control":end_control}
 total=sum(split.values());payload=hw+fi;header=total-payload
 fixed=total-hw
 if n:
  per=fixed/n
  for t in range(n):
   allocated[t]+=per
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(l5),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"packed_bits":packed_bits,"packed_bytes":
  packed_bytes,"metadata":meta,"lit_bits":lit_bits,"rep_bits":rep_bits,
  "exp_bits":exp_bits,"uncomp_bits":uncomp_bits,"files":files,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
fC={}
def gN(byte,mode):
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
def e2(data,mode):
 return"".join(gN(byte,mode)for byte in data).encode("ascii")
def f0(mode):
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
def jJ(raw,mode):
 dist=[0]*16;ent=0;first= -1;oL=0;dollar=0;quote=0;n3=0;u_count=0
 zero=0;one=0;pat=f0(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);n3+=token.count(92);u_count+=token.count(117)
   rest=token.replace(digits,b"",1);zero+=rest.count(48);one+=rest.count(49)
   for c in digits:
    oL+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-n3-u_count-zero-one-oL
 return(dollar,quote,n3,u_count,zero,one,ent,first,oL,tuple
  (dist),other)
def dx(data,mode,line_size,eol):
 raw=e2(data,mode)
 (dollar,quote,n3,u_count,zero,one,ent,first,oL,dist,other)\
  =jJ(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pn=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,n3,u_count,zero,one,ent,first,pn,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,oL,dist,other)
 return body,encoded_chars,stats,lines
def gM(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dx(data,alphabet_mode,line_size,eol)
def dd(body,mode,line_size,eol,oV):
 if not body:
  return b""if not oV else None
 qO=[];pos=0
 for idx,ln in enumerate(oV):
  sW=body[pos:pos+ln]
  if len(sW)!=ln:
   return None
  pos+=ln;qO.append(sW)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qO:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qO)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=f0(mode)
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
 back=bytes(out);again,_c,_s,_l=dx(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def nx(seq,line_size=64,alphabet_mode="primary",i7=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hX(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n9(v))if v else 0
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
  pM=(data_bits+7)//8;data_bytes=dict_bytes+pM
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pM*8-data_bits)).to_bytes(pM,"big")if pM else b""
  else:
   sym=bytes(pM)
  payload=dictionary+sym;byte_pad=pM*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
  kD=(f"-----begin {member_name}-----")
  ku=(f"-----end {member_name}-----")
 else:
  kD=(f"-----BEGIN {member_name}-----")
  ku=(f"-----END {member_name}-----")
 kC=kD.encode()+eol;kt=ku.encode()+eol
 s9,md,stats,lines=gM(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,oX,u_count,zero_count,one_count,
  kJ,ki,pn,lA,max_line_len,mean_line_len
  ,nC,pJ,ss)=stats
 pl=len(lines)
 rL=container_mode in("no_header_footer","header_footer_excluded")
 mD=b""if rL else kC
 mE=b""if rL else kt;body=s9+(eol if lines else b"")
 text=mD+body+mE
 split={"header":0 if rL else 8*len(kD),"header_crlf":0 if
  rL else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*oX,"u_chars":8*u_count,
  "zero_chars":8*zero_count,"one_chars":8*one_count,"hex_digit_chars":8*
  nC,"other_body_chars":8*ss,"line_crlfs":8*len(eol)*
  pn,"final_crlf":8*len(eol)if lines else 0,"footer":0 if rL
  else 8*len(ku),"footer_crlf":0 if rL else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i9=data_bits;kB=total-i9;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rL:
   if not raw.startswith(kC):
    ok=False
   raw=raw[len(kC):]
   if not raw.endswith(kt):
    ok=False
   raw=raw[:len(raw)-len(kt)]if kt else raw
  iJ=raw
  if iJ!=body:
   ok=False
  i8=dd(iJ,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if i8 is None:
   ok=False;i8=b""
  mo=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(i8)!=mo:
   ok=False
  if alphabet_mode=="check":
   if len(i8)<4:
    ok=False;i8=b""
   else:
    body,chk=(i8[:-4],i8[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    i8=body
  if i8!=payload:
   ok=False
  if len(i8)!=data_bytes:
   ok=False
  fork=i8
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");go=len(sym)*8;decoded=[]
    for t in range(n):
     shift=go-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mc=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mc+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mc))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kB/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kB\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pq=((0,n,"shell",data_mode,n,8*len(kC),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kD,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pl,len(kC),md,pn,byte_pad,len
  (text),md,pl,kJ,len(kt),len(
  kt),len(text),line_size,data_mode,len(kC),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kD.encode()),tuple(ku.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kC)),("data_bytes",data_bytes),("lines",
  pl),("encoded_chars",md),("line_breaks",pn),(
  "escape_count",kJ),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",oX)
  ,("u_count",u_count),("zero_count",zero_count),("one_count",one_count),
  ("first_escape_pos",ki),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",nC),(
  "hex_digit_distribution",pJ),("other_body_chars",ss),(
  "body_chars",md))
 return{"total":total,"header":kB,"preamble":kB,
  "payload":i9,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pq,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pn,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kB,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pn,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pn,"archive_pad_bytes":pn,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pl,md,pn,md),
  "trailer_hex":(tuple(kt),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kC),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kC),"main_block":len
  (kC),"file_block":len(kC),"archive_block_bytes":len(
  kC)+len(kt),"dir_offset":len(kC),
  "dir_length":pl,"offsets":(len(kC),),"header_bytes":
  kC,"shell_text":text,"escape_chars":kJ,"shell_data":
  payload,"shell_encoded":s9}
hG=("primary","boundary","check","minimal","twodigit",
 "chrprint")
def gI(byte,mode):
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
def eT(data,mode):
 return"".join(gI(byte,mode)for byte in data).encode("ascii")
def fV(mode):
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
def jF(raw,mode):
 nl=mode in hG;dist=[0]*(8 if nl else 16);ent=0;first= -1
 dollar=0;quote=0;n3=0;u_count=0;x_count=0;kO=0;oL=0
 pat=fV(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);n3+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if nl:
    kO+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oL+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-n3-u_count-x_count-kO-oL
 return(dollar,quote,n3,u_count,x_count,kO,ent,first,
  oL,tuple(dist),other)
def dt(data,mode,line_size,eol):
 raw=eT(data,mode)
 (dollar,quote,n3,u_count,x_count,kO,ent,first,oL,
  dist,other)=jF(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=gI(byte,mode).encode("ascii")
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
 pn=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,n3,u_count,x_count,kO,ent,first,
  pn,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,oL,dist,other)
 return body,encoded_chars,stats,lines
def gH(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dt(data,alphabet_mode,line_size,eol)
def c7(body,mode,line_size,eol,oV):
 if not body:
  return b""if not oV else None
 qO=[];pos=0
 for idx,ln in enumerate(oV):
  sW=body[pos:pos+ln]
  if len(sW)!=ln:
   return None
  pos+=ln;qO.append(sW)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qO:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qO)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=fV(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in hG:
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
 back=bytes(out);again,_c,_s,_l=dt(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def nk(seq,line_size=64,alphabet_mode="primary",i7=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hX(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n9(v))if v else 0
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
  pM=(data_bits+7)//8;data_bytes=dict_bytes+pM
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pM*8-data_bits)).to_bytes(pM,"big")if pM else b""
  else:
   sym=bytes(pM)
  payload=dictionary+sym;byte_pad=pM*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
  kD=(f"-----begin {member_name}-----")
  ku=(f"-----end {member_name}-----")
 else:
  kD=(f"-----BEGIN {member_name}-----")
  ku=(f"-----END {member_name}-----")
 kC=kD.encode()+eol;kt=ku.encode()+eol
 s9,md,stats,lines=gH(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,oX,u_count,x_count,octal_digit_count,
  kJ,ki,pn,lA,max_line_len,mean_line_len
  ,nC,pJ,ss)=stats
 pl=len(lines)
 rL=container_mode in("no_header_footer","header_footer_excluded")
 mD=b""if rL else kC
 mE=b""if rL else kt;body=s9+(eol if lines else b"")
 text=mD+body+mE
 split={"header":0 if rL else 8*len(kD),"header_crlf":0 if
  rL else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*oX,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  nC,"other_body_chars":8*ss,"line_crlfs":8*len(eol)*
  pn,"final_crlf":8*len(eol)if lines else 0,"footer":0 if rL
  else 8*len(ku),"footer_crlf":0 if rL else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i9=data_bits;kB=total-i9;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rL:
   if not raw.startswith(kC):
    ok=False
   raw=raw[len(kC):]
   if not raw.endswith(kt):
    ok=False
   raw=raw[:len(raw)-len(kt)]if kt else raw
  iJ=raw
  if iJ!=body:
   ok=False
  i8=c7(iJ,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if i8 is None:
   ok=False;i8=b""
  mo=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(i8)!=mo:
   ok=False
  if alphabet_mode=="check":
   if len(i8)<4:
    ok=False;i8=b""
   else:
    body,chk=(i8[:-4],i8[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    i8=body
  if i8!=payload:
   ok=False
  if len(i8)!=data_bytes:
   ok=False
  fork=i8
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");go=len(sym)*8;decoded=[]
    for t in range(n):
     shift=go-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mc=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mc+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mc))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kB/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kB\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pq=((0,n,"octal",data_mode,n,8*len(kC),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kD,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pl,len(kC),md,pn,byte_pad,len
  (text),md,pl,kJ,len(kt),len(
  kt),len(text),line_size,data_mode,len(kC),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kD.encode()),tuple(ku.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kC)),("data_bytes",data_bytes),("lines",
  pl),("encoded_chars",md),("line_breaks",pn),(
  "escape_count",kJ),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",oX)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",ki),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  nC),("digit_distribution",pJ),("other_body_chars",
  ss),("body_chars",md))
 return{"total":total,"header":kB,"preamble":kB,
  "payload":i9,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pq,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pn,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kB,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pn,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pn,"archive_pad_bytes":pn,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pl,md,pn,md),
  "trailer_hex":(tuple(kt),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kC),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kC),"main_block":len
  (kC),"file_block":len(kC),"archive_block_bytes":len(
  kC)+len(kt),"dir_offset":len(kC),
  "dir_length":pl,"offsets":(len(kC),),"header_bytes":
  kC,"octal_text":text,"escape_chars":kJ,"octal_data":
  payload,"octal_encoded":s9}
d6=("octalesc",)
def jD(byte,mode):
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
def gF(data,mode):
 return"".join(jD(byte,mode)for byte in data).encode("ascii")
def hN(mode):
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
def nV(raw,mode):
 nl=mode in d6;dist=[0]*(8 if nl else 16);ent=0
 first= -1;dollar=0;quote=0;n3=0;u_count=0;x_count=0;kO=0;oL=0
 pat=hN(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);n3+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if nl:
    kO+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oL+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-n3-u_count-x_count-kO-oL
 return(dollar,quote,n3,u_count,x_count,kO,ent,first,
  oL,tuple(dist),other)
def eQ(data,mode,line_size,eol):
 raw=gF(data,mode)
 (dollar,quote,n3,u_count,x_count,kO,ent,first,oL,
  dist,other)=nV(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=jD(byte,mode).encode("ascii")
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
 pn=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,n3,u_count,x_count,kO,ent,first,
  pn,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,oL,dist,other)
 return body,encoded_chars,stats,lines
def jC(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return eQ(data,alphabet_mode,line_size,eol)
def ee(body,mode,line_size,eol,oV):
 if not body:
  return b""if not oV else None
 qO=[];pos=0
 for idx,ln in enumerate(oV):
  sW=body[pos:pos+ln]
  if len(sW)!=ln:
   return None
  pos+=ln;qO.append(sW)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qO:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qO)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=hN(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in d6:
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
 back=bytes(out);again,_c,_s,_l=eQ(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def rf(seq,line_size=64,alphabet_mode="primary",i7=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hX(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n9(v))if v else 0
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
  pM=(data_bits+7)//8;data_bytes=dict_bytes+pM
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pM*8-data_bits)).to_bytes(pM,"big")if pM else b""
  else:
   sym=bytes(pM)
  payload=dictionary+sym;byte_pad=pM*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
  kD=(f"-----begin {member_name}-----")
  ku=(f"-----end {member_name}-----")
 else:
  kD=(f"-----BEGIN {member_name}-----")
  ku=(f"-----END {member_name}-----")
 kC=kD.encode()+eol;kt=ku.encode()+eol
 s9,md,stats,lines=jC(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,oX,u_count,x_count,octal_digit_count,
  kJ,ki,pn,lA,max_line_len,mean_line_len
  ,nC,pJ,ss)=stats
 pl=len(lines)
 rL=container_mode in("no_header_footer","header_footer_excluded")
 mD=b""if rL else kC
 mE=b""if rL else kt;body=s9+(eol if lines else b"")
 text=mD+body+mE
 split={"header":0 if rL else 8*len(kD),"header_crlf":0 if
  rL else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*oX,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  nC,"other_body_chars":8*ss,"line_crlfs":8*len(eol)*
  pn,"final_crlf":8*len(eol)if lines else 0,"footer":0 if rL
  else 8*len(ku),"footer_crlf":0 if rL else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i9=data_bits;kB=total-i9;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rL:
   if not raw.startswith(kC):
    ok=False
   raw=raw[len(kC):]
   if not raw.endswith(kt):
    ok=False
   raw=raw[:len(raw)-len(kt)]if kt else raw
  iJ=raw
  if iJ!=body:
   ok=False
  i8=ee(iJ,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if i8 is None:
   ok=False;i8=b""
  mo=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(i8)!=mo:
   ok=False
  if alphabet_mode=="check":
   if len(i8)<4:
    ok=False;i8=b""
   else:
    body,chk=(i8[:-4],i8[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    i8=body
  if i8!=payload:
   ok=False
  if len(i8)!=data_bytes:
   ok=False
  fork=i8
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");go=len(sym)*8;decoded=[]
    for t in range(n):
     shift=go-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mc=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mc+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mc))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kB/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kB\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pq=((0,n,"hex",data_mode,n,8*len(kC),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kD,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pl,len(kC),md,pn,byte_pad,len
  (text),md,pl,kJ,len(kt),len(
  kt),len(text),line_size,data_mode,len(kC),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kD.encode()),tuple(ku.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kC)),("data_bytes",data_bytes),("lines",
  pl),("encoded_chars",md),("line_breaks",pn),(
  "escape_count",kJ),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",oX)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",ki),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  nC),("digit_distribution",pJ),("other_body_chars",
  ss),("body_chars",md))
 return{"total":total,"header":kB,"preamble":kB,
  "payload":i9,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pq,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pn,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kB,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pn,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pn,"archive_pad_bytes":pn,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pl,md,pn,md),
  "trailer_hex":(tuple(kt),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kC),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kC),"main_block":len
  (kC),"file_block":len(kC),"archive_block_bytes":len(
  kC)+len(kt),"dir_offset":len(kC),
  "dir_length":pl,"offsets":(len(kC),),"header_bytes":
  kC,"hex_text":text,"escape_chars":kJ,"hex_data":
  payload,"hex_encoded":s9}
gw=("primary","boundary","check","minimal","prefix0b",
 "grouped","chrprint")
cI=("octalesc",)
def fR(byte,mode):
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
def d9(data,mode):
 return"".join(fR(byte,mode)for byte in data).encode("ascii")
def eK(mode):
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
def fP(m,mode):
 if mode=="grouped":
  return m.group(1)+m.group(2)
 return m.group(1)
def hI(raw,mode):
 j2=mode in gw;nl=mode in cI
 if j2:
  dist=[0]*2
 elif nl:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;b_count=0;one_count=0;n3=0;zero_count=0;x_count=0
 kO=0;oL=0;ip=0;pat=eK(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=fP(m,mode);b_count+=token.count(98)
   n3+=token.count(92);x_count+=token.count(120)
   if j2:
    ip+=len(digits);zero_count+=digits.count(48)
    one_count+=digits.count(49);dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif nl:
    kO+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oL+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-b_count-one_count-n3-zero_count-x_count-kO\
  -oL
 return(b_count,one_count,n3,zero_count,x_count,kO,ent,
  first,oL,tuple(dist),other,ip)
def c4(data,mode,line_size,eol):
 raw=d9(data,mode)
 (b_count,one_count,n3,zero_count,x_count,kO,ent,first,
  oL,dist,other,ip)=hI(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=fR(byte,mode).encode("ascii")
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
 pn=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(b_count,one_count,n3,zero_count,x_count,kO,ent,
  first,pn,encoded_chars,max(phys)if phys else 0,round(sum(phys)/
  len(phys),12)if phys else 0.0,oL,dist,other,ip)
 return body,encoded_chars,stats,lines
def fQ(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return c4(data,alphabet_mode,line_size,eol)
def cJ(body,mode,line_size,eol,oV):
 if not body:
  return b""if not oV else None
 qO=[];pos=0
 for idx,ln in enumerate(oV):
  sW=body[pos:pos+ln]
  if len(sW)!=ln:
   return None
  pos+=ln;qO.append(sW)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qO:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qO)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=eK(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=fP(m,mode)
   if mode in gw:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in cI:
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
def j1(seq,line_size=64,alphabet_mode="primary",i7=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hX(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n9(v))if v else 0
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
  pM=(data_bits+7)//8;data_bytes=dict_bytes+pM
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pM*8-data_bits)).to_bytes(pM,"big")if pM else b""
  else:
   sym=bytes(pM)
  payload=dictionary+sym;byte_pad=pM*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
  kD=(f"-----begin {member_name}-----")
  ku=(f"-----end {member_name}-----")
 else:
  kD=(f"-----BEGIN {member_name}-----")
  ku=(f"-----END {member_name}-----")
 kC=kD.encode()+eol;kt=ku.encode()+eol
 s9,md,stats,lines=fQ(payload,alphabet_mode,
  line_size,eol)
 (b_count,one_count,oX,zero_count,x_count,octal_digit_count,
  kJ,ki,pn,lA,max_line_len,mean_line_len
  ,nC,pJ,ss,binary_digit_count)=stats
 pl=len(lines)
 rL=container_mode in("no_header_footer","header_footer_excluded")
 mD=b""if rL else kC
 mE=b""if rL else kt;body=s9+(eol if lines else b"")
 text=mD+body+mE
 split={"header":0 if rL else 8*len(kD),"header_crlf":0 if
  rL else 8*len(eol),"b_chars":8*b_count,"one_bit_chars":8*
  one_count,"backslash_chars":8*oX,"zero_bit_chars":8*zero_count,
  "x_chars":8*x_count,"octal_digit_chars":8*octal_digit_count,
  "hex_digit_chars":8*nC,"other_body_chars":8*ss,
  "line_crlfs":8*len(eol)*pn,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if rL else 8*len(ku),"footer_crlf":0 if
  rL else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i9=data_bits;kB=total-i9;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rL:
   if not raw.startswith(kC):
    ok=False
   raw=raw[len(kC):]
   if not raw.endswith(kt):
    ok=False
   raw=raw[:len(raw)-len(kt)]if kt else raw
  iJ=raw
  if iJ!=body:
   ok=False
  i8=cJ(iJ,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if i8 is None:
   ok=False;i8=b""
  mo=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(i8)!=mo:
   ok=False
  if alphabet_mode=="check":
   if len(i8)<4:
    ok=False;i8=b""
   else:
    body,chk=(i8[:-4],i8[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    i8=body
  if i8!=payload:
   ok=False
  if len(i8)!=data_bytes:
   ok=False
  fork=i8
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");go=len(sym)*8;decoded=[]
    for t in range(n):
     shift=go-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mc=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mc+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mc))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kB/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kB\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pq=((0,n,"binary",data_mode,n,8*len(kC),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kD,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pl,len(kC),md,pn,byte_pad,len
  (text),md,pl,kJ,len(kt),len(
  kt),len(text),line_size,data_mode,len(kC),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kD.encode()),tuple(ku.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kC)),("data_bytes",data_bytes),("lines",
  pl),("encoded_chars",md),("line_breaks",pn),(
  "escape_count",kJ),("text_bytes",len(text)),("b_count",b_count
  ),("one_count",one_count),("backslash_count",oX),("zero_count",
  zero_count),("x_count",x_count),("octal_digit_count",octal_digit_count)
  ,("first_escape_pos",ki),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",nC),(
  "digit_distribution",pJ),("other_body_chars",ss),(
  "body_chars",md),("binary_digit_count",binary_digit_count))
 return{"total":total,"header":kB,"preamble":kB,
  "payload":i9,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pq,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pn,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kB,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pn,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pn,"archive_pad_bytes":pn,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pl,md,pn,md),
  "trailer_hex":(tuple(kt),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kC),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kC),"main_block":len
  (kC),"file_block":len(kC),"archive_block_bytes":len(
  kC)+len(kt),"dir_offset":len(kC),
  "dir_length":pl,"offsets":(len(kC),),"header_bytes":
  kC,"binary_text":text,"escape_chars":kJ,"binary_data"
  :payload,"binary_encoded":s9}
fy=("primary","boundary","check","minimal","chrprint")
co=("primary","boundary","check","minimal","chrprint",
 "dent")
b8=("binesc",)
cq=("octalesc",)
def eP(byte,mode):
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
def dp(data,mode):
 return"".join(eP(byte,mode)for byte in data).encode("ascii"
  )
def eb(mode):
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
def eN(m,mode):
 return m.group(1)
def gA(raw,mode):
 iD=mode in co;j2=mode in b8
 nl=mode in cq
 if iD:
  dist=[0]*10
 elif j2:
  dist=[0]*2
 elif nl:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;d_count=0;decimal_digit_count=0;n3=0;binary_digit_count=0
 x_count=0;kO=0;oL=0;pat=eb(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=eN(m,mode);d_count+=token.count(100)
   n3+=token.count(92);x_count+=token.count(120)
   if iD:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif j2:
    binary_digit_count+=len(digits);dist[0]+=digits.count(48)
    dist[1]+=digits.count(49)
   elif nl:
    kO+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oL+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-d_count-decimal_digit_count-n3-binary_digit_count-x_count\
  -kO-oL
 total_digit_count=decimal_digit_count+binary_digit_count+kO+oL
 return(d_count,decimal_digit_count,n3,binary_digit_count,x_count,
  kO,ent,first,oL,tuple(dist),other,total_digit_count)
def cK(data,mode,line_size,eol):
 raw=dp(data,mode)
 (d_count,decimal_digit_count,n3,binary_digit_count,x_count,
  kO,ent,first,oL,dist,other,total_digit_count)=gA(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=eP(byte,mode).encode("ascii")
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
 pn=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(d_count,decimal_digit_count,n3,binary_digit_count,x_count,
  kO,ent,first,pn,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,oL,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def eO(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cK(data,alphabet_mode,line_size,eol)
def cw(body,mode,line_size,eol,oV):
 if not body:
  return b""if not oV else None
 qO=[];pos=0
 for idx,ln in enumerate(oV):
  sW=body[pos:pos+ln]
  if len(sW)!=ln:
   return None
  pos+=ln;qO.append(sW)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qO:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qO)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=eb(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=eN(m,mode)
   if mode in fy:
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in b8:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in cq:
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
 back=bytes(out);again,_c,_s,_l=cK(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def iC(seq,line_size=64,alphabet_mode="primary",i7=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hX(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n9(v))if v else 0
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
  pM=(data_bits+7)//8;data_bytes=dict_bytes+pM
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pM*8-data_bits)).to_bytes(pM,"big")if pM else b""
  else:
   sym=bytes(pM)
  payload=dictionary+sym;byte_pad=pM*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
  kD=(f"-----begin {member_name}-----")
  ku=(f"-----end {member_name}-----")
 else:
  kD=(f"-----BEGIN {member_name}-----")
  ku=(f"-----END {member_name}-----")
 kC=kD.encode()+eol;kt=ku.encode()+eol
 s9,md,stats,lines=eO(payload,alphabet_mode,
  line_size,eol)
 (d_count,decimal_digit_count,oX,binary_digit_count,x_count,
  octal_digit_count,kJ,ki,pn,lA,
  max_line_len,mean_line_len,nC,pJ,ss,
  total_digit_count)=stats
 pl=len(lines)
 rL=container_mode in("no_header_footer","header_footer_excluded")
 mD=b""if rL else kC
 mE=b""if rL else kt;body=s9+(eol if lines else b"")
 text=mD+body+mE
 split={"header":0 if rL else 8*len(kD),"header_crlf":0 if
  rL else 8*len(eol),"d_chars":8*d_count,"decimal_digit_chars":8*
  decimal_digit_count,"backslash_chars":8*oX,"binary_digit_chars":
  8*binary_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*nC,"other_body_chars":8*
  ss,"line_crlfs":8*len(eol)*pn,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if rL else 8*len(ku),
  "footer_crlf":0 if rL else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i9=data_bits;kB=total-i9;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rL:
   if not raw.startswith(kC):
    ok=False
   raw=raw[len(kC):]
   if not raw.endswith(kt):
    ok=False
   raw=raw[:len(raw)-len(kt)]if kt else raw
  iJ=raw
  if iJ!=body:
   ok=False
  i8=cw(iJ,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if i8 is None:
   ok=False;i8=b""
  mo=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(i8)!=mo:
   ok=False
  if alphabet_mode=="check":
   if len(i8)<4:
    ok=False;i8=b""
   else:
    body,chk=(i8[:-4],i8[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    i8=body
  if i8!=payload:
   ok=False
  if len(i8)!=data_bytes:
   ok=False
  fork=i8
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");go=len(sym)*8;decoded=[]
    for t in range(n):
     shift=go-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mc=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mc+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mc))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kB/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kB\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pq=((0,n,"decimal",data_mode,n,8*len(kC),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kD,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pl,len(kC),md,pn,byte_pad,len
  (text),md,pl,kJ,len(kt),len(
  kt),len(text),line_size,data_mode,len(kC),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kD.encode()),tuple(ku.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kC)),("data_bytes",data_bytes),("lines",
  pl),("encoded_chars",md),("line_breaks",pn),(
  "escape_count",kJ),("text_bytes",len(text)),("d_count",d_count
  ),("decimal_digit_count",decimal_digit_count),("backslash_count",
  oX),("binary_digit_count",binary_digit_count),("x_count",x_count
  ),("octal_digit_count",octal_digit_count),("first_escape_pos",
  ki),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",nC),("digit_distribution",
  pJ),("other_body_chars",ss),("body_chars",md),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":kB,"preamble":kB,
  "payload":i9,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pq,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pn,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kB,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pn,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pn,"archive_pad_bytes":pn,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pl,md,pn,md),
  "trailer_hex":(tuple(kt),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kC),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kC),"main_block":len
  (kC),"file_block":len(kC),"archive_block_bytes":len(
  kC)+len(kt),"dir_offset":len(kC),
  "dir_length":pl,"offsets":(len(kC),),"header_bytes":
  kC,"decimal_text":text,"escape_chars":kJ,
  "decimal_data":payload,"decimal_encoded":s9}
fF=("primary","boundary","check","minimal","chrprint")
cu=("primary","boundary","check","minimal","chrprint")
bT=("descesc","dent")
ca=("binesc",)
cv=("octalesc",)
def e3(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def el(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def e5(byte,mode):
 if mode=="minimal":
  return"\\t"+el(byte)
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
  return"\\t"+e3(byte)
 return"\\t"+e3(byte)
def dy(data,mode):
 return"".join(e5(byte,mode)for byte in data).encode("ascii"
  )
def em(mode):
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
def de(m,mode):
 return m.group(1)
def gP(raw,mode):
 jn=mode in cu
 iD=mode in bT
 j2=mode in ca;nl=mode in cv
 if jn:
  dist=[0]*3
 elif iD:
  dist=[0]*10
 elif j2:
  dist=[0]*2
 elif nl:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;t_count=0;ternary_digit_count=0;n3=0;decimal_digit_count=0
 x_count=0;kO=0;oL=0;pat=em(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=de(m,mode)
   t_count+=token.count(116);n3+=token.count(92);x_count+=token.count(120)
   if jn:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif iD:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif j2:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif nl:
    kO+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oL+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-t_count-ternary_digit_count-n3-decimal_digit_count\
  -x_count-kO-oL
 total_digit_count=ternary_digit_count+decimal_digit_count+kO+oL
 return(t_count,ternary_digit_count,n3,decimal_digit_count,x_count
  ,kO,ent,first,oL,tuple(dist),other,total_digit_count)
def cP(data,mode,line_size,eol):
 raw=dy(data,mode)
 (t_count,ternary_digit_count,n3,decimal_digit_count,x_count,
  kO,ent,first,oL,dist,other,total_digit_count)=gP(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=e5(byte,mode).encode("ascii")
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
 pn=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(t_count,ternary_digit_count,n3,decimal_digit_count,x_count
  ,kO,ent,first,pn,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,oL,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def e4(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cP(data,alphabet_mode,line_size,eol)
def cz(body,mode,line_size,eol,oV):
 if not body:
  return b""if not oV else None
 qO=[];pos=0
 for idx,ln in enumerate(oV):
  sW=body[pos:pos+ln]
  if len(sW)!=ln:
   return None
  pos+=ln;qO.append(sW)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qO:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qO)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=em(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=de(m,mode)
   if mode in fF:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in ca:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in cv:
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
 back=bytes(out);again,_c,_s,_l=cP(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def jm(seq,line_size=64,alphabet_mode="primary",i7=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hX(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n9(v))if v else 0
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
  pM=(data_bits+7)//8;data_bytes=dict_bytes+pM
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pM*8-data_bits)).to_bytes(pM,"big")if pM else b""
  else:
   sym=bytes(pM)
  payload=dictionary+sym;byte_pad=pM*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
  kD=(f"-----begin {member_name}-----")
  ku=(f"-----end {member_name}-----")
 else:
  kD=(f"-----BEGIN {member_name}-----")
  ku=(f"-----END {member_name}-----")
 kC=kD.encode()+eol;kt=ku.encode()+eol
 s9,md,stats,lines=e4(payload,alphabet_mode,
  line_size,eol)
 (t_count,ternary_digit_count,oX,decimal_digit_count,x_count,
  octal_digit_count,kJ,ki,pn,lA,
  max_line_len,mean_line_len,nC,pJ,ss,
  total_digit_count)=stats
 pl=len(lines)
 rL=container_mode in("no_header_footer","header_footer_excluded")
 mD=b""if rL else kC
 mE=b""if rL else kt;body=s9+(eol if lines else b"")
 text=mD+body+mE
 split={"header":0 if rL else 8*len(kD),"header_crlf":0 if
  rL else 8*len(eol),"t_chars":8*t_count,"ternary_digit_chars":8*
  ternary_digit_count,"backslash_chars":8*oX,"decimal_digit_chars"
  :8*decimal_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*nC,"other_body_chars":8*
  ss,"line_crlfs":8*len(eol)*pn,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if rL else 8*len(ku),
  "footer_crlf":0 if rL else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i9=data_bits;kB=total-i9;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rL:
   if not raw.startswith(kC):
    ok=False
   raw=raw[len(kC):]
   if not raw.endswith(kt):
    ok=False
   raw=raw[:len(raw)-len(kt)]if kt else raw
  iJ=raw
  if iJ!=body:
   ok=False
  i8=cz(iJ,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if i8 is None:
   ok=False;i8=b""
  mo=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(i8)!=mo:
   ok=False
  if alphabet_mode=="check":
   if len(i8)<4:
    ok=False;i8=b""
   else:
    body,chk=(i8[:-4],i8[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    i8=body
  if i8!=payload:
   ok=False
  if len(i8)!=data_bytes:
   ok=False
  fork=i8
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");go=len(sym)*8;decoded=[]
    for t in range(n):
     shift=go-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mc=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mc+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mc))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kB/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kB\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pq=((0,n,"ternary",data_mode,n,8*len(kC),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kD,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pl,len(kC),md,pn,byte_pad,len
  (text),md,pl,kJ,len(kt),len(
  kt),len(text),line_size,data_mode,len(kC),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kD.encode()),tuple(ku.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kC)),("data_bytes",data_bytes),("lines",
  pl),("encoded_chars",md),("line_breaks",pn),(
  "escape_count",kJ),("text_bytes",len(text)),("t_count",t_count
  ),("ternary_digit_count",ternary_digit_count),("backslash_count",
  oX),("decimal_digit_count",decimal_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  ki),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",nC),("digit_distribution",
  pJ),("other_body_chars",ss),("body_chars",md),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":kB,"preamble":kB,
  "payload":i9,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pq,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pn,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kB,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pn,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pn,"archive_pad_bytes":pn,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pl,md,pn,md),
  "trailer_hex":(tuple(kt),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kC),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kC),"main_block":len
  (kC),"file_block":len(kC),"archive_block_bytes":len(
  kC)+len(kt),"dir_offset":len(kC),
  "dir_length":pl,"offsets":(len(kC),),"header_bytes":
  kC,"ternary_text":text,"escape_chars":kJ,
  "ternary_data":payload,"ternary_encoded":s9}
do=("primary","boundary","check","minimal","chrprint")
bI=("primary","boundary","check","minimal",
 "chrprint")
bC=("ternesc",)
bB=("descesc","dent")
bF=("binesc",)
bJ=("octalesc",)
def c8(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def cM(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def bz(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def da(byte,mode):
 if mode=="minimal":
  return"\\q"+cM(byte)
 if mode=="ternesc":
  return"\\t"+bz(byte)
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
  return"\\q"+c8(byte)
 return"\\q"+c8(byte)
def cx(data,mode):
 return"".join(da(byte,mode)for byte in data).encode(
  "ascii")
def cN(mode):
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
def cd(m,mode):
 return m.group(1)
def eh(raw,mode):
 fr=mode in bI
 jn=mode in bC
 iD=mode in bB
 j2=mode in bF
 nl=mode in bJ
 if fr:
  dist=[0]*4
 elif jn:
  dist=[0]*3
 elif iD:
  dist=[0]*10
 elif j2:
  dist=[0]*2
 elif nl:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;q_count=0;quaternary_digit_count=0;n3=0;ternary_digit_count=0
 x_count=0;kO=0;oL=0;pat=cN(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=cd(m,mode)
   q_count+=token.count(113);n3+=token.count(92);x_count+=token.count(120)
   if fr:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif jn:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif iD:
    for c in digits:
     dist[c-48]+=1
   elif j2:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif nl:
    kO+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oL+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-q_count-quaternary_digit_count-n3-ternary_digit_count\
  -x_count-kO-oL
 total_digit_count=quaternary_digit_count+ternary_digit_count+kO\
  +oL
 return(q_count,quaternary_digit_count,n3,ternary_digit_count,
  x_count,kO,ent,first,oL,tuple(dist),other,
  total_digit_count)
def b2(data,mode,line_size,eol):
 raw=cx(data,mode)
 (q_count,quaternary_digit_count,n3,ternary_digit_count,x_count,
  kO,ent,first,oL,dist,other,total_digit_count)=eh(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=da(byte,mode).encode("ascii")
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
 pn=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(q_count,quaternary_digit_count,n3,ternary_digit_count,
  x_count,kO,ent,first,pn,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oL,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def c9(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return b2(data,alphabet_mode,line_size,eol)
def bN(body,mode,line_size,eol,oV):
 if not body:
  return b""if not oV else None
 qO=[];pos=0
 for idx,ln in enumerate(oV):
  sW=body[pos:pos+ln]
  if len(sW)!=ln:
   return None
  pos+=ln;qO.append(sW)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qO:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qO)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=cN(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=cd(m,mode)
   if mode in do:
    value=int(digits,4)
   elif mode in bC:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in bF:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in bJ:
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
def fq(seq,line_size=64,alphabet_mode="primary",i7
 ="primary",line_mode="crlf",label_mode="primary",container_mode=
 "primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hX(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n9(v))if v else 0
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
  pM=(data_bits+7)//8;data_bytes=dict_bytes+pM
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pM*8-data_bits)).to_bytes(pM,"big")if pM else b""
  else:
   sym=bytes(pM)
  payload=dictionary+sym;byte_pad=pM*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
  kD=(f"-----begin {member_name}-----")
  ku=(f"-----end {member_name}-----")
 else:
  kD=(f"-----BEGIN {member_name}-----")
  ku=(f"-----END {member_name}-----")
 kC=kD.encode()+eol;kt=ku.encode()+eol
 s9,md,stats,lines=c9(payload,alphabet_mode,
  line_size,eol)
 (q_count,quaternary_digit_count,oX,ternary_digit_count,x_count,
  octal_digit_count,kJ,ki,pn,lA,
  max_line_len,mean_line_len,nC,pJ,ss,
  total_digit_count)=stats
 pl=len(lines)
 rL=container_mode in("no_header_footer","header_footer_excluded")
 mD=b""if rL else kC
 mE=b""if rL else kt;body=s9+(eol if lines else b"")
 text=mD+body+mE
 split={"header":0 if rL else 8*len(kD),"header_crlf":0 if
  rL else 8*len(eol),"q_chars":8*q_count,"quaternary_digit_chars":8
  *quaternary_digit_count,"backslash_chars":8*oX,
  "ternary_digit_chars":8*ternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*nC,
  "other_body_chars":8*ss,"line_crlfs":8*len(eol)*pn,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if rL else 8*
  len(ku),"footer_crlf":0 if rL else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i9=data_bits;kB=total-i9;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rL:
   if not raw.startswith(kC):
    ok=False
   raw=raw[len(kC):]
   if not raw.endswith(kt):
    ok=False
   raw=raw[:len(raw)-len(kt)]if kt else raw
  iJ=raw
  if iJ!=body:
   ok=False
  i8=bN(iJ,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if i8 is None:
   ok=False;i8=b""
  mo=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(i8)!=mo:
   ok=False
  if alphabet_mode=="check":
   if len(i8)<4:
    ok=False;i8=b""
   else:
    body,chk=(i8[:-4],i8[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    i8=body
  if i8!=payload:
   ok=False
  if len(i8)!=data_bytes:
   ok=False
  fork=i8
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");go=len(sym)*8;decoded=[]
    for t in range(n):
     shift=go-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mc=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mc+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mc))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kB/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kB\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pq=((0,n,"quaternary",data_mode,n,8*len(kC),8*data_bytes
  ,byte_pad,data_bytes),)
 header_vals=(kD,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pl,len(kC),md,pn,byte_pad,len
  (text),md,pl,kJ,len(kt),len(
  kt),len(text),line_size,data_mode,len(kC),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kD.encode()),tuple(ku.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kC)),("data_bytes",data_bytes),("lines",
  pl),("encoded_chars",md),("line_breaks",pn),(
  "escape_count",kJ),("text_bytes",len(text)),("q_count",q_count
  ),("quaternary_digit_count",quaternary_digit_count),("backslash_count",
  oX),("ternary_digit_count",ternary_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  ki),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",nC),("digit_distribution",
  pJ),("other_body_chars",ss),("body_chars",md),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":kB,"preamble":kB,
  "payload":i9,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pq,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pn,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kB,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pn,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pn,"archive_pad_bytes":pn,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pl,md,pn,md),
  "trailer_hex":(tuple(kt),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kC),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kC),"main_block":len
  (kC),"file_block":len(kC),"archive_block_bytes":len(
  kC)+len(kt),"dir_offset":len(kC),
  "dir_length":pl,"offsets":(len(kC),),"header_bytes":
  kC,"quaternary_text":text,"escape_chars":kJ,
  "quaternary_data":payload,"quaternary_encoded":s9}
fD=("primary","boundary","check","minimal","chrprint")
cr=("primary","boundary","check","minimal","chrprint")
bD=("quatesc",)
bS=("ternesc",)
bR=("descesc","dent")
b9=("binesc",)
ct=("octalesc",)
def eW(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def ej(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def bA(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def bO(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def eY(byte,mode):
 if mode=="minimal":
  return"\\5"+ej(byte)
 if mode=="quatesc":
  return"\\q"+bA(byte)
 if mode=="ternesc":
  return"\\t"+bO(byte)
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
  return"\\5"+eW(byte)
 return"\\5"+eW(byte)
def dv(data,mode):
 return"".join(eY(byte,mode)for byte in data).encode("ascii"
  )
def ek(mode):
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
def db(m,mode):
 return m.group(1)
def gJ(raw,mode):
 jc=mode in cr
 fr=mode in bD
 jn=mode in bS
 iD=mode in bR
 j2=mode in b9;nl=mode in ct
 if jc:
  dist=[0]*5
 elif fr:
  dist=[0]*4
 elif jn:
  dist=[0]*3
 elif iD:
  dist=[0]*10
 elif j2:
  dist=[0]*2
 elif nl:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;five_count=0;senary_digit_count=0;n3=0
 quaternary_digit_count=0;x_count=0;kO=0;oL=0
 pat=ek(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=db(m,mode)
   if jc:
    five_count+=token.count(53)
   n3+=token.count(92);x_count+=token.count(120)
   if jc:
    senary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif fr:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif jn:
    for c in digits:
     dist[c-48]+=1
   elif iD:
    for c in digits:
     dist[c-48]+=1
   elif j2:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif nl:
    kO+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oL+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-five_count-senary_digit_count-n3-quaternary_digit_count\
  -x_count-kO-oL
 total_digit_count=senary_digit_count+quaternary_digit_count+kO+oL
 return(five_count,senary_digit_count,n3,quaternary_digit_count,
  x_count,kO,ent,first,oL,tuple(dist),other,
  total_digit_count)
def cO(data,mode,line_size,eol):
 raw=dv(data,mode)
 (five_count,senary_digit_count,n3,quaternary_digit_count,x_count,
  kO,ent,first,oL,dist,other,total_digit_count)=gJ(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=eY(byte,mode).encode("ascii")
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
 pn=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(five_count,senary_digit_count,n3,quaternary_digit_count,
  x_count,kO,ent,first,pn,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oL,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def eX(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cO(data,alphabet_mode,line_size,eol)
def cy(body,mode,line_size,eol,oV):
 if not body:
  return b""if not oV else None
 qO=[];pos=0
 for idx,ln in enumerate(oV):
  sW=body[pos:pos+ln]
  if len(sW)!=ln:
   return None
  pos+=ln;qO.append(sW)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qO:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qO)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=ek(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=db(m,mode)
   if mode in fD:
    value=int(digits,5)
   elif mode in bD:
    value=int(digits,4)
   elif mode in bS:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in b9:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in ct:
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
 back=bytes(out);again,_c,_s,_l=cO(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def jb(seq,line_size=64,alphabet_mode="primary",i7=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hX(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n9(v))if v else 0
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
  pM=(data_bits+7)//8;data_bytes=dict_bytes+pM
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pM*8-data_bits)).to_bytes(pM,"big")if pM else b""
  else:
   sym=bytes(pM)
  payload=dictionary+sym;byte_pad=pM*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
  kD=(f"-----begin {member_name}-----")
  ku=(f"-----end {member_name}-----")
 else:
  kD=(f"-----BEGIN {member_name}-----")
  ku=(f"-----END {member_name}-----")
 kC=kD.encode()+eol;kt=ku.encode()+eol
 s9,md,stats,lines=eX(payload,alphabet_mode,
  line_size,eol)
 (five_count,senary_digit_count,oX,quaternary_digit_count,x_count,
  octal_digit_count,kJ,ki,pn,lA,
  max_line_len,mean_line_len,nC,pJ,ss,
  total_digit_count)=stats
 pl=len(lines)
 rL=container_mode in("no_header_footer","header_footer_excluded")
 mD=b""if rL else kC
 mE=b""if rL else kt;body=s9+(eol if lines else b"")
 text=mD+body+mE
 split={"header":0 if rL else 8*len(kD),"header_crlf":0 if
  rL else 8*len(eol),"five_chars":8*five_count,"senary_digit_chars"
  :8*senary_digit_count,"backslash_chars":8*oX,
  "quaternary_digit_chars":8*quaternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*nC,
  "other_body_chars":8*ss,"line_crlfs":8*len(eol)*pn,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if rL else 8*
  len(ku),"footer_crlf":0 if rL else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i9=data_bits;kB=total-i9;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rL:
   if not raw.startswith(kC):
    ok=False
   raw=raw[len(kC):]
   if not raw.endswith(kt):
    ok=False
   raw=raw[:len(raw)-len(kt)]if kt else raw
  iJ=raw
  if iJ!=body:
   ok=False
  i8=cy(iJ,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if i8 is None:
   ok=False;i8=b""
  mo=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(i8)!=mo:
   ok=False
  if alphabet_mode=="check":
   if len(i8)<4:
    ok=False;i8=b""
   else:
    body,chk=(i8[:-4],i8[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    i8=body
  if i8!=payload:
   ok=False
  if len(i8)!=data_bytes:
   ok=False
  fork=i8
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");go=len(sym)*8;decoded=[]
    for t in range(n):
     shift=go-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mc=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mc+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mc))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kB/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kB\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pq=((0,n,"quinary",data_mode,n,8*len(kC),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kD,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pl,len(kC),md,pn,byte_pad,len
  (text),md,pl,kJ,len(kt),len(
  kt),len(text),line_size,data_mode,len(kC),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kD.encode()),tuple(ku.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kC)),("data_bytes",data_bytes),("lines",
  pl),("encoded_chars",md),("line_breaks",pn),(
  "escape_count",kJ),("text_bytes",len(text)),("five_count",
  five_count),("senary_digit_count",senary_digit_count),(
  "backslash_count",oX),("quaternary_digit_count",
  quaternary_digit_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",ki),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  nC),("digit_distribution",pJ),("other_body_chars",
  ss),("body_chars",md),("total_digit_count",
  total_digit_count))
 return{"total":total,"header":kB,"preamble":kB,
  "payload":i9,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pq,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pn,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kB,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pn,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pn,"archive_pad_bytes":pn,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pl,md,pn,md),
  "trailer_hex":(tuple(kt),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kC),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kC),"main_block":len
  (kC),"file_block":len(kC),"archive_block_bytes":len(
  kC)+len(kt),"dir_offset":len(kC),
  "dir_length":pl,"offsets":(len(kC),),"header_bytes":
  kC,"quinary_text":text,"escape_chars":kJ,
  "quinary_data":payload,"quinary_encoded":s9}
def cB(seq,line_size=64,alphabet_mode="primary",
 i7="primary",line_mode="crlf",label_mode="primary",
 container_mode="primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hX(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n9(v))if v else 0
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
  pM=(data_bits+7)//8;data_bytes=dict_bytes+pM
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pM*8-data_bits)).to_bytes(pM,"big")if pM else b""
  else:
   sym=bytes(pM)
  payload=dictionary+sym;byte_pad=pM*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
  kD=(f"-----begin {member_name}-----")
  ku=(f"-----end {member_name}-----")
 else:
  kD=(f"-----BEGIN {member_name}-----")
  ku=(f"-----END {member_name}-----")
 kC=kD.encode()+eol;kt=ku.encode()+eol
 s9,md,stats,lines=bL(payload,
  alphabet_mode,line_size,eol)
 (x_marker_count,duoquadragesary_digit_count,oX,
  henaquadragesary_digit_count,x_count,octal_digit_count,kJ,
  ki,pn,lA,max_line_len,mean_line_len,nC,
  pJ,ss,total_digit_count)=stats
 pl=len(lines)
 rL=container_mode in("no_header_footer","header_footer_excluded")
 mD=b""if rL else kC
 mE=b""if rL else kt;body=s9+(eol if lines else b"")
 text=mD+body+mE
 split={"header":0 if rL else 8*len(kD),"header_crlf":0 if
  rL else 8*len(eol),"x_marker_chars":8*x_marker_count,
  "duoquadragesary_digit_chars":8*duoquadragesary_digit_count,
  "backslash_chars":8*oX,"henaquadragesary_digit_chars":8*
  henaquadragesary_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*nC,"other_body_chars":8*
  ss,"line_crlfs":8*len(eol)*pn,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if rL else 8*len(ku),
  "footer_crlf":0 if rL else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i9=data_bits;kB=total-i9;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rL:
   if not raw.startswith(kC):
    ok=False
   raw=raw[len(kC):]
   if not raw.endswith(kt):
    ok=False
   raw=raw[:len(raw)-len(kt)]if kt else raw
  iJ=raw
  if iJ!=body:
   ok=False
  i8=bw(iJ,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if i8 is None:
   ok=False;i8=b""
  mo=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(i8)!=mo:
   ok=False
  if alphabet_mode=="check":
   if len(i8)<4:
    ok=False;i8=b""
   else:
    body,chk=(i8[:-4],i8[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    i8=body
  if i8!=payload:
   ok=False
  if len(i8)!=data_bytes:
   ok=False
  fork=i8
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");go=len(sym)*8;decoded=[]
    for t in range(n):
     shift=go-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mc=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mc+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mc))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kB/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kB\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pq=((0,n,"icosididary",data_mode,n,8*len(kC),8*
  data_bytes,byte_pad,data_bytes),)
 header_vals=(kD,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pl,len(kC),md,pn,byte_pad,len
  (text),md,pl,kJ,len(kt),len(
  kt),len(text),line_size,data_mode,len(kC),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kD.encode()),tuple(ku.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kC)),("data_bytes",data_bytes),("lines",
  pl),("encoded_chars",md),("line_breaks",pn),(
  "escape_count",kJ),("text_bytes",len(text)),("x_marker_count",
  x_marker_count),("duoquadragesary_digit_count",
  duoquadragesary_digit_count),("backslase_count",oX),(
  "henaquadragesary_digit_count",henaquadragesary_digit_count),("x_count"
  ,x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  ki),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",nC),("digit_distribution",
  pJ),("other_body_chars",ss),("body_chars",md),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":kB,"preamble":kB,
  "payload":i9,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pq,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pn,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kB,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pn,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pn,"archive_pad_bytes":pn,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pl,md,pn,md),
  "trailer_hex":(tuple(kt),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kC),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kC),"main_block":len
  (kC),"file_block":len(kC),"archive_block_bytes":len(
  kC)+len(kt),"dir_offset":len(kC),
  "dir_length":pl,"offsets":(len(kC),),"header_bytes":
  kC,"duoquadragesary_text":text,"escape_chars":kJ,
  "duoquadragesary_data":payload,"duoquadragesary_encoded":s9}
def bP(ids):
 key=tuple(ids)
 if key in fC:
  return fC[key]
 result=a6(list(ids));fC[key]=result
 return result
def a6(ids):
 freq=kx(ids);n,v=len(ids),len(freq);vk=vk_of(freq)
 freqs=list(freq.values());v1,v2=vk.get(1,0),vk.get(2,0)
 h=eC(freq)if n else 0.0;h_bits=h/math.log(2)
 ln_v=math.log(v)if v>1 else 0.0;even=ratio(h,ln_v)
 plugin=(r12(h),r12(h_bits),r12(h/math.log(10)),r12(math.exp(h))if n else
  0.0,r12(even),r12(1-even)if ln_v>0 else 0.0,r12(ln_v-h)if v else 0.0)
 core=cB(ids)
 b4=float(cB(ids,alphabet_mode=
  "henaquadragesc")["total"])
 dn=float(cB(ids,alphabet_mode=
  "quadragesc")["total"])
 b3=float(cB(ids,alphabet_mode=
  "enneatriacontesc")["total"])
 cl=float(cB(ids,alphabet_mode=
  "octatriacontesc")["total"])
 b5=float(cB(ids,alphabet_mode=
  "heptatriacontesc")["total"])
 ck=float(cB(ids,alphabet_mode=
  "hexatriacontesc")["total"])
 b6=float(cB(ids,alphabet_mode=
  "pentatriacontesc")["total"])
 b7=float(cB(ids,alphabet_mode=
  "tetratriacontesc")["total"])
 cH=float(cB(ids,alphabet_mode=
  "tritriacontesc")["total"])
 cT=float(cB(ids,alphabet_mode=
  "dotriacontesc")["total"])
 cD=float(cB(ids,alphabet_mode=
  "hentriacontesc")["total"])
 d4=float(cB(ids,alphabet_mode=
  "triacontesc")["total"])
 di=float(cB(ids,alphabet_mode=
  "enneaicosesc")["total"])
 dV=float(cB(ids,alphabet_mode=
  "octaicosesc")["total"])
 dk=float(cB(ids,alphabet_mode=
  "heptaicosesc")["total"])
 dQ=float(cB(ids,alphabet_mode=
  "hexaicosesc")["total"])
 dm=float(cB(ids,alphabet_mode=
  "pentaicosesc")["total"])
 cF=float(cB(ids,alphabet_mode=
  "icositetresc")["total"])
 dl=float(cB(ids,alphabet_mode=
  "icositriesc")["total"])
 dR=float(cB(ids,alphabet_mode=
  "icosididesc")["total"])
 dS=float(cB(ids,alphabet_mode=
  "icosihenesc")["total"])
 g9=float(cB(ids,alphabet_mode="icosaesc")[
  "total"])
 dG=float(cB(ids,alphabet_mode=
  "enneaesc")["total"])
 eA=float(cB(ids,alphabet_mode="octaesc")
  ["total"])
 dO=float(cB(ids,alphabet_mode=
  "heptaesc")["total"])
 et=float(cB(ids,alphabet_mode="hexaesc")
  ["total"])
 dW=float(cB(ids,alphabet_mode=
  "pentaesc")["total"])
 d0=float(cB(ids,alphabet_mode=
  "tetraesc")["total"])
 fu=float(cB(ids,alphabet_mode="triesc")[
  "total"])
 fe=float(cB(ids,alphabet_mode="duoesc")[
  "total"])
 gu=float(cB(ids,alphabet_mode="unesc")[
  "total"])
 i3=float(cB(ids,alphabet_mode="nonesc")[
  "total"])
 gg=float(cB(ids,alphabet_mode="octesc")[
  "total"])
 ft=float(cB(ids,alphabet_mode="septesc")[
  "total"])
 je=float(cB(ids,alphabet_mode="senesc")[
  "total"])
 hm=float(jb(ids)["total"])
 eD=float(fq(ids)["total"])
 hv=float(jm(ids)["total"])
 gU=float(iC(ids)["total"])
 iq=float(j1(ids)["total"])
 oM=float(rf(ids)["total"]);kP=float(nk(ids)["total"])
 k5=float(nx(ids)["total"])
 kT=float(nr(ids)["total"]);rk=float(tn(ids)["total"])
 ol=float(qS(ids)["total"]);mM=float(oK(ids)["total"])
 nF=float(pT(ids)["total"]);nJ=float(pV(ids)["total"])
 np=float(pu(ids)["total"]);pp=float(rX(ids)["total"])
 r1=float(tQ(ids)["total"]);im=float(jY(ids)["total"])
 p2=float(sE(ids)["total"])
 ih=float(jT(ids)["total"])
 ij=float(jV(ids)["total"])
 ii=float(jU(ids)["total"])
 il=float(jX(ids)["total"])
 ie=float(jR(ids)["total"])
 ig=float(jS(ids)["total"])
 ik=float(jW(ids)["total"])
 nN=float(p1(ids)["total"]);pZ=float(sC(ids)["total"])
 pW=float(sz(ids)["total"]);oO=float(rh(ids)["total"])
 oN=float(rg(ids)["total"]);oI=float(rb(ids)["total"])
 pX=float(sA(ids)["total"]);po=float(rW(ids)["total"])
 p7=float(sG(ids)["total"]);n1=float(qD(ids)["total"])
 oU=float(rq(ids)["total"]);n2=float(qE(ids)["total"])
 n8=float(qK(ids)["total"]);py=float(r3(ids)["total"])
 qC=float(sO(ids)["total"]);mb=float(oj(ids)["total"])
 pP=float(sr(ids)["total"])
 jf=float(k3(ids)["total"])
 p5=float(sF(ids)["total"]);nO=float(p6(ids)["total"])
 mG=float(oJ(ids)["total"]);sD=float(um(ids)["total"])
 j7=float(lW(ids)["total"]);o9=float(rE(ids)["total"])
 f3=float(gQ(ids,0.5)[0])if n else 0.0
 kL=float(m3(ids)["total"])
 m4=float(o7(ids)["total"]);mZ=float(o4(ids)["total"])
 o3=float(rA(ids)["total"]);m0=float(o5(ids)["total"])
 o6=float(rC(ids)["total"])
 ji=float(k8(ids)["total"])
 o2=float(rx(ids)["total"]);nP=float(p8(ids)["total"])
 it=float(j6(ids)["total"])
 gV=float(iE(ids)["total"]);b_lz=float(core["total"])
 per_token=ratio(b_lz,n);occ_lengths=core["allocated"];s7=mg(ids)
 pm_c=tL(ids);gol=kz(ids);rans_c=px(ids);tans_c=pO(ids)
 oT,_,_=iP(freq)
 mN=float(sum(f*oT[x]for x,f in freq.items()))
 hs=float(sum(f*(0 if f==n else math.ceil(-math.log2(f/n)))for
  f in freq.values()))if n else 0.0
 to=n*h_bits;_,rz=ts(ids);bwt=qJ(ids);ppm=rZ(ids)
 ctw=qT(ids);rep=gk(ids);dmc=qZ(ids)
 m5=float(o8(ids)["total"])
 i5=[("duoquadragesary",b_lz),("henaquadragesary",
  b4),("quadragesary",dn),(
  "enneatriacontary",b3),("octatriacontary",
  cl),("heptatriacontary",b5),(
  "hexatriacontary",ck),("pentatriacontary",
  b6),("tetratriacontary",b7),(
  "tritriacontary",cH),("dotriacontary",
  cT),("hentriacontary",cD),(
  "triacontary",d4),("enneaicosary",di),(
  "octaicosary",dV),("heptaicosary",dk),(
  "hexaicosary",dQ),("pentaicosary",dm),(
  "icositetradary",cF),("icositridary",
  dl),("icosididary",dR),("icosihenary",
  dS),("icosary",g9),("enneadecary",
  dG),("octodecary",eA),("heptadecary",
  dO),("hexadecary",et),("pentadecary",
  dW),("tetradecary",d0),("tridecary",
  fu),("duodecary",fe),("undecary",
  gu),("nonary",i3),("octonary",gg),(
  "septenary",ft),("senary",je),("quinary",
  hm),("quaternary",eD),("ternary",hv
  ),("decimal",gU),("binary",iq),("hex",oM),(
  "octal",kP),("shell",k5),("regex",kT),("js",
  rk),("css",ol),("hent",mM),("uesc",nF),(
  "utf7",nJ),("puny",np),("pct",pp),("qp",r1
  ),("base91",im),("z85",p2),("base45",ih),(
  "base62",ij),("base58",ii),("base85",il),
  ("base16",ie),("base32",ig),("base64",ik)
  ,("yenc",nN),("xxe",pZ),("uue",pW),("hqx",
  oO),("hog",oN),("grp",oI),("wad",pX),("pak"
  ,po),("zoo",p7),("arc",n1),("lha",oU),(
  "arj",n2),("cab",n8),("rar",py),("ar",qC),(
  "cpio",mb),("tar",pP),("7z",jf),("zip",
  p5),("zlib",nO),("gzip",mG),("xz",sD),(
  "bzip2",j7),("lzx",o9),("lznt1",kL),("lzrw",
  m4),("lzjb",mZ),("lzf",o3),("lzma",m0),(
  "lzo",o6),("snappy",ji),("lz4",o2),("zstd",
  nP),("brotli",it),("deflate",gV),("lzss",
  m5),("lzw",float(rD(ids)["total"])),("lz77",m5),(
  "adaptive_huffman",float(gR(ids))),("elias_delta",float(
  s7["totals"]["delta"])),("elias_gamma",float(s7["totals"][
  "gamma"])),("elias_omega",float(s7["totals"]["omega"])),(
  "package_merge",float(pm_c["total"])),("golomb",float(gol["total"])),(
  "huffman",mN),("shannon_length",hs),("fixed_length",
  float(n*n9(v))if v>1 else 0.0),("byte_8n",float(8*n)),(
  "arithmetic_ideal",to),("arithmetic_terminated",to+2 if n
  else 0.0),("adaptive_arithmetic",f3),("tans",tans_c[
  "total_bits"]),("rans",rans_c["total_bits"]),("dmc",dmc["total_bits"]),
  ("repair",rep["b_fixed"]),("ctw",ctw["total_bits"]),("ppm",ppm[
  "total_bits"]),("bwt_mtf",bwt["b_mtf"]),("lz78",rz)]
 ka=tuple((label,r12(other),r12(b_lz-other),r12(ratio(b_lz,other
  )),r12(other-b_lz),r12(ratio(other,b_lz)))for label,other in
  i5)
 elems=core["elements"];counts=core["counts"];oZ=counts.get("literal",0)
 rep_n=0;mp=0;t9=oZ;iX=core["archive_blocks"]
 gr=core["extra_n"];sT=core["chunks"]
 def pL(vals):
  return(r12(tA(vals)),r12(pf(vals)),min(vals)if vals else 0,
   max(vals)if vals else 0,r12(tM(vals)))
 def op(vals):
  cnts=Counter(vals)
  return tuple((x,cnts[x],r12(ratio(cnts[x],len(vals))))for x in sorted(
   cnts))
 def l6(pairs):
  tot=sum(c for _lab,c in pairs)
  return tuple((lab,c,r12(ratio(c,tot)))for lab,c in pairs)
 lit_freq=core["lit_freq"];rt=[(x,lit_freq.get(x,0))for x in core["distinct"]]
 tq=sorted(rt,key=lambda r:(-r[1],repr(r[0])))[:10]
 mV=sorted(rt,key=lambda r:(r[1],repr(r[0])))[:10]
 width_v=n9(v)if v>1 else 0;header=core["header"];payload=core["payload"]
 split=core["split"]
 nz=tuple((label,bits,r12(ratio(bits,b_lz)))for label,bits in((
  "header",split["header"]),("header_crlf",split["header_crlf"]),(
  "x_marker_chars",split["x_marker_chars"]),(
  "duoquadragesary_digit_chars",split["duoquadragesary_digit_chars"]),(
  "backslash_chars",split["backslash_chars"]),(
  "henaquadragesary_digit_chars",split["henaquadragesary_digit_chars"]),(
  "x_chars",split["x_chars"]),("octal_digit_chars",split[
  "octal_digit_chars"]),("hex_digit_chars",split["hex_digit_chars"]),(
  "other_body_chars",split["other_body_chars"]),("line_crlfs",split[
  "line_crlfs"]),("final_crlf",split["final_crlf"]),("footer",split[
  "footer"]),("footer_crlf",split["footer_crlf"]),))
 t2=tuple((label,r12(other),r12(other-b_lz),r12(ratio(other,b_lz)))
  for label,other in(("fixed_length",float(n*width_v)),("stored",float(8+
  8*n)),("byte_8n",float(8*n))))
 ml_vals=core["ml_vals"];of_vals=core["of_vals"];j8=[e[6]for e in elems]
 hl=(core["total"],r12(per_token),r12(ratio(payload,n)),r12(
  per_token-h_bits),r12(ratio(per_token,h_bits)),r12(ratio(h_bits,
  per_token)),r12(b_lz-to),header,payload,r12(ratio(header,b_lz)),
  r12(ratio(payload,b_lz)),t9,oZ,rep_n,mp,sT,
  iX,gr,n,r12(ratio(t9,n)),r12(ratio(n,n)),r12
  (ratio(rep_n+mp,t9)),pL(ml_vals),pL(of_vals)
  ,pL(j8),op(ml_vals),op(of_vals),op
  (core["rep_slots"]),op([e[2]for e in elems]),nz,(core[
  "wlit"],core["chunk_size"],core["window"]),(sT,iX,
  gr),(t9,sT,n),tuple(tq),tuple(mV),(
  core["decode_ok"],core["covered"],core["consumed"],core["trailing"]),
  t2,l6((("ml_2",sum(1 for x in ml_vals if x==2)),("ml_3",
  sum(1 for x in ml_vals if x==3)),("ml_4_6",sum(1 for x in ml_vals if 4
  <=x<=6)),("ml_7_12",sum(1 for x in ml_vals if 7<=x<=12)),("ml_13_32",
  sum(1 for x in ml_vals if 13<=x<=32)),("ml_33_plus",sum(1 for x in
  ml_vals if x>=33)))),l6((("of_1",sum(1 for x in of_vals if x==1
  )),("of_2",sum(1 for x in of_vals if x==2)),("of_3_4",sum(1 for x in
  of_vals if 3<=x<=4)),("of_5_8",sum(1 for x in of_vals if 5<=x<=8)),(
  "of_9_32",sum(1 for x in of_vals if 9<=x<=32)),("of_33_plus",sum(1 for
  x in of_vals if x>=33)))),tuple((lab,c,r12(ratio(c,tot)))for lab,c,tot
  in(("entry",sT,sT),("header_block",iX,sT),(
  "extra_block",gr,sT),("token",t9,t9),(
  "literal",oZ,t9),("rep_match",rep_n,t9),(
  "explicit_match",mp,t9),("match",rep_n+mp,t9)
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
 lc=(list(elems[:10]),list(elems[max(0,len(elems)-10):]))
 ks=sorted({k for k in(1,2,4,8,16,32,64,128,256)if k<=n}|({n}if n else
  set()))
 kR,prev=[],None
 for k in ks:
  pc=cB(ids[:k]);pay_k=pc["total"];elem_k=len(pc["elements"])
  vals=(float(pay_k),ratio(pay_k,k),ratio(pay_k,k))
  if prev is None:
   s3=(0.0,)*6
  else:
   s3=(r12(vals[0]-prev[0]),r12(ratio(vals[0],prev[0])),r12(vals[1]-
    prev[1]),r12(ratio(vals[1],prev[1])),r12(vals[2]-prev[2]),r12(ratio(
    vals[2],prev[2])))
  kR.append((k,elem_k,pay_k,r12(vals[1]),r12(vals[2]))+s3);prev=vals
 ce=(hl,ka,lc,tuple(
  kR))
 primary=per_token
 def ld(label,seq=None,**kw):
  if seq is None:
   seq=ids
  seq=list(seq);c=cB(seq,**kw);bpt=ratio(c["total"],len(seq))
  return(label,c["total"],r12(bpt),c["header"],c["payload"],len(c[
   "elements"]),c["counts"].get("rep_match",0)+c["counts"].get(
   "explicit_match",0),c["counts"].get("uncompressed_chunk",0),r12(bpt-
   per_token),r12(ratio(bpt,per_token)),c["decode_ok"])
 hapax={x for x,f in freq.items()if f==1};dis={x for x,f in freq.items()if f<2}
 def lX(cap_k):
  seen=Counter();out=[]
  for x in ids:
   seen[x]+=1;out.append(x if seen[x]<=cap_k else"__overflow__")
  return out
 jo=[ld("line_76",line_size=76),ld("line_72",
  line_size=72),ld("no_wrapping",line_size=0),ld(
  "escape_boundary_60",alphabet_mode="boundary",line_size=60),ld
  ("minimal_duoquadragesary",alphabet_mode="minimal"),ld(
  "henaquadragesary_escape",alphabet_mode="henaquadragesc"),ld(
  "quadragesary_escape",alphabet_mode="quadragesc"),ld(
  "enneatriacontary_escape",alphabet_mode="enneatriacontesc"),ld
  ("octatriacontary_escape",alphabet_mode="octatriacontesc"),ld(
  "heptatriacontary_escape",alphabet_mode="heptatriacontesc"),ld
  ("hexatriacontary_escape",alphabet_mode="hexatriacontesc"),ld(
  "pentatriacontary_escape",alphabet_mode="pentatriacontesc"),ld
  ("tetratriacontary_escape",alphabet_mode="tetratriacontesc"),
  ld("tritriacontary_escape",alphabet_mode="tritriacontesc"),
  ld("dotriacontary_escape",alphabet_mode="dotriacontesc"),
  ld("hentriacontary_escape",alphabet_mode="hentriacontesc"),
  ld("triacontary_escape",alphabet_mode="triacontesc"),
  ld("enneaicosary_escape",alphabet_mode="enneaicosesc"),
  ld("octaicosary_escape",alphabet_mode="octaicosesc"),
  ld("heptaicosary_escape",alphabet_mode="heptaicosesc"),
  ld("hexaicosary_escape",alphabet_mode="hexaicosesc"),
  ld("pentaicosary_escape",alphabet_mode="pentaicosesc"),
  ld("icositetradary_escape",alphabet_mode="icositetresc"),
  ld("icositridary_escape",alphabet_mode="icositriesc"),
  ld("icosididary_escape",alphabet_mode="icosididesc"),
  ld("icosihenary_escape",alphabet_mode="icosihenesc"),
  ld("icosary_escape",alphabet_mode="icosaesc"),ld(
  "enneadecary_escape",alphabet_mode="enneaesc"),ld(
  "octodecary_escape",alphabet_mode="octaesc"),ld(
  "heptadecary_escape",alphabet_mode="heptaesc"),ld(
  "hexadecary_escape",alphabet_mode="hexaesc"),ld(
  "pentadecary_escape",alphabet_mode="pentaesc"),ld(
  "tetradecary_escape",alphabet_mode="tetraesc"),ld(
  "tridecary_escape",alphabet_mode="triesc"),ld(
  "duodecary_escape",alphabet_mode="duoesc"),ld(
  "undecary_escape",alphabet_mode="unesc"),ld("nonary_escape",
  alphabet_mode="nonesc"),ld("octonary_escape",alphabet_mode=
  "octesc"),ld("septenary_escape",alphabet_mode="septesc"),
  ld("senary_escape",alphabet_mode="senesc"),ld(
  "quinary_escape",alphabet_mode="quinesc"),ld(
  "quaternary_escape",alphabet_mode="quatesc"),ld(
  "ternary_escape",alphabet_mode="ternesc"),ld("decimal_escape",
  alphabet_mode="descesc"),ld("decimal_entity",alphabet_mode=
  "dent"),ld("binary_escape",alphabet_mode="binesc"),ld
  ("hex_escape",alphabet_mode="hexesc"),ld("octal_escape",
  alphabet_mode="octalesc"),ld("shell_escape",alphabet_mode=
  "shellesc"),ld("regex_escape",alphabet_mode="regexesc"),
  ld("js_escape",alphabet_mode="jsesc"),ld("css_escape"
  ,alphabet_mode="cssesc"),ld("html_entity",alphabet_mode="hent"
  ),ld("chr_printable",alphabet_mode="chrprint"),ld(
  "checksum_double_sha256",alphabet_mode="check"),ld("lf",
  line_mode="lf"),ld("longer_label",label_mode="longer"),
  ld("no_header_footer",container_mode="no_header_footer"),
  ld("header_footer_excluded",container_mode=
  "header_footer_excluded"),ld("crlfs_excluded",container_mode=
  "crlfs_excluded"),ld("container_excluded",container_mode=
  "data_only"),ld("data_8bit",data_mode="byte8"),ld(
  "data_utf8_newline",data_mode="utf8"),ld("data_dictionary",
  data_mode="dictionary"),ld("reversed",list(reversed(ids))),
  ld("hapax_merged",["__hapax__"if x in hapax else x for x in
  ids]),ld("hapax_removed",[x for x in ids if x not in hapax]),
  ld("dis_merged",["__dis__"if x in dis else x for x in ids])]
 for cap_k in(2,3,5):
  jo.append(ld(f"cap_{cap_k}_overflow",lX(
   cap_k)))
 half=n//2
 tH=[ld("first_half",ids[:half]),ld("second_half",
  ids[half:]),ld("even_positions",ids[1::2]),ld(
  "odd_positions",ids[0::2])]
 if hapax:
  ot=hX(hapax)[0];q0=[x for x in ids if x!=ot]
 else:
  q0=list(ids)
 s5=[]
 for x in ids:
  s5.append(x)
  if x in hapax:
   s5.append(x)
 k1=[ld("drop_one_hapax_type",q0),ld(
  "duplicate_hapax",s5)]
 variants=(tuple(jo),tuple(tH),tuple(k1))
 sgt=t4(freq)if n else{"h":0.0,"p0":0.0}
 sk=(sgt["h"]-sgt["p0"]*math.log(sgt["p0"]/v1)if sgt["p0"]>0 and v1
  >0 else sgt["h"])
 sb_h=nt(freq)[0];katz_h=iR(freq)[0];jm_h=mk(jm_qs(freqs))
 kn_h,mkn_h,_=mS(freq);wb_h,pY,_=nL(freq)
 tb,sc,sd_b=e9(ids);huff_l=ratio(mN,n)
 pG=ratio(hs,n);te=float(n9(v))if v>1 else 0.0
 jM=(gQ(ids,0.5)[0]/n if n else 0.0);lz_pt=ratio(rz,n)
 lz_c=len(mY(ids)["phrases"]);tu=lz_c*math.log2(n)/n if n>1 else 0.0
 ln2=math.log(2);ppm_pt=ratio(ppm["total_bits"],n)
 tN=ratio(sum(ppm["escape_counts"].values()),n)
 tb=[("duoquadragesary",ratio(b_lz,n)*ln2),("henaquadragesary",ratio
  (b4,n)*ln2),("quadragesary",ratio(
  dn,n)*ln2),("enneatriacontary",ratio(
  b3,n)*ln2),("octatriacontary",ratio(
  cl,n)*ln2),("heptatriacontary",ratio(
  b5,n)*ln2),("hexatriacontary",ratio(
  ck,n)*ln2),("pentatriacontary",ratio(
  b6,n)*ln2),("tetratriacontary",ratio(
  b7,n)*ln2),("tritriacontary",ratio(
  cH,n)*ln2),("dotriacontary",ratio(cT
  ,n)*ln2),("hentriacontary",ratio(cD,n)*ln2),(
  "triacontary",ratio(d4,n)*ln2),("enneaicosary",ratio(
  di,n)*ln2),("octaicosary",ratio(dV,n)*
  ln2),("heptaicosary",ratio(dk,n)*ln2),("hexaicosary",
  ratio(dQ,n)*ln2),("pentaicosary",ratio(
  dm,n)*ln2),("icositetradary",ratio(cF
  ,n)*ln2),("icositridary",ratio(dl,n)*ln2),(
  "icosididary",ratio(dR,n)*ln2),("icosihenary",ratio(
  dS,n)*ln2),("icosary",ratio(g9,n)*ln2),(
  "enneadecary",ratio(dG,n)*ln2),("octodecary",ratio(
  eA,n)*ln2),("heptadecary",ratio(dO,n)*ln2)
  ,("hexadecary",ratio(et,n)*ln2),("pentadecary",ratio(
  dW,n)*ln2),("tetradecary",ratio(d0,n)*ln2
  ),("tridecary",ratio(fu,n)*ln2),("duodecary",ratio(
  fe,n)*ln2),("undecary",ratio(gu,n)*ln2),(
  "nonary",ratio(i3,n)*ln2),("octonary",ratio(gg,n)
  *ln2),("septenary",ratio(ft,n)*ln2),("senary",ratio(
  je,n)*ln2),("quinary",ratio(hm,n)*ln2),(
  "quaternary",ratio(eD,n)*ln2),("ternary",ratio(
  hv,n)*ln2),("decimal",ratio(gU,n)*ln2),("binary",
  ratio(iq,n)*ln2),("hex",ratio(oM,n)*ln2),("octal",
  ratio(kP,n)*ln2),("shell",ratio(k5,n)*ln2),("regex",
  ratio(kT,n)*ln2),("js",ratio(rk,n)*ln2),("css",ratio(
  ol,n)*ln2),("hent",ratio(mM,n)*ln2),("uesc",ratio(
  nF,n)*ln2),("utf7",ratio(nJ,n)*ln2),("puny",ratio(
  np,n)*ln2),("pct",ratio(pp,n)*ln2),("qp",ratio(r1,
  n)*ln2),("base91",ratio(im,n)*ln2),("z85",ratio(p2,n)*
  ln2),("base45",ratio(ih,n)*ln2),("base62",ratio(ij,
  n)*ln2),("base58",ratio(ii,n)*ln2),("base85",ratio(
  il,n)*ln2),("base16",ratio(ie,n)*ln2),("base32",
  ratio(ig,n)*ln2),("base64",ratio(ik,n)*ln2),("yenc"
  ,ratio(nN,n)*ln2),("xxe",ratio(pZ,n)*ln2),("uue",ratio(
  pW,n)*ln2),("hqx",ratio(oO,n)*ln2),("hog",ratio(oN
  ,n)*ln2),("grp",ratio(oI,n)*ln2),("wad",ratio(pX,n)*ln2),
  ("pak",ratio(po,n)*ln2),("zoo",ratio(p7,n)*ln2),("arc",
  ratio(n1,n)*ln2),("lha",ratio(oU,n)*ln2),("arj",ratio(
  n2,n)*ln2),("cab",ratio(n8,n)*ln2),("rar",ratio(py
  ,n)*ln2),("ar",ratio(qC,n)*ln2),("cpio",ratio(mb,n)*ln2),
  ("tar",ratio(pP,n)*ln2),("7z",ratio(jf,n)*ln2),("zip",
  ratio(p5,n)*ln2),("zlib",ratio(nO,n)*ln2),("gzip",ratio(
  mG,n)*ln2),("xz",ratio(sD,n)*ln2),("bzip2",ratio(
  j7,n)*ln2),("lzx",ratio(o9,n)*ln2),("lznt1",ratio(
  kL,n)*ln2),("lzrw",ratio(m4,n)*ln2),("lzjb",ratio(
  mZ,n)*ln2),("lzf",ratio(o3,n)*ln2),("lzma",ratio(
  m0,n)*ln2),("lzo",ratio(o6,n)*ln2),("snappy",ratio(
  ji,n)*ln2),("lz4",ratio(o2,n)*ln2),("zstd",ratio(
  nP,n)*ln2),("brotli",ratio(it,n)*ln2),("deflate",
  ratio(gV,n)*ln2),("lzss",ratio(m5,n)*ln2),("lzw",
  ratio(rD(ids)["total"],n)*ln2),("lz77",ratio(m5,n)*ln2),(
  "adaptive_huffman",ratio(gR(ids),n)*ln2),("elias_delta",
  ratio(s7["totals"]["delta"],n)*ln2),("elias_gamma",ratio(s7[
  "totals"]["gamma"],n)*ln2),("elias_omega",ratio(s7["totals"][
  "omega"],n)*ln2),("package_merge",ratio(pm_c["total"],n)*ln2),(
  "package_merge_l",10.0 if n else 0.0),("golomb",ratio(gol["total"],n)*
  ln2),("golomb_m",float(gol["m"])if n else 0.0),("tans",ratio(tans_c[
  "total_bits"],n)*ln2),("tans_e",float(tans_c["e"])if n else 0.0),(
  "rans",ratio(rans_c["total_bits"],n)*ln2),("rans_e",float(rans_c["e"])
  if n else 0.0),("dmc",ratio(dmc["total_bits"],n)*ln2),("dmc_states",
  float(len(dmc["states"]))if n else 0.0),("repair",rep["per_token"]*ln2)
  ,("repair_g_over_n",rep["g_over_n"]),("ctw",ratio(ctw["total_bits"],n)*
  ln2),("ppm",ppm_pt*ln2),("ppm_escapes_per_token",tN),("bwt_mtf",
  bwt["per_token"]*ln2),("bwt_run_count_share",ratio(bwt["run_count"],bwt
  ["m"])),("lz78",lz_pt*ln2),("lz78_normalized_complexity",tu),(
  "huffman",huff_l*ln2),("shannon_length",pG*ln2),("fixed_length",
  te*ln2),("arithmetic_ideal",h_bits*ln2),("arithmetic_terminated",
  ratio(to+2,n)*ln2 if n else 0.0),("adaptive_arithmetic_alpha_0p5",
  jM*ln2),("simple_good_turing",sgt["h"]),(
  "simple_good_turing_full",sk),("stupid_backoff",sb_h),(
  "katz_backoff",katz_h),("jelinek_mercer",jm_h),("kneser_ney",kn_h),(
  "modified_kneser_ney",mkn_h),("witten_bell",wb_h),("witten_bell_full",
  pY),("perks",iF(freqs,ratio(1,v))[0]),("laplace",
  iF(freqs,1.0)[0]),("jeffreys",iF(freqs,0.5)[0]),(
  "wolpert_wolf",iF(freqs,1/math.sqrt(n)if n else 0.0)[0]),(
  "nsb",tF(freqs)["primary"])]+tb
 nq={"package_merge_l","golomb_m","tans_e","rans_e","simpson",
  "gini_simpson","berger_parker","lz78_normalized_complexity",
  "bwt_run_count_share","ppm_escapes_per_token","repair_g_over_n",
  "dmc_states"}
 t3=sd_b/ln2;entropy_comp=[]
 for label,val in tb:
  val_b=val if label in nq else val/ln2
  entropy_comp.append((label,r12(val_b),r12(val_b-h_bits),r12(ratio(val_b
   ,h_bits)),r12(val_b-per_token),r12(ratio(val_b,per_token)),r12(ratio(
   val_b-h_bits,t3)),r12(ratio(val_b-per_token,t3))))
 exp_h=math.exp(h)if n else 0.0;two_lz=2.0**min(per_token,1000.0)if n else 0.0
 richness_comp=[(label,r12(val),r12(val-exp_h),r12(ratio(val,exp_h)),r12(
  val-two_lz),r12(ratio(val,two_lz)))for label,val in sc]
 shares=(r12(ratio(v1,v)),r12(ratio(v2,v)),r12(ratio(v-v1,v)),r12(ratio(
  v1,n)),r12(ratio(2*v2,n)))
 first_pos={}
 for _i,_x in enumerate(ids,1):
  first_pos.setdefault(_x,_i)
 spectrum=[];qU=om=sZ=cum_lz=0.0
 for k in range(1,11):
  group=[x for x in freq if freq[x]==k];count=len(group);qU+=ratio(count,v)
  om+=ratio(k*count,n)
  oG=(count*(k/n)*(-math.log(k/n))/h if n and h>0 else 0.0);sZ+=oG
  idx=[i for i,x in enumerate(ids)if freq[x]==k]
  ry=ratio(sum(occ_lengths[i]for i in idx),b_lz);cum_lz+=ry
  spectrum.append((k,count,r12(ratio(count,v)),r12(ratio(k*count,n)),r12(
   qU),r12(om),r12(oG),r12(sZ),r12(ry),r12
   (cum_lz),r12(tA([occ_lengths[i]for i in idx])),r12(tA([
   first_pos[x]for x in group]))))
 gt=[x for x in freq if freq[x]>10]
 gt_ent=sum((freq[x]/n)*(-math.log(freq[x]/n))/h for x in gt)if n and h>0 else 0.0
 gt_idx=[i for i,x in enumerate(ids)if freq[x]>10]
 gt_lz=ratio(sum(occ_lengths[i]for i in gt_idx),b_lz)
 spectrum.append(("gt10",len(gt),r12(ratio(len(gt),v)),r12(ratio(sum(freq
  [x]for x in gt),n)),r12(ratio(v,v)),r12(ratio(n,n)),r12(gt_ent),r12(
  sZ+gt_ent),r12(gt_lz),r12(cum_lz+gt_lz),r12(tA([occ_lengths[i
  ]for i in gt_idx])),r12(tA([first_pos[x]for x in gt]))))
 oi=(h_bits,per_token)
 iG=hX(x for x,f in freq.items()if f>=3);per_id=[]
 tS,tR={},{}
 for ident in iG:
  f=freq[ident];p=ratio(f,n);pE= -math.log2(p)if p>0 else 0.0
  term= -p*math.log(p)if p>0 else 0.0;tI=list(ids);tI.remove(ident)
  sx=[x for x in ids if x!=ident]
  def leave(seq):
   si=kx(seq)
   hb=(eC(si)/math.log(2)if seq else 0.0)
   vals=(hb,ratio(cB(seq)["total"],len(seq)))
   out=[r12(x)for x in vals]
   for val,base in zip(vals,oi):
    out.append(r12(val-base));out.append(r12(ratio(val,base)))
   return tuple(out),vals
  occ,rQ=leave(tI);typ,sv=leave(sx)
  tS[ident]=sv[1]-oi[1];tR[ident]=rQ[1]-oi[1]
  lR=sum(occ_lengths[i]for i,x in enumerate(ids)if x==ident)
  per_id.append((ident,f,r12(p),r12(pE),r12(term),r12(ratio(term,h
   )),core["covering_counts"].get(ident,0),core["covered_counts"].get(
   ident,0),r12(lR),r12(ratio(lR,b_lz)))+occ+typ)
 if iG:
  n4=[lambda d:d< -0.1,lambda d:-0.1<=d< -0.01,lambda d:-0.01<=d<0
   ,lambda d:0<=d<0.01,lambda d:0.01<=d<0.1,lambda d:d>=0.1]
  sP=[hX(x for x in iG if test(tS[x]))for
   test in n4]
  ow=sorted(iG,key=lambda x:(-freq[x],repr(x)))
  q1=sorted(iG,key=lambda x:(freq[x],repr(x)))
  def entry(x):
   p=ratio(freq[x],n)
   return(x,freq[x],r12(-math.log2(p))if p>0 else 0.0,r12(sum(occ_lengths
    [i]for i,y in enumerate(ids)if y==x)),r12(tS[x]),r12(tR[x])
    )
  eligible=(len(iG),stats4([tS[x]for x in iG]),
   stats4([tR[x]for x in iG]),[(len(bd),bd)for bd in
   sP],[entry(x)for x in ow[:10]],[entry(x)for x in q1[
   :10]],per_id)
 else:
  eligible=(0,(0.0,)*4,(0.0,)*4,[(0,[])]*6,[],[],[])
 if n and v:
  vals=list(freq.values())
  summary=[r12(v/n),r12(n/v),r12(pf(vals)),r12(tM(vals))]
  bands={"above_mean":hX(x for x,f in freq.items()if f*v>n),
   "at_mean":hX(x for x,f in freq.items()if f*v==n),
   "below_mean":hX(x for x,f in freq.items()if f*v<n)}
 else:
  summary=[0.0,0.0,0.0,0.0];bands={"above_mean":[],"at_mean":[],"below_mean":[]}
 return{"plugin":plugin,"duoquadragesary":ce,"primary"
  :r12(primary),"variants":variants,"entropy_comp":entropy_comp,
  "richness_comp":richness_comp,"shares":shares,"spectrum":spectrum,
  "eligible":eligible,"summary":summary,"bands":bands}
def nE(ids):
 freq=kx(ids);n=len(ids)
 if not n:
  return[0.0,0.0,0.0]
 desc=sorted(freq.values(),reverse=True)
 return[r12(sum(desc[:min(k,len(desc))])/n)for k in(1,5,10)]
def oq():
 return[p.read_text(errors="replace")for p in sorted(REPO.rglob("*.md"))]
def ke():
 out=[]
 for text in oq():
  out+=re.findall(r"analyze_results identifier-duoquadragesary-escape",
   text,flags=re.IGNORECASE)
 return out
def fd():
 return sum(len(re.findall(r"identifier-duoquadragesary-escape",t,flags=
  re.IGNORECASE))for t in oq())
def test_analyze_results_identifier_duoquadragesary_escape_total():
 ids=dU();assert len(ids)==EXPECTED_TOTAL
 assert len(set(ids))==EXPECTED_DISTINCT
def test_analyze_results_identifier_duoquadragesary_escape_maximum():
 ids=dU()
 assert max(kx(ids).values())==EXPECTED_MAX_FREQUENCY
 assert ic(ids,EXPECTED_MAX_FREQUENCY)==EXPECTED_MAX_SORTED
def test_analyze_results_identifier_duoquadragesary_escape_minimum():
 ids=dU()
 assert min(kx(ids).values())==EXPECTED_MIN_FREQUENCY
 assert ic(ids,EXPECTED_MIN_FREQUENCY)==EXPECTED_MIN_SORTED
def test_analyze_results_identifier_duoquadragesary_escape_plugin():
 tP=bP(dU())
 assert tP["plugin"]==EXPECTED_PLUGIN;h=EXPECTED_PLUGIN[0]
 assert abs(EXPECTED_PLUGIN[1]-h/math.log(2))<1e-9
 assert abs(EXPECTED_PLUGIN[3]-math.exp(h))<1e-9
def test_analyze_results_identifier_duoquadragesary_escape_primary():
 tP=bP(dU())
 assert tP["duoquadragesary"]==EXPECTED_DUOQUADRAGESARY
 assert tP["primary"]==EXPECTED_PRIMARY;prim=EXPECTED_DUOQUADRAGESARY[0]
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
  "duoquadragesary_digit_chars","backslash_chars",
  "henaquadragesary_digit_chars","x_chars","octal_digit_chars",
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
 assert sum(prim[42][22][17][1])==2*prim[42][23];assert len(prim[42][22][17][1])==42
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
 assert prim[42][39]==(0,11,0);assert len(EXPECTED_DUOQUADRAGESARY[1])==121
 assert EXPECTED_DUOQUADRAGESARY[1][0][0]=="duoquadragesary"
 assert EXPECTED_DUOQUADRAGESARY[1][1][0]=="henaquadragesary"
 assert EXPECTED_DUOQUADRAGESARY[1][2][0]=="quadragesary"
 assert EXPECTED_DUOQUADRAGESARY[1][3][0]=="enneatriacontary"
 assert EXPECTED_DUOQUADRAGESARY[1][4][0]=="octatriacontary"
 assert EXPECTED_DUOQUADRAGESARY[1][5][0]=="heptatriacontary"
 assert EXPECTED_DUOQUADRAGESARY[1][6][0]=="hexatriacontary"
 assert EXPECTED_DUOQUADRAGESARY[1][7][0]=="pentatriacontary"
 assert EXPECTED_DUOQUADRAGESARY[1][8][0]=="tetratriacontary"
 assert EXPECTED_DUOQUADRAGESARY[1][9][0]=="tritriacontary"
 assert EXPECTED_DUOQUADRAGESARY[1][10][0]=="dotriacontary"
 assert EXPECTED_DUOQUADRAGESARY[1][11][0]=="hentriacontary"
 assert EXPECTED_DUOQUADRAGESARY[1][12][0]=="triacontary"
 assert EXPECTED_DUOQUADRAGESARY[1][13][0]=="enneaicosary"
 assert EXPECTED_DUOQUADRAGESARY[1][14][0]=="octaicosary"
 assert EXPECTED_DUOQUADRAGESARY[1][15][0]=="heptaicosary"
 assert EXPECTED_DUOQUADRAGESARY[1][16][0]=="hexaicosary"
 assert EXPECTED_DUOQUADRAGESARY[1][17][0]=="pentaicosary"
 assert EXPECTED_DUOQUADRAGESARY[1][18][0]=="icositetradary"
 assert EXPECTED_DUOQUADRAGESARY[1][19][0]=="icositridary"
 assert EXPECTED_DUOQUADRAGESARY[1][20][0]=="icosididary"
 assert EXPECTED_DUOQUADRAGESARY[1][21][0]=="icosihenary"
 assert EXPECTED_DUOQUADRAGESARY[1][22][0]=="icosary"
 assert EXPECTED_DUOQUADRAGESARY[1][23][0]=="enneadecary"
 assert EXPECTED_DUOQUADRAGESARY[1][24][0]=="octodecary"
 assert EXPECTED_DUOQUADRAGESARY[1][25][0]=="heptadecary"
 assert EXPECTED_DUOQUADRAGESARY[1][26][0]=="hexadecary"
 assert EXPECTED_DUOQUADRAGESARY[1][27][0]=="pentadecary"
 assert EXPECTED_DUOQUADRAGESARY[1][28][0]=="tetradecary"
 assert EXPECTED_DUOQUADRAGESARY[1][29][0]=="tridecary"
 assert EXPECTED_DUOQUADRAGESARY[1][30][0]=="duodecary"
 assert EXPECTED_DUOQUADRAGESARY[1][31][0]=="undecary"
 assert EXPECTED_DUOQUADRAGESARY[1][32][0]=="nonary"
 assert EXPECTED_DUOQUADRAGESARY[1][33][0]=="octonary"
 assert EXPECTED_DUOQUADRAGESARY[1][34][0]=="septenary"
 assert EXPECTED_DUOQUADRAGESARY[1][35][0]=="senary"
 assert EXPECTED_DUOQUADRAGESARY[1][36][0]=="quinary"
 assert EXPECTED_DUOQUADRAGESARY[1][37][0]=="quaternary"
 assert EXPECTED_DUOQUADRAGESARY[1][38][0]=="ternary"
 assert EXPECTED_DUOQUADRAGESARY[1][39][0]=="decimal"
 assert EXPECTED_DUOQUADRAGESARY[1][40][0]=="binary"
 assert EXPECTED_DUOQUADRAGESARY[1][41][0]=="hex"
 assert EXPECTED_DUOQUADRAGESARY[1][42][0]=="octal"
 assert EXPECTED_DUOQUADRAGESARY[1][43][0]=="shell"
 assert EXPECTED_DUOQUADRAGESARY[1][44][0]=="regex"
 assert EXPECTED_DUOQUADRAGESARY[1][45][0]=="js"
 assert EXPECTED_DUOQUADRAGESARY[1][46][0]=="css"
 assert EXPECTED_DUOQUADRAGESARY[1][47][0]=="hent"
 assert EXPECTED_DUOQUADRAGESARY[1][48][0]=="uesc"
 assert EXPECTED_DUOQUADRAGESARY[1][49][0]=="utf7"
 assert EXPECTED_DUOQUADRAGESARY[1][50][0]=="puny"
 assert EXPECTED_DUOQUADRAGESARY[1][51][0]=="pct"
 assert EXPECTED_DUOQUADRAGESARY[1][52][0]=="qp"
 assert EXPECTED_DUOQUADRAGESARY[1][53][0]=="base91"
 assert EXPECTED_DUOQUADRAGESARY[1][54][0]=="z85"
 assert EXPECTED_DUOQUADRAGESARY[1][55][0]=="base45"
 assert EXPECTED_DUOQUADRAGESARY[1][56][0]=="base62"
 assert EXPECTED_DUOQUADRAGESARY[1][57][0]=="base58"
 assert EXPECTED_DUOQUADRAGESARY[1][58][0]=="base85"
 assert EXPECTED_DUOQUADRAGESARY[1][59][0]=="base16"
 assert EXPECTED_DUOQUADRAGESARY[1][60][0]=="base32"
 assert EXPECTED_DUOQUADRAGESARY[1][61][0]=="base64"
 assert EXPECTED_DUOQUADRAGESARY[1][62][0]=="yenc"
 assert EXPECTED_DUOQUADRAGESARY[1][63][0]=="xxe"
 assert EXPECTED_DUOQUADRAGESARY[1][64][0]=="uue"
 assert EXPECTED_DUOQUADRAGESARY[1][65][0]=="hqx"
 assert EXPECTED_DUOQUADRAGESARY[1][66][0]=="hog"
 assert EXPECTED_DUOQUADRAGESARY[1][67][0]=="grp"
 assert EXPECTED_DUOQUADRAGESARY[1][68][0]=="wad"
 assert EXPECTED_DUOQUADRAGESARY[1][69][0]=="pak"
 assert EXPECTED_DUOQUADRAGESARY[1][70][0]=="zoo"
 assert EXPECTED_DUOQUADRAGESARY[1][71][0]=="arc"
 assert EXPECTED_DUOQUADRAGESARY[1][72][0]=="lha"
 assert EXPECTED_DUOQUADRAGESARY[1][73][0]=="arj"
 assert EXPECTED_DUOQUADRAGESARY[1][74][0]=="cab"
 assert EXPECTED_DUOQUADRAGESARY[1][75][0]=="rar"
 assert EXPECTED_DUOQUADRAGESARY[1][76][0]=="ar"
 assert EXPECTED_DUOQUADRAGESARY[1][77][0]=="cpio"
 assert EXPECTED_DUOQUADRAGESARY[1][78][0]=="tar"
 assert EXPECTED_DUOQUADRAGESARY[1][79][0]=="7z"
 assert EXPECTED_DUOQUADRAGESARY[1][80][0]=="zip"
 assert EXPECTED_DUOQUADRAGESARY[1][81][0]=="zlib"
 assert EXPECTED_DUOQUADRAGESARY[1][82][0]=="gzip"
 assert prim[42][22][7][0]=="x_marker_count"
 assert prim[42][22][8][0]=="duoquadragesary_digit_count"
 assert prim[42][22][9][0]=="backslase_count"
 assert prim[42][22][10][0]=="henaquadragesary_digit_count"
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
 assert EXPECTED_DUOQUADRAGESARY[1][83][0]=="xz"
 for row in EXPECTED_DUOQUADRAGESARY[1]:
  assert abs(row[2]-(prim[0]-row[1]))<1e-9;assert abs(row[4]-(row[1]-prim[0]))<1e-9
 token=EXPECTED_DUOQUADRAGESARY[2];assert len(token[0])==min(10,prim[11]+prim[17])
 assert len(token[1])==min(10,prim[11]+prim[17])
 for elem in token[0]+token[1]:
  assert elem[2]in("literal","rep_match","explicit_match","uncompressed")
  assert elem[6]>0
  if elem[2]=="literal":
   assert elem[4]==1
  elif elem[2]in("rep_match","explicit_match"):
   assert elem[4]>=2;assert elem[5]>=1
def test_analyze_results_identifier_duoquadragesary_escape_prefix():
 rows=EXPECTED_DUOQUADRAGESARY[3];prim=EXPECTED_DUOQUADRAGESARY[0]
 assert rows[-1][0]==EXPECTED_TOTAL;assert rows[-1][2]==prim[0]
 for row in rows:
  assert abs(row[3]-row[2]/row[0])<1e-9;assert abs(row[4]-row[2]/row[0])<1e-9
def test_analyze_results_identifier_duoquadragesary_escape_variants():
 tP=bP(dU())
 assert tP["variants"]==EXPECTED_VARIANTS;rows=EXPECTED_VARIANTS[0]
 assert len(rows)==71
 for row in rows:
  assert row[3]+row[4]==row[1];assert row[5]>=row[7]
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
  assert row[10]is True or(row[0]=="data_8bit"and EXPECTED_DISTINCT>256),row[
   0]
def test_analyze_results_identifier_duoquadragesary_escape_nv_sens():
 nv=EXPECTED_VARIANTS[1]
 assert[r[0]for r in nv]==["first_half","second_half","even_positions",
  "odd_positions"]
 for row in nv:
  assert row[3]+row[4]==row[1];assert row[10]is True
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
 sens=EXPECTED_VARIANTS[2];assert len(sens)==2
 for row in sens:
  assert row[10]is True;assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_duoquadragesary_escape_comp():
 tP=bP(dU())
 assert tP["entropy_comp"]==EXPECTED_ENTROPY_COMP
 assert len(EXPECTED_ENTROPY_COMP)==154
 assert[r[0]for r in EXPECTED_ENTROPY_COMP[:6]]==["duoquadragesary",
  "henaquadragesary","quadragesary","enneatriacontary","octatriacontary",
  "heptatriacontary"]
 for row in EXPECTED_ENTROPY_COMP:
  assert abs(row[2]-(row[1]-EXPECTED_PLUGIN[1]))<1e-9
  assert abs(row[4]-(row[1]-EXPECTED_PRIMARY))<1e-9
 assert tP["richness_comp"]==EXPECTED_RICHNESS_COMP
 assert len(EXPECTED_RICHNESS_COMP)==14;assert tP["shares"]==EXPECTED_SHARES
 assert abs(EXPECTED_RICHNESS_COMP[-1][1]-EXPECTED_DISTINCT/
  EXPECTED_TOTAL)<1e-9
def test_analyze_results_identifier_duoquadragesary_escape_spectrum():
 tP=bP(dU())
 assert tP["spectrum"]==EXPECTED_SPECTRUM
 assert[r[0]for r in EXPECTED_SPECTRUM]==list(range(1,11))+["gt10"]
 assert sum(r[1]for r in EXPECTED_SPECTRUM)==EXPECTED_DISTINCT
 assert EXPECTED_SPECTRUM[-1][4]==1.0;assert EXPECTED_SPECTRUM[-1][5]==1.0
 assert EXPECTED_SPECTRUM[-1][9]==1.0
def test_analyze_results_identifier_duoquadragesary_escape_eligible():
 tP=bP(dU())
 assert tP["eligible"]==EXPECTED_ELIGIBLE
def test_analyze_results_identifier_duoquadragesary_escape_elig_ids():
 qG=[]
 for count,band in EXPECTED_ELIGIBLE[3]:
  assert count==len(band);assert band==sorted(band);qG+=band
 assert len(EXPECTED_ELIGIBLE[3])==6;assert len(qG)==EXPECTED_ELIGIBLE[0]
 assert len(set(qG))==len(qG);per_id=EXPECTED_ELIGIBLE[6]
 assert[e[0]for e in per_id]==sorted(qG);assert all(e[1]>=3 for e in per_id)
 for entry in per_id:
  assert len(entry)==22;assert abs(entry[2]-entry[1]/EXPECTED_TOTAL)<1e-9
  assert abs(entry[3]+math.log2(entry[2]))<1e-9;assert entry[6]>=1
  assert entry[7]<=entry[1];assert entry[8]>=0.0;assert 0.0<=entry[9]<=1.0
  assert abs(entry[14]-(entry[11]-EXPECTED_PRIMARY))<1e-9
  assert abs(entry[20]-(entry[17]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_duoquadragesary_escape_elig_order():
 top_f=[e[1]for e in EXPECTED_ELIGIBLE[4]]
 qI=[e[1]for e in EXPECTED_ELIGIBLE[5]]
 assert top_f==sorted(top_f,reverse=True);assert qI==sorted(qI)
 for stats in EXPECTED_ELIGIBLE[1:3]:
  assert stats[2]<=stats[1]<=stats[3];assert stats[2]<=stats[0]<=stats[3]
def test_analyze_results_identifier_duoquadragesary_escape_summary():
 tP=bP(dU())
 assert tP["summary"]==EXPECTED_SUMMARY
 assert abs(EXPECTED_SUMMARY[0]-EXPECTED_DISTINCT/EXPECTED_TOTAL)<1e-9
 assert abs(EXPECTED_SUMMARY[1]-EXPECTED_TOTAL/EXPECTED_DISTINCT)<1e-9
def test_analyze_results_identifier_duoquadragesary_escape_bands():
 tP=bP(dU())
 assert tP["bands"]==EXPECTED_BANDS
 counts={k:len(v)for k,v in EXPECTED_BANDS.items()}
 assert counts==EXPECTED_BAND_COUNTS;assert sum(counts.values())==EXPECTED_DISTINCT
def test_analyze_results_identifier_duoquadragesary_escape_top_shares():
 ids=dU();assert nE(ids)==EXPECTED_TOP_SHARES
 assert EXPECTED_TOP_SHARES[0]<=EXPECTED_TOP_SHARES[1]
 assert EXPECTED_TOP_SHARES[1]<=EXPECTED_TOP_SHARES[2]
def test_analyze_results_identifier_duoquadragesary_escape_top10():
 freq=kx(dU())
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_TOP10
def test_analyze_results_identifier_duoquadragesary_escape_bottom10():
 freq=kx(dU())
 ranked=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_BOTTOM10
def test_analyze_results_identifier_duoquadragesary_escape_dist():
 freq=kx(dU())
 dist=dict(sorted(Counter(freq.values()).items()));assert dist==EXPECTED_FOF
 assert sum(dist.values())==EXPECTED_DISTINCT
 assert sum(f*c for f,c in dist.items())==EXPECTED_TOTAL
def test_analyze_results_identifier_duoquadragesary_escape_probes():
 gamma=0.5772156649015328606;assert abs(s4(1)+gamma)<1e-9
 assert abs(su(1)-math.pi**2/6)<1e-9;assert gd(5)=="00101"
 assert f9(5)=="01101";assert gh(4)=="101000"
 assert c6(1)==[0];assert c6(2)==[1]
 assert c6(3)==[0,0];assert c6(4)==[1,0]
 assert e6(0)==8
 assert bL(b"","primary",64,b"\r\n")==(b"",0,(0,0,0,
  0,0,0,0,-1,0,0,0,0.0,0,(0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0
  ,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0),0,0),[])
 assert bL(b"\x00","primary",64,b"\r\n")[0]==b"\\x00"
 assert bL(b"Hello","primary",64,b"\r\n")[0]==b"\\x1U\\x2H\\x2O"b"\\x2O\\x2R"
 assert bL(b"\x00\xff","primary",64,b"\r\n")[0]==b"\\x00\\x63"
 assert bL(b"\x00\x01\x0a\xff","minimal",64,b"\r\n")[
  0]==b"\\x0\\x1\\xA\\x63"
 assert bL(b"\x00\xff","heptaicosesc",64,b"\r\n")[0]\
  ==b"\\a00\\a9C"
 assert bw(b"\\a00\\a9C\r\n","heptaicosesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bw(b"\\a9D\r\n","heptaicosesc",64,
  b"\r\n",[4])is None
 assert bL(b"\x00\xff","henaquadragesc",64,b"\r\n")[
  0]==b"\\x00\\x69"
 assert bw(b"\\x00\\x69\r\n","henaquadragesc",
  64,b"\r\n",[8])==b"\x00\xff"
 assert bw(b"\\x6A\r\n","henaquadragesc",64,
  b"\r\n",[4])is None
 assert bL(b"\x00\xff","quadragesc",64,b"\r\n")[0]==b"\\x00\\x6F"
 assert bw(b"\\x00\\x6F\r\n","quadragesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bw(b"\\x6G\r\n","quadragesc",64,b"\r\n"
  ,[4])is None
 assert bL(b"\x00\xff","enneatriacontesc",64,b"\r\n"
  )[0]==b"\\x00\\x6L"
 assert bw(b"\\x00\\x6L\r\n","enneatriacontesc"
  ,64,b"\r\n",[8])==b"\x00\xff"
 assert bw(b"\\x6M\r\n","enneatriacontesc",64,
  b"\r\n",[4])is None
 assert bL(b"\x00\xff","octatriacontesc",64,b"\r\n")[
  0]==b"\\x00\\x6R"
 assert bw(b"\\x00\\x6R\r\n","octatriacontesc",
  64,b"\r\n",[8])==b"\x00\xff"
 assert bw(b"\\x6S\r\n","octatriacontesc",64,
  b"\r\n",[4])is None
 assert bL(b"\x00\xff","heptatriacontesc",64,b"\r\n"
  )[0]==b"\\x00\\x6X"
 assert bw(b"\\x00\\x6X\r\n","heptatriacontesc"
  ,64,b"\r\n",[8])==b"\x00\xff"
 assert bw(b"\\x6Y\r\n","heptatriacontesc",64,
  b"\r\n",[4])is None
 assert bL(b"\x00\xff","hexatriacontesc",64,b"\r\n")[
  0]==b"\\x00\\x73"
 assert bw(b"\\x00\\x73\r\n","hexatriacontesc",
  64,b"\r\n",[8])==b"\x00\xff"
 assert bw(b"\\x74\r\n","hexatriacontesc",64,
  b"\r\n",[4])is None
 assert bL(b"\x00\xff","pentatriacontesc",64,b"\r\n"
  )[0]==b"\\x00\\x7A"
 assert bw(b"\\x00\\x7A\r\n","pentatriacontesc"
  ,64,b"\r\n",[8])==b"\x00\xff"
 assert bw(b"\\x7B\r\n","pentatriacontesc",64,
  b"\r\n",[4])is None
 assert bL(b"\x00\xff","tetratriacontesc",64,b"\r\n"
  )[0]==b"\\v00\\v7H"
 assert bw(b"\\v00\\v7H\r\n","tetratriacontesc"
  ,64,b"\r\n",[8])==b"\x00\xff"
 assert bw(b"\\v7I\r\n","tetratriacontesc",64,
  b"\r\n",[4])is None
 assert bL(b"\x00\xff","tritriacontesc",64,b"\r\n")[
  0]==b"\\b00\\b7O"
 assert bw(b"\\b00\\b7O\r\n","tritriacontesc",
  64,b"\r\n",[8])==b"\x00\xff"
 assert bw(b"\\b7P\r\n","tritriacontesc",64,
  b"\r\n",[4])is None
 assert bL(b"\x00\xff","dotriacontesc",64,b"\r\n")[0
  ]==b"\\r00\\r7V"
 assert bw(b"\\r00\\r7V\r\n","dotriacontesc",64
  ,b"\r\n",[8])==b"\x00\xff"
 assert bw(b"\\r80\r\n","dotriacontesc",64,
  b"\r\n",[4])is None
 assert bL(b"\x00\xff","hentriacontesc",64,b"\r\n")[
  0]==b"\\f00\\f87"
 assert bw(b"\\f00\\f87\r\n","hentriacontesc",
  64,b"\r\n",[8])==b"\x00\xff"
 assert bw(b"\\f88\r\n","hentriacontesc",64,
  b"\r\n",[4])is None
 assert bL(b"\x00\xff","triacontesc",64,b"\r\n")[0]\
  ==b"\\m00\\m8F"
 assert bw(b"\\m00\\m8F\r\n","triacontesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bw(b"\\m8G\r\n","triacontesc",64,
  b"\r\n",[4])is None
 assert bL(b"\x00\xff","enneaicosesc",64,b"\r\n")[0]\
  ==b"\\l00\\l8N"
 assert bw(b"\\l00\\l8N\r\n","enneaicosesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bw(b"\\l8O\r\n","enneaicosesc",64,
  b"\r\n",[4])is None
 assert bL(b"\x00\xff","octaicosesc",64,b"\r\n")[0]\
  ==b"\\j00\\j93"
 assert bw(b"\\j00\\j93\r\n","octaicosesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bw(b"\\j94\r\n","octaicosesc",64,
  b"\r\n",[4])is None
 assert bL(b"\x00\xff","hexaicosesc",64,b"\r\n")[0]\
  ==b"\\z00\\z9L"
 assert bw(b"\\z00\\z9L\r\n","hexaicosesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bw(b"\\z9M\r\n","hexaicosesc",64,
  b"\r\n",[4])is None
 assert bL(b"\x00\xff","pentaicosesc",64,b"\r\n")[0]\
  ==b"\\y00\\yA5"
 assert bw(b"\\y00\\yA5\r\n","pentaicosesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bw(b"\\yA6\r\n","pentaicosesc",64,
  b"\r\n",[4])is None
 assert bL(b"\x00\xff","icositetresc",64,b"\r\n")[0]\
  ==b"\\k00\\kAF"
 assert bw(b"\\k00\\kAF\r\n","icositetresc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bw(b"\\kB0\r\n","icositetresc",64,
  b"\r\n",[4])is None
 assert bL(b"\x00\xff","icositriesc",64,b"\r\n")[0]\
  ==b"\\g00\\gB2"
 assert bw(b"\\g00\\gB2\r\n","icositriesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bw(b"\\gB3\r\n","icositriesc",64,
  b"\r\n",[4])is None
 assert bL(b"\x00\xff","icosididesc",64,b"\r\n")[0]\
  ==b"\\v00\\vBD"
 assert bw(b"\\v00\\vBD\r\n","icosididesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bw(b"\\vBE\r\n","icosididesc",64,
  b"\r\n",[4])is None
 assert bL(b"\x00\xff","icosihenesc",64,b"\r\n")[0]\
  ==b"\\w00\\wC3"
 assert bw(b"\\w00\\wC3\r\n","icosihenesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bw(b"\\wC4\r\n","icosihenesc",64,
  b"\r\n",[4])is None
 assert bL(b"\x00\xff","icosaesc",64,b"\r\n")[0]==b"\\i00\\iCF"
 assert bw(b"\\i00\\iCF\r\n","icosaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bw(b"\\iCG\r\n","icosaesc",64,b"\r\n",[
  4])is None
 assert bL(b"\x00\xff","enneaesc",64,b"\r\n")[0]==b"\\n00\\nD8"
 assert bw(b"\\n00\\nD8\r\n","enneaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bw(b"\\nD9\r\n","enneaesc",64,b"\r\n",[
  4])is None
 assert bL(b"\x00\xff","octaesc",64,b"\r\n")[0]==b"\\o00\\oE3"
 assert bw(b"\\o00\\oE3\r\n","octaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bw(b"\\oE4\r\n","octaesc",64,b"\r\n",[4
  ])is None
 assert bL(b"\x00\xff","heptaesc",64,b"\r\n")[0]==b"\\e00\\eF0"
 assert bw(b"\\e00\\eF0\r\n","heptaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bw(b"\\eF1\r\n","heptaesc",64,b"\r\n",[
  4])is None
 assert bL(b"\x00\xff","hexaesc",64,b"\r\n")[0]==b"\\h00\\hFF"
 assert bw(b"\\h00\\hFF\r\n","hexaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bw(b"\\hff\r\n","hexaesc",64,b"\r\n",[4
  ])is None
 assert bL(b"\x00\xff","pentaesc",64,b"\r\n")[0]==b"\\p000\\p120"
 assert bw(b"\\p000\\p120\r\n","pentaesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bw(b"\\p121\r\n","pentaesc",64,b"\r\n",
  [5])is None
 assert bL(b"\x00\xff","tetraesc",64,b"\r\n")[0]==b"\\q000\\q143"
 assert bw(b"\\q000\\q143\r\n","tetraesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bw(b"\\q144\r\n","tetraesc",64,b"\r\n",
  [5])is None
 assert bL(b"\x00\xff","triesc",64,b"\r\n")[0]==b"\\t000\\t168"
 assert bw(b"\\t000\\t168\r\n","triesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bw(b"\\t169\r\n","triesc",64,b"\r\n",[5
  ])is None
 assert bL(b"\x00\xff","duoesc",64,b"\r\n")[0]==b"\\d000\\d193"
 assert bL(b"\x00\xff","unesc",64,b"\r\n")[0]==b"\\u000\\u212"
 assert bL(b"\x00\xff","nonesc",64,b"\r\n")[0]==b"\\9000\\9313"
 assert bL(b"\x00\xff","octesc",64,b"\r\n")[0]==b"\\8000\\8377"
 assert bL(b"\x00\xff","septesc",64,b"\r\n")[0]==b"\\7000\\7513"
 assert bL(b"\x00\xff","ternesc",64,b"\r\n")[0]==b"\\t000000\\t100110"
 assert bL(b"Hi&<>$'\\\x00","chrprint",64,b"\r\n")[0
  ]==b"Hi&<>$'\\x28\\x00"
 assert bw(b"\\x00\r\n","primary",64,b"\r\n",[4
  ])==b"\x00"
 assert bw(b"\\x1U\\x2H\r\n","primary",64,
  b"\r\n",[8])==b"He"
 assert bw(b"\\x63\r\n","primary",64,b"\r\n",[4
  ])==b"\xff"
 assert bw(b"\\x0a\r\n","primary",64,b"\r\n",[4
  ])==b"$"
 assert bw(b"\\x0b\r\n","primary",64,b"\r\n",[4
  ])==b"%"
 assert bw(b"\\x0c\r\n","primary",64,b"\r\n",[4
  ])==b"&"
 assert bw(b"\\x0d\r\n","primary",64,b"\r\n",[4
  ])==b"'"
 assert bw(b"\\x0e\r\n","primary",64,b"\r\n",[4
  ])==b"("
 assert bw(b"\\x0f\r\n","primary",64,b"\r\n",[4
  ])==b")"
 assert bw(b"\\x0g\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bw(b"\\x0h\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bw(b"\\x0i\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bw(b"\\x0j\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bw(b"\\x0k\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bw(b"\\x0l\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bw(b"\\x0m\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bw(b"\\x0n\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bw(b"\\x0o\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bw(b"\\x0p\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bw(b"\\x0q\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bw(b"\\x0r\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bw(b"\\x0s\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bw(b"\\x0t\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bw(b"\\x0u\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bw(b"\\x0v\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bw(b"\\x0w\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bw(b"\\x0x\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bw(b"\\x0y\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bw(b"\\x0z\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bw(b"\\x64\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bw(b"\\xff\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bw(b"\\x0Z\r\n","primary",64,b"\r\n",[4
  ])==b"#"
 assert bw(b"\\v00\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bw(b"x00\r\n","primary",64,b"\r\n",[3])is None
 assert bw(b"\\x0\r\n","primary",64,b"\r\n",[3]
  )is None
 assert bw(b"\\x0\\x1\\xA\\x63\r\n","minimal",
  64,b"\r\n",[13])==b"\x00\x01\x0a\xff"
 assert bw(b"\\x00\r\n","minimal",64,b"\r\n",[4
  ])is None
 assert bw(b"\\d000\\d193\r\n","duoesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bw(b"\\d194\r\n","duoesc",64,b"\r\n",[5
  ])is None
 assert bw(b"\\u000\\u212\r\n","unesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bw(b"\\u213\r\n","unesc",64,b"\r\n",[5]
  )is None
 assert bw(b"\\9000\\9313\r\n","nonesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bw(b"\\9314\r\n","nonesc",64,b"\r\n",[5
  ])is None
 assert bw(b"\\8000\\8377\r\n","octesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bw(b"\\8400\r\n","octesc",64,b"\r\n",[5
  ])is None
 assert bw(b"\\7000\\7513\r\n","septesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bw(b"\\7514\r\n","septesc",64,b"\r\n",[
  5])is None
 assert bw(b"\\t000000\\t100110\r\n","ternesc",
  64,b"\r\n",[16])==b"\x00\xff"
 assert bw(b"\\t100111\r\n","ternesc",64,
  b"\r\n",[8])is None
 assert bL(b"\x00\xff","quinesc",64,b"\r\n")[0]==b"\\50000\\52010"
 assert bw(b"\\50000\\52010\r\n","quinesc",64,
  b"\r\n",[12])==b"\x00\xff"
 assert bL(b"\x00\xff","quatesc",64,b"\r\n")[0]==b"\\q0000\\q3333"
 assert bw(b"\\q0000\\q3333\r\n","quatesc",64,
  b"\r\n",[12])==b"\x00\xff"
 assert bw(b"Hi&<>$'\\x28\\x00\r\n","chrprint",
  64,b"\r\n",[15])==b"Hi&<>$'\\\x00"
 assert bw(b"\\x00 \r\n","primary",64,b"\r\n",[
  5])is None
 assert bw(b"\\x00\t\r\n","primary",64,b"\r\n",
  [5])is None
 assert bw(b"\xff\\n00\r\n","primary",64,
  b"\r\n",[5])is None
 oa=bL(b"foob","check",64,b"\r\n")
 r4=bw(oa[0]+b"\r\n","check",64,
  b"\r\n",[len(r)for r in oa[3]])
 assert r4[:4]==b"foob";assert len(r4)==8
 single=cB(["a","a","a","a","a"]);assert single["decode_ok"]is True
 assert single["chunks"]==1;assert single["total"]==sum(single["split"].values())
 assert single["header"]+single["payload"]==single["total"]
 assert single["header_vals"][1]=="IDENTIFIERS";assert single["header_vals"][2]==64
 assert single["header_bytes"]==(b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["duoquadragesary_text"].startswith(
  b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["duoquadragesary_text"].endswith(
  b"-----END IDENTIFIERS-----\r\n")
 assert single["fields"][7]==("x_marker_count",single["data_bytes"])
 assert single["fields"][8]==("duoquadragesary_digit_count",2*single[
  "data_bytes"])
 assert single["fields"][9]==("backslase_count",single["data_bytes"])
 assert single["fields"][10]==("henaquadragesary_digit_count",0)
 assert single["fields"][11]==("x_count",0)
 assert single["fields"][12]==("octal_digit_count",0)
 assert single["fields"][16]==("hex_digit_count",0)
 assert single["fields"][20]==("total_digit_count",2*single["data_bytes"]
  )
 assert single["fields"][5][1]==single["data_bytes"]
 assert single["fields"][13][1]==0;assert single["fields"][14][1]<=64
 pair=cB(["a","b","a","b","a","b"]);assert pair["decode_ok"]is True
 assert pair["wlit"]==1;seq=["_a"]*20+["B"]*5+["c","d","e"]
 core=cB(seq);assert core["decode_ok"]is True
 assert core["covered"]==len(seq);assert core["trailing"]==0
 assert core["header"]+core["payload"]==core["total"]
 rv=cB([f"x{i}"for i in range(70)])
 assert rv["chunks"]==1;assert rv["decode_ok"]is True
 for kw in({"line_size":76},{"line_size":72},{"line_size":0},{
  "alphabet_mode":"boundary","line_size":60},{"alphabet_mode":"minimal"},
  {"alphabet_mode":"henaquadragesc"},{"alphabet_mode":"quadragesc"},{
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
  assert cB(seq,**kw)["decode_ok"]is True,kw
 assert jb(seq)["decode_ok"]is True
 assert fq(seq)["decode_ok"]is True
 assert jm(seq)["decode_ok"]is True
 assert nx(seq)["decode_ok"]is True
 assert nr(seq)["decode_ok"]is True;assert tn(seq)["decode_ok"]is True
 assert qS(seq)["decode_ok"]is True;assert oK(seq)["decode_ok"]is True
 assert pu(seq)["decode_ok"]is True;assert rX(seq)["decode_ok"]is True
 assert jY(seq)["decode_ok"]is True;assert sE(seq)["decode_ok"]is True
 assert jT(seq)["decode_ok"]is True
 assert jT(seq)["decode_ok"]is True
 assert jV(seq)["decode_ok"]is True;assert sA(seq)["decode_ok"]is True
 assert rW(seq)["decode_ok"]is True;assert qD(seq)["decode_ok"]is True
 assert qE(seq)["decode_ok"]is True;assert qK(seq)["decode_ok"]is True
 assert r3(seq)["decode_ok"]is True;assert sO(seq)["decode_ok"]is True
 assert oj(seq)["decode_ok"]is True
 assert k3(seq)["decode_ok"]is True;assert sF(seq)["decode_ok"]is True
 assert p6(seq)["decode_ok"]is True;assert oJ(seq)["decode_ok"]is True
 assert um(seq)["decode_ok"]is True;assert lW(seq)["decode_ok"]is True
 assert rE(seq)["decode_ok"]is True;assert m3(seq)["decode_ok"]is True
 assert o4(seq)["decode_ok"]is True;assert rA(seq)["decode_ok"]is True
 assert o5(seq)["decode_ok"]is True;assert rC(seq)["decode_ok"]is True
 assert k8(seq)["decode_ok"]is True;assert rx(seq)["decode_ok"]is True
 assert p8(seq)["decode_ok"]is True
 assert j6(seq)["decode_ok"]is True
 assert iE(seq)["decode_ok"]is True
 assert o8(seq)["decode_ok"]is True;assert sN(seq)["decode_ok"]is True
 assert gR(seq)==sN(seq)["total"];empty=bP([])
 assert empty["primary"]==0.0;assert empty["eligible"][0]==0
 assert empty["summary"]==[0.0,0.0,0.0,0.0];assert empty["duoquadragesary"][3]==()
 r7=bP(["a"]*20);assert r7["eligible"][0]==1
 assert r7["plugin"][0]==0.0;assert r7["primary"]>0.0
 pg=["a","b","a","c","a","b"];mixed=bP(pg)
 assert mixed["primary"]>0.0
 h_bits= -(0.5*math.log2(0.5)+(1/3)*math.log2(1/3)+(1/6)*math.log2(1/6))
 assert abs(mixed["plugin"][1]-h_bits)<1e-9;assert tL(seq)["decode_ok"]is True
 assert kz(seq)["decode_ok"]is True
 assert pO(seq)["decode_ok"]is True;assert px(seq)["decode_ok"]is True
 assert mg(seq)["decode_ok"]is True;assert rD(seq)["decode_ok"]is True
def test_analyze_results_identifier_duoquadragesary_escape_first_last():
 ids=dU();assert ids[:10]==EXPECTED_FIRST10
 assert ids[-10:]==EXPECTED_LAST10
 digest=hashlib.sha256(repr(ids).encode()).hexdigest();assert digest==EXPECTED_SHA256
 assert ke()==EXPECTED_DOC_ANCHORS
 assert fd()==EXPECTED_DOC_OCCURRENCES
