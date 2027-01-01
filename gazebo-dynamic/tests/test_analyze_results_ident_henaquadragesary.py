"""Static parity contract (#9764): scripts/analyze_results.py identifier-henaquadragesary-escape
item-sequence codelength profile vs documented
anchors (none invented); assumptions in PR body.
EXPECTED tables and comparator core segment live in
analyze_results_ident_henaquadragesary_expected.py (split to stay under the 1048576-byte
inventory threshold)."""
import ast
import hashlib
import heapq
import math
import re
from collections import Counter
from pathlib import Path
from analyze_results_ident_henaquadragesary_expected import (
    EXPECTED_TOTAL,
    EXPECTED_DISTINCT,
    EXPECTED_MAX_FREQUENCY,
    EXPECTED_MAX_SORTED,
    EXPECTED_MIN_FREQUENCY,
    EXPECTED_MIN_SORTED,
    EXPECTED_PLUGIN,
    EXPECTED_HENAQUADRAGESARY,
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
    bK,
    bs,
    aB,
    aT,
    aA,
    aW,
    ap,
    au,
    ar,
    aE,
    ae,
    al,
    af,
    ak,
    ag,
    ah,
    aQ,
    aD,
    aq,
    aC,
    aR,
    aS,
    bk,
    aO,
    a1,
    aP,
    a0,
    aU,
    aV,
    a9,
    a7,
    be,
    bq,
    bc,
    a8,
    br,
    bl,
    a2,
    bm,
    bj,
    bp,
    bt,
    bG,
    bD,
    az,
    aa,
    aj,
    ab,
    ai,
    ac,
    aw,
    aK,
    av,
    aN,
    am,
    at,
    ao,
    ad,
    aH,
    ay,
    an,
    ax,
    aI,
    aJ,
    bf,
    aF,
    aY,
    aG,
    aX,
    aL,
    aM,
    a6,
    a3,
    bb,
    bn,
    ba,
    a5,
    bo,
    bg,
    aZ,
    bh,
    bI,
    bx,
    bE,
    bw,
    b0,
    bv,
    bH,
    bu,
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
def dQ():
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
def kq(ids):
 return Counter(ids)
def h8(ids,target):
 return sorted(x for x,f in kq(ids).items()if f==target)
def pa(vals):
 if not vals:
  return 0.0
 vals=sorted(vals);h=(len(vals)-1)*0.5;lo,hi=math.floor(h),math.ceil(h)
 return vals[lo]+(h-lo)*(vals[hi]-vals[lo])
def tw(vals):
 return sum(vals)/len(vals)if vals else 0.0
def tI(vals):
 if not vals:
  return 0.0
 mu=tw(vals)
 return math.sqrt(sum((v-mu)**2 for v in vals)/len(vals))
def stats4(vals):
 if not vals:
  return(0.0,0.0,0.0,0.0)
 return(r12(tw(vals)),r12(pa(vals)),r12(min(vals)),r12(max(
  vals)))
def vk_of(freq):
 return Counter(f for f in freq.values()if f>0)
def ey(freq):
 freq={x:f for x,f in freq.items()if f>0};n=sum(freq.values())
 if not n:
  return 0.0
 return-sum((f/n)*math.log(f/n)for f in freq.values())
def sZ(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result-=1.0/x;x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(math.log(x)-0.5*inv-inv2/12.0+inv2**2/120.0-inv2**3/252.0)
 return result
def sp(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result+=1.0/(x*x);x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(inv+0.5*inv2+inv*inv2/6.0-inv2**2*inv/30.0+inv2**3*inv/42.0)
 return result
ALPHAS=[10**(-3+0.25*j)for j in range(17)]
def tB(freqs,n=None,v=None,js=None,oW=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 if js is None:
  js=list(range(17))
 if oW is None:
  oW=[0.0]*len(js)
 rows=[]
 for j,lp in zip(js,oW):
  a=ALPHAS[j];big_a=n+v*a
  if big_a>0 and v>0:
   e_val=sZ(big_a+1)-sum(((f+a)/big_a)*sZ(f+a+1)for f in freqs)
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
 primary=sum(r["w"]*r["e"]for r in rows);ts=rows[0]if rows else None
 for r in rows:
  if ts is None or r["w"]>ts["w"]:
   ts=r
 return{"rows":rows,"primary":primary,"map":ts,"n":n,"v":v}
jm=0.5772156649015328606
def en(k):
 q8=sum(1/j for j in range(1,k));psi_k= -jm+q8
 alt=sum(((-1)**(j-1))/j for j in range(1,k))
 rf=(math.log(2)-((-1)**(k-1))*(math.log(2)-alt))
 return-psi_k+((-1)**k)*rf
def er(freq):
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
def e5(ids):
 freq=kq(ids);n,v=len(ids),len(freq)
 me=("miller_madow","panzeri_treves","grassberger",
  "hausser_strimmer","chao_shen","basharin_sd","jackknife_entropy",
  "simpson","gini_simpson","renyi_2","berger_parker")
 kS=("chao1","chao1_bc","zelterman","chao_bunge10","chao_lee",
  "efron_thisted10","good_toulmin10","jackknife1","jackknife2",
  "bootstrap","good_turing_v_over_c","margalef","menhinick","ttr")
 if not n or not v:
  return([(label,0.0)for label in me],[(label,0.0)for label in
   kS],0.0)
 vk=vk_of(freq);v1,v2=vk.get(1,0),vk.get(2,0);h=ey(freq)
 corr=(v-1)/(2*n);s_val=sum(n/f for f in freq.values())
 tF=h+corr+(s_val-1)/(12*n*n)
 grassberger=sum((f/n)*(math.log(n)+en(f))for f in freq.
  values())
 qM=1-v1/n;h_cs=0.0
 for f in freq.values():
  ph=qM*f/n;denom=1-(1-ph)**n
  if ph>0 and denom>0:
   h_cs-=ph*math.log(ph)/denom
 m2=sum((f/n)*math.log(f/n)**2 for f in freq.values());q_var=max(m2-h*h,0.0)
 sd_b=math.sqrt(q_var/n+(v-1)/(2*n*n))
 if n>=2:
  rr=0.0
  for ident,f in freq.items():
   tQ=dict(freq);tQ[ident]-=1;rr+=(f/n)*ey(tQ)
  oN=n*h-(n-1)*rr
 else:
  oN=h
 ps=[f/n for f in freq.values()];simpson=sum(p*p for p in ps)
 s8=[("miller_madow",h+corr),("panzeri_treves",tF),(
  "grassberger",grassberger),("hausser_strimmer",er(freq)),
  ("chao_shen",h_cs),("basharin_sd",sd_b),("jackknife_entropy",oN)
  ,("simpson",simpson),("gini_simpson",1-simpson),("renyi_2",-math.log(
  simpson)if simpson>0 else 0.0),("berger_parker",max(ps)),]
 chao1=(v+v1**2/(2*v2)if v2>0 else v+v1*(v1-1)/2);chao1_bc=v+v1*(v1-1)/(2*(v2+1))
 lam_z=2*v2/v1 if v1 else 0.0;q_z=1-math.exp(-lam_z)
 zelterman=v/q_z if q_z>0 else float(v);n_rare=sum(k*vk.get(k,0)for k in range(1,11))
 q_rare=sum(k*k*vk.get(k,0)for k in range(1,11))
 theta=(1-v1*q_rare/n_rare**2 if n_rare else 0.0)
 tX=sum(1 for f in freq.values()if f>10)
 sW=sum(1 for f in freq.values()if 2<=f<=10)
 lU=(tX+sW/theta if theta>0 else float(v))
 if qM>0 and n>1:
  kk=sum(f*(f-1)for f in freq.values());gamma2=max(v/qM*kk/(n*(n-1))-1.0,0.0)
  chao_lee=v/qM+v1/qM*gamma2
 else:
  chao_lee=float(v)
 s10=v+sum(((-1)**(k+1))*vk.get(k,0)for k in range(1,11));jack1=v+v1*(n-1)/n
 jack2=(v+v1*(2*n-3)/n-v2*(n-2)**2/(n*(n-1))if n>=2 else 0.0)
 bootstrap=v+sum((1-f/n)**n for f in freq.values())
 ku=(v/qM if qM>0 else float(v))
 r8=[("chao1",chao1),("chao1_bc",chao1_bc),("zelterman",zelterman),
  ("chao_bunge10",lU),("chao_lee",chao_lee),("efron_thisted10",
  float(s10)),("good_toulmin10",float(s10)),("jackknife1",jack1),(
  "jackknife2",jack2),("bootstrap",bootstrap),("good_turing_v_over_c",
  ku),("margalef",(v-1)/math.log(n)if n>1 else 0.0),("menhinick"
  ,v/math.sqrt(n)),("ttr",v/n),]
 return s8,r8,sd_b
def iB(freqs,beta,n=None,v=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 big_a=n+v*beta
 if big_a<=0 or not freqs:
  return 0.0,0.0,big_a
 h_val=sZ(big_a+1)-sum(((f+beta)/big_a)*sZ(f+beta+1)for f in
  freqs)
 hq= -sum(((f+beta)/big_a)*math.log((f+beta)/big_a)for f in freqs if f+
  beta>0)
 return h_val,hq,big_a
def hx(freqs,tR):
 freqs=[f for f in freqs if f>0];n=sum(freqs)
 if not n or tR>=1:
  return 0.0
 return-sum((1-tR)*(f/n)*math.log((1-tR)*(f/n))for f in freqs)
def ug(freqs,tR,split):
 base=hx(freqs,tR)
 if tR>0 and split>0:
  return base+tR*math.log(split/tR)
 return base
def nH(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values());n=sum(freqs)
 if not n:
  return 0.0,0.0,0.0
 v1=sum(1 for f in freqs if f==1);tR=v1/(n+v1)if n+v1>0 else 0.0
 return(hx(freqs,tR),ug(freqs,tR,v1),tR)
def mf(qs):
 return-sum(q*math.log(q)for q in qs if q>0)
def j9(ps,qs):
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
def kn_qs(freqs,qT=0.75,lam=None,lower=None):
 freqs=[f for f in freqs if f>0];n,v=sum(freqs),len(freqs)
 if not n or not v:
  return[],0.0
 if lam is None:
  lam=qT*v/n
 if lower is None:
  lower=[1/v]*v
 qs=[max(f-qT,0.0)/n+lam*u for f,u in zip(freqs,lower)]
 return qs,lam
def hd(freq):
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
 _,_,_,_,c1,c2,c3=hd(freq)
 def disc(f):
  return c1 if f==1 else c2 if f==2 else c3
 lam=sum(disc(f)for f in freqs)/n;qs=[max(f-disc(f),0.0)/n+lam/v for f in freqs]
 return qs,lam
def mO(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0,0.0
 qs,lam=kn_qs(freqs);qms,_=mkn_qs(freq)
 return mf(qs),mf(qms),lam
def iO(freq):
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
def mN(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0
 return(mf(jm_qs(freqs)),iO(freq))
def rh(freq,pM=5,qT=0.75,lower=None,n_q=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"alpha":0.0,"r":0.0,"qs":[],"seen":[],"sum_seen":0.0}
 seen=[f>pM for f in freqs];sX=n if n_q is None else n_q
 qs=[(f-qT)/sX if s else 0.0 for f,s in zip(freqs,seen)]
 sum_seen=sum(q for q,s in zip(qs,seen)if s);tR=1.0-sum_seen
 if not any(not s for s in seen):
  alpha=0.0
  if sum_seen>0:
   qs=[q/sum_seen if s else 0.0 for q,s in zip(qs,seen)];sum_seen=sum(qs)
 else:
  if lower is None:
   u_val=1.0/(v if v_u is None else v_u)if(v if v_u is None else v_u)else 0.0
   lower=[u_val]*v
  t2=sum(u for u,s in zip(lower,seen)if not s)
  alpha=tR/t2 if t2 else 0.0
  qs=[q if s else alpha*u for q,s,u in zip(qs,seen,lower)]
 return{"h":mf(qs),"alpha":alpha,"r":tR,"qs":qs,"seen":seen,
  "sum_seen":sum_seen}
def iN(freq):
 raw=rh(freq)
 return raw["h"],raw["alpha"],raw["r"]
def sb_raw(freq,pM=5,alpha=0.4,lower=None,n_s=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"z":0.0,"qs":[],"rs":[],"seen":[]}
 seen=[f>pM for f in freqs];sX=n if n_s is None else n_s
 if lower is None:
  vv=v if v_u is None else v_u;u_val=1.0/vv if vv else 0.0;lower=[u_val]*v
 rs=[f/sX if s and sX else alpha*u if not s else 0.0 for f,s,u
  in zip(freqs,seen,lower)]
 z=sum(rs);qs=[r/z if z else 0.0 for r in rs]
 return{"h":mf(qs),"z":z,"qs":qs,"rs":rs,"seen":seen}
def np(freq):
 raw=sb_raw(freq)
 return raw["h"],raw["z"]
def gj(freq,kmax=10,sx=False,use_z=True,k3=
 None):
 freq={x:f for x,f in freq.items()if f>0};vk=vk_of(freq)
 rL=sorted(k for k,c in vk.items()if c>0);z_of_k={}
 for idx,k in enumerate(rL):
  q=rL[idx-1]if idx else 0;t=(rL[idx+1]if idx+1<len(rL)else 2*k-q)
  z_of_k[k]=ratio(2*vk[k],t-q)
 ks=[k for k in rL if kmax is None or k<=kmax]
 if not ks:
  return ks,z_of_k,0.0,0.0,0.0,[]
 ys=[math.log(z_of_k[k])if use_z and z_of_k[k]>0 else math.log(vk[k])if
  not use_z else 0.0 for k in ks]
 xs=[math.log(k)for k in ks]
 if k3 is not None:
  b=k3;a=tw([y-b*x for x,y in zip(xs,ys)])
 elif len(ks)<2:
  b,a=0.0,ys[0]
 else:
  ws=[vk[k]if sx else 1.0 for k in ks];sw=sum(ws)
  mx=sum(w*x for w,x in zip(ws,xs))/sw;my=sum(w*y for w,y in zip(ws,ys))/sw
  denom=sum(w*(x-mx)**2 for w,x in zip(ws,xs))
  b=(sum(w*(x-mx)*(y-my)for w,x,y in zip(ws,xs,ys))/denom if denom else
   0.0)
  a=my-b*mx
 residuals=[y-(a+b*x)for x,y in zip(xs,ys)];my=tw(ys)
 ss_tot=sum((y-my)**2 for y in ys);ss_res=sum(r*r for r in residuals)
 r2=1-ss_res/ss_tot if ss_tot>0 else 0.0
 return ks,z_of_k,a,b,r2,residuals
def pB(k,b):
 if k<1:
  return 0.0
 return(k+1)*(1+1/k)**b
def t0(freq,kmax=10,sx=False,use_z=True,k3=None,
 tR=None,qT="smoothed"):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 ks,z_of_k,a,b,r2,residuals=gj(freq,kmax=kmax,sx=
  sx,use_z=use_z,k3=k3)
 if not n or not v:
  return{"h":0.0,"p0":0.0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":z_of_k,
   "residuals":residuals,"qs":[],"fstars":[],"sum_fstar":0.0}
 vk=vk_of(freq);v1=vk.get(1,0);p0=ratio(v1,n)if tR is None else tR
 def q5(k):
  if qT=="none":
   return float(k)
  if qT=="raw_turing"and vk.get(k+1,0)>0 and vk.get(k,0):
   return(k+1)*vk[k+1]/vk[k]
  return pB(k,b)
 fstars=[q5(f)for f in freqs];sum_fstar=sum(fstars)
 qs=[(1-p0)*fs/sum_fstar if sum_fstar else 0.0 for fs in fstars]
 return{"h":mf(qs),"p0":p0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":
  z_of_k,"residuals":residuals,"qs":qs,"fstars":fstars,"sum_fstar":
  sum_fstar}
def k0(freq):
 raw=t0(freq)
 return raw["h"],raw["p0"],raw["a"],raw["b"]
def eu(ids):
 left={x:set()for x in set(ids)};right={x:set()for x in set(ids)}
 for prev,cur in zip(ids,ids[1:]):
  left[cur].add(prev);right[prev].add(cur)
 return({x:len(s)for x,s in left.items()},{x:len(s)for x,s in right.items
  ()})
def iL(uh):
 items=sorted(uh.items())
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
def cO(lengths):
 out={};code,prev=0,0
 for ident,length in sorted(lengths.items(),key=lambda kv:(kv[1],kv[0])):
  code<<=(length-prev);out[ident]=format(code,"b").zfill(length);code+=1;prev=length
 return out
def jc(freq):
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
def fh(freq):
 freq={x:f for x,f in freq.items()if f>0};n,v=sum(freq.values()),len(freq)
 if not n or not v:
  return(0.0,0.0,0.0,0)
 lengths,_,_=iL(freq);h_bits=ey(freq)/math.log(2)
 length=sum(f*lengths[x]for x,f in freq.items())/n
 return(length,h_bits,length-h_bits,max(lengths.values()))
def gM(ids,alpha,ks=()):
 v=len(set(ids));counts={};total=0.0;prefix={};wanted=set(ks)
 for t,ident in enumerate(ids,start=1):
  before=counts.get(ident,0.0)+alpha;denom=(t-1)+alpha*v
  if denom>0 and before>0:
   total-=math.log2(before/denom)
  counts[ident]=counts.get(ident,0.0)+1
  if t in wanted:
   prefix[t]=total
 return total,prefix
def n5(x):
 return math.ceil(math.log2(x))if x>1 else 0
def mU(seq):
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
def to(seq,nG=None):
 parse=mU(seq);v=(len(set(seq))if nG is None else nG)
 literal=n5(max(v,1))
 bits=sum(n5(max(b,1))+literal for b in parse["bounds"])
 if parse["incomplete"]is not None:
  bits+=n5(max(parse["dict_size"],1))
 return parse,float(bits)
def tp(seq):
 n=len(seq);freq=kq(seq)
 h_bits=(ey(freq)/math.log(2)if n else 0.0);parse,bits=to(seq)
 c=len(parse["phrases"]);norm=(c*math.log2(n)/n if n>1 else 0.0)
 return(h_bits,c,bits,ratio(bits,n),norm)
def nw(x):
 return(1,x)if isinstance(x,str)else(0,x)
def kY(seq):
 sent="__sentinel__";tK=set(seq)
 while sent in tK:
  sent+="_"
 return sent
def jh(ranks):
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
def db(ranks):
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
def nd(seq,alphabet):
 lst=list(alphabet);out=[]
 for x in seq:
  idx=lst.index(x);out.append(idx)
  if idx:
   lst.pop(idx);lst.insert(0,x)
 return out
def tW(seq):
 runs=[]
 for x in seq:
  if runs and runs[-1][0]==x:
   runs[-1]=(x,runs[-1][1]+1)
  else:
   runs.append((x,1))
 return runs
def cQ(counts,total):
 if not total:
  return 0.0
 return-sum((c/total)*math.log2(c/total)for c in counts if c)
def qF(seq,hm="first",rF=None):
 seq=list(seq);n=len(seq);alphabet=sorted(set(seq),key=nw)
 if hm=="none":
  sent=None;ext=seq;rank={x:i for i,x in enumerate(alphabet)}
  order=db([rank[x]for x in ext])
  last=[ext[i-1]for i in order]if n else[];primary_index=order.index(0)if n else 0
 else:
  sent=kY(seq);ext=seq+[sent]
  if hm=="last":
   rank={x:i for i,x in enumerate(alphabet)};rank[sent]=len(alphabet)
  else:
   rank={sent:0};rank.update({x:i+1 for i,x in enumerate(alphabet)})
  order=jh([rank[x]for x in ext]);last=[ext[i-1]for i in order]
  primary_index=order.index(0)
 m=len(ext);runs=tW(last)
 if rF is not None:
  iY=list(rF)
 elif sent is not None:
  iY=[sent]+alphabet
 else:
  iY=alphabet
 mtf=nd(last,iY)
 h_mtf_bits=cQ(Counter(mtf).values(),m);b_mtf=m*h_mtf_bits
 h_l_bits=cQ(Counter(last).values(),m);starts={}
 for pos,x in enumerate(sorted(last,key=lambda y:rank[y])):
  starts.setdefault(x,pos)
 seen=Counter();lf=[]
 for x in last:
  lf.append(starts[x]+seen[x]);seen[x]+=1
 ob=[];idx=primary_index
 for _ in range(m):
  ob.append(last[idx]);idx=lf[idx]
 tP=ob[::-1]
 return{"n":n,"m":m,"sentinel":sent,"primary_index":primary_index,"last":
  last,"runs":runs,"run_count":len(runs),"mtf":mtf,"zero_share":ratio(mtf
  .count(0),m),"h_mtf_bits":h_mtf_bits,"b_mtf":b_mtf,"per_token":ratio(
  b_mtf,n),"h_l_bits":h_l_bits,"b_bwt0":m*h_l_bits,"lf":lf,"inverse_ok":
  tP==ext,}
def rV(seq,o9=2,method="C",nD=True,rD=None):
 seq=list(seq);n=len(seq);uc=len(set(seq))
 ud=(uc if rD is None else rD)
 contexts={o:{}for o in range(o9+1)};bits=[];probs=[];coded=[]
 escape_counts=Counter()
 for t,x in enumerate(seq):
  prob=1.0;kM=None
  for order in range(o9,-1,-1):
   if order>t:
    escape_counts[order]+=1
    continue
   ctx=tuple(seq[t-order:t])if order else();sT=contexts[order].get(ctx)
   if not sT:
    escape_counts[order]+=1
    continue
   total=sum(sT.values());distinct=len(sT);c=sT.get(x,0)
   if c>0:
    if method=="A":
     factor=c/(total+1)
    elif method=="B":
     factor=(c-0.5)/total
    elif method=="D":
     factor=(2*c-1)/(2*total)
    else:
     factor=c/(total+distinct)
    prob*=factor;kM=order
    break
   if method=="A":
    factor=1/(total+1)
   elif method in("B","D"):
    factor=distinct/(2*total)
   else:
    factor=distinct/(total+distinct)
   prob*=factor;escape_counts[order]+=1
  if kM is None:
   kM= -1;prob*=(1/ud if ud>0 else 1.0)
  probs.append(prob);bits.append(-math.log2(prob)if prob>0 else 0.0)
  coded.append(kM)
  if nD or kM<0:
   top=o9
  else:
   top=kM
  for order in range(min(top,t)+1):
   ctx=tuple(seq[t-order:t])if order else()
   sT=contexts[order].setdefault(ctx,Counter());sT[x]+=1
 return{"bits":bits,"probs":probs,"coded":coded,"escape_counts":
  escape_counts,"contexts":contexts,"total_bits":sum(bits)}
def oX(a,b):
 m=max(a,b)
 return m+math.log(math.exp(a-m)+math.exp(b-m))
def qP(seq,o8=2,alpha=0.5,prior=0.5,lO=None):
 seq=list(seq);n=len(seq);uc=len(set(seq))
 ub=(uc if lO is None else lO);nodes={};bits=[];probs=[]
 kt_bits=[[],[],[]]
 def tA(ctx):
  node=nodes.get(ctx)
  if node is None:
   node={"counts":Counter(),"total":0,"log_pe":0.0,"log_pw":0.0,
    "sum_child":0.0}
   nodes[ctx]=node
  return node
 for t,x in enumerate(seq):
  path=[tuple(seq[t-d:t])if d else()for d in range(min(o8,t)+1)]
  for ctx in path:
   tA(ctx)
  for d in range(3):
   ctx=(tuple(seq[t-d:t])if d and t>=d else());node=nodes.get(ctx)
   c=node["counts"].get(x,0)if node else 0;total=node["total"]if node else 0
   q=((c+alpha)/(total+alpha*ub)if ub>0 else 1.0)
   kt_bits[d].append(-math.log2(q)if q>0 else 0.0)
  kT=nodes[()]["log_pw"]
  for ctx in path:
   node=nodes[ctx]
   if ub>0:
    node["log_pe"]+=math.log((node["counts"].get(x,0)+alpha)/(node[
     "total"]+alpha*ub))
  n8=None;n7=None
  for depth in range(len(path)-1,-1,-1):
   node=nodes[path[depth]];old_pw=node["log_pw"]
   if depth==o8:
    new_pw=node["log_pe"]
   else:
    if n8 is not None:
     node["sum_child"]+=(n7-n8)
    new_pw=oX(math.log(prior)+node["log_pe"],math.log(1-prior)+
     node["sum_child"])
   node["log_pw"]=new_pw;n8,n7=old_pw,new_pw
  delta=nodes[()]["log_pw"]-kT;probs.append(math.exp(delta))
  bits.append(-delta/math.log(2))
  for ctx in path:
   node=nodes[ctx];node["counts"][x]+=1;node["total"]+=1
 return{"bits":bits,"probs":probs,"total_bits":sum(bits),"nodes":nodes,
  "kt_bits":kt_bits}
def rI(node,depth,o8=2,prior=0.5):
 if depth==o8:
  return 1.0
 return math.exp(math.log(prior)+node["log_pe"]-node["log_pw"])
def kQ(seq,tie="min_repr",l6="overlap",pM=2,cap=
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
  if l6=="nonoverlap":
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
  if best<pM:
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
def gU(sym,rules):
 if sym[0]=="T":
  return[sym[1]]
 a,b=rules[sym[1]]
 return gU(a,rules)+gU(b,rules)
def gg(seq,**kw):
 seq=list(seq);n=len(seq);v=len(set(seq));core=kQ(seq,**kw)
 r_count=len(core["rules"]);m=len(core["final"]);g=m+2*r_count;alphabet=v+r_count
 b_fixed=float(g*n5(alphabet))if alphabet>1 else 0.0
 return{"core":core,"n":n,"v":v,"r_count":r_count,"m":m,"g":g,"alphabet":
  alphabet,"b_fixed":b_fixed,"per_token":ratio(b_fixed,n),"g_over_n":
  ratio(g,n)}
def qV(seq,alpha0=0.5,pM=4,beta=0.5,guard=True,reset=True):
 seq=list(seq);v=len(set(seq))
 def pe(b,total):
  return{"b":b,"e":{},"C":total,"next":{},"default":0,"tc":{},"visits":0}
 states=[pe(alpha0,v*alpha0)];current=0;clones=0;bits=[];probs=[];coded_at=[]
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
  dc=states[dest]["visits"]-(1 if dest==current else 0);cloned=False
  if st["tc"][x]>=pM and(not guard or dc>st["tc"][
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
def pq(vals,q):
 if not vals:
  return 0.0
 s=sorted(vals)
 if len(s)==1:
  return float(s[0])
 pos=q*(len(s)-1);lo=math.floor(pos);hi=math.ceil(pos)
 if lo==hi:
  return float(s[int(pos)])
 return s[lo]+(s[hi]-s[lo])*(pos-lo)
def hT(syms):
 try:
  return sorted(syms)
 except TypeError:
  return sorted(syms,key=repr)
def qf(freq,m,alloc="primary"):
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
def pt(seq,m=None,alloc="primary",f0="asc",tc=
 False,lower=1<<23,flush=4):
 seq=list(seq);freq=kq(seq);n,v=len(seq),len(freq)
 if m is None:
  m=4096 if v<=4096 else 1
  while m<2*v:
   m<<=1
 elif m<v:
  m=1
  while m<2*v:
   m<<=1
 mbits=int(math.log2(m))if m>0 else 0
 if f0=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=hT(freq)
 q=qf(freq,m,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/m)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/m)*math.log2(q[x]/m)for x in alphabet)if v else 0.0)
 pg=(list(range(n))if tc else list(range(n-1,-1,-1)));state=lower
 emitted=[];rows=[]
 for pos in pg:
  x=seq[pos];before=state;qq,cc=q[x],cum[x];x_max=((lower>>mbits)<<8)*qq;cnt=0
  while state>=x_max:
   emitted.append(state&255);state>>=8;cnt+=1
  state=((state//qq)<<mbits)+(state%qq)+cc
  rows.append((pos+1,x,qq,cc,before,cnt,state))
 x_final=state;s1=len(emitted)
 if not n:
  total_bits=0.0
 elif flush is None:
  total_bits=8*s1+math.log2(x_final)
 else:
  total_bits=float(8*(s1+flush))
 stack=list(emitted);dstate=x_final;decoded=[];si=[None]*m if v else[]
 for x in alphabet:
  for slot in range(cum[x],cum[x]+q[x]):
   si[slot]=x
 ok=True
 for _ in range(n):
  slot=dstate&(m-1);x=si[slot]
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
 q1=list(reversed(seq))if tc else list(seq)
 decode_ok=bool(ok and decoded==q1)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"m":m,"mbits":
  mbits,"lower":lower,"ideal":ideal,"cross":cross,"h_q":h_q,"x_final":
  x_final,"emitted":emitted,"e":s1,"total_bits":total_bits,"rows":
  rows,"decode_ok":decode_ok,"decode_final":dstate,"consumed":s1-len
  (stack),"decoded":decoded}
def hU(slot,table_l,r_bits,spread):
 if spread=="bitrev":
  rank=0;x=slot
  for _ in range(r_bits):
   rank=(rank<<1)|(x&1);x>>=1
  return rank
 return(slot*spread)%table_l
def pK(seq,table_l=None,alloc="primary",f0="asc",
 tc=False,end_state=None,jf=None,spread=2654435761):
 seq=list(seq);freq=kq(seq);n,v=len(seq),len(freq)
 if table_l is None:
  table_l=4096 if v<=4096 else 1
  while table_l<2*v:
   table_l<<=1
 elif table_l<v:
  table_l=1
  while table_l<2*v:
   table_l<<=1
 r_bits=int(math.log2(table_l))if table_l>0 else 0
 if f0=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=hT(freq)
 q=qf(freq,table_l,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/table_l)*math.log2(q[x]/table_l)for x in alphabet)if v
  else 0.0)
 ends=[cum[x]+q[x]for x in alphabet];slot_symbol=[];slot_rank=[]
 for slot in range(table_l):
  rank=hU(slot,table_l,r_bits,spread);slot_rank.append(rank)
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
 pg=(list(range(n))if tc else list(range(n-1,-1,-1)));cur=end_state
 emitted=[];rows=[];nb_by_pos=[0]*n
 for pos in pg:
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
 initial=cur;s1=sum(nb_by_pos)
 if jf is None:
  jf=r_bits
 total_bits=float(jf+s1)if n else 0.0;stack=list(emitted)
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
 q1=list(reversed(seq))if tc else list(seq)
 decode_ok=bool(ok and decoded==q1 and dstate==end_state and not
  stack)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"l":table_l,"r":
  r_bits,"ideal":ideal,"cross":cross,"h_q":h_q,"slot_symbol":slot_symbol,
  "slot_rank":slot_rank,"slots_of":slots_of,"slot_j":slot_j,"slot_t":
  slot_t,"slot_nb":slot_nb,"initial":initial,"end_state":end_state,
  "emitted":emitted,"e":s1,"total_bits":total_bits,"rows":rows,
  "nb_by_pos":nb_by_pos,"decode_ok":decode_ok,"decode_final":dstate,
  "consumed":s1 if decode_ok else 0,"decoded":decoded,"visits":
  visits,"spread":spread}
def g3(m):
 b=0 if m==1 else(m-1).bit_length()
 return b,(1<<b)-m
def g2(n,m):
 q,rem=divmod(n,m)
 if m==1:
  return q+1
 b,cutoff=g3(m)
 return q+1+(b-1 if rem<cutoff else b)
def ff(n,m,unary="zeros_one"):
 q,rem=divmod(n,m)
 if unary=="ones_zero":
  prefix="1"*q+"0"
 else:
  prefix="0"*q+"1"
 if m==1:
  return prefix
 b,cutoff=g3(m)
 if rem<cutoff:
  return prefix+(format(rem,f"0{b-1}b")if b>1 else"")
 return prefix+format(rem+cutoff,f"0{b}b")
def hj(ids,freq,mode="freq_desc"):
 if mode=="id_asc":
  return hT(freq)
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
def kt(ids,pr="freq_desc",tb=None,unary="zeros_one"):
 ids=list(ids);freq=kq(ids);order=hj(ids,freq,pr)
 ranks={x:i for i,x in enumerate(order)};occ_ranks=[ranks[x]for x in ids]
 if tb is not None:
  m_star=tb
 elif ids:
  m_star=min(range(1,65),key=lambda m:(sum(g2(r,m)for r in
   occ_ranks),m))
 else:
  m_star=1
 lengths=[g2(r,m_star)for r in occ_ranks]
 codewords={x:ff(ranks[x],m_star,unary)for x in order}
 bits="".join(codewords[x]for x in ids);decoded=[];pos=0
 b,cutoff=g3(m_star);ok=True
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
def fc(v):
 return 2*(v.bit_length()-1)+1
def fb(v):
 fl=v.bit_length()-1
 return fc(fl+1)+fl
def fd(v):
 total=1;k=v
 while k>1:
  bits=k.bit_length();total+=bits;k=bits-1
 return total
def gY(v):
 a,b=1,2;k=2
 while b<=v:
  a,b=b,a+b;k+=1
 return k
def f9(v):
 fl=v.bit_length()-1
 return"0"*fl+format(v,"b")
def f5(v):
 fl=v.bit_length()-1;suffix=(format(v-(1<<fl),f"0{fl}b")if fl else"")
 return f9(fl+1)+suffix
def gd(v):
 groups=[];k=v
 while k>1:
  groups.append(format(k,"b"));k=len(groups[-1])-1
 return"".join(reversed(groups))+"0"
def df(v):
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
def gm(v):
 return"0"*(v-1)+"1"
jl=(("delta",f5,fb),("gamma",
 f9,fc),("omega",gd,fd)
 ,("fibonacci",df,gY),("unary",gm,
 lambda v:v))
def gy(bits,pos):
 z=0
 while pos<len(bits)and bits[pos]=="0":
  z+=1;pos+=1
 if pos+z+1>len(bits):
  return None,pos
 return int(bits[pos:pos+z+1],2),pos+z+1
def gx(bits,pos):
 head,pos=gy(bits,pos)
 if head is None:
  return None,pos
 fl=head-1
 if pos+fl>len(bits):
  return None,pos
 suffix=int(bits[pos:pos+fl],2)if fl else 0
 return(1<<fl)+suffix,pos+fl
def gz(bits,pos):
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
fq={"delta":gx,"gamma":gy,"omega":
 gz}
def mc(ids,pr="freq_desc",offset=0):
 ids=list(ids);freq=kq(ids);order=hj(ids,freq,pr)
 ranks={x:i+1 for i,x in enumerate(order)};coded={x:ranks[x]+offset for x in order}
 totals,codewords,lengths={},{},{}
 for label,cw_fn,len_fn in jl:
  codewords[label]={x:cw_fn(coded[x])for x in order}
  lengths[label]={x:len_fn(coded[x])for x in order}
  totals[label]=sum(lengths[label][x]for x in ids)
 occ_lengths=[lengths["delta"][x]for x in ids];decode={}
 for label in("delta","gamma","omega"):
  bits="".join(codewords[label][x]for x in ids);inv={coded[x]:x for x in order}
  decoded,pos,ok=[],0,True
  for _ in ids:
   value,pos=fq[label](bits,pos)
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
def nk(freq,limit=10,oO=False,sl=False,
 ga=False):
 freq={x:f for x,f in freq.items()if f>0};v=len(freq)
 if not v:
  return{},True,limit
 feasible=v<=(1<<limit);used=limit if feasible else n5(v)
 if v==1:
  return{next(iter(freq)):1},feasible,used
 asc=hT(freq);rank={x:i for i,x in enumerate(asc)}
 def t3(x):
  return-rank[x]if sl else rank[x]
 t4=[(freq[x],0,t3(x),x)for x in asc]
 t4.sort(key=lambda t:(t[0],t[1],t[2]))
 if ga:
  queue=sorted(t4,key=lambda t:(-t[0],repr(t[3])))
 else:
  queue=list(t4)
 for _level in range(used,1,-1):
  rQ=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];rQ.append((a[0]+b[0],1,len(rQ),(a,b)))
  merged=t4+rQ
  merged.sort(key=lambda t:(t[0],-t[1]if oO else t[1],t[2]));queue=merged
 lengths={x:0 for x in freq}
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*v-2]:
  count(item)
 return lengths,feasible,used
def tH(ids,limit=10,**kw):
 ids=list(ids);freq=kq(ids)
 lengths,feasible,used=nk(freq,limit,**kw);codewords={}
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
p5="\uffffNYT"
def qe(counts,distinct,nf,kA,g7):
 rank={x:i for i,x in enumerate(distinct)};heap=[]
 for x in distinct:
  if x in counts or g7 is not None:
   weight=counts.get(x,0)+(g7 or 0.0)
   heap.append((weight,0,x,rank[x],("leaf",x)))
 if kA:
  heap.append((nf,0,p5,len(distinct),("leaf",p5)))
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
def lr(seq,bitstring,distinct,width,mL,nf,
 no,g7):
 counts={};pos=0;decoded=[];v=len(distinct)
 for _ in range(len(seq)):
  th=(no or g7 is not None or len(counts)<v)
  root,_paths,sH=qe(counts,distinct,nf,th,
   g7)
  if root is None:
   return False,pos,len(bitstring)-pos
  node=root
  while node[0]!="leaf":
   if pos>=len(bitstring):
    return False,pos,0
   bit=bitstring[pos];pos+=1;node=node[1]if bit=="0"else node[2]
  if node[1]==p5:
   if width:
    chunk=bitstring[pos:pos+width]
    if len(chunk)<width:
     return False,pos,0
    pos+=width;idx=int(chunk,2)
   else:
    idx=0
   if idx>=len(mL):
    return False,pos,len(bitstring)-pos
   symbol=mL[idx]
  else:
   symbol=node[1]
  decoded.append(symbol);counts[symbol]=counts.get(symbol,0)+1
 ok=decoded==list(seq)and pos==len(bitstring)
 return ok,pos,len(bitstring)-pos
def sJ(seq,nf=1.0,no=False,kB="id_asc",
 k9=False,hw=False,g7=None):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct)
 if k9:
  width=n5(v+1)
 else:
  width=n5(v)
 if kB=="first":
  mL=[]
  for x in seq:
   if x not in mL:
    mL.append(x)
 else:
  mL=list(distinct)
 rc={x:i for i,x in enumerate(mL)};counts={};rows=[];n1=[]
 attributed={};first_pos={};first_bits={};split=[0,0,0];new_count=0;repeat_count=0
 cum=0
 for pos,x in enumerate(seq,1):
  kU=x in counts;iw=counts.get(x,0)
  if hw:
   counts[x]=iw+1
  th=(no or g7 is not None or len(counts)<v)
  _root,paths,sH=qe(counts,distinct,nf,th,
   g7)
  if kU:
   repeat_count+=1
  else:
   new_count+=1;first_pos[x]=pos
  if g7 is not None or kU or hw:
   code=paths[x]
   if kU:
    split[2]+=len(code)
   else:
    split[0]+=len(code)
  else:
   rK=paths[p5];fixed=format(rc[x],"b").zfill(width)if width else""
   code=rK+fixed;split[0]+=len(rK);split[1]+=width
  if not kU:
   first_bits[x]=len(code)
  cum+=len(code);n1.append(code);attributed[x]=attributed.get(x,0)+len(code)
  rows.append((pos,x,kU,iw,code,len(code),cum))
  if not hw:
   counts[x]=iw+1
 bitstring="".join(n1)
 g6=(no or g7 is not None or len(counts)<v)
 _root,final_paths,final_depths=qe(counts,distinct,nf,
  g6,g7)
 if hw:
  decode_ok=False;consumed=0;trailing=len(bitstring)
 elif seq:
  decode_ok,consumed,trailing=lr(seq,bitstring,distinct,width,
   mL,nf,no,g7)
 else:
  decode_ok,consumed,trailing=True,0,0
 return{"total":cum,"rows":rows,"bitstring":bitstring,"occ_lengths":[r[5]
  for r in rows],"attributed":attributed,"first_pos":first_pos,
  "first_bits":first_bits,"split":tuple(split),"new_count":new_count,
  "repeat_count":repeat_count,"final_paths":final_paths,"final_depths":
  final_depths,"decode_ok":decode_ok,"consumed":consumed,"trailing":
  trailing,"width":width,"distinct":distinct}
def gN(seq):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct);width=n5(v)
 rank={x:i for i,x in enumerate(distinct)};counts={};total=0;pop=heapq.heappop
 push=heapq.heappush;tf=heapq.heapify
 for x in seq:
  nyt=x not in counts;leaves=[(c,0,s,rank[s],s==x)for s,c in counts.items()]
  if len(counts)<v:
   leaves.append((1.0,0,p5,v,nyt))
  tf(leaves);seqn=v+1;depth=0
  while len(leaves)>1:
   w1,h1,m1,_a,c1=pop(leaves);w2,h2,m2,_b,c2=pop(leaves);qJ=c1 or c2
   if qJ:
    depth+=1
   push(leaves,(w1+w2,1+(h1 if h1>h2 else h2),m1 if m1<m2 else m2,seqn,
    qJ))
   seqn+=1
  total+=depth+(width if nyt else 0);counts[x]=counts.get(x,0)+1
 return total
def lE(seq,i,window,max_len,overlap,k6):
 n=len(seq);qD,best_d=0,0;tu=min(max_len,n-i)
 for d in range(1,min(window,i)+1):
  ell=0;limit=tu if overlap else min(tu,d)
  while ell<limit and seq[i+ell]==seq[i-d+ell]:
   ell+=1
  if ell>qD or(k6 and ell==qD and ell>0):
   qD,best_d=ell,d
   if qD==tu and not k6:
    break
 return qD,best_d
def o4(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,k6=False,iP=True,m9=True,ha=
 "sorted",width_v=None):
 seq=list(seq);n=len(seq);v=len(set(seq))if width_v is None else width_v
 width=n5(v)if v>1 else 0;mS=(1 if iP else 0)+width
 oi=n5(window)if window>1 else 0
 rj=n5(max_len-min_match+1)if max_len>=min_match else 0;tokens=[]
 allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter();cum=0;i=0
 while i<n:
  ell,d=lE(seq,i,window,max_len,overlap,k6)
  iD=ell<min_match
  if lazy and not iD and i+1<n:
   qY,sG=lE(seq,i+1,window,max_len,overlap,k6
    )
   if qY>=ell+1:
    iD=True
  if iD:
   charge=mS;cum+=charge
   tokens.append((i+1,"literal",seq[i],1,charge,cum,(seq[i],)));allocated[i]+=charge
   lit_counts[seq[i]]+=1;i+=1
  else:
   charge=((1 if m9 else 0)+oi+rj);cum+=charge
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
def hN(seq,order):
 freq=kq(seq)
 if order=="freq_desc":
  return[x for x,_f in sorted(freq.items(),key=lambda kv:(-kv[1],repr(kv[
   0])))]
 if order=="first":
  seen=[]
  for x in seq:
   if x not in seen:
    seen.append(x)
  return seen
 return hT(freq)
def m0(codes,initial,offset=0,cap=None,qH=None,na=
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
  out.extend(cur);skip=(na is not None and len(prev)>=na)
  if not skip:
   if cap is not None and qH=="freeze"and next_code>=cap:
    pass
   else:
    dictionary[next_code]=prev+(cur[0],);next_code+=1
    if cap is not None and qH=="reset"and next_code>=cap and cap>len(
     initial):
     dictionary={offset+i:(x,)for i,x in enumerate(initial)}
     next_code=offset+len(initial)
  prev=cur
 return{"ok":ok,"out":out,"kwkwk":kwkwk,"final_size":len(dictionary),
  "next_code":next_code}
def rz(seq,order="sorted",offset=0,cap=None,qH=None,
 na=None,nI="primary",width_v=None):
 seq=list(seq);n=len(seq);initial=hN(seq,order);v=len(initial)
 dictionary={(x,):offset+i for i,x in enumerate(initial)};next_code=offset+v;raw=[]
 additions=[]
 if n:
  w=(seq[0],);start=1
  for i in range(1,n):
   c=seq[i]
   if na is not None and len(w)>=na:
    raw.append((start,dictionary[w],w,next_code));w=(c,);start=i+1
   elif w+(c,)in dictionary:
    w=w+(c,)
   else:
    raw.append((start,dictionary[w],w,next_code))
    if cap is not None and qH=="freeze"and next_code>=cap:
     pass
    else:
     phrase=w+(c,);dictionary[phrase]=next_code
     additions.append((next_code,phrase,len(phrase),len(raw)));next_code+=1
     if cap is not None and qH=="reset"and next_code>=cap and cap>v:
      dictionary={(x,):offset+j for j,x in enumerate(initial)};next_code=offset+v
    w=(c,);start=i+1
  raw.append((start,dictionary[w],w,next_code))
 final_size=len(dictionary);widths=[]
 for _start,code,sI,tz in raw:
  if nI=="fixed_final":
   width=n5(max(2,final_size))
  elif nI=="fixed_initial":
   vv=v if width_v is None else width_v;width=max(1,n5(vv))
  elif nI=="code_value":
   width=max(1,code.bit_length())
  elif v<=1:
   width=1
  elif offset:
   width=max(1,n5(tz+1))
  else:
   width=max(1,n5(tz))
  widths.append(width)
 emissions=[];allocated=[0.0]*n;contain_counts=Counter();multi_counts=Counter();cum=0
 for idx,((start,code,phrase,tz),width)in enumerate(zip(raw,widths),
  1):
  cum+=width;emissions.append((idx,start,code,phrase,len(phrase),width,cum,tz))
  for j,x in enumerate(phrase):
   allocated[start-1+j]+=width/len(phrase)
   if len(phrase)>1:
    multi_counts[x]+=1
  for x in set(phrase):
   contain_counts[x]+=1
 dec=m0([e[2]for e in emissions],initial,offset=offset,cap=cap,
  qH=qH,na=na)
 return{"total":cum,"emissions":emissions,"additions":additions,
  "allocated":allocated,"contain_counts":contain_counts,"multi_counts":
  multi_counts,"final_size":final_size,"final_next_code":next_code,
  "decode_ok":dec["ok"]and dec["out"]==seq,"covered":len(dec["out"]),
  "trailing":0,"kwkwk":dec["kwkwk"],"decoder_final_size":dec["final_size"
  ]}
def cH(freq,alphabet,limit=15):
 used=[x for x in alphabet if freq.get(x,0)>0];lengths={x:0 for x in alphabet}
 m=len(used)
 if not m:
  return lengths
 if m==1:
  lengths[used[0]]=1
  return lengths
 feasible=m<=(1<<limit);nE=limit if feasible else n5(m)
 order={x:i for i,x in enumerate(alphabet)}
 t4=sorted([(freq[x],0,order[x],x)for x in used],key=lambda t:(t[0],
  t[1],t[2]))
 queue=list(t4)
 for _level in range(nE,1,-1):
  rQ=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];rQ.append((a[0]+b[0],1,len(rQ),(a,b)))
  queue=sorted(t4+rQ,key=lambda t:(t[0],t[1],t[2]))
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*m-2]:
  count(item)
 return lengths
def lv(lengths,alphabet):
 codes={};code,prev=0,0
 for x in sorted((x for x in alphabet if lengths.get(x,0)>0),key=lambda x
  :(lengths[x],alphabet.index(x))):
  ln=lengths[x];code<<=(ln-prev);codes[x]=format(code,"b").zfill(ln);code+=1;prev=ln
 return codes
def iA(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,k6=False,header_mode="primary",kc=4,rB=15,
 q4=False,mw=False,qI=False,iR=False,
 dI=None):
 seq=list(seq);n=len(seq);distinct=hT(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if iR:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lE(seq,i,window,max_len,overlap,k6)
  iD=ell<min_match
  if lazy and not iD and i+1<n:
   qY,_dn=lE(seq,i+1,window,max_len,overlap,k6)
   if qY>=ell+1:
    iD=True
  if iD:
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
 if qI:
  alphabet=(distinct+len_syms+[("dist",d)for d in dist_alphabet]+[("eob",
   )])
  freq=Counter(ll_freq)
  for d,c in dist_freq.items():
   freq[("dist",d)]+=c
  lengths=cH(freq,alphabet,rB)
  ll_lengths={x:lengths[x]for x in ll_alphabet}
  dist_lengths={d:lengths[("dist",d)]for d in dist_alphabet}
  codes=lv(lengths,alphabet)
  rp={x:codes[x]for x in ll_alphabet if x in codes}
  mb={d:codes[("dist",d)]for d in dist_alphabet if("dist",d)in
   codes}
 else:
  if q4:
   w_ll=n5(v+16)if v+16>1 else 1;ll_lengths={x:w_ll for x in ll_alphabet}
  else:
   ll_lengths=cH(ll_freq,ll_alphabet,rB)
  if mw:
   dist_lengths={d:6 for d in dist_alphabet}
  else:
   dist_lengths=cH(dist_freq,dist_alphabet,rB)
  rp=lv(ll_lengths,ll_alphabet)
  mb=lv(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 elif header_mode=="three_only":
  header=3
 elif qI:
  header=3+kc*len(alphabet)
 else:
  mT=(len(ll_alphabet)if dI is None else
   dI)
  header=(3+kc*mT+kc*window)
 tokens=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;lP=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   ll_len=ll_lengths[arg];d_len=0;charge=ll_len;shown=arg
   lP.append(rp[arg]);lit_counts[arg]+=1;covering_counts[arg]+=1
  else:
   ll_len=ll_lengths[("len",ell)];d_len=dist_lengths[arg];charge=ll_len+d_len
   shown=(ell,arg);lP.append(rp[("len",ell)])
   lP.append(mb[arg])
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
 lP.append(rp[("eob",)]);bits="".join(lP)
 rev_ll={c:x for x,c in rp.items()}
 r6={c:x for x,c in mb.items()}
 max_ll=max((len(c)for c in rev_ll),default=0)
 max_d=max((len(c)for c in r6),default=0);decoded=[];pos=0;ok=True;trailing=0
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
    if bits[pos:end]in r6:
     hit_d=bits[pos:end]
     break
   if hit_d is None:
    ok=False
    break
   pos+=len(hit_d);d=r6[hit_d]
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
def eH(seq,pos,gZ,mode):
 if mode=="single":
  return 0
 if gZ:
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
  if gZ:
   return 0
  return 1 if base in(1,2)else 2
 if mode=="eight":
  return 2*base+(pos%2)
 raise ValueError(mode)
def cX(mode):
 return{"primary":4,"single":1,"two":3,"eight":8}[mode]
def j2(seq,window=128,max_len=24,min_match=2,overlap=True,lazy=
 False,k6=False,iv="primary",px=4,kc=4
 ,header_mode="primary",rB=15,iR=False):
 seq=list(seq);n=len(seq);distinct=hT(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if iR:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lE(seq,i,window,max_len,overlap,k6)
  iD=ell<min_match
  if lazy and not iD and i+1<n:
   qY,_dn=lE(seq,i+1,window,max_len,overlap,k6)
   if qY>=ell+1:
    iD=True
  if iD:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 iu=[];tG=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   tG.append((start,arg))
  else:
   pE=tG[0][0]if tG else start
   iu.append((pE,list(tG),ell,arg));tG=[]
 if tG:
  iu.append((tG[0][0],list(tG),0,0))
 n_ctx=cX(iv);lit_freq=[Counter()for _ in range(n_ctx)]
 lit_contexts={};gZ=True
 for _start,lits,_ell,_d in iu:
  for pos1,sym in lits:
   ctx=eH(seq,pos1-1,gZ,iv);gZ=False
   lit_contexts[pos1]=ctx;lit_freq[ctx][sym]+=1
 lit_lengths=[cH(lit_freq[c],distinct,64 if rB is
  None else rB)for c in range(n_ctx)]
 oS=[lv(lit_lengths[c],distinct)for c in range(n_ctx)]
 oa=sorted({(len(lits),ell)for _s,lits,ell,_d in iu})
 cmd_alphabet=oa+[("eob",)];cmd_freq=Counter()
 for _s,lits,ell,_d in iu:
  cmd_freq[(len(lits),ell)]+=1
 cmd_freq[("eob",)]+=1
 cmd_lengths=cH(cmd_freq,cmd_alphabet,64 if rB is
  None else rB)
 n9=lv(cmd_lengths,cmd_alphabet)
 dist_alphabet=([("short",k)for k in range(px)]+[("dist",d)for d
  in range(1,window+1)])
 dist_freq=Counter();ring=[];ring_hits=[0]*px;explicit=0;ir=[]
 for _s,_lits,ell,d in iu:
  if not ell:
   ir.append(None)
   continue
  if px and d in ring:
   slot=ring.index(d);sym=("short",slot);ring_hits[slot]+=1
  else:
   sym=("dist",d);explicit+=1
  dist_freq[sym]+=1;ir.append(sym)
  if px:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:px]
 dist_lengths=cH(dist_freq,dist_alphabet,64 if rB
  is None else rB)
 mb=lv(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 else:
  header=(6+2+kc*(n_ctx*v+len(cmd_alphabet)+len(dist_alphabet))+
   10*(len(cmd_alphabet)-1))
 commands=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;lP=[]
 for idx,(start,lits,ell,d)in enumerate(iu,1):
  pair=(len(lits),ell);sR=cmd_lengths[pair];lP.append(n9[pair])
  rn=[];contexts=[]
  for pos1,sym in lits:
   ctx=lit_contexts[pos1];contexts.append(ctx);ln=lit_lengths[ctx][sym]
   rn.append(ln);lP.append(oS[ctx][sym]);allocated[pos1-1]+=ln
   lit_counts[sym]+=1
  qU=0
  if ell:
   sym_d=ir[idx-1];qU=dist_lengths[sym_d]
   lP.append(mb[sym_d]);l5=start+len(lits)
   for j in range(ell):
    allocated[l5-1+j]+=(sR+qU)/ell
    covered_counts[seq[l5-1+j]]+=1
  charge=sR+sum(rn)+qU;payload+=charge
  commands.append((idx,start,len(lits),ell,d,tuple(contexts),sR,
   qU,tuple(rn),sum(rn),charge,payload))
  ix=[sym for _p,sym in lits]
  if ell:
   cs=start+len(lits);ix+=seq[cs-1:cs-1+ell]
  for x in set(ix):
   covering_counts[x]+=1
 eob_len=cmd_lengths[("eob",)];payload+=eob_len
 lP.append(n9[("eob",)]);bits="".join(lP)
 tS={c:x for x,c in n9.items()}
 tT=[{c:x for x,c in codes.items()}for codes in oS]
 r6={c:x for x,c in mb.items()}
 tt=max((len(c)for c in tS),default=0)
 tv=[max((len(c)for c in rev),default=0)for rev in tT]
 rC=max((len(c)for c in r6),default=0)
 def r0(rev,pos,maxlen):
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];pos=0;ok=True;trailing=0;qS=[];dB=True
 while True:
  sym,pos2=r0(tS,pos,tt)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   trailing=len(bits)-pos
   break
  ins,ell=sym
  for _ in range(ins):
   if iv=="single":
    ctx=0
   elif dB:
    base=0;ctx=(2*base+(len(decoded)%2)if iv=="eight"else base)
   else:
    prev=decoded[-1]
    if isinstance(prev,str)and prev.startswith("_"):
     base=1
    elif isinstance(prev,str)and prev[:1].isupper():
     base=2
    else:
     base=3
    if iv=="primary":
     ctx=base
    elif iv=="two":
     ctx=1 if base in(1,2)else 2
    else:
     ctx=2*base+(len(decoded)%2)
   dB=False;lit,pos2=r0(tT[ctx],pos,tv[ctx])
   if lit is None:
    ok=False
    break
   pos=pos2;decoded.append(lit)
  if not ok:
   break
  if ell:
   dsym,pos2=r0(r6,pos,rC)
   if dsym is None:
    ok=False
    break
   pos=pos2
   if dsym[0]=="short":
    if dsym[1]>=len(qS):
     ok=False
     break
    d=qS[dsym[1]]
   else:
    d=dsym[1]
   if d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
   if px:
    qS=[d]+[x for x in qS if x!=d];qS=qS[:px]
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
def lx(uh,alphabet,table_l):
 v=len(alphabet)
 if not v:
  return{}
 q={x:1 for x in alphabet};rest=table_l-v
 t7=sum(uh.get(x,0)for x in alphabet)
 if rest<=0 or t7<=0:
  return q
 raw={x:rest*uh.get(x,0)/t7 for x in alphabet}
 base={x:math.floor(raw[x])for x in alphabet}
 for x in alphabet:
  q[x]+=base[x]
 rem=rest-sum(base.values())
 order=sorted(alphabet,key=lambda x:(-(raw[x]-base[x]),-uh.get(x,0),
  repr(x)))
 for x in order[:rem]:
  q[x]+=1
 return q
def p4(seq,window=128,max_len=24,min_match=3,overlap=True,lazy=
 False,k6=False,px=3,fse_l=4096,iQ="fse",
 kc=4,header_mode="primary",rB=15,iR=False):
 seq=list(seq);n=len(seq);distinct=hT(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if iR:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lE(seq,i,window,max_len,overlap,k6)
  iD=ell<min_match
  if lazy and not iD and i+1<n:
   qY,_dn=lE(seq,i+1,window,max_len,overlap,k6)
   if qY>=ell+1:
    iD=True
  if iD:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 sf=[];tG=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   tG.append((start,arg))
  else:
   pG=tG[0][0]if tG else start
   sf.append((pG,list(tG),ell,arg));tG=[]
 if tG:
  sf.append((tG[0][0],list(tG),0,0))
 g8=[];kE=[]
 for _s,lits,_ell,_d in sf:
  for pos1,sym in lits:
   g8.append(pos1);kE.append(sym)
 lit_n=len(kE);lit_freq=Counter(kE);table_l=fse_l
 while table_l<max(2,v):
  table_l<<=1
 r_bits=int(math.log2(table_l));q=lx(lit_freq,distinct,table_l);cum={};run=0
 for x in distinct:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in distinct};nb_by_pos={}
 if iQ=="huffman":
  lit_lengths=cH(lit_freq,distinct,64 if rB is
   None else rB)
  for pos1,sym in zip(g8,kE):
   nb_by_pos[pos1]=lit_lengths[sym]
  renorm_bits=sum(nb_by_pos.values());final_bits=0;lit_bits=renorm_bits
  kr=list(kE);fse_ok=True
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
   x=kE[idx];found=None
   for nb in range(r_bits+1):
    t=cur>>nb
    if q[x]<=t<2*q[x]and nb==r_bits-(t.bit_length()-1):
     found=(t-q[x],nb,t)
     break
   if found is None:
    raise ValueError("FSE encode state")
   j,nb,t=found;emitted.append(cur-(t<<nb));nb_by_pos[g8[idx]]=nb
   cur=table_l+slots_of[x][j]
  initial=cur;renorm_bits=sum(nb_by_pos.values());final_bits=r_bits if lit_n else 0
  lit_bits=renorm_bits+final_bits;stack=list(emitted);dstate=initial;kr=[]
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
   kr.append(x);t=slot_t[slot];nb=slot_nb[slot]
   value=stack.pop()if stack else 0;dstate=(t<<nb)+value
  fse_ok=bool(fse_ok and kr==kE and dstate==table_l and
   not stack)
 ll_values=sorted({len(lits)for _s,lits,_e,_d in sf})
 ll_alphabet=ll_values+[("eob",)]
 ll_freq=Counter(len(lits)for _s,lits,_e,_d in sf);ll_freq[("eob",)]+=1
 ml_alphabet=sorted({ell for _s,_l,ell,_d in sf if ell})
 ml_freq=Counter(ell for _s,_l,ell,_d in sf if ell);ring=[]
 ring_hits=[0]*px;explicit=0;repeat_n=0;nr=[]
 for _s,_lits,ell,d in sf:
  if not ell:
   nr.append(None)
   continue
  if px and d in ring:
   slot=ring.index(d);sym=("R",slot+1);ring_hits[slot]+=1;repeat_n+=1
  else:
   sym=("OF",d);explicit+=1
  nr.append(sym)
  if px:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:px]
 ni={s for s in nr if s}
 of_alphabet=([("R",k+1)for k in range(px)if("R",k+1)in ni
  ]+sorted((s for s in ni if s[0]=="OF"),key=lambda s:s[1]))
 of_freq=Counter(s for s in nr if s)
 limit=64 if rB is None else rB
 ll_lengths=cH(ll_freq,ll_alphabet,limit)
 ml_lengths=cH(ml_freq,ml_alphabet,limit)
 of_lengths=cH(of_freq,of_alphabet,limit)
 rp=lv(ll_lengths,ll_alphabet)
 rE=lv(ml_lengths,ml_alphabet)
 rN=lv(of_lengths,of_alphabet)
 dF=sum(1 for s in of_alphabet if s[0]=="OF")
 if header_mode=="excluded":
  header=0
 else:
  header=(8+kc*(v+len(ll_alphabet)+len(ml_alphabet)+len(
   of_alphabet))+6*(len(ll_values)+len(ml_alphabet))+8*dF)
 sequences=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 sd=0;l8=0;lP=[];ki=ratio(final_bits,lit_n)
 for idx,(start,lits,ell,d)in enumerate(sf,1):
  ll=len(lits);ll_len=ll_lengths[ll];ml_len=ml_lengths[ell]if ell else 0
  of_sym=nr[idx-1];of_len=of_lengths[of_sym]if ell else 0
  lit_nb=sum(nb_by_pos[pos1]for pos1,_sym in lits)
  for pos1,_sym in lits:
   allocated[pos1-1]+=nb_by_pos[pos1]+ki
  if ell:
   l5=start+ll
   for j in range(ell):
    allocated[l5-1+j]+=(ll_len+ml_len+of_len)/ell
    covered_counts[seq[l5-1+j]]+=1
  charge=lit_nb+ll_len+ml_len+of_len;l8+=charge
  sd+=ll_len+ml_len+of_len;lP.append(rp[ll])
  if ell:
   lP.append(rE[ell]);lP.append(rN[of_sym])
  l3=(of_sym[0]+str(of_sym[1])if of_sym and of_sym[0]=="R"else d)
  sequences.append((idx,start,ll,ell,d,l3,lit_nb,ll_len,ml_len,
   of_len,charge,l8))
  ix=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;ix+=seq[cs-1:cs-1+ell]
  for x in set(ix):
   covering_counts[x]+=1
 eob_len=ll_lengths[("eob",)];sd+=eob_len;lP.append(rp[("eob",)])
 bits="".join(lP);payload=lit_bits+sd
 rev_ll={c:x for x,c in rp.items()};rev_ml={c:x for x,c in rE.items()}
 rev_of={c:x for x,c in rN.items()}
 def r0(rev,pos):
  maxlen=max((len(c)for c in rev),default=0)
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];oU=list(kr);pos=0;ok=fse_ok;qS=[]
 while ok:
  sym,pos2=r0(rev_ll,pos)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   break
  ll=sym
  if ll>len(oU):
   ok=False
   break
  decoded.extend(oU[:ll]);oU=oU[ll:]
  if len(decoded)==n:
   continue
  if len(decoded)>n:
   ok=False
   break
  ml,pos2=r0(rev_ml,pos)
  if ml is None:
   ok=False
   break
  pos=pos2;of_sym,pos2=r0(rev_of,pos)
  if of_sym is None:
   ok=False
   break
  pos=pos2
  if of_sym[0]=="R":
   if of_sym[1]-1>=len(qS):
    ok=False
    break
   d=qS[of_sym[1]-1]
  else:
   d=of_sym[1]
  if d>len(decoded)or not d:
   ok=False
   break
  for _ in range(ml):
   decoded.append(decoded[-d])
  if px:
   qS=[d]+[x for x in qS if x!=d];qS=qS[:px]
 trailing=len(bits)-pos;consumed=lit_bits+pos
 ok=bool(ok and decoded==seq and not oU and pos==sd==len(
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
def rt(seq,window=256,max_len=64,min_match=4,overlap=True,lazy=
 False,k6=False,i0=16,iQ="fixed",nz=
 8,header_mode="primary",iR=False):
 seq=list(seq);n=len(seq);distinct=hT(set(seq));v=len(distinct)
 width_v=max(1,n5(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if iR:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lE(seq,i,window,max_len,overlap,k6)
  iD=ell<min_match
  if lazy and not iD and i+1<n:
   qY,_dn=lE(seq,i+1,window,max_len,overlap,k6)
   if qY>=ell+1:
    iD=True
  if iD:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 sf=[];tG=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   tG.append((start,arg))
  else:
   pG=tG[0][0]if tG else start
   sf.append((pG,list(tG),ell,arg));tG=[]
 if tG:
  sf.append((tG[0][0],list(tG),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in sf for _p,sym in lits)
 if iQ=="huffman":
  lit_lengths=cH(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def oy(x):
  return 0 if x<15 else(x-15)//255+1
 header=0 if header_mode=="excluded"else 64;sequences=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();l8=0
 split={"token":0,"ll_ext":0,"ml_ext":0,"offset":0,"literal":0}
 for idx,(start,lits,ell,d)in enumerate(sf,1):
  ll=len(lits);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
  ll_ext=8*oy(ll);ml_ext=8*oy(ell-4)if ell else 0
  rO=i0 if ell else 0
  charge=(nz+ll_ext+ml_ext+rO+lit_bits);l8+=charge
  split["token"]+=nz;split["ll_ext"]+=ll_ext;split["ml_ext"]+=ml_ext
  split["offset"]+=rO;split["literal"]+=lit_bits
  for pos1,sym in lits:
   allocated[pos1-1]+=lit_lengths[sym]
  if ell:
   l5=start+ll;per=(nz+ll_ext+ml_ext+rO)/ell
   for j in range(ell):
    allocated[l5-1+j]+=per;covered_counts[seq[l5-1+j]]+=1
  sequences.append((idx,start,ll,ell,d,nz,lit_bits,ll_ext,ml_ext,
   rO,charge,l8))
  ix=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;ix+=seq[cs-1:cs-1+ell]
  for x in set(ix):
   covering_counts[x]+=1
 payload=l8;decoded=[]
 oU=[sym for _s,lits,_e,_d in sf for _p,sym in lits];ok=True
 for _start,lits,ell,d in sf:
  ll=len(lits)
  if ll>len(oU):
   ok=False
   break
  decoded.extend(oU[:ll]);oU=oU[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=header+payload;ok=bool(ok and decoded==seq and not oU)
 return{"total":total,"header":header,"payload":payload,"sequences":
  sequences,"raw":raw,"allocated":allocated,"lit_freq":lit_freq,
  "lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def k4(seq,window=65536,max_len=64,min_match=4,overlap=True,lazy
 =False,k6=False,oc="cheapest",iQ="fixed",
 hf="primary",sm="primary",iR=False):
 seq=list(seq);n=len(seq);distinct=hT(set(seq));v=len(distinct)
 width_v=max(1,n5(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if iR:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lE(seq,i,window,max_len,overlap,k6)
  iD=ell<min_match
  if lazy and not iD and i+1<n:
   qY,_dn=lE(seq,i+1,window,max_len,overlap,k6)
   if qY>=ell+1:
    iD=True
  if iD:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 oq=[];tG=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   tG.append((start,arg))
  else:
   if tG:
    oq.append((tG[0][0],list(tG),0,0));tG=[]
   oq.append((start,[],ell,arg))
 if tG:
  oq.append((tG[0][0],list(tG),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in oq for _p,sym in lits)
 if iQ=="huffman":
  lit_lengths=cH(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def pJ(ll):
  if sm=="extended":
   return 2
  if ll-1<60:
   return 1
  return min(5,1+max(1,(ll-1).bit_length()//8+(1 if(ll-1).bit_length()%8
   else 0)))
 def j7(ell,d):
  if oc=="copy2":
   return 24,"copy_2"
  if oc=="copy4":
   return 40,"copy_4"
  if 4<=ell<=11 and d<2048:
   return 16,"copy_1"
  if d<65536:
   return 24,"copy_2"
  return 40,"copy_4"
 preamble=0
 if hf!="excluded":
  varint=max(1,(n.bit_length()+6)//7 if n else 1);preamble=8*varint
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 l8=0
 split={"preamble":preamble,"literal_tag":0,"literal_payload":0,"copy_1":
  0,"copy_2":0,"copy_4":0}
 for idx,(start,lits,ell,d)in enumerate(oq,1):
  if lits:
   ll=len(lits);tag=8*pJ(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;l8+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    l8))
   ix=[sym for _p,sym in lits]
  else:
   charge,label=j7(ell,d);l8+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,l8))
   ix=seq[start-1:start-1+ell]
  for x in set(ix):
   covering_counts[x]+=1
 payload=l8;decoded=[]
 oU=[sym for _s,lits,_e,_d in oq for _p,sym in lits];ok=True
 for _start,lits,ell,d in oq:
  ll=len(lits)
  if ll>len(oU):
   ok=False
   break
  decoded.extend(oU[:ll]);oU=oU[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=preamble+payload;ok=bool(ok and decoded==seq and not oU)
 return{"total":total,"header":preamble,"preamble":preamble,"payload":
  payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq":
  lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def ry(seq,window=65536,max_len=64,min_match=3,overlap=True,lazy=
 False,k6=False,oc="cheapest",iQ="fixed",
 header_mode="primary",sm="primary",iR=False):
 seq=list(seq);n=len(seq);distinct=hT(set(seq));v=len(distinct)
 width_v=max(1,n5(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if iR:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lE(seq,i,window,max_len,overlap,k6)
  iD=ell<min_match
  if lazy and not iD and i+1<n:
   qY,_dn=lE(seq,i+1,window,max_len,overlap,k6)
   if qY>=ell+1:
    iD=True
  if iD:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 oq=[];tG=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   tG.append((start,arg))
  else:
   if tG:
    oq.append((tG[0][0],list(tG),0,0));tG=[]
   oq.append((start,[],ell,arg))
 if tG:
  oq.append((tG[0][0],list(tG),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in oq for _p,sym in lits)
 if iQ=="huffman":
  lit_lengths=cH(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def pJ(ll):
  if sm=="extended":
   return 2
  if ll<=18:
   return 1
  return 1+(ll-18+254)//255
 def j7(ell,d):
  if oc=="medium":
   return 24,"medium_copy"
  if oc=="long":
   extra=(max(0,ell-33)+254)//255
   return 24+8*extra,"long_copy"
  if ell<=8 and d<=16384:
   return 16,"short_copy"
  if ell<=33 and d<=49151:
   return 24,"medium_copy"
  extra=(max(0,ell-33)+254)//255
  return 24+8*extra,"long_copy"
 mF=0
 if header_mode!="excluded":
  mF=48
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 l8=0
 split={"header":mF//2,"literal_tag":0,"literal_payload":0,
  "short_copy":0,"medium_copy":0,"long_copy":0,"eos":mF//2}
 for idx,(start,lits,ell,d)in enumerate(oq,1):
  if lits:
   ll=len(lits);tag=8*pJ(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;l8+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    l8))
   ix=[sym for _p,sym in lits]
  else:
   charge,label=j7(ell,d);l8+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,l8))
   ix=seq[start-1:start-1+ell]
  for x in set(ix):
   covering_counts[x]+=1
 payload=l8;decoded=[]
 oU=[sym for _s,lits,_e,_d in oq for _p,sym in lits];ok=True
 for _start,lits,ell,d in oq:
  ll=len(lits)
  if ll>len(oU):
   ok=False
   break
  decoded.extend(oU[:ll]);oU=oU[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=mF+payload;ok=bool(ok and decoded==seq and not oU)
 return{"total":total,"header":mF,"preamble":mF,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def o1(seq,window=4096,max_len=273,min_match=2,overlap=True,lazy=
 False,k6=False,r1=4,iQ="fixed",header_mode=
 "primary",iR=False):
 seq=list(seq);n=len(seq);distinct=hT(set(seq));v=len(distinct)
 width_v=max(1,n5(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if iR:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lE(seq,i,window,max_len,overlap,k6)
  iD=ell<min_match
  if lazy and not iD and i+1<n:
   qY,_dn=lE(seq,i+1,window,max_len,overlap,k6)
   if qY>=ell+1:
    iD=True
  if iD:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 lit_freq=Counter(arg for _s,kind,arg,_e in raw if kind=="literal")
 if iQ=="huffman":
  lit_lengths=cH(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 104
 end_marker=0 if header_mode=="excluded"else 32;mE=header+end_marker
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 l8=0
 split={"header":header,"literal":0,"rep_match":0,"explicit_match":0,
  "end_marker":end_marker}
 ring=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   charge=2+lit_lengths[arg];pw= -1;d=0;split["literal"]+=charge
   allocated[start-1]+=charge;ix=[arg]
  else:
   d=arg;rk=n5(ell)
   if r1>0 and d in ring:
    pw=ring.index(d);charge=4+rk;split["rep_match"]+=charge
   else:
    pw= -1;charge=20+rk;split["explicit_match"]+=charge
   if r1>0:
    if d in ring:
     ring.remove(d)
    ring.insert(0,d);del ring[r1:]
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   ix=seq[start-1:start-1+ell]
  l8+=charge
  elements.append((idx,kind,start,ell,d,pw,charge,l8))
  for x in set(ix):
   covering_counts[x]+=1
 payload=l8;decoded=[];ok=True
 for _s,kind,arg,ell in raw:
  if kind=="literal":
   decoded.append(arg)
  else:
   if not arg or arg>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-arg])
 total=mE+payload;ok=bool(ok and decoded==seq)
 return{"total":total,"header":mE,"preamble":mE,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "ring":list(ring),"covered_counts":covered_counts,"covering_counts":
  covering_counts,"distinct":distinct,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0}
def rw(seq,window=8192,max_len=262,min_match=3,overlap=True,lazy=
 False,k6=False,tU=32,iQ="fixed",header_mode=
 "primary",pM=8,iR=False):
 seq=list(seq);n=len(seq);distinct=hT(set(seq));v=len(distinct)
 width_v=max(1,n5(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if iR:
   raw.append(("literal",i));i+=1
   continue
  ell,d=lE(seq,i,window,max_len,overlap,k6)
  iD=ell<min_match
  if lazy and not iD and i+1<n:
   qY,_dn=lE(seq,i+1,window,max_len,overlap,k6)
   if qY>=ell+1:
    iD=True
  if iD:
   raw.append(("literal",i));i+=1
  else:
   raw.append(("match",i,d,ell));i+=ell
 grouped=[];j=0
 while j<len(raw):
  if raw[j][0]=="match":
   grouped.append(raw[j]);j+=1
   continue
  start=raw[j][1];run=0
  while(j<len(raw)and raw[j][0]=="literal"and run<tU):
   run+=1;j+=1
  grouped.append(("literal",start,run))
 lit_freq=Counter()
 for item in grouped:
  if item[0]=="literal":
   for x in seq[item[1]:item[1]+item[2]]:
    lit_freq[x]+=1
 if iQ=="huffman":
  lit_lengths=cH(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;elements=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();l8=0
 split={"control":0,"literal_payload":0,"short_match":0,"long_match":0}
 for idx,item in enumerate(grouped,1):
  if item[0]=="literal":
   _k,start,ll=item;i5=sum(lit_lengths[x]for x in seq[start:start+ll])
   charge=8+i5;split["control"]+=8;split["literal_payload"]+=i5
   per=charge/ll
   for t in range(ll):
    allocated[start+t]+=per
   ix=seq[start:start+ll]
   elements.append((idx,"literal",start+1,ll,0,charge,l8+charge))
  else:
   _k,start,d,ell=item
   if ell<=pM:
    charge=16;split["short_match"]+=charge
   else:
    charge=24;split["long_match"]+=charge
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   ix=seq[start:start+ell]
   elements.append((idx,"match",start+1,ell,d,charge,l8+charge))
  l8+=charge
  for x in set(ix):
   covering_counts[x]+=1
 payload=l8;decoded=[];ok=True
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
def o0(seq,window=1024,max_len=10,min_match=3,overlap=True,lazy=
 False,k6=False,block=8,iQ="fixed",header_mode=
 "primary",match_charge=16,iR=False):
 seq=list(seq);n=len(seq);distinct=hT(set(seq));v=len(distinct)
 width_v=max(1,n5(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if iR:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=lE(seq,i,window,max_len,overlap,k6)
  iD=ell<min_match
  if lazy and not iD and i+1<n:
   qY,_dn=lE(seq,i+1,window,max_len,overlap,k6)
   if qY>=ell+1:
    iD=True
  if iD:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if iQ=="huffman":
  lit_lengths=cH(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;ti=len(raw)
 blocks=(ti+block-1)//block if ti else 0;full_blocks=ti//block
 partial_items=ti%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();l8=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  j0=block if idx<=full_blocks*block else partial_items
  m8=8.0/j0 if j0 else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+m8
   allocated[start]+=charge;ix=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+m8;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   ix=seq[start:start+ell]
  l8+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),l8 if l8!=int(l8)else int(
   l8)))
  for x in set(ix):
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
def o3(seq,window=4096,max_len=18,min_match=3,overlap=True,lazy=
 False,k6=False,block=8,iQ="fixed",header_mode=
 "primary",match_charge=16,iR=False):
 seq=list(seq);n=len(seq);distinct=hT(set(seq));v=len(distinct)
 width_v=max(1,n5(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if iR:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=lE(seq,i,window,max_len,overlap,k6)
  iD=ell<min_match
  if lazy and not iD and i+1<n:
   qY,_dn=lE(seq,i+1,window,max_len,overlap,k6)
   if qY>=ell+1:
    iD=True
  if iD:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if iQ=="huffman":
  lit_lengths=cH(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;ti=len(raw)
 blocks=(ti+block-1)//block if ti else 0;full_blocks=ti//block
 partial_items=ti%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();l8=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  j0=block if idx<=full_blocks*block else partial_items
  m8=8.0/j0 if j0 else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+m8
   allocated[start]+=charge;ix=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+m8;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   ix=seq[start:start+ell]
  l8+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),l8 if l8!=int(l8)else int(
   l8)))
  for x in set(ix):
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
def hM(pos):
 for limit,bits in((16,12),(32,11),(64,10),(128,9),(256,8),(512,7),(1024,
  6),(2048,5)):
  if pos<limit:
   return bits
 return 4
def mX(seq,window=4096,chunk_size=4096,min_match=3,overlap=True,
 lazy=False,k6=False,block=8,iQ="fixed",header_mode=
 "primary",match_charge=16,iR=False,dG=None):
 seq=list(seq);n=len(seq);distinct=hT(set(seq));v=len(distinct)
 width_v=max(1,n5(v))if v>1 else 1
 chunks=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[];raw=[]
 for ci,chunk in enumerate(chunks):
  base=ci*chunk_size;i=0
  while i<len(chunk):
   if iR:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
    continue
   lb=dG if dG else hM(i);cap=(1<<lb)+2
   eff_w=min(window,i,1<<(16-lb))
   ell,d=lE(chunk,i,eff_w,cap,overlap,k6);iD=ell<min_match
   if lazy and not iD and i+1<len(chunk):
    lb2=dG if dG else hM(i+1)
    qY,_dn=lE(chunk,i+1,min(window,i+1,1<<(16-lb2)),(1<<lb2
     )+2,overlap,k6)
    if qY>=ell+1:
     iD=True
   if iD:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
   else:
    raw.append((ci,"match",base+i,i,ell,d,lb));i+=ell
 lit_freq=Counter()
 for _ci,kind,start,_pos,_ell,_d,_lb in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if iQ=="huffman":
  lit_lengths=cH(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 16*len(chunks)
 fk=[0]*len(chunks)
 for item in raw:
  fk[item[0]]+=1
 blocks=sum((c+block-1)//block for c in fk)
 full_blocks=sum(c//block for c in fk)
 partial_blocks=sum(1 for c in fk if c%block)
 partial_items=fk[-1]%block if fk else 0;qL=Counter()
 j1=[];mM=[]
 for item in raw:
  ci=item[0];i6=qL[ci];qL[ci]+=1;bi=i6//block
  mM.append((ci,bi))
 jZ=Counter(mM);block_starts=[];kV=set()
 for item,key in zip(raw,mM):
  if key not in kV:
   kV.add(key);block_starts.append(item[2]+1)
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 l8=0.0
 split={"chunk_header":header,"flag_mask":8*blocks,"literal":0,"match":0}
 gf=[0]*len(chunks)
 for idx,(ci,kind,start,pos,ell,d,lb)in enumerate(raw,1):
  m8=8.0/jZ[mM[idx-1]]
  iK=(16.0/fk[ci]if header else 0.0)
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base
   charge=base+m8+iK;allocated[start]+=charge
   ix=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+m8+iK
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   ix=seq[start:start+ell]
  gf[ci]+=base;l8+=charge
  elements.append((idx,ci,kind,start+1,pos,ell,d,lb,charge if charge!=int
   (charge)else int(charge),l8 if l8!=int(l8)else
   int(l8)))
  for x in set(ix):
   covering_counts[x]+=1
 for ci in range(len(chunks)):
  sM=(fk[ci]+block-1)//block
  gf[ci]+=8*sM+(16 if header else 0)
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
 per_chunk=tuple((ci,min(chunk_size,n-ci*chunk_size),fk[ci],
  sum(1 for r in raw if r[0]==ci and r[1]=="literal"),sum(1 for r in raw
  if r[0]==ci and r[1]=="match"),gf[ci])for ci in range(len(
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
def nS(of,ring,kR):
 if kR and of in ring:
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
 if kR:
  ring[:]=[of,ring[0],ring[1]]
 return slot,extra,value
def rA(seq,window=32768,block_size=32768,min_match=2,max_len=257,
 overlap=True,lazy=False,k6=False,kR=True,iQ=
 "huffman",header_mode="primary",mn=0,iR=False):
 seq=list(seq);n=len(seq);distinct=hT(set(seq));v=len(distinct)
 rc={x:i for i,x in enumerate(distinct)}
 width_v=max(1,n5(v))if v>1 else 1
 lR=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 raw=[]
 for bi,block in enumerate(lR):
  base=bi*block_size;ring=[1,1,1];i=0
  while i<len(block):
   if iR:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,rc[block[i]],None
     ))
    i+=1
    continue
   ell,d=lE(block,i,window,max_len,overlap,k6)
   iD=ell<min_match
   if lazy and not iD and i+1<len(block):
    qY,_dn=lE(block,i+1,window,max_len,overlap,k6)
    if qY>=ell+1:
     iD=True
   if iD:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,rc[block[i]],None
     ))
    i+=1
   else:
    slot,extra,value=nS(d,ring,kR);lh=min(ell-2,7)
    ls=ell-10 if ell>=10 else None
    raw.append((bi,"match",base+i,ell,d,slot,lh,extra,value,v+slot*8+lh,
     ls))
    i+=ell
 lit_freq=Counter()
 for item in raw:
  if item[1]=="literal":
   lit_freq[seq[item[2]]]+=1
 fj=[0]*len(lR)
 for item in raw:
  fj[item[0]]+=1
 iV=[];gb=[];block_headers=[]
 for bi in range(len(lR)):
  items=[r for r in raw if r[0]==bi];o7=Counter(r[9]for r in items)
  rl=Counter(r[10]for r in items if r[10]is not None)
  ml,_,_=iL(o7);ll,_,_=iL(rl)
  iV.append(ml);gb.append(ll)
  block_headers.append(0 if header_mode=="excluded"else 24+4*len(
   o7)+4*len(rl))
 header=sum(block_headers);elements=[];element_bases=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();l8=0.0
 split={"block_header":header,"main_tree":0,"length_tree":0,
  "extra_offset":0}
 ge=list(block_headers)
 for idx,(bi,kind,start,ell,d,slot,lh,extra,_value,sym,ls)in enumerate(
  raw,1):
  if kind=="literal"and iQ=="fixed":
   o6=width_v
  else:
   o6=iV[bi][sym]
  kC=gb[bi][ls]if ls is not None else 0
  mm=extra+(mn if kind=="match"and slot>=3 else 0)
  split["main_tree"]+=o6;split["length_tree"]+=kC
  split["extra_offset"]+=mm;jV=o6+kC+mm
  element_bases.append(jV)
  iK=(block_headers[bi]/fj[bi]if fj[
   bi]else 0.0)
  charge=jV+iK
  if kind=="literal":
   allocated[start]+=charge;ix=seq[start:start+1]
  else:
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   ix=seq[start:start+ell]
  ge[bi]+=jV;l8+=charge
  elements.append((idx,bi,kind,start+1,ell,d,slot,lh,extra,charge if
   charge!=int(charge)else int(charge),l8 if l8!=int(
   l8)else int(l8)))
  for x in set(ix):
   covering_counts[x]+=1
 payload=split["main_tree"]+split["length_tree"]+split["extra_offset"];decoded=[]
 ok=True
 for bi,block in enumerate(lR):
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
     if kR:
      ring[:]=[of,ring[0],ring[1]]
    else:
     e=slot-3;of=(1<<e)+value
     if kR:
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
 per_block=tuple((bi,min(block_size,n-bi*block_size),fj[bi],
  sum(1 for r in raw if r[0]==bi and r[1]=="literal"),sum(1 for r in raw
  if r[0]==bi and r[1]=="match"),ge[bi])for bi in range(len(
  lR)))
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"raw":raw,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"width_v":width_v,"split":
  split,"blocks":len(lR),"block_size":block_size,"window":window,
  "min_match":min_match,"max_len":max_len,"block_headers":block_headers,
  "main_distinct":sum(len(x)for x in iV),"length_distinct":sum(
  len(x)for x in gb),"covered_counts":covered_counts,
  "covering_counts":covering_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "per_block":per_block}
def cY(tV):
 bits=bin(tV+1)[3:]
 return[int(ch)for ch in reversed(bits)]
def lS(seq,block_size=4096,t8=True,t9=True,ua=True
 ,gh=False,group_size=50,header_mode="primary",km=
 False):
 seq=list(seq);n=len(seq);distinct=hT(set(seq))
 lR=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 elements=[];element_bases=[];element_ends=[];allocated=[0.0]*n
 covering_counts=Counter();covered_counts=Counter()
 split={"block_header":0,"selector":0,"table_header":0,"coded":0};block_headers=[]
 block_overheads=[];per_block=[];tx=[];zero_runs=[];huff_lengths=[]
 counts=Counter();a_sizes=[];iJ=0;l8=0.0;decoded=[];ok=True
 for bi,block in enumerate(lR):
  base=bi*block_size;f2=hT(set(block));sent=kY(block)
  if gh:
   alphabet=[sent]+f2
  else:
   alphabet=f2+[sent]
  a_size=len(alphabet);a_sizes.append(a_size)
  rank={x:i for i,x in enumerate(alphabet)}
  if t8:
   ext=block+[sent];order=db([rank[x]for x in ext])
   last=[ext[i-1]for i in order];primary_index=order.index(0)
   j8=[base+i-1 if i else None for i in order]
  else:
   ext=list(block);last=list(block);primary_index=0
   j8=[base+j for j in range(len(block))]
  if t9:
   mtf=nd(last,alphabet)
  else:
   mtf=[]
  tx.extend(mtf)
  e4=([ln for val,ln in tW(mtf)if val==0]if t9
   else[])
  zero_runs.extend(e4);coded=[]
  if t9:
   j=0
   while j<len(mtf):
    if mtf[j]==0 and ua:
     tV=1
     while j+tV<len(mtf)and mtf[j+tV]==0:
      tV+=1
     cover=tuple(range(j,j+tV))
     for sym in cY(tV):
      coded.append((sym,"runa"if sym==0 else"runb",cover))
     j+=tV
    elif mtf[j]==0:
     coded.append((0,"zero",(j,)));j+=1
    else:
     coded.append((mtf[j]+1,"nonzero",(j,)));j+=1
   eob=a_size+1;j5=a_size+2
  else:
   for j,x in enumerate(last):
    coded.append((rank[x],"bwt",(j,)))
   eob=a_size;j5=a_size+1
  coded.append((eob,"eob",()));freq=Counter(sym for sym,_k,_c in coded)
  if km:
   width=max(1,n5(j5))if j5>1 else 1
   lengths={sym:(width if freq.get(sym)else 0)for sym in range(
    j5)}
   nx=0
  else:
   lengths=cH(freq,list(range(j5)),20);nx=5
   rW=lengths[0]
   for sym in range(j5):
    nx+=1+2*abs(lengths[sym]-rW);rW=lengths[sym]
  huff_lengths.extend(lengths[sym]for sym in range(j5))
  groups= -(-len(coded)//group_size);iJ+=groups;hl=3+15+groups
  kx=0 if header_mode=="excluded"else 48+16+16*(-(-a_size//16))
  l4=sum(lengths[sym]for sym,_k,_c in coded)
  rP=(kx+hl+nx);block_headers.append(kx)
  block_overheads.append(rP);split["block_header"]+=kx
  split["selector"]+=hl;split["table_header"]+=nx
  split["coded"]+=l4
  per_block.append((bi,len(block),a_size,primary_index,len(
   e4),len(coded),groups,rP+l4))
  spread=(rP+lengths[eob])/len(block)
  for t in range(len(block)):
   allocated[base+t]+=spread
  for sym,kind,cover in coded:
   counts[kind]+=1;element_bases.append(lengths[sym])
   if kind=="eob":
    element_ends.append(len(block))
   else:
    element_ends.append(max(cover)+1)
   charge=lengths[sym]+rP/len(coded);l8+=charge
   elements.append((len(elements)+1,bi,sym,kind,charge if charge!=int(
    charge)else int(charge),l8 if l8!=int(l8)else
    int(l8)))
   if kind=="eob":
    continue
   share=lengths[sym]/len(cover);pz=set()
   for j in cover:
    pos=j8[j]
    if pos is None:
     for t in range(len(block)):
      allocated[base+t]+=share/len(block)
    else:
     allocated[pos]+=share;pz.add(seq[pos])
   for x in pz:
    covering_counts[x]+=1
  if t9:
   for j,v in enumerate(mtf):
    if v==0 and j8[j]is not None:
     covered_counts[seq[j8[j]]]+=1
  t4=[sym for sym,_k,_c in coded]
  if km:
   bitstr="".join(format(sym,"b").zfill(width)for sym in t4)
   got=[int(bitstr[i:i+width],2)for i in range(0,len(bitstr),width)]
   consumed=len(bitstr)
  else:
   codes=lv(lengths,list(range(j5)))
   bitstr="".join(codes[sym]for sym in t4)
   rev={c:sym for sym,c in codes.items()};got=[];cur=""
   for ch in bitstr:
    cur+=ch
    if cur in rev:
     got.append(rev[cur]);cur=""
   consumed=len(bitstr)-len(cur)
   if cur:
    ok=False
  if got!=t4 or consumed!=l4:
   ok=False
  if t9:
   ty=[];tG=[]
   for sym in got:
    if sym==eob:
     break
    if ua and sym in(0,1):
     tG.append(sym)
     continue
    if tG:
     tV=sum((d+1)*(1<<k)for k,d in enumerate(tG))
     ty.extend([0]*tV);tG=[]
    ty.append(0 if sym==0 else sym-1)
   if tG:
    tV=sum((d+1)*(1<<k)for k,d in enumerate(tG))
    ty.extend([0]*tV)
   lst=list(alphabet);ri=[]
   for idx in ty:
    x=lst[idx];ri.append(x)
    if idx:
     lst.pop(idx);lst.insert(0,x)
  else:
   ri=[alphabet[sym]for sym in got if sym!=eob]
  if t8:
   starts={}
   for pos,x in enumerate(sorted(ri,key=lambda y:rank[y])):
    starts.setdefault(x,pos)
   seen=Counter();lf=[]
   for x in ri:
    lf.append(starts[x]+seen[x]);seen[x]+=1
   ob=[];idx=primary_index
   for _ in range(len(ri)):
    ob.append(ri[idx]);idx=lf[idx]
   tP=ob[::-1];n2=tP[:-1]
   if tP!=ext:
    ok=False
  else:
   n2=ri
  if n2!=block:
   ok=False
  decoded.extend(n2)
 header=split["block_header"];total=sum(split.values());payload=total-header
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"element_ends":
  element_ends,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"blocks":len(lR),"block_size":block_size,"group_size":
  group_size,"block_headers":block_headers,"block_overheads":
  block_overheads,"per_block":tuple(per_block),"mtf":tx,"zero_runs":
  zero_runs,"huff_lengths":huff_lengths,"counts":counts,"a_sizes":a_sizes
  ,"groups":iJ,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def e2(value):
 return 8*(-(-max(1,value.bit_length())//7))
def ui(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,k6=False,r1=4,el=
 False,dV=True,lX="choice",container_mode=
 "primary",g9=2):
 seq=list(seq);n=len(seq);distinct=hT(set(seq));v=len(distinct)
 wlit=max(1,n5(v))if v else 0
 lZ=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[
  ]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;chunk_payloads=0;l8=0;decoded=[]
 ok=True
 for ci,chunk in enumerate(lZ):
  base=ci*chunk_size;m=len(chunk);raw=[];i=0
  while i<m:
   ell,d=lE(chunk,i,window,max_len,overlap,k6)
   iD=ell<min_match
   if lazy and not iD and i+1<m:
    qY,_dn=lE(chunk,i+1,window,max_len,overlap,k6)
    if qY>=ell+1:
     iD=True
   if iD:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[];tokens=[];nz=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=g9+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    rk=n5(ell)
    if r1>0 and arg in ring:
     slot=ring.index(arg);charge=4+rk;tkind="rep_match"
    else:
     slot= -1;charge=20+rk;tkind="explicit_match"
    if r1>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[r1:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   nz+=charge
  props=8 if(dV or ci==0)else 0;kG=40+props
  iU=nz+32;hu=24;go=m*wlit
  if lX=="uncompressed":
   choice="uncompressed"
  elif lX=="lzma":
   choice="lzma"
  else:
   choice=("lzma"if kG+iU<=hu+
    go else"uncompressed")
  if el or ci==0:
   reset="dict+state+props"
  elif dV:
   reset="state+props"
  else:
   reset="none"
  if choice=="lzma":
   kx=kG;i5=iU
  else:
   kx=hu;i5=go;reset="uncompressed"
  chunk_headers+=kx;chunk_payloads+=i5
  tY=(hu+go-kx-i5)
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   kx,i5,tY))
  counts[choice+"_chunk"]+=1;spread=kx/m
  for t in range(m):
   allocated[base+t]+=spread
  if choice=="lzma":
   md=32/m
   for t in range(m):
    allocated[base+t]+=md
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1;l8+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,l8))
    element_bases.append(charge);ix=chunk[start:start+ell];per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    for x in set(ix):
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
   l8+=i5
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,
    i5,l8))
   element_bases.append(i5)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   out=list(chunk)
  if out!=chunk:
   ok=False
  decoded.extend(out)
 end_control=8;block_padding=(-(64+chunk_headers+chunk_payloads+end_control))%32
 lV=64
 unpadded= -(-(64+chunk_headers+chunk_payloads+end_control+lV)//8
  )
 varints=(e2(1),e2(unpadded),e2(n)
  )
 oM=8+sum(varints);mK=oM+(-oM)%32+32
 split={"stream_header":96,"block_header":64,"chunk_headers":
  chunk_headers,"chunk_payloads":chunk_payloads,"end_control":end_control
  ,"block_padding":block_padding,"check":lV,"index":mK,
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
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(lZ),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"unpadded":unpadded,"varints":varints,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
fw=(3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,
 83,99,115,131,163,195,227,258)
eE=(0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,
 0)
eD=(1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,
 769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577)
dY=(0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11
 ,12,12,13,13)
def d8(ml):
 if ml<=3:
  return 257,3,0
 if ml>=258:
  return 285,258,0
 for idx in range(len(fw)-1):
  if fw[idx]<=ml<fw[idx+1]:
   return(257+idx,fw[idx],eE[idx])
 return 285,258,0
def dm(of):
 of=min(max(of,1),32768)
 for idx in range(len(eD)-1):
  if eD[idx]<=of<eD[idx+1]:
   return(idx,eD[idx],dY[idx])
 return(29,eD[29],dY[29])
def nQ(lengths):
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
def oF(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,k6=False,lQ="dynamic",container_mode="primary",
 kI=None,dH=0):
 seq=list(seq);n=len(seq);distinct=hT(set(seq));v=len(distinct)
 wlit=max(1,n5(v))if v else 0
 if kI:
  chunks=[seq[i:i+kI]for i in range(0,n,kI)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"gzip_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 l8=0;decoded=[];ok=True;q3=tuple(0 for _ in range(286))
 ms=tuple(0 for _ in range(30));q2=tuple(0 for _ in range(19))
 oA=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*kI if kI else 0);m=len(chunk)
  f4=hT(set(chunk))
  sym_of={x:i for i,x in enumerate(f4)};raw=[]
  if lQ=="stored":
   raw=[]
  elif lQ=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=lE(chunk,i,window,max_len,overlap,k6);emit=ell<min_match
    if lazy and not emit and i+1<m:
     qY,_dn=lE(chunk,i+1,window,max_len,overlap,k6
      )
     if qY>=ell+1:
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
    ll_freq[d8(ell)[0]]+=1;dist_freq[dm(arg)[0]]+=1
  if lQ!="stored":
   ll_freq[256]+=1
  if lQ in("dynamic","static"):
   iS=cH(ll_freq,list(range(286)),15)
   f6=cH(dist_freq,list(range(30)),15)
  elif lQ=="fixed":
   iS={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   f6={x:5 for x in range(30)}
  else:
   iS={x:0 for x in range(286)};f6={x:0 for x in range(30)}
  tn=[iS[x]for x in range(286)]
  oj=[f6[x]for x in range(30)]
  if lQ in("dynamic","static"):
   rle=nQ(tn+oj);sQ=Counter(sym for sym,_t,_e in rle)
   iq=cH(sQ,list(range(19)),7)
   table=sum(iq[sym]+extra for sym,_t,extra in rle);block_header=74
  elif lQ=="fixed":
   rle=[];iq={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];iq={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   q3=tuple(tn);ms=tuple(oj)
   q2=tuple(iq[x]for x in range(19));oA=list(rle)
  nz=0;nc=0;iW=0
  if lQ=="stored":
   nz=m*wlit;l8+=nz
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,nz,
    l8))
   element_bases.append(nz)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=iS[sym_of[arg]];nc+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=d8(ell);dsym,_db,dextra=dm(arg)
     charge=(iS[lsym]+lextra+f6[dsym]+dextra);iW+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     ix=chunk[start:start+ell]
     for x in set(ix):
      covering_counts[x]+=1
     for x in ix:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    nz+=charge;l8+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     l8))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  q0=(0 if lQ=="stored"else iS[256])
  if lQ!="stored":
   l8+=q0
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,q0,
    l8))
   element_bases.append(q0);counts["eob"]+=1
  if lQ=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+nz+q0))%8
  gzip_header=80+dH;trailer=64;hp=table
  if container_mode=="no_container":
   gzip_header=0;trailer=0
  elif container_mode=="no_header":
   gzip_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   hp=0
  iX=(gzip_header+block_header+hp+nz+
   q0+padding+trailer)
  split["gzip_header"]+=gzip_header;split["block_header"]+=block_header
  split["table"]+=hp;split["tokens"]+=nz;split["eob"]+=q0
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,nc+iW,nc,iW
   ,gzip_header,block_header,hp,nz,q0,padding,
   trailer,iX))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":q3
  ,"dist_lengths":ms,"cl_lengths":q2,"rle":oA,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def p2(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,k6=False,lQ="dynamic",container_mode="primary",
 kI=None,dH=0,cinfo=7,flevel=2,fdict=False):
 seq=list(seq);n=len(seq);distinct=hT(set(seq));v=len(distinct)
 wlit=max(1,n5(v))if v else 0
 if kI:
  chunks=[seq[i:i+kI]for i in range(0,n,kI)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"zlib_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 l8=0;decoded=[];ok=True;q3=tuple(0 for _ in range(286))
 ms=tuple(0 for _ in range(30));q2=tuple(0 for _ in range(19))
 oA=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*kI if kI else 0);m=len(chunk)
  f4=hT(set(chunk))
  sym_of={x:i for i,x in enumerate(f4)};raw=[]
  if lQ=="stored":
   raw=[]
  elif lQ=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=lE(chunk,i,window,max_len,overlap,k6);emit=ell<min_match
    if lazy and not emit and i+1<m:
     qY,_dn=lE(chunk,i+1,window,max_len,overlap,k6
      )
     if qY>=ell+1:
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
    ll_freq[d8(ell)[0]]+=1;dist_freq[dm(arg)[0]]+=1
  if lQ!="stored":
   ll_freq[256]+=1
  if lQ in("dynamic","static"):
   iS=cH(ll_freq,list(range(286)),15)
   f6=cH(dist_freq,list(range(30)),15)
  elif lQ=="fixed":
   iS={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   f6={x:5 for x in range(30)}
  else:
   iS={x:0 for x in range(286)};f6={x:0 for x in range(30)}
  tn=[iS[x]for x in range(286)]
  oj=[f6[x]for x in range(30)]
  if lQ in("dynamic","static"):
   rle=nQ(tn+oj);sQ=Counter(sym for sym,_t,_e in rle)
   iq=cH(sQ,list(range(19)),7)
   table=sum(iq[sym]+extra for sym,_t,extra in rle);block_header=74
  elif lQ=="fixed":
   rle=[];iq={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];iq={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   q3=tuple(tn);ms=tuple(oj)
   q2=tuple(iq[x]for x in range(19));oA=list(rle)
  nz=0;nc=0;iW=0
  if lQ=="stored":
   nz=m*wlit;l8+=nz
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,nz,
    l8))
   element_bases.append(nz)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=iS[sym_of[arg]];nc+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=d8(ell);dsym,_db,dextra=dm(arg)
     charge=(iS[lsym]+lextra+f6[dsym]+dextra);iW+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     ix=chunk[start:start+ell]
     for x in set(ix):
      covering_counts[x]+=1
     for x in ix:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    nz+=charge;l8+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     l8))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  q0=(0 if lQ=="stored"else iS[256])
  if lQ!="stored":
   l8+=q0
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,q0,
    l8))
   element_bases.append(q0);counts["eob"]+=1
  if lQ=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+nz+q0))%8
  zlib_header=16+dH;trailer=32;hp=table
  if container_mode=="no_container":
   zlib_header=0;trailer=0
  elif container_mode=="no_header":
   zlib_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   hp=0
  iX=(zlib_header+block_header+hp+nz+
   q0+padding+trailer)
  split["zlib_header"]+=zlib_header;split["block_header"]+=block_header
  split["table"]+=hp;split["tokens"]+=nz;split["eob"]+=q0
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,nc+iW,nc,iW
   ,zlib_header,block_header,hp,nz,q0,padding,
   trailer,iX))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":q3
  ,"dist_lengths":ms,"cl_lengths":q2,"rle":oA,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,"cmf"
  :(cinfo<<4)|8,"flg":((flevel<<6)|(32 if fdict else 0)|((-(((cinfo<<4)|8
  )*256+(flevel<<6)+(32 if fdict else 0)))%31))}
def sB(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,k6=False,lQ="dynamic",container_mode="primary",
 kI=None,dH=0):
 seq=list(seq);n=len(seq);distinct=hT(set(seq));v=len(distinct)
 wlit=max(1,n5(v))if v else 0
 if kI:
  chunks=[seq[i:i+kI]for i in range(0,n,kI)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"local_header":0,"central_directory":0,"eocd":0,"extra":0,
  "block_header":0,"table":0,"tokens":0,"eob":0,"padding":0}
 l8=0;decoded=[];ok=True;q3=tuple(0 for _ in range(286))
 ms=tuple(0 for _ in range(30));q2=tuple(0 for _ in range(19))
 oA=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*kI if kI else 0);m=len(chunk)
  f4=hT(set(chunk))
  sym_of={x:i for i,x in enumerate(f4)};raw=[]
  if lQ=="stored":
   raw=[]
  elif lQ=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=lE(chunk,i,window,max_len,overlap,k6);emit=ell<min_match
    if lazy and not emit and i+1<m:
     qY,_dn=lE(chunk,i+1,window,max_len,overlap,k6
      )
     if qY>=ell+1:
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
    ll_freq[d8(ell)[0]]+=1;dist_freq[dm(arg)[0]]+=1
  if lQ!="stored":
   ll_freq[256]+=1
  if lQ in("dynamic","static"):
   iS=cH(ll_freq,list(range(286)),15)
   f6=cH(dist_freq,list(range(30)),15)
  elif lQ=="fixed":
   iS={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   f6={x:5 for x in range(30)}
  else:
   iS={x:0 for x in range(286)};f6={x:0 for x in range(30)}
  tn=[iS[x]for x in range(286)]
  oj=[f6[x]for x in range(30)]
  if lQ in("dynamic","static"):
   rle=nQ(tn+oj);sQ=Counter(sym for sym,_t,_e in rle)
   iq=cH(sQ,list(range(19)),7)
   table=sum(iq[sym]+extra for sym,_t,extra in rle);block_header=74
  elif lQ=="fixed":
   rle=[];iq={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];iq={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   q3=tuple(tn);ms=tuple(oj)
   q2=tuple(iq[x]for x in range(19));oA=list(rle)
  nz=0;nc=0;iW=0
  if lQ=="stored":
   nz=m*wlit;l8+=nz
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,nz,
    l8))
   element_bases.append(nz)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=iS[sym_of[arg]];nc+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=d8(ell);dsym,_db,dextra=dm(arg)
     charge=(iS[lsym]+lextra+f6[dsym]+dextra);iW+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     ix=chunk[start:start+ell]
     for x in set(ix):
      covering_counts[x]+=1
     for x in ix:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    nz+=charge;l8+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     l8))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  q0=(0 if lQ=="stored"else iS[256])
  if lQ!="stored":
   l8+=q0
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,q0,
    l8))
   element_bases.append(q0);counts["eob"]+=1
  if lQ=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+nz+q0))%8
  local_header=328;central_directory=456;eocd=176 if mi==0 else 0
  extra=dH if mi==0 else 0;hp=table
  if container_mode=="no_container":
   local_header=0;central_directory=0;eocd=0;extra=0
  elif container_mode=="no_local":
   local_header=0
  elif container_mode=="no_cd":
   central_directory=0
  elif container_mode=="no_eocd":
   eocd=0
  elif container_mode=="no_table":
   hp=0
  iX=(local_header+central_directory+eocd+extra+block_header+
   hp+nz+q0+padding)
  split["local_header"]+=local_header;split["central_directory"]+=central_directory
  split["eocd"]+=eocd;split["extra"]+=extra;split["block_header"]+=block_header
  split["table"]+=hp;split["tokens"]+=nz;split["eob"]+=q0
  split["padding"]+=padding;counts["member"]+=1;counts["rle"]+=len(rle)
  per_member.append((mi,m,nc+iW,nc,iW
   ,local_header,block_header,hp,nz,q0,padding,
   central_directory,eocd,extra,iX))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":q3
  ,"dist_lengths":ms,"cl_lengths":q2,"rle":oA,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "container":(split["local_header"]+split["central_directory"]+split[
  "eocd"]+split["extra"]),"filename_len":11,"entries":len(chunks),
  "method":(0 if lQ=="stored"else 8)}
ju=(("name",100),("mode",8),("uid",8),("gid",8),("size",12),(
 "mtime",12),("chksum",8),("typeflag",1),("linkname",100),("magic",6),(
 "version",2),("uname",32),("gname",32),("devmajor",8),("devminor",8),(
 "prefix",155),("padding",12))
def jG(name,size,fmt="ustar",typeflag=b"0",prefix=b""):
 magic=b"ustar "if fmt=="gnu"else b"ustar\x00"
 version=b" \x00"if fmt=="gnu"else b"00"
 parts=[name,b"0000644\x00",b"0000000\x00",b"0000000\x00",("%011o\x00"%
  size).encode(),b"00000000000\x00",b"        ",typeflag,b"",magic,
  version,b"",b"",b"0000000\x00",b"0000000\x00",prefix,b""]
 out=b""
 for(_label,width),val in zip(ju,parts):
  out+=val[:width].ljust(width,b"\x00")
 assert len(out)==512
 return out
def gK(header):
 return sum(header)
def sn(seq,blocking=20,end_blocks=2,record_padding=True,fmt="ustar"
 ,container_mode="primary",data_mode="wlit",mh=None):
 seq=list(seq);n=len(seq);distinct=hT(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n5(v))if v else 0
 if mh:
  chunks=[seq[i:i+mh]for i in range(0,n,mh)]or[[]]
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
 gW=0;kf=0
 if fmt in("pax","longname"):
  gW=1;kf=1024
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pm=[]
 e7=0;gP=0;f3=0;kx=0;e8=0
 l8=0;decoded=[];ok=True;iG=None;mt=0;rU=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m
  elif data_mode=="utf8":
   data_bytes=sum(len(str(x).encode())+1 for x in chunk);data_bits=8*data_bytes
  elif data_mode=="dictionary":
   sk=m*wlit;data_bytes=dict_bytes+(sk+7)//8;data_bits=sk
  else:
   data_bits=m*wlit;data_bytes=(data_bits+7)//8
  byte_pad=data_bytes*8-data_bits if data_mode in("wlit","dictionary")else 0
  if data_mode=="dictionary":
   byte_pad=(data_bytes-dict_bytes)*8-data_bits
  im=((data_bytes+511)//512)*512 if data_bytes else 0
  n3=im-data_bytes
  hdr=jG(name if fmt!="longname"else b"identifiers",data_bytes,
   fmt="gnu"if fmt=="gnu"else"ustar",prefix=prefix)
  if ei==0:
   iG=hdr;mt=data_bytes
  kx+=4096;e8+=8*im;e7+=data_bits
  gP+=byte_pad;f3+=n3;counts["entry"]+=1
  counts["literal"]+=m;counts["data_block"]+=im//512
  pm.append((ei,m,fmt,data_mode,m,4096,8*im,8*n3+
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   l8+=wlit if data_mode in("wlit","dictionary")else 8
   charge=wlit if data_mode in("wlit","dictionary")else 8
   elements.append((len(elements)+1,ei,"literal",rU+t+1,1,(x,index[
    x]),charge,l8))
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
  rU+=m
 qZ=8*512*end_blocks
 subtotal_bytes=512*gW+(512 if gW else 0)+sum(512+(
  (r[8]+511)//512)*512 if r[8]else 512 for r in pm)+512*end_blocks
 if record_padding and blocking:
  record_bytes=(-subtotal_bytes)%(512*blocking)
 else:
  record_bytes=0
 kO=8*record_bytes;mm=8*kf;ow=len(chunks)
 split={"header_name":800*ow,"header_rest":3296*ow,
  "extra_entry":mm,"data_bits":e7,"dictionary":8*
  dict_bytes*ow if data_mode=="dictionary"else 0,"byte_padding":
  gP,"block_padding":8*(sum((((r[8]+511)//512)*512-r[8])if r[8
  ]else 0 for r in pm)),"end_blocks":qZ,"record_padding":
  kO}
 if data_mode in("byte8","utf8"):
  pass
 total=sum(split.values());payload=e7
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
 checksum=gK(iG)if iG else 0;total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":ow,
  "chunk_size":mh or 0,"window":blocking,"per_chunk":tuple(
  pm),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":e8,"packed_bytes":
  e8//8,"metadata":{"bytes":total_bytes,"pack":ow,
  "unpack":end_blocks,"files":ow+gW,"name_bytes":len(
  name)},"lit_bits":e7,"rep_bits":gP,"exp_bits":
  split["block_padding"],"uncomp_bits":kO,"files":ow+
  gW,"fixed":fixed,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"checksum":checksum
  ,"checksum_octal":"%06o"%checksum,"data_bytes":mt,
  "data_blocks_bytes":((mt+511)//512)*512 if mt else 0,
  "total_bytes":total_bytes,"blocking":blocking,"end_blocks":end_blocks,
  "record_bytes":record_bytes,"subtotal_bytes":subtotal_bytes,
  "dict_bytes":dict_bytes,"decode_ok":ok,"covered":len(decoded),
  "consumed":total if ok else 0,"trailing":0}
hB=(("magic",6),("ino",8),("mode",8),("uid",8),("gid",8),(
 "nlink",8),("mtime",8),("filesize",8),("devMajor",8),("devMinor",8),(
 "rdevMajor",8),("rdevMinor",8),("namesize",8),("check",8))
def hF(name,size,fmt="newc",ino=1,mode=0o100644,nlink=1,check=0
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
def nO(fmt,mG,rG):
 total=mG+rG+1
 if fmt in("newc","newc_crc"):
  return(-total)%4
 if fmt=="binary":
  return total%2
 return 0
def fO(fmt,data_bytes):
 if fmt in("newc","newc_crc"):
  return(-data_bytes)%4
 if fmt=="binary":
  return data_bytes%2
 return 0
def oe(seq,fmt="newc",trailer=True,archive_block=512,pd=
 "primary",extra_entry=None,container_mode="primary",data_mode="wlit",
 mh=None):
 seq=list(seq);n=len(seq);distinct=hT(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n5(v))if v else 0
 if mh:
  chunks=[seq[i:i+mh]for i in range(0,n,mh)]or[[]]
 else:
  chunks=[seq]
 if pd=="short":
  name=b"x"
 elif pd=="long":
  name=b"a"*101
 else:
  name=b"identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pm=[]
 e7=0;gP=0;l8=0;decoded=[];ok=True;rU=0
 split={"header_magic":0,"header_fields":0,"name":0,"name_padding":0,
  "extra_entry":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0,"trailer_header":0,"trailer_name":0,"trailer_padding":
  0,"archive_padding":0}
 mv=();mt=0;kj=0;f8=0;subtotal_bytes=0
 def kf(kind):
  if kind=="directory":
   return(b"d",0o040755,b"",2)
  if kind=="symlink":
   return(b"link",0o120777,b"identifiers",2)
  return(name,0o100644,b"",1)
 def nV(kind):
  nonlocal subtotal_bytes;ename,emode,edata,eino=kf(kind)
  hdr,_vals=hF(ename,len(edata),fmt=fmt,ino=eino,mode=emode)
  npad=nO(fmt,len(hdr),len(ename));dpad=fO(fmt,len(edata))
  t6=len(hdr)+len(ename)+1+npad+len(edata)+dpad;split["extra_entry"]+=8*t6
  subtotal_bytes+=t6;counts["extra_entry"]+=1
 if extra_entry in("directory","symlink"):
  nV(extra_entry)
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pI=(data_bits+7)//8;data_bytes=dict_bytes+pI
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
  hdr,vals=hF(name,data_bytes,fmt=fmt,check=check)
  npad=nO(fmt,len(hdr),len(name));dpad=fO(fmt,data_bytes)
  if ei==0:
   mv=vals;mt=data_bytes;kj=check;f8=dpad
  tr=6 if fmt!="binary"else 2;split["header_magic"]+=8*tr
  split["header_fields"]+=8*(len(hdr)-tr);split["name"]+=8*(len(name)+1)
  split["name_padding"]+=8*npad;split["data_bits"]+=data_bits
  split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
  split["byte_padding"]+=byte_pad;split["data_padding"]+=8*dpad
  kb=len(hdr)+len(name)+1+npad+data_bytes+dpad;subtotal_bytes+=kb
  e7+=data_bits;gP+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  pm.append((ei,m,fmt,data_mode,m,8*(len(hdr)+len(name)+1+npad),8*
   (data_bytes+dpad),byte_pad+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;l8+=charge
   elements.append((len(elements)+1,ei,"literal",rU+t+1,1,(x,index[
    x]),charge,l8))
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
  rU+=m
 if extra_entry=="hardlink":
  nV("hardlink")
 trailer_vals=()
 if trailer:
  thdr,trailer_vals=hF(b"TRAILER!!!",0,fmt=fmt,ino=0,mode=0)
  tpad=nO(fmt,len(thdr),10);split["trailer_header"]=8*len(thdr)
  split["trailer_name"]=8*11;split["trailer_padding"]=8*tpad
  subtotal_bytes+=len(thdr)+11+tpad
 if archive_block:
  jJ=(-subtotal_bytes)%archive_block
 else:
  jJ=0
 split["archive_padding"]=8*jJ;total=sum(split.values())
 i5=e7
 if container_mode=="data_only":
  total=i5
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
 header=total-i5
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);ow=len(chunks)
 extra_n=counts.get("extra_entry",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  i5,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  ow,"chunk_size":mh or 0,"window":archive_block,
  "per_chunk":tuple(pm),"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*(mt+f8),
  "packed_bytes":mt+f8,"metadata":{"bytes":
  total_bytes,"pack":ow,"unpack":1 if trailer else 0,"files":
  ow+extra_n+(1 if trailer else 0),"name_bytes":len(name)},
  "lit_bits":e7,"rep_bits":gP,"exp_bits":split[
  "data_padding"],"uncomp_bits":split["archive_padding"],"files":
  ow+extra_n,"extra_n":extra_n,"archive_blocks":total_bytes//512
  if archive_block==512 else(total_bytes+511)//512,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":kj,"check_hex":"%08x"%kj,
  "data_bytes":mt,"data_padded_bytes":mt+f8,
  "total_bytes":total_bytes,"archive_block":archive_block,"trailer":1 if
  trailer else 0,"archive_pad_bytes":jJ,"subtotal_bytes":
  subtotal_bytes,"dict_bytes":dict_bytes,"header_vals":mv,
  "header_hex":tuple("%08x"%x for x in mv),"trailer_vals":
  trailer_vals,"trailer_hex":tuple("%08x"%x for x in trailer_vals),
  "magic":"070702"if fmt=="newc_crc"else"070707"if fmt in("odc","binary")
  else"070701","namesize":len(name)+1,"mode":0o100644,
  "header_name_padded":pm[0][5]//8 if pm else 0,
  "trailer_padded":(split["trailer_header"]+split["trailer_name"]+split[
  "trailer_padding"])//8,"decode_ok":ok,"covered":len(decoded),"consumed"
  :total if ok else 0,"trailing":0}
lc=(("name",16),("mtime",12),("uid",6),("gid",6),("mode",8),(
 "size",10),("end_magic",2))
nM=b"!<arch>\n"
fr=b"!<thin>\n"
def lt(name_field,size,mtime=0,uid=0,gid=0,mode="100644"):
 vals=(name_field,mtime,uid,gid,mode,size,"`\n")
 renders=(name_field.ljust(16),str(mtime).ljust(12),str(uid).ljust(6),str
  (gid).ljust(6),mode.ljust(8),str(size).ljust(10),"`\n")
 hdr="".join(renders).encode();assert len(hdr)==60,renders
 return hdr,vals,renders
def hD(data_bytes):
 return data_bytes%2
def sK(seq,fmt="primary",pd="primary",extra_member=None,
 container_mode="primary",data_mode="wlit",mh=None,nonzero=False):
 seq=list(seq);n=len(seq);distinct=hT(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n5(v))if v else 0
 if mh:
  chunks=[seq[i:i+mh]for i in range(0,n,mh)]or[[]]
 else:
  chunks=[seq]
 if pd=="short":
  member_name="x/"
 elif pd=="no_slash":
  member_name="identifiers"
 elif pd=="long":
  member_name="a"*101
 else:
  member_name="identifiers/"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pm=[]
 e7=0;gP=0;l8=0;decoded=[];ok=True;rU=0
 split={"global_magic":64,"header_name":0,"header_mtime":0,"header_uid":0
  ,"header_gid":0,"header_mode":0,"header_size":0,"header_end_magic":0,
  "extra_member":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0}
 mv=();g0=();mt=0;f8=0;mo=()
 gX=();mtime,uid,gid=(1,1000,1000)if nonzero else(0,0,0)
 def nW(k5):
  nonlocal mo,gX
  hdr,vals,renders=lt("//",len(k5),mtime=mtime,uid=uid,
   gid=gid)
  dpad=hD(len(k5));t6=60+len(k5)+dpad
  split["extra_member"]+=8*t6;counts["extra_member"]+=1;mo=vals
  gX=renders
 if fmt=="gnu"or pd=="long":
  nW((member_name+"\n").encode())
 if extra_member=="symbol_table":
  hdr,vals,renders=lt("/",4,mtime=mtime,uid=uid,gid=gid)
  split["extra_member"]+=8*(60+4);counts["extra_member"]+=1;mo=vals
  gX=renders
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pI=(data_bits+7)//8;data_bytes=dict_bytes+pI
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
   name_field="#1/11";nt=data_bytes+11;split["extra_member"]+=88
   dpad=hD(nt)
  elif fmt=="gnu"or pd=="long":
   name_field="/0";nt=data_bytes;dpad=hD(data_bytes)
  else:
   name_field=member_name;nt=data_bytes;dpad=hD(data_bytes)
  if fmt=="thin":
   dpad=0
  hdr,vals,renders=lt(name_field,nt,mtime=mtime,uid=uid,
   gid=gid)
  if ei==0:
   mv=vals;g0=renders;mt=data_bytes;f8=dpad
  split["header_name"]+=128;split["header_mtime"]+=96;split["header_uid"]+=48
  split["header_gid"]+=48;split["header_mode"]+=64;split["header_size"]+=80
  split["header_end_magic"]+=16
  if fmt=="thin":
   split["data_bits"]+=0;split["byte_padding"]+=0
  else:
   split["data_bits"]+=data_bits
   split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
   split["byte_padding"]+=byte_pad
  split["data_padding"]+=8*dpad;e7+=data_bits
  gP+=byte_pad if fmt!="thin"else 0;counts["entry"]+=1
  counts["literal"]+=m;stored=0 if fmt=="thin"else data_bytes
  pm.append((ei,m,fmt,data_mode,m,480,8*(stored+dpad),(byte_pad if
   fmt!="thin"else 0)+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;l8+=charge
   elements.append((len(elements)+1,ei,"literal",rU+t+1,1,(x,index[
    x]),charge,l8))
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
  rU+=m
 total=sum(split.values());i5=0 if fmt=="thin"else e7
 if container_mode=="data_only":
  total=i5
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
 header=total-i5
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);ow=len(chunks)
 extra_n=counts.get("extra_member",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  i5,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  ow,"chunk_size":mh or 0,"window":68,"per_chunk":tuple(
  pm),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*((0 if fmt=="thin"else mt)+
  f8),"packed_bytes":(0 if fmt=="thin"else mt)+
  f8,"metadata":{"bytes":total_bytes,"pack":ow,
  "unpack":extra_n,"files":ow+extra_n,"name_bytes":len(member_name
  )},"lit_bits":e7,"rep_bits":gP,"exp_bits":split
  ["data_padding"],"uncomp_bits":split["extra_member"],"files":ow+
  extra_n,"extra_n":extra_n,"archive_blocks":ow+extra_n,"fixed":
  header,"covering_counts":covering_counts,"covered_counts":
  covered_counts,"distinct":distinct,"check":mt,"check_hex":str(
  mt).ljust(10),"data_bytes":mt,"data_padded_bytes":
  mt+f8,"total_bytes":total_bytes,"archive_block":2,
  "trailer":0,"archive_pad_bytes":f8,"subtotal_bytes":
  total_bytes,"dict_bytes":dict_bytes,"header_vals":mv,
  "header_hex":g0,"trailer_vals":mo,"trailer_hex":
  gX,"magic":"!<thin>"if fmt=="thin"else"!<arch>","namesize":
  len(member_name),"mode":"100644","header_name_padded":60,
  "trailer_padded":8,"member_name":member_name,"end_magic":(0x60,0x0A),
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
fA=(0x52,0x61,0x72,0x21,0x1A,0x07,0x01,0x00)
eF=(0x52,0x61,0x72,0x21,0x1A,0x07,0x00)
def nU(value):
 out=[];value=int(value)
 while True:
  byte=value&0x7F;value>>=7
  if value:
   out.append(byte|0x80)
  else:
   out.append(byte)
   return bytes(out)
def hS(value):
 return len(nU(value))
def lI(data):
 crc=0xFFFFFFFF
 for byte in data:
  crc^=byte
  for _ in range(8):
   crc=(crc>>1)^(0xEDB88320 if crc&1 else 0)
 return crc^0xFFFFFFFF
def lH(fields):
 size=len(fields);body=nU(size)+fields;crc=lI(body)
 return crc.to_bytes(4,"little")+body,crc,size
def eW(solid=False):
 fields=(nU(1)+nU(0)+nU(1 if solid else 0))
 return lH(fields)
def fU():
 fields=(nU(5)+nU(0)+nU(0))
 return lH(fields)
def eV(name,data_bytes,ss=None):
 if ss is None:
  ss=data_bytes
 name_b=name.encode();vals=(2,2,data_bytes,0,ss,32,0,2,len(name_b))
 fields=b"".join(nU(x)for x in vals)+name_b;block,crc,size=lH(fields)
 renders=tuple(tuple(nU(x))for x in vals)+(tuple(name_b),)
 widths=(("crc32",4),("header_size",hS(size)),("type",1),(
  "header_flags",1),("data_size",hS(data_bytes)),("file_flags",
  1),("unpacked_size",hS(ss)),("attributes",1),(
  "compression_info",1),("host_os",1),("name_length",hS(len(
  name_b))),("name",len(name_b)))
 return block,crc,size,vals,renders,widths
def rY(seq,rar4=False,solid=False,extra_block=None,pd=
 "primary",container_mode="primary",data_mode="wlit",mh=None,
 ho=False):
 seq=list(seq);n=len(seq);distinct=hT(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n5(v))if v else 0
 if mh or ho:
  size=mh or 4096;chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pd=="short":
  member_name="x"
 elif pd=="long":
  member_name="a"*101
 elif pd=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pm=[]
 e7=0;gP=0;l8=0;decoded=[];ok=True;rU=0
 split={"signature":0,"main_header":0,"file_crc":0,"file_header_size":0,
  "file_type":0,"file_header_flags":0,"file_data_size":0,"file_flags":0,
  "file_unpacked":0,"file_attributes":0,"file_compression":0,"file_host":
  0,"file_name_length":0,"file_name":0,"extra_block":0,"data_bits":0,
  "dictionary":0,"byte_padding":0,"end_header":0}
 kh={"recovery":24,"encryption":32,"comment":16}
 extra_n=1 if extra_block else 0
 if extra_block:
  split["extra_block"]+=8*kh[extra_block];counts["extra_member"]+=1
 first={};uf=len(chunks)if ho else 1;pD=7 if rar4 else 8
 m5=13 if rar4 else 8;split["signature"]+=8*pD*uf
 split["main_header"]+=8*m5*uf;split["end_header"]+=64*uf
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pI=(data_bits+7)//8;data_bytes=dict_bytes+pI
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
  directory=pd=="directory";stored=0 if directory else data_bytes
  ss=0 if directory else data_bytes
  block,crc,hsize,vals,renders,widths=eV(member_name,stored,
   ss)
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
  e7+=data_bits;gP+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  pm.append((ei,m,"rar4"if rar4 else"rar5",data_mode,m,8*len(block
   ),8*stored,byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;l8+=charge
   elements.append((len(elements)+1,ei,"literal",rU+t+1,1,(x,index[
    x]),charge,l8))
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
  rU+=m
 total=sum(split.values())
 i5=0 if pd=="directory"else e7
 if container_mode=="data_only":
  total=i5
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_signature":
  total-=split["signature"];split["signature"]=0
 elif container_mode=="no_headers":
  on=("main_header","file_crc","file_header_size","file_type",
   "file_header_flags","file_data_size","file_flags","file_unpacked",
   "file_attributes","file_compression","file_host","file_name_length",
   "file_name","extra_block","end_header")
  total-=sum(split[k]for k in on)
  for k in on:
   split[k]=0
 elif container_mode=="no_end":
  total-=split["end_header"];split["end_header"]=0
 header=total-i5
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);ow=len(chunks);total_bytes=total//8
 main_block,main_crc,m7=eW(solid)
 ou,s6,ov=fU()
 return{"total":total,"header":header,"preamble":header,"payload":
  i5,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  ow,"chunk_size":(mh or 4096)if(mh or
  ho)else 0,"window":51,"per_chunk":tuple(pm),"counts":
  counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*first["stored"],"packed_bytes":first["stored"],
  "metadata":{"bytes":total_bytes,"pack":ow,"unpack":extra_n,
  "files":ow+extra_n,"name_bytes":len(member_name)},"lit_bits":
  e7,"rep_bits":gP,"exp_bits":split["extra_block"
  ],"uncomp_bits":split["dictionary"],"files":ow+extra_n,"extra_n"
  :extra_n,"archive_blocks":ow+extra_n,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":first["data_bytes"],"check_hex":tuple(
  nU(first["data_bytes"])),"data_bytes":first["data_bytes"],
  "data_padded_bytes":first["stored"],"total_bytes":total_bytes,
  "archive_block":2+ow+extra_n+(2*(uf-1)if ho else
  0),"trailer":8,"archive_pad_bytes":0,"subtotal_bytes":total_bytes,
  "dict_bytes":dict_bytes,"header_vals":first["vals"]+(first["hsize"],
  first["crc"],1 if solid else 0,main_crc,m7,s6,ov),
  "header_hex":first["renders"],"trailer_vals":(5,0,0,ov,s6),
  "trailer_hex":tuple(tuple(nU(x))for x in(5,0,0)),"magic":
  eF if rar4 else fA,"namesize":len(member_name)
  ,"mode":32,"header_name_padded":first["block_bytes"],"trailer_padded":8
  ,"member_name":member_name,"end_magic":(5,0,0),"fields":first["widths"]
  ,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
ft=tuple(b"MSCF")
def ql(value):
 return int(value).to_bytes(2,"little")
def qm(value):
 return int(value).to_bytes(4,"little")
def qG(seq,ht=0,reserved_area=False,po=False,
 set_id=0,oL=0,pd="primary",container_mode="primary",
 data_mode="wlit",mh=None,kn=None,block_size=32768):
 seq=list(seq);n=len(seq);distinct=hT(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n5(v))if v else 0
 size=mh or kn
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pd=="short":
  member_name="x"
 elif pd=="long":
  member_name="a"*101
 elif pd=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 directory=pd=="directory";files=len(chunks)
 folders=files if kn else 1
 kf=12 if reserved_area else 24 if po else 0
 extra_n=1 if reserved_area else 2 if po else 0
 flags=0x0004 if reserved_area else 0x0003 if po else 0
 coff_files=36+kf+8*folders;ip=16+len(member_name)+1
 data_start=coff_files+ip*files;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();pm=[];lY=[];e7=0
 gP=0;l8=0;decoded=[];ok=True;rU=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pI=(data_bits+7)//8;data_bytes=dict_bytes+pI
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
  lY.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"blocks":blocks,"byte_pad":byte_pad,"payload":payload}
   )
  e7+=data_bits;gP+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  pm.append((ei,m,"cab",data_mode,m,8*ip,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;l8+=charge
   elements.append((len(elements)+1,ei,"literal",rU+t+1,1,(x,index[
    x]),charge,l8))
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
  rU+=m
 total_blocks=sum(r["blocks"]for r in lY)
 jg=sum(r["stored"]for r in lY)
 total_bytes=data_start+jg+8*total_blocks;folder_starts=[]
 cursor=data_start
 if kn:
  for row in lY:
   folder_starts.append(cursor);cursor+=8*row["blocks"]+row["stored"]
 else:
  folder_starts=[data_start]
 cR=[r["blocks"]for r in lY]if kn else[
  total_blocks]
 split={"cfheader_signature":32,"cfheader_reserved1":32,
  "cfheader_cb_cabinet":32,"cfheader_reserved2":32,"cfheader_coff_files":
  32,"cfheader_reserved3":32,"cfheader_version_minor":8,
  "cfheader_version_major":8,"cfheader_c_folders":16,"cfheader_c_files":
  16,"cfheader_flags":16,"cfheader_set_id":16,"cfheader_i_cabinet":16,
  "reserved_area":8*12 if reserved_area else 0,"prev_next_strings":8*24
  if po else 0,"cffolder_coff_cab_start":32*folders,
  "cffolder_c_cf_data":16*folders,"cffolder_type_compress":16*folders,
  "cffile_cb_file":32*files,"cffile_uoff_folder_start":32*files,
  "cffile_i_folder":16*files,"cffile_date":16*files,"cffile_time":16*
  files,"cffile_attribs":16*files,"cffile_name":8*len(member_name)*files,
  "cffile_nul":8*files,"extra_entry":0,"cfdata_headers":64*total_blocks,
  "data_bits":0 if directory else e7,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":gP}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());i5=0 if directory else e7
 if container_mode=="data_only":
  total=i5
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
 header=total-i5
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lY[0]
 kl=min(block_size,first["stored"])
 archive_blocks=1+folders+files+total_blocks
 header_vals=(0,total_bytes,0,coff_files,0,3,1,folders,files,flags,set_id
  ,oL,folder_starts[0],total_blocks,ht,first["stored"],
  0,0,0x0021,0,0x20)
 header_hex=(tuple(b"MSCF"),tuple(qm(total_bytes)),tuple(qm(
  coff_files)),tuple(qm(folder_starts[0])),tuple(ql(
  total_blocks)),tuple(ql(ht)),tuple(qm(first[
  "stored"])),tuple(member_name.encode()),(0,))
 fields=(("cfheader",36),("cffolder",8),("cffile_fixed",16),("name",len(
  member_name)),("nul",1),("cfdata_header",8))
 return{"total":total,"header":header,"preamble":header,"payload":
  i5,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":block_size,"per_chunk":tuple(pm)
  ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jg,"packed_bytes":jg,"metadata":{
  "bytes":total_bytes,"pack":folders,"unpack":total_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":e7,"rep_bits":
  gP,"exp_bits":split["reserved_area"]+split[
  "prev_next_strings"],"uncomp_bits":split["dictionary"],"files":files,
  "extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(qm(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  jg,"total_bytes":total//8,"trailer":8,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0,kl,kl,first["blocks"]),
  "trailer_hex":(tuple(qm(0)),tuple(ql(kl)),tuple(
  ql(kl))),"magic":ft,"namesize":len(
  member_name),"mode":0x20,"header_name_padded":ip,
  "trailer_padded":8,"member_name":member_name,"end_magic":(ht
  ,flags,coff_files),"fields":fields,"decode_ok":ok,"covered":len(decoded
  ),"consumed":total if ok else 0,"trailing":0,"folders":folders,
  "folder_starts":tuple(folder_starts),"folder_blocks":tuple(
  cR),"data_start":data_start,"coff_files":coff_files,
  "total_blocks":total_blocks}
sE=(0x60,0xEA)
def qj(value):
 return int(value).to_bytes(2,"little")
def qk(value):
 return int(value).to_bytes(4,"little")
def qi(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def qA(seq,method=0,oB=None,extended=False,e3=0
 ,file_comment=0,pd="primary",container_mode="primary",data_mode=
 "wlit",mh=None):
 seq=list(seq);n=len(seq);distinct=hT(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n5(v))if v else 0
 size=mh
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pd=="short":
  member_name="x"
 elif pd=="long":
  member_name="a"*101
 elif pd=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 h7="identifiers.arj";directory=pd=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);m6={"volume":0x04,"chapter":0x08}.get(oB,0)
 file_flags=0x01 if oB=="garble"else 0
 extra_n=((1 if extended else 0)+(1 if e3 else 0)+(1 if
  file_comment else 0))
 main_block=(34+len(h7)+1+e3+1+4+2+(16 if extended
  else 0))
 file_block=(34+len(member_name)+1+file_comment+1+4+2);elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();pm=[];lY=[];e7=0
 gP=0;l8=0;decoded=[];ok=True;rU=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pI=(data_bits+7)//8;data_bytes=dict_bytes+pI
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
  lY.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  e7+=data_bits;gP+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  pm.append((ei,m,"arj",data_mode,m,8*file_block,8*stored,byte_pad
   if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;l8+=charge
   elements.append((len(elements)+1,ei,"literal",rU+t+1,1,(x,index[
    x]),charge,l8))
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
  rU+=m
 jg=sum(r["stored"]for r in lY)
 total_bytes=main_block+files*file_block+jg+4
 split={"main_header_id":16,"main_basic_size":16,"main_first_size":8,
  "main_archiver_version":8,"main_min_version":8,"main_host_os":8,
  "main_arj_flags":8,"main_security_version":8,"main_file_type":8,
  "main_reserved":8,"main_time_created":32,"main_time_modified":32,
  "main_archive_size":32,"main_security_offset":32,"main_filespec_pos":16
  ,"main_security_length":16,"main_encryption_version":8,
  "main_last_chapter":8,"main_name":8*len(h7),"main_name_nul":8
  ,"main_comment":8*e3,"main_comment_nul":8,"main_crc":32,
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
  directory else e7,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":gP,
  "end_marker_id":16,"end_marker_size":16}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());i5=0 if directory else e7
 if container_mode=="data_only":
  total=i5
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
 header=total-i5
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lY[0];archive_blocks=files+2
 m4=(qj(0xEA60)+qj(30)+bytes([30,11,1,2,m6,0,
  2,0])+qk(0)+qk(0)+qk(total_bytes)+qk(0)+
  qj(0)+qj(0)+bytes([0,0]))
 assert len(m4)==34
 main_crc=qi(m4+h7.encode()+b"\x00"+b"c"*
  e3+b"\x00")
 mq=(qj(0xEA60)+qj(30)+bytes([30,11,1,2,file_flags,
  method,1 if directory else 0,0])+qk(0)+qk(first["stored"])+
  qk(first["stored"])+qk(qi(first["payload"]))+qj
  (0)+qj(0x20)+qj(0))
 assert len(mq)==34
 file_crc=qi(mq+member_name.encode()+b"\x00"+b"c"*
  file_comment+b"\x00")
 header_vals=(0xEA60,30,30,11,1,2,m6,0,2,0,0,0,total_bytes,0,0,0,
  0,0,main_crc,16 if extended else 0,0xEA60,30,30,11,1,2,file_flags,
  method,1 if directory else 0,0,0,first["stored"],first["stored"],
  qi(first["payload"]),0,0x20,0,file_crc,0)
 header_hex=(tuple(m4),tuple(h7.encode()),(0,),tuple(
  qk(main_crc)),tuple(mq),tuple(member_name.encode()),(0,),
  tuple(qk(file_crc)),tuple(qj(0xEA60)+qj(0)))
 fields=(("main_header",main_block),("file_header",file_block),(
  "end_marker",4))
 return{"total":total,"header":header,"preamble":header,"payload":
  i5,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":114,"per_chunk":tuple(pm),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jg,"packed_bytes":jg,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":e7,"rep_bits":
  gP,"exp_bits":split["main_comment"]+split["file_comment"]+
  split["main_extended_data"],"uncomp_bits":split["dictionary"],"files":
  files,"extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(qk(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  jg,"total_bytes":total//8,"trailer":4,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0xEA60,0,method,m6,file_flags),"trailer_hex":(
  tuple(qj(0xEA60)),tuple(qj(0)),tuple(qk(main_crc))),
  "magic":sE,"namesize":len(member_name),"mode":0x20,
  "header_name_padded":file_block,"trailer_padded":4,"member_name":
  member_name,"end_magic":(method,m6,file_flags),"fields":fields,
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0,"main_block":main_block,"file_block":file_block,"main_crc"
  :main_crc,"file_crc":file_crc}
jt="-lh0-"
def qr(value):
 return int(value).to_bytes(2,"little")
def qt(value):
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
def gC(mode):
 if mode=="extended16":
  return bytes(16)
 if mode=="directory":
  return b"\x02identifiers/\x00"
 if mode=="comment16":
  return b"\x3f"+b"c"*16+b"\x00"
 return b""
def rm(seq,method="-lh0-",level=1,gV=None,pd=
 "primary",container_mode="primary",data_mode="wlit",mh=None):
 seq=list(seq);n=len(seq);distinct=hT(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n5(v))if v else 0
 size=mh
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pd=="short":
  member_name="x"
 elif pd=="long":
  member_name="a"*101
 elif pd=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 directory=pd=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extended_data=gC(gV)
 extra_n=1 if gV else 0
 if level==0:
  header_block=22+len(member_name)
 elif level==2:
  header_block=28+len(member_name)
 else:
  header_block=27+len(member_name)
 header_block+=len(extended_data)
 dJ=(20+len(member_name)if level==0 else 25+len(
  member_name))
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pm=[]
 lY=[];e7=0;gP=0;l8=0;decoded=[];ok=True
 rU=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pI=(data_bits+7)//8;data_bytes=dict_bytes+pI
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
  lY.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  e7+=data_bits;gP+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  pm.append((ei,m,"lha",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;l8+=charge
   elements.append((len(elements)+1,ei,"literal",rU+t+1,1,(x,index[
    x]),charge,l8))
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
  rU+=m
 jg=sum(r["stored"]for r in lY)
 total_bytes=files*header_block+jg+1;te=0 if level==0 else 1
 split={"header_size":(16 if level==2 else 8)*files,"header_checksum":8*
  files,"method_id":40*files,"compressed_size":32*files,"original_size":
  32*files,"timestamp":32*files,"file_attribute":8*files,"level":8*files,
  "filename_length":8*files,"filename":8*len(member_name)*files,"crc16":
  16*te*files,"os_id":8*te*files,"extended_size":16*te*
  files,"extended_data":8*len(extended_data)*files,"extra_entry":0,
  "data_bits":0 if directory else e7,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":gP,"end_marker":8}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());i5=0 if directory else e7
 if container_mode=="data_only":
  total=i5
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
 header=total-i5
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lY[0];archive_blocks=files+1
 crc16=lD(first["payload"])
 body=(method.encode()+qt(first["stored"])+qt(first["stored"]
  )+qt(0)+bytes([0x20,level,len(member_name)])+member_name.encode()
  )
 if level:
  body+=(qr(crc16)+b"U"+qr(len(extended_data)))
 assert len(body)==dJ;checksum=sum(body)%256
 nt=(qr(dJ)if level==2 else bytes([
  dJ]))
 header_bytes=(nt+bytes([checksum])+body+extended_data)
 assert len(header_bytes)==header_block
 header_vals=(dJ,checksum,method,first["stored"],first[
  "stored"],0,0x20,level,len(member_name),crc16 if level else 0,0x55 if
  level else 0,len(extended_data)if level else 0,total_bytes,files,
  header_block,1)
 header_hex=(tuple(nt),(checksum,),tuple(method.encode()),tuple(
  qt(first["stored"])),tuple(member_name.encode()),tuple(qr(
  crc16)),(0x55,)if level else(),tuple(qr(len(extended_data))),(0,)
  )
 fields=(("header",header_block),("end_marker",1))
 return{"total":total,"header":header,"preamble":header,"payload":
  i5,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":39,"per_chunk":tuple(pm),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jg,"packed_bytes":jg,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":e7,"rep_bits":
  gP,"exp_bits":split["extended_data"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(method.encode()),"data_bytes":first["data_bytes"],
  "data_padded_bytes":jg,"total_bytes":total//8,"trailer":1,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,level,len(
  extended_data),files),"trailer_hex":((0,),tuple(method.encode()),tuple(
  qr(crc16))),"magic":tuple(method.encode()),"namesize":len(
  member_name),"mode":0x20,"header_name_padded":header_block,
  "trailer_padded":1,"member_name":member_name,"end_magic":(method,level,
  len(extended_data)),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "header_checksum":checksum,"crc16":crc16,"header_bytes":header_bytes}
jo=2
jn=0x1A
def qg(value):
 return int(value).to_bytes(2,"little")
def qh(value):
 return int(value).to_bytes(4,"little")
def lu(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def qz(seq,method=2,pd="primary",container_mode="primary",
 data_mode="wlit",mh=None):
 seq=list(seq);n=len(seq);distinct=hT(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n5(v))if v else 0
 size=mh
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pd=="short":
  member_name="x"
 elif pd=="long13":
  member_name="a"*13
 elif pd=="truncated":
  member_name=("a"*101)[:13]
 elif pd=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 mp=member_name[:13];tC=13-len(mp)
 directory=pd=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=29;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();pm=[];lY=[];e7=0
 gP=0;l8=0;decoded=[];ok=True;rU=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pI=(data_bits+7)//8;data_bytes=dict_bytes+pI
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
  lY.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  e7+=data_bits;gP+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  pm.append((ei,m,"arc",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;l8+=charge
   elements.append((len(elements)+1,ei,"literal",rU+t+1,1,(x,index[
    x]),charge,l8))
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
  rU+=m
 jg=sum(r["stored"]for r in lY)
 total_bytes=files*header_block+jg+2
 split={"marker":8*files,"method":8*files,"filename":8*len(mp)*
  files,"nul_padding":8*tC*files,"compressed_size":32*files,
  "dos_date":16*files,"dos_time":16*files,"crc16":16*files,
  "original_size":32*files,"extra_entry":0,"data_bits":0 if directory
  else e7,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":gP,
  "end_marker":16}
 total=sum(split.values());i5=0 if directory else e7
 if container_mode=="data_only":
  total=i5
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
 header=total-i5
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lY[0];archive_blocks=files+1
 crc16=lu(first["payload"]);field=mp.encode()+bytes(tC)
 assert len(field)==13
 header_bytes=(bytes([0x1A,method])+field+qh(first["stored"])+
  qg(0x0021)+qg(0)+qg(crc16)+qh(first["stored"]))
 assert len(header_bytes)==header_block;checksum=crc16
 header_vals=(0x1A,method,mp,first["stored"],0x0021,0,crc16,first
  ["stored"],total_bytes,files,header_block,2,len(mp),tC,13,
  method)
 header_hex=((0x1A,),(method,),tuple(field),tuple(qh(first["stored"
  ])),tuple(qg(0x0021)),tuple(qg(crc16)),tuple(qh(first
  ["stored"])),(0x1A,0),(13,))
 fields=(("header",header_block),("end_marker",2))
 return{"total":total,"header":header,"preamble":header,"payload":
  i5,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":31,"per_chunk":tuple(pm),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jg,"packed_bytes":jg,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":e7,"rep_bits":
  gP,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":jg,"total_bytes":total//8,"trailer":2,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0x1A,0,method,tC,files),
  "trailer_hex":((0x1A,0),tuple(field),tuple(qg(crc16))),"magic":(
  0x1A,method),"namesize":len(mp),"mode":method,
  "header_name_padded":header_block,"trailer_padded":2,"member_name":
  member_name,"end_magic":(method,len(mp),tC),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc16":
  crc16,"header_bytes":header_bytes}
jv=0
qd=0xFDC4A7DC
def qw(value):
 return int(value).to_bytes(2,"little")
def qx(value):
 return int(value).to_bytes(4,"little")
def lL(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def lM(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def sC(seq,method=0,pd="primary",container_mode="primary",
 data_mode="wlit",mh=None,e3=0,gT=0,
 ue=0,deleted=0):
 seq=list(seq);n=len(seq);distinct=hT(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n5(v))if v else 0
 size=mh
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pd=="short":
  member_name="x"
 elif pd=="long13":
  member_name="a"*13
 elif pd=="truncated":
  member_name=("a"*101)[:13]
 else:
  member_name="identifiers"
 mp=member_name[:13];tC=13-len(mp);directory=False;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks)
 extra_n=((1 if e3 else 0)+(1 if gT else 0)+(1 if
  ue else 0))
 header_block=56;archive_block_bytes=34;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();pm=[];lY=[];e7=0
 gP=0;l8=0;decoded=[];ok=True;rU=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pI=(data_bits+7)//8;data_bytes=dict_bytes+pI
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
  lY.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  e7+=data_bits;gP+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  pm.append((ei,m,"zoo",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;l8+=charge
   elements.append((len(elements)+1,ei,"literal",rU+t+1,1,(x,index[
    x]),charge,l8))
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
  rU+=m
 jg=sum(r["stored"]for r in lY)
 kf=e3+files*(gT+ue)
 total_bytes=archive_block_bytes+e3+files*header_block+kf\
  -e3+jg
 split={"archive_tag":32,"first_offset":32,"zero":32,"major_version":8,
  "minor_version":8,"archive_comment_offset":32,"archive_comment_length":
  16,"reserved":96,"archive_padding":16,"entry_tag":32*files,
  "next_offset":32*files,"entry_offset":32*files,"dos_date":16*files,
  "dos_time":16*files,"crc16":16*files,"original_size":32*files,
  "compressed_size":32*files,"entry_major":8*files,"entry_minor":8*files,
  "deleted":8*files,"structure":8*files,"entry_comment_offset":32*files,
  "entry_comment_length":16*files,"filename":8*len(mp)*files,
  "nul_padding":8*tC*files,"variable_dir_length":8*files,"timezone":
  8*files,"crc32":32*files,"entry_padding":8*files,"extra_entry":8*
  kf,"data_bits":0 if directory else e7,
  "dictionary":8*dict_bytes if data_mode=="dictionary"and not directory
  else 0,"byte_padding":gP}
 total=sum(split.values());i5=0 if directory else e7
 h6=tuple(k for k in split if k in("archive_tag","first_offset"
  ,"zero","major_version","minor_version","archive_comment_offset",
  "archive_comment_length","reserved","archive_padding"))
 mg=tuple(k for k in split if k not in h6 and k not in(
  "extra_entry","data_bits","dictionary","byte_padding"))
 if container_mode=="data_only":
  total=i5
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in h6)
  for k in h6:
   split[k]=0
 elif container_mode=="no_entry_header":
  total-=sum(split[k]for k in mg)
  for k in mg:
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
 header=total-i5
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lY[0];archive_blocks=files+1
 crc16=lL(first["payload"]);field=mp.encode()+bytes(tC)
 assert len(field)==13;first_offset=archive_block_bytes+e3;offsets=[]
 pos=first_offset
 for r in lY:
  offsets.append(pos);pos+=header_block+ue+gT+r["stored"]
 assert pos==total_bytes,(pos,total_bytes);crc16=lL(first["payload"])
 crc32=lM(first["payload"])
 cN=archive_block_bytes if e3 else 0
 dE=(offsets[0]+header_block+ue if gT else
  0)
 next_offset=offsets[1]if files>1 else 0
 gO=(qx(qd)+qx(first_offset)+qx(0)+
  bytes([2,10])+qx(cN)+qw(e3)+
  bytes(12)+bytes(2))
 assert len(gO)==34
 kb=(qx(qd)+qx(next_offset)+qx(offsets[0
  ])+qw(0x0021)+qw(0)+qw(crc16)+qx(first["stored"
  ])+qx(first["stored"])+bytes([2,10,deleted,0])+qx(
  dE)+qw(gT)+field+bytes([ue,0])+
  qx(crc32)+bytes(1))
 assert len(kb)==header_block;header_bytes=gO+kb
 checksum=crc16
 header_vals=(qd,first_offset,0,2,10,cN,
  e3,12,qd,next_offset,offsets[0],0x0021,0,crc16,first
  ["stored"],first["stored"],2,10,deleted,0,dE,
  gT,mp,ue,0,crc32,total_bytes,files,
  archive_block_bytes,header_block,len(mp),tC,13,method)
 header_hex=(tuple(qx(qd)),tuple(qx(first_offset)),
  tuple(qx(0)),(2,),(10,),tuple(qx(cN)),
  tuple(qw(e3)),tuple(bytes(12)),tuple(bytes(2)),tuple
  (qx(qd)),tuple(qx(next_offset)),tuple(qx(
  offsets[0])),tuple(qw(0x0021)),tuple(qw(0)),tuple(qw(
  crc16)),tuple(qx(first["stored"])),tuple(qx(first["stored"]
  )),(2,),(10,),(deleted,),(0,),tuple(qx(dE)),tuple(
  qw(gT)),tuple(field),(ue,),(0,),tuple(qx(
  crc32)),tuple(bytes(1)))
 fields=(("archive_header",archive_block_bytes),("entry_header",
  header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  i5,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":90,"per_chunk":tuple(pm),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jg,"packed_bytes":jg,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":e7,"rep_bits":
  gP,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":jg,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,deleted,tC,files)
  ,"trailer_hex":((0,),tuple(field),tuple(qw(crc16))),"magic":(
  qd,),"namesize":len(mp),"mode":method,
  "header_name_padded":header_block,"trailer_padded":0,"member_name":
  member_name,"end_magic":(method,len(mp),tC),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc32":
  crc32,"archive_block_bytes":archive_block_bytes,"first_offset":
  first_offset,"offsets":tuple(offsets),"crc16":crc16,"header_bytes":
  header_bytes}
lj=b"PACK"
def qu(value):
 return int(value).to_bytes(4,"little")
def rS(seq,pd="primary",container_mode="primary",data_mode=
 "wlit",mh=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=hT(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n5(v))if v else 0
 size=mh
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pd=="short":
  member_name="x"
 elif pd=="long56":
  member_name="a"*56
 elif pd=="truncated":
  member_name=("a"*101)[:56]
 else:
  member_name="identifiers"
 mp=member_name[:56];tC=56-len(mp);dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=64;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pm=[]
 lY=[];e7=0;gP=0;l8=0;decoded=[];ok=True
 rU=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pI=(data_bits+7)//8;data_bytes=dict_bytes+pI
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
  lY.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  e7+=data_bits;gP+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  pm.append((ei,m,"pak",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;l8+=charge
   elements.append((len(elements)+1,ei,"literal",rU+t+1,1,(x,index[
    x]),charge,l8))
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
  rU+=m
 jg=sum(r["stored"]for r in lY);kf=0
 total_bytes=archive_block_bytes+jg+files*header_block
 split={"magic":32,"directory_offset":32,"directory_length":32,"filename"
  :8*len(mp)*files,"nul_padding":8*tC*files,"file_offset":32
  *files,"file_length":32*files,"extra_entry":0,"data_bits":
  e7,"dictionary":8*dict_bytes if data_mode=="dictionary"
  else 0,"byte_padding":gP}
 total=sum(split.values());i5=e7
 h6=("magic","directory_offset","directory_length")
 mg=("filename","nul_padding","file_offset","file_length")
 if container_mode=="data_only":
  total=i5
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in h6)
  for k in h6:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in mg)
  for k in mg:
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
 header=total-i5
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lY[0];archive_blocks=files+1
 field=mp.encode()+bytes(tC);assert len(field)==56
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in lY:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in lY:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 gO=(lj+qu(dir_offset)+qu(dir_length))
 assert len(gO)==12
 kb=(field+qu(offsets[0])+qu(first["stored"]))
 assert len(kb)==header_block;header_bytes=gO+kb
 header_vals=("PACK",dir_offset,dir_length,mp,offsets[0],first[
  "stored"],total_bytes,files,archive_block_bytes,header_block,len(
  mp),tC,56,0,layout,data_mode)
 header_hex=(tuple(lj),tuple(qu(dir_offset)),tuple(qu
  (dir_length)),tuple(field),tuple(qu(offsets[0])),tuple(qu(
  first["stored"])))
 fields=(("archive_header",archive_block_bytes),("directory",header_block
  ))
 return{"total":total,"header":header,"preamble":header,"payload":
  i5,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":76,"per_chunk":tuple(pm),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jg,"packed_bytes":jg,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":e7,"rep_bits":
  gP,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":jg,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,tC,files),
  "trailer_hex":((0,),tuple(field)),"magic":("PACK",),"namesize":len(
  mp),"mode":0,"header_name_padded":header_block,"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(mp),tC),
  "fields":fields,"decode_ok":ok,"covered":len(decoded),"consumed":total
  if ok else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"crc32":0,"archive_block_bytes":
  archive_block_bytes,"dir_offset":dir_offset,"dir_length":dir_length,
  "offsets":tuple(offsets),"header_bytes":header_bytes}
lm=b"PWAD"
def qv(value):
 return int(value).to_bytes(4,"little")
def sv(seq,pd="primary",m3="primary",container_mode=
 "primary",data_mode="wlit",mh=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=hT(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n5(v))if v else 0
 size=mh
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pd=="short":
  member_name="X"
 elif pd=="lower":
  member_name="identifi"
 elif pd=="truncated":
  member_name="identifiers".upper()[:8]
 else:
  member_name="IDENTIFI"
 mp=member_name[:8];tC=8-len(mp)
 magic=b"IWAD"if m3=="iwad"else lm;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pm=[]
 lY=[];e7=0;gP=0;l8=0;decoded=[];ok=True
 rU=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pI=(data_bits+7)//8;data_bytes=dict_bytes+pI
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
  lY.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  e7+=data_bits;gP+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  pm.append((ei,m,"wad",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;l8+=charge
   elements.append((len(elements)+1,ei,"literal",rU+t+1,1,(x,index[
    x]),charge,l8))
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
  rU+=m
 jg=sum(r["stored"]for r in lY);kf=0
 total_bytes=archive_block_bytes+jg+files*header_block
 split={"magic":32,"numlumps":32,"infotableofs":32,"filepos":32*files,
  "size":32*files,"name_field":8*len(mp)*files,"nul_padding":8*
  tC*files,"extra_entry":0,"data_bits":e7,"dictionary":
  8*dict_bytes if data_mode=="dictionary"else 0,"byte_padding":
  gP}
 total=sum(split.values());i5=e7
 h6=("magic","numlumps","infotableofs")
 mg=("filepos","size","name_field","nul_padding")
 if container_mode=="data_only":
  total=i5
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in h6)
  for k in h6:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in mg)
  for k in mg:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_filepos_size":
  drop=("filepos","size");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-i5
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lY[0];archive_blocks=files+1
 field=mp.encode()+bytes(tC);assert len(field)==8
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in lY:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in lY:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 gO=(magic+qv(files)+qv(dir_offset))
 assert len(gO)==12
 kb=(qv(offsets[0])+qv(first["stored"])+field)
 assert len(kb)==header_block;header_bytes=gO+kb
 header_vals=(magic.decode(),files,dir_offset,mp,offsets[0],first
  ["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  mp),tC,8,0,layout,data_mode)
 header_hex=(tuple(magic),tuple(qv(files)),tuple(qv(
  dir_offset)),tuple(qv(offsets[0])),tuple(qv(first["stored"]
  )),tuple(field))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  i5,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":28,"per_chunk":tuple(pm),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jg,"packed_bytes":jg,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":e7,"rep_bits":
  gP,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":jg,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,tC,files),
  "trailer_hex":((0,),tuple(field)),"magic":(magic.decode(),),"namesize":
  len(mp),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  mp),tC),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
fv=b"KenSilverman"
def qn(value):
 return int(value).to_bytes(4,"little")
def q7(seq,pd="primary",sh="primary",container_mode=
 "primary",data_mode="wlit",mh=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=hT(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n5(v))if v else 0
 size=mh
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pd=="short":
  member_name="X.DAT"
 elif pd=="lower":
  member_name="identifi.dat"
 elif pd=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFI.DAT"
 mp=member_name[:12];tC=12-len(mp)
 signature=b"kensilverman"if sh=="lower_sig"else fv;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=16;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pm=[]
 lY=[];e7=0;gP=0;l8=0;decoded=[];ok=True
 rU=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pI=(data_bits+7)//8;data_bytes=dict_bytes+pI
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
  lY.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  e7+=data_bits;gP+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  pm.append((ei,m,"grp",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;l8+=charge
   elements.append((len(elements)+1,ei,"literal",rU+t+1,1,(x,index[
    x]),charge,l8))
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
  rU+=m
 jg=sum(r["stored"]for r in lY);kf=0
 total_bytes=archive_block_bytes+jg+files*header_block
 split={"signature":96,"numfiles":32,"name_field":8*len(mp)*files
  ,"nul_padding":8*tC*files,"size":32*files,"extra_entry":0,
  "data_bits":e7,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":gP}
 total=sum(split.values());i5=e7
 h6=("signature","numfiles");mg=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=i5
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in h6)
  for k in h6:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in mg)
  for k in mg:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-i5
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lY[0];archive_blocks=files+1
 field=mp.encode()+bytes(tC);assert len(field)==12
 if layout=="dir_after":
  offsets=[];pos=16
  for r in lY:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=16;offsets=[];pos=16+files*header_block
  for r in lY:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 gO=(signature+qn(files));assert len(gO)==16
 kb=(field+qn(first["stored"]));assert len(kb)==header_block
 header_bytes=gO+kb
 header_vals=(signature.decode(),files,dir_offset,mp,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  mp),tC,12,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(qn(files)),tuple(qn(
  dir_offset)),tuple(field),tuple(qn(first["stored"])),tuple(
  qn(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  i5,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":32,"per_chunk":tuple(pm),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jg,"packed_bytes":jg,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":e7,"rep_bits":
  gP,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":jg,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,tC,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(mp),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  mp),tC),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
fx=b"DHF"
def qo(value):
 return int(value).to_bytes(4,"little")
def ra(seq,pd="primary",sh="primary",container_mode=
 "primary",data_mode="wlit",mh=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=hT(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n5(v))if v else 0
 size=mh
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pd=="short":
  member_name="X.DAT"
 elif pd=="lower":
  member_name="identifiers.d"
 elif pd=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFIERS.D"
 mp=member_name[:13];tC=13-len(mp)
 signature=b"dhf"if sh=="lower_sig"else fx;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=17;archive_block_bytes=7;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pm=[]
 lY=[];e7=0;gP=0;l8=0;decoded=[];ok=True
 rU=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pI=(data_bits+7)//8;data_bytes=dict_bytes+pI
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
  lY.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  e7+=data_bits;gP+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  pm.append((ei,m,"hog",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;l8+=charge
   elements.append((len(elements)+1,ei,"literal",rU+t+1,1,(x,index[
    x]),charge,l8))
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
  rU+=m
 jg=sum(r["stored"]for r in lY);kf=0
 total_bytes=archive_block_bytes+jg+files*header_block
 split={"signature":24,"numfiles":32,"name_field":8*len(mp)*files
  ,"nul_padding":8*tC*files,"size":32*files,"extra_entry":0,
  "data_bits":e7,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":gP}
 total=sum(split.values());i5=e7
 h6=("signature","numfiles");mg=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=i5
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in h6)
  for k in h6:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in mg)
  for k in mg:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-i5
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lY[0];archive_blocks=files+1
 field=mp.encode()+bytes(tC);assert len(field)==13
 if layout=="dir_after":
  offsets=[];pos=7
  for r in lY:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=7;offsets=[];pos=7+files*header_block
  for r in lY:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 gO=(signature+qo(files));assert len(gO)==7
 kb=(field+qo(first["stored"]));assert len(kb)==header_block
 header_bytes=gO+kb
 header_vals=(signature.decode(),files,dir_offset,mp,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  mp),tC,13,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(qo(files)),tuple(qo(
  dir_offset)),tuple(field),tuple(qo(first["stored"])),tuple(
  qo(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  i5,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":24,"per_chunk":tuple(pm),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jg,"packed_bytes":jg,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":e7,"rep_bits":
  gP,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":jg,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,tC,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(mp),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  mp),tC),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
jr=b"(This file must be converted with BinHex 4.0)"
gs=("!\"#$%&'()*+,-012345689@ABCDEFGHIJKLMN"
 "PQRSTUVXYZ[`abcdefhijklmpqr")
assert len(gs)==64
assert len(jr)==45
def lz(data):
 crc=0
 for byte in data:
  crc^=byte<<8
  for _ in range(8):
   crc=((crc<<1)^0x1021)&0xFFFF if crc&0x8000 else(crc<<1)&0xFFFF
 return crc
def eN(data):
 out=bytearray();escaped=0
 for byte in data:
  out.append(byte)
  if byte==0x90:
   out.append(0);escaped+=1
 return bytes(out),escaped
def hK(data):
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
def lA(data,sc):
 out=bytearray();i=0
 while i<len(data):
  byte=data[i]
  if byte==0x90:
   if i+1>=len(data):
    return None
   nxt=data[i+1]
   if nxt==0:
    out.append(0x90);i+=2
   elif sc and out:
    out.extend([out[-1]]*nxt);i+=2
   else:
    return None
  else:
   out.append(byte);i+=1
 return bytes(out)
def rb(seq,jL="primary",line_mode="lf",wrap=64,pd=
 "primary",pO="primary",hk="empty",sb="escape",
 container_mode="primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hT(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n5(v))if v else 0
 if pd=="short":
  member_name="X.DAT"
 elif pd=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 pN="BINA"if pO=="bina_muse"else"TEXT"
 sU="MUSE"if pO=="bina_muse"else"????";dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pI=(data_bits+7)//8;data_bytes=dict_bytes+pI
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pI*8-data_bits)).to_bytes(pI,"big")if pI else b""
  else:
   sym=bytes(pI)
  payload=dictionary+sym;byte_pad=pI*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 r4=payload if hk=="copy"else b"";name_bytes=member_name.encode()
 mH=(bytes([len(name_bytes)])+name_bytes+bytes([0])+pN.
  encode()+sU.encode()+(0).to_bytes(2,"big")+data_bytes.to_bytes(4,
  "big")+len(r4).to_bytes(4,"big"))
 mD=lz(mH);qR=lz(payload)
 i9=lz(r4);header=mH+mD.to_bytes(2,"big")
 assert len(header)==22+len(name_bytes)
 if container_mode=="no_header":
  binary=(payload+qR.to_bytes(2,"big")+r4+i9.
   to_bytes(2,"big"))
 elif container_mode=="no_crcs":
  binary=mH+payload+r4
 else:
  binary=(header+payload+qR.to_bytes(2,"big")+r4+i9
   .to_bytes(2,"big"))
 ij=len(binary)
 if sb=="run":
  rle,escaped=hK(binary)
 else:
  rle,escaped=eN(binary)
 py=len(rle);encoded_chars=(8*py+5)//6
 rR=encoded_chars*6-8*py
 acc=int.from_bytes(rle,"big")<<rR if py else 0;chars=[]
 for pos in range(encoded_chars):
  shift=6*(encoded_chars-1-pos);chars.append(gs[(acc>>shift)&63])
 s5="".join(chars).encode();assert len(s5)==encoded_chars
 width=wrap if wrap else max(1,encoded_chars)
 lines=[s5[i:i+width]for i in range(0,encoded_chars,width)]or[b""]
 mP=len(lines)if encoded_chars else 0
 if not encoded_chars:
  lines=[]
 eol=b"\r\n"if line_mode=="crlf"else b"\n";banner=jr
 if jL in("no_banner","banner_excluded"):
  jM=b"";jK=0;f1=0
 elif jL=="banner_no_lf":
  jM=banner;jK=8*len(banner);f1=0
 else:
  jM=banner+eol;jK=8*len(banner);f1=8*len(eol)
 if jL=="colons_lfs_excluded":
  text=banner+s5
  split={"banner":jK,"banner_lf":0,"opening_colon":0,
   "encoded_chars":8*encoded_chars,"line_lfs":0,"closing_colon":0,
   "final_lf":0}
 else:
  body=eol.join(lines)
  if lines:
   body+=eol
  text=(jM+b":"+body+b":"+eol)
  split={"banner":jK,"banner_lf":f1,"opening_colon":
   8,"encoded_chars":8*encoded_chars,"line_lfs":8*len(eol)*mP,
   "closing_colon":8,"final_lf":8*len(eol)}
 total=sum(split.values());assert total==8*len(text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split};split["encoded_chars"]=0
 i5=data_bits;kx=total-i5;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if jL not in("no_banner","banner_excluded",
   "colons_lfs_excluded"):
   if jL=="banner_no_lf":
    assert raw.startswith(banner);raw=raw[len(banner):]
   else:
    assert raw.startswith(banner+eol);raw=raw[len(banner)+len(eol):]
  elif jL=="colons_lfs_excluded":
   assert raw.startswith(banner);raw=raw[len(banner):]
  if jL!="colons_lfs_excluded":
   assert raw.startswith(b":");assert raw.endswith(b":"+eol);raw=raw[1:-1-len(eol)]
   raw=raw.replace(eol,b"")
  if raw!=s5:
   ok=False
  rev={c:i for i,c in enumerate(gs)};value=0
  for byte in raw:
   value=(value<<6)|rev[chr(byte)]
  if rR and value&((1<<rR)-1):
   ok=False
  r9=(value>>rR).to_bytes(py,"big")if py else b""
  if r9!=rle:
   ok=False
  jW=lA(r9,sb=="run")
  if jW!=binary:
   ok=False
  if container_mode=="no_header":
   fork=jW[:data_bytes]if jW else b""
   rest=jW[data_bytes:]if jW else b""
   if len(rest)!=4+len(r4):
    ok=False
   elif int.from_bytes(rest[:2],"big")!=qR:
    ok=False
   elif rest[2:2+len(r4)]!=r4:
    ok=False
   elif int.from_bytes(rest[2+len(r4):],"big")!=i9:
    ok=False
  elif container_mode=="no_crcs":
   fork=jW[len(mH):len(mH)+data_bytes]if jW else b""
   if jW[:len(mH)]!=mH:
    ok=False
  else:
   if jW[:len(header)]!=header:
    ok=False
   fork=jW[len(header):len(header)+data_bytes]if jW else b""
   tail=jW[len(header)+data_bytes:]if jW else b""
   if len(tail)!=4+len(r4):
    ok=False
   elif int.from_bytes(tail[:2],"big")!=qR:
    ok=False
   elif tail[2:2+len(r4)]!=r4:
    ok=False
   elif int.from_bytes(tail[2+len(r4):],"big")!=i9:
    ok=False
   if lz(mH)!=mD:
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
    packed=int.from_bytes(sym,"big");gk=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gk-wlit*(t+1)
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
 elements=[];element_bases=[];l8=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;l8+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,l8))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kx/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kx\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pm=((0,n,"hqx",data_mode,n,8*len(header),8*data_bytes,byte_pad,
  data_bytes),)
 header_vals=(jr.decode(),member_name,0,pN,sU,0,
  data_bytes,len(r4),mD,qR,i9,ij,
  py,escaped,encoded_chars,mP,rR,len(text),wrap,
  data_mode,len(header),byte_pad)
 header_hex=(tuple(name_bytes),tuple(pN.encode()),tuple(sU.
  encode()),tuple(mD.to_bytes(2,"big")),tuple(qR.to_bytes(2
  ,"big")),tuple(i9.to_bytes(2,"big")))
 fields=(("banner",45),("header",len(header)),("data_fork",data_bytes),(
  "resource_fork",len(r4)),("encoded_chars",encoded_chars),("lines"
  ,mP))
 return{"total":total,"header":kx,"preamble":kx,
  "payload":i5,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":0,"window":wrap,"per_chunk":pm,
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*py,"packed_bytes":py,"metadata":{"bytes":
  len(text),"pack":1,"unpack":2,"files":1,"name_bytes":len(member_name)},
  "lit_bits":data_bits,"rep_bits":byte_pad,"exp_bits":8*escaped,
  "uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,"archive_blocks":2,
  "fixed":kx,"covering_counts":Counter(seq),"covered_counts":
  Counter(),"distinct":distinct,"check":ij,"check_hex":tuple(
  name_bytes),"data_bytes":data_bytes,"data_padded_bytes":data_bytes,
  "total_bytes":total//8 if container_mode!="data_only"else data_bytes,
  "trailer":0,"subtotal_bytes":ij,"archive_pad_bytes":rR,
  "archive_block":2,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(mD,qR,
  i9,escaped),"trailer_hex":(tuple(mD.to_bytes(2,"big")
  ),tuple(name_bytes)),"magic":(jr.decode(),),"namesize":len(
  member_name),"mode":0,"header_name_padded":len(header),"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(member_name),0),
  "fields":fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,
  "consumed":total if ok else 0,"trailing":0,"header_block":len(header),
  "main_block":len(header),"file_block":len(header),"crc32":0,
  "archive_block_bytes":41,"dir_offset":len(header),"dir_length":
  mP,"offsets":(len(header),),"header_bytes":header,"hqx_text":
  text,"hqx_binary":binary,"hqx_rle":rle,"hqx_encoded":s5}
def dy(data,pZ):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];spaces=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    spaces+=1;out.append(96 if pZ=="backtick"else 32)
   else:
    out.append(32+group)
 return bytes(out),pad,spaces
def dx(chars,pZ):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if byte==32 or byte==96:
    group=0;want=96 if pZ=="backtick"else 32
    if byte!=want:
     return None
   else:
    group=byte-32
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def su(seq,pn="644",pd="primary",line_mode="lf",
 pZ="space",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=hT(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n5(v))if v else 0
 if pd=="short":
  member_name="X.DAT"
 elif pd=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=pn;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pI=(data_bits+7)//8;data_bytes=dict_bytes+pI
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pI*8-data_bits)).to_bytes(pI,"big")if pI else b""
  else:
   sym=bytes(pI)
  payload=dictionary+sym;byte_pad=pI*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
 kz=f"begin {perm} {member_name}";ky=kz.encode()+eol
 pY=b"`"if pZ=="backtick"else b" ";zero_line=pY+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 ne=len(chunks);gS=[];oD=0;space_count=0;ma=[]
 for chunk in chunks:
  enc,pad,spaces=dy(chunk,pZ);oD+=pad
  space_count+=spaces;gS.append(enc)
  if container_mode=="length_excluded":
   ma.append(enc)
  else:
   ma.append(bytes([32+len(chunk)])+enc)
 s5=b"".join(gS);encoded_chars=len(s5)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 rH=container_mode in("no_header_end","header_end_excluded")
 mz=b""if rH else ky;mA=b""if rH else end_line
 body=b"".join(line+eol for line in ma)
 text=mz+body+zero_line+mA
 split={"header":0 if rH else 8*len(kz),"header_lf":0 if
  rH else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*ne,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*ne,"zero_line":8*len(zero_line),
  "end_line":0 if rH else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i5=data_bits;kx=total-i5;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rH:
   if not raw.startswith(ky):
    ok=False
   raw=raw[len(ky):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  i4=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=pY:
    length=raw[0]-32;s4=4*((length+2)//3)
    lW=dx(raw[1:1+s4],pZ)
    if lW is None or length<1:
     ok=False
     break
    parts.append(lW[:length]);raw=raw[1+s4:]
   if raw!=pY:
    ok=False
   i4=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=pY:
    ok=False;e6=lines
   else:
    e6=lines[:-1]
   if len(e6)!=ne:
    ok=False
   parts=[]
   for line in e6:
    if container_mode=="length_excluded":
     lW=dx(line,pZ)
     if lW is None:
      ok=False;lW=b""
     parts.append(lW)
    else:
     if not line:
      ok=False
      continue
     length=line[0]-32
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     lW=dx(line[1:],pZ)
     if lW is None:
      ok=False;lW=b""
     parts.append(lW[:length])
   i4=b"".join(parts)
   if container_mode=="length_excluded":
    i4=i4[:data_bytes]
  if i4!=payload:
   ok=False
  fork=i4
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gk=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gk-wlit*(t+1)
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
 elements=[];element_bases=[];l8=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;l8+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,l8))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kx/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kx\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pm=((0,n,"uue",data_mode,n,8*len(ky),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kz,member_name,int(perm),pZ,chunk_size,
  data_bytes,ne,len(ky),encoded_chars,oD,byte_pad
  ,len(text),ne,ne,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(ky),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(kz.encode()),tuple(pY),tuple(b"end"))
 fields=(("header",len(ky)),("data_bytes",data_bytes),("chunks",
  ne),("encoded_chars",encoded_chars),("length_chars",ne)
  ,("text_bytes",len(text)))
 return{"total":total,"header":kx,"preamble":kx,
  "payload":i5,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":pm,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oD,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kx,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oD,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oD,"archive_pad_bytes":oD,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(ne,encoded_chars,oD,
  space_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode()
  )),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(ky),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ky),"main_block":len
  (ky),"file_block":len(ky),"crc32":0,
  "archive_block_bytes":len(ky)+len(zero_line)+len(end_line),
  "dir_offset":len(ky),"dir_length":ne,"offsets":(len(
  ky),),"header_bytes":ky,"uue_text":text,"uue_data":
  payload,"uue_encoded":s5}
hy=(b"+-0123456789ABCDEFGHIJKLMNOPQR"
 b"STUVWXYZabcdefghijklmnopqrstuv"b"wxyz")
def dA(data,alphabet_mode):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];la=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    la+=1
   if alphabet_mode=="uue":
    out.append(32+group)
   else:
    out.append(hy[group])
 return bytes(out),pad,la
def dz(chars,alphabet_mode):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if alphabet_mode=="uue":
    group=byte-32
   elif byte in hy:
    group=hy.index(byte)
   else:
    return None
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def sy(seq,pn="644",pd="primary",line_mode="lf",
 alphabet_mode="xxe",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=hT(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n5(v))if v else 0
 if pd=="short":
  member_name="X.DAT"
 elif pd=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=pn;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pI=(data_bits+7)//8;data_bytes=dict_bytes+pI
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pI*8-data_bits)).to_bytes(pI,"big")if pI else b""
  else:
   sym=bytes(pI)
  payload=dictionary+sym;byte_pad=pI*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
 kz=f"begin {perm} {member_name}";ky=kz.encode()+eol
 pY=b" "if alphabet_mode=="uue"else b"+";zero_line=pY+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 ne=len(chunks);gS=[];oD=0;zero_count=0;ma=[]
 for chunk in chunks:
  enc,pad,zeros=dA(chunk,alphabet_mode);oD+=pad
  zero_count+=zeros;gS.append(enc)
  if container_mode=="length_excluded":
   ma.append(enc)
  else:
   if alphabet_mode=="uue":
    kD=bytes([32+len(chunk)])
   else:
    kD=hy[len(chunk):len(chunk)+1]
   ma.append(kD+enc)
 s5=b"".join(gS);encoded_chars=len(s5)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 rH=container_mode in("no_header_end","header_end_excluded")
 mz=b""if rH else ky;mA=b""if rH else end_line
 body=b"".join(line+eol for line in ma)
 text=mz+body+zero_line+mA
 split={"header":0 if rH else 8*len(kz),"header_lf":0 if
  rH else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*ne,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*ne,"zero_line":8*len(zero_line),
  "end_line":0 if rH else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i5=data_bits;kx=total-i5;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rH:
   if not raw.startswith(ky):
    ok=False
   raw=raw[len(ky):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  i4=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=pY:
    if alphabet_mode=="uue":
     length=raw[0]-32
    elif raw[0]in hy:
     length=hy.index(raw[0])
    else:
     length= -1
    s4=4*((length+2)//3)
    lW=dz(raw[1:1+s4],alphabet_mode)
    if lW is None or length<1:
     ok=False
     break
    parts.append(lW[:length]);raw=raw[1+s4:]
   if raw!=pY:
    ok=False
   i4=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=pY:
    ok=False;e6=lines
   else:
    e6=lines[:-1]
   if len(e6)!=ne:
    ok=False
   parts=[]
   for line in e6:
    if container_mode=="length_excluded":
     lW=dz(line,alphabet_mode)
     if lW is None:
      ok=False;lW=b""
     parts.append(lW)
    else:
     if not line:
      ok=False
      continue
     if alphabet_mode=="uue":
      length=line[0]-32
     elif line[0]in hy:
      length=hy.index(line[0])
     else:
      length= -1
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     lW=dz(line[1:],alphabet_mode)
     if lW is None:
      ok=False;lW=b""
     parts.append(lW[:length])
   i4=b"".join(parts)
   if container_mode=="length_excluded":
    i4=i4[:data_bytes]
  if i4!=payload:
   ok=False
  fork=i4
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gk=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gk-wlit*(t+1)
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
 elements=[];element_bases=[];l8=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;l8+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,l8))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kx/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kx\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pm=((0,n,"xxe",data_mode,n,8*len(ky),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kz,member_name,int(perm),alphabet_mode,chunk_size,
  data_bytes,ne,len(ky),encoded_chars,oD,byte_pad
  ,len(text),ne,ne,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(ky),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(kz.encode()),tuple(pY),tuple(b"end"))
 fields=(("header",len(ky)),("data_bytes",data_bytes),("chunks",
  ne),("encoded_chars",encoded_chars),("length_chars",ne)
  ,("text_bytes",len(text)))
 return{"total":total,"header":kx,"preamble":kx,
  "payload":i5,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":pm,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oD,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kx,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oD,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oD,"archive_pad_bytes":oD,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(ne,encoded_chars,oD,
  zero_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode())
  ),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(ky),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ky),"main_block":len
  (ky),"file_block":len(ky),"crc32":0,
  "archive_block_bytes":len(ky)+len(zero_line)+len(end_line),
  "dir_offset":len(ky),"dir_length":ne,"offsets":(len(
  ky),),"header_bytes":ky,"xxe_text":text,"xxe_data":
  payload,"xxe_encoded":s5,"xxe_alphabet":hy}
def h5(payload,line_size,kd,container_mode):
 qN={0,10,13,61}
 if kd=="tab":
  qN=qN|{9}
 emitted=bytearray();pQ=0;s9=0;line_start_escapes=0
 for byte in payload:
  c=(byte+42)%256;qB=len(emitted)%line_size==0
  mQ=(qB and c in(32,46)and kd!="no_line_start")
  if container_mode=="escapes_excluded":
   emitted.append(c);pQ+=1
  elif c in qN or mQ:
   emitted.append(61);emitted.append((c+64)%256);s9+=1
   if mQ and c not in qN:
    line_start_escapes+=1
  else:
   emitted.append(c);pQ+=1
 return(bytes(emitted),pQ,s9,line_start_escapes)
def cy(emitted,container_mode):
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
def pW(seq,line_size=128,pd="primary",line_mode="crlf",
 kd="primary",header_mode="primary",container_mode="primary",
 data_mode="wlit"):
 import binascii;seq=list(seq);n=len(seq);distinct=hT(set(seq))
 v=len(distinct);index={x:i for i,x in enumerate(distinct)}
 wlit=max(1,n5(v))if v else 0
 if pd=="short":
  member_name="X.DAT"
 elif pd=="lower":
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
  pI=(data_bits+7)//8;data_bytes=dict_bytes+pI
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pI*8-data_bits)).to_bytes(pI,"big")if pI else b""
  else:
   sym=bytes(pI)
  payload=dictionary+sym;byte_pad=pI*8-data_bits
 else:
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
  kz=(f"=ybegin part=1 total=1 "f"line={line_size} size={
   data_bytes} "f"name={member_name}")
 else:
  kz=(f"=ybegin line={line_size} "f"size={data_bytes} "f"name={
   member_name}")
 kp=(f"=yend size={data_bytes} "f"crc32={crc32:08x}")
 if header_mode=="pcrc32":
  kp+=f" pcrc32={crc32:08x}"
 ky=kz.encode()+eol;ko=kp.encode()+eol
 emitted,pQ,s9,line_start_escapes=h5(payload,
  line_size,kd,container_mode)
 lines=[emitted[i:i+line_size]for i in range(0,len(emitted),line_size)]
 pf=len(lines)
 rH=container_mode in("no_header_footer","header_footer_excluded")
 mz=b""if rH else ky
 mA=b""if rH else ko;body=b"".join(line+eol for line in lines)
 text=mz+body+mA
 split={"header":0 if rH else 8*len(kz),"header_crlf":0 if
  rH else 8*len(eol),"unescaped_bytes":8*pQ,
  "escape_introducers":8*(s9-line_start_escapes),"escaped_bytes":8*(
  s9-line_start_escapes),"line_start_escapes":16*line_start_escapes,
  "encoded_line_crlfs":8*len(eol)*pf,"footer":0 if rH else 8
  *len(kp),"footer_crlf":0 if rH else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i5=data_bits;kx=total-i5;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rH:
   if not raw.startswith(ky):
    ok=False
   if f"size={data_bytes}"not in kz:
    ok=False
   raw=raw[len(ky):]
   if not raw.endswith(ko):
    ok=False
   if f"crc32={crc32:08x}"not in kp:
    ok=False
   raw=raw[:len(raw)-len(ko)]if ko else raw
  if container_mode=="escapes_excluded":
   parts=[];pos=0;pv=len(emitted)
   while pv>0:
    take=min(line_size,pv);parts.append(raw[pos:pos+take]);pos+=take
    if raw[pos:pos+len(eol)]!=eol:
     ok=False
    pos+=len(eol);pv-=take
   if pos!=len(raw):
    ok=False
   iE=b"".join(parts)
  elif not eol:
   iE=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pf:
    ok=False
   iE=b"".join(rows)
  if iE!=emitted:
   ok=False
  i4=cy(iE,container_mode)
  if i4 is None:
   ok=False;i4=b""
  if i4!=payload:
   ok=False
  if binascii.crc32(i4)&0xFFFFFFFF!=crc32:
   ok=False
  fork=i4
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gk=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gk-wlit*(t+1)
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
 elements=[];element_bases=[];l8=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;l8+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,l8))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kx/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kx\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pm=((0,n,"yenc",data_mode,n,8*len(ky),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kz,member_name,line_size,kd,line_size,
  data_bytes,pf,len(ky),len(emitted),s9,byte_pad,len
  (text),pQ,pf,len(emitted),len(ko),len(
  ko),len(text),line_size,data_mode,len(ky),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"=ybegin"),tuple(str(
  line_size).encode()),tuple(kz.encode()),tuple(kp.
  encode()),tuple(b"=yend"))
 fields=(("header",len(ky)),("data_bytes",data_bytes),("lines",
  pf),("emitted_bytes",len(emitted)),("escape_count",s9),(
  "text_bytes",len(text)))
 return{"total":total,"header":kx,"preamble":kx,
  "payload":i5,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pm,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*s9,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,
  "archive_blocks":2,"fixed":kx,"covering_counts":Counter(seq),
  "covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+s9,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+s9,"archive_pad_bytes":s9,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pf,len(emitted),s9,
  line_start_escapes),"trailer_hex":(tuple(ko),tuple(member_name
  .encode())),"magic":("=ybegin",),"namesize":len(member_name),"mode":
  line_size,"header_name_padded":len(ky),"trailer_padded":0,
  "member_name":member_name,"end_magic":(0,len(member_name),0),"fields":
  fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":
  total if ok else 0,"trailing":0,"header_block":len(ky),
  "main_block":len(ky),"file_block":len(ky),"crc32":
  crc32,"archive_block_bytes":len(ky)+len(ko),
  "dir_offset":len(ky),"dir_length":pf,"offsets":(len(
  ky),),"header_bytes":ky,"yenc_text":text,"yenc_data":
  payload,"yenc_emitted":emitted,"yenc_crc32":crc32}
qa=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789+/")
qb=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789-_")
def fH(payload,alphabet_mode,i3,container_mode):
 alphabet=qb if alphabet_mode=="urlsafe"else qa;chars=[]
 for i in range(0,len(payload),3):
  group=payload[i:i+3];value=int.from_bytes(group.ljust(3,b"\x00"),"big")
  take=len(group)+1
  for shift in(18,12,6,0)[:take]:
   chars.append(alphabet[(value>>shift)&63])
 l9=len(chars);nj=(-l9)%4
 if i3=="none"or container_mode=="padding_excluded":
  pj=0
 else:
  pj=nj
 s5=("".join(chars)+"="*pj).encode()
 return s5,l9,pj
def bX(s5,alphabet_mode):
 alphabet=qb if alphabet_mode=="urlsafe"else qa
 try:
  text=s5.decode("ascii")
 except Exception:
  return None
 sj=text.rstrip("=");pj=len(text)-len(sj)
 if pj>2 or"="in sj:
  return None
 if pj and len(text)%4:
  return None
 if len(sj)%4==1:
  return None
 if any(c not in alphabet for c in sj):
  return None
 padded=sj+"="*((-len(sj))%4);out=bytearray()
 for i in range(0,len(padded),4):
  group=padded[i:i+4];value=0
  for c in group:
   value=(value<<6)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(3,"big");take=3-group.count("=");out+=raw[:take]
 return bytes(out)
def jS(seq,line_size=64,alphabet_mode="primary",i3=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hT(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n5(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pI=(data_bits+7)//8;data_bytes=dict_bytes+pI
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pI*8-data_bits)).to_bytes(pI,"big")if pI else b""
  else:
   sym=bytes(pI)
  payload=dictionary+sym;byte_pad=pI*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kz=(f"-----begin {member_name}-----")
  kp=(f"-----end {member_name}-----")
 else:
  kz=(f"-----BEGIN {member_name}-----")
  kp=(f"-----END {member_name}-----")
 ky=kz.encode()+eol;ko=kp.encode()+eol
 s5,l9,pj=fH(payload,alphabet_mode,
  i3,container_mode)
 if line_size:
  lines=[s5[i:i+line_size]for i in range(0,len(s5),line_size)]
 else:
  lines=[s5]if s5 else[]
 pf=len(lines)
 rH=container_mode in("no_header_footer","header_footer_excluded")
 mz=b""if rH else ky
 mA=b""if rH else ko;body=b"".join(line+eol for line in lines)
 text=mz+body+mA
 split={"header":0 if rH else 8*len(kz),"header_crlf":0 if
  rH else 8*len(eol),"encoded_data_chars":8*l9,
  "padding_chars":8*pj,"encoded_line_crlfs":8*len(eol)*pf,
  "footer":0 if rH else 8*len(kp),"footer_crlf":0 if
  rH else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i5=data_bits;kx=total-i5;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rH:
   if not raw.startswith(ky):
    ok=False
   raw=raw[len(ky):]
   if not raw.endswith(ko):
    ok=False
   raw=raw[:len(raw)-len(ko)]if ko else raw
  if not eol:
   iF=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pf:
    ok=False
   iF=b"".join(rows)
  if iF!=s5:
   ok=False
  i4=bX(iF,alphabet_mode)
  if i4 is None:
   ok=False;i4=b""
  if i4!=payload:
   ok=False
  if len(i4)!=data_bytes:
   ok=False
  fork=i4
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gk=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gk-wlit*(t+1)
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
 elements=[];element_bases=[];l8=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;l8+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,l8))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kx/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kx\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pm=((0,n,"base64",data_mode,n,8*len(ky),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kz,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pf,len(ky),len(s5),pj,byte_pad,
  len(text),l9,pf,len(s5),len(ko),len(
  ko),len(text),line_size,data_mode,len(ky),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kz.encode()),tuple(kp.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ky)),("data_bytes",data_bytes),("lines",
  pf),("encoded_chars",len(s5)),("padding_count",pj),(
  "text_bytes",len(text)))
 return{"total":total,"header":kx,"preamble":kx,
  "payload":i5,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pm,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pj,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kx,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pj,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pj,"archive_pad_bytes":pj,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pf,len(s5),pj,l9)
  ,"trailer_hex":(tuple(ko),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ky),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ky),"main_block":len
  (ky),"file_block":len(ky),"archive_block_bytes":len(
  ky)+len(ko),"dir_offset":len(ky),
  "dir_length":pf,"offsets":(len(ky),),"header_bytes":
  ky,"base64_text":text,"base64_data":payload,"base64_encoded":
  s5}
p8=("ABCDEFGHIJKLMNOPQRSTUVWXYZ234567")
p6=("0123456789ABCDEFGHIJKLMNOPQRSTUV")
nN={0:0,1:2,2:4,3:5,4:7,5:8}
p7={0:0,2:6,4:4,5:3,7:1}
def fD(payload,alphabet_mode,i3,container_mode):
 alphabet=p6 if alphabet_mode=="hex"else p8;chars=[]
 for i in range(0,len(payload),5):
  group=payload[i:i+5];value=int.from_bytes(group.ljust(5,b"\x00"),"big")
  take=nN[len(group)]
  for shift in(35,30,25,20,15,10,5,0)[:take]:
   chars.append(alphabet[(value>>shift)&31])
 l9=len(chars);nj=(-l9)%8
 if i3=="none"or container_mode=="padding_excluded":
  pj=0
 else:
  pj=nj
 s5=("".join(chars)+"="*pj).encode()
 return s5,l9,pj
def bT(s5,alphabet_mode):
 alphabet=p6 if alphabet_mode=="hex"else p8
 try:
  text=s5.decode("ascii").upper()
 except Exception:
  return None
 sj=text.rstrip("=");pj=len(text)-len(sj)
 if"="in sj:
  return None
 rem=len(sj)%8
 if rem not in p7:
  return None
 if pj and(len(text)%8 or pj!=p7[rem]):
  return None
 if any(c not in alphabet for c in sj):
  return None
 padded=sj+"="*((-len(sj))%8);out=bytearray()
 for i in range(0,len(padded),8):
  group=padded[i:i+8];value=0
  for c in group:
   value=(value<<5)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(5,"big");take=(8-group.count("="))*5//8;out+=raw[:take]
 return bytes(out)
def jO(seq,line_size=64,alphabet_mode="primary",i3=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hT(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n5(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pI=(data_bits+7)//8;data_bytes=dict_bytes+pI
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pI*8-data_bits)).to_bytes(pI,"big")if pI else b""
  else:
   sym=bytes(pI)
  payload=dictionary+sym;byte_pad=pI*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kz=(f"-----begin {member_name}-----")
  kp=(f"-----end {member_name}-----")
 else:
  kz=(f"-----BEGIN {member_name}-----")
  kp=(f"-----END {member_name}-----")
 ky=kz.encode()+eol;ko=kp.encode()+eol
 s5,l9,pj=fD(payload,alphabet_mode,
  i3,container_mode)
 if label_mode=="lower_encoded":
  s5=s5.lower()
 if line_size:
  lines=[s5[i:i+line_size]for i in range(0,len(s5),line_size)]
 else:
  lines=[s5]if s5 else[]
 pf=len(lines)
 rH=container_mode in("no_header_footer","header_footer_excluded")
 mz=b""if rH else ky
 mA=b""if rH else ko;body=b"".join(line+eol for line in lines)
 text=mz+body+mA
 split={"header":0 if rH else 8*len(kz),"header_crlf":0 if
  rH else 8*len(eol),"encoded_data_chars":8*l9,
  "padding_chars":8*pj,"encoded_line_crlfs":8*len(eol)*pf,
  "footer":0 if rH else 8*len(kp),"footer_crlf":0 if
  rH else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i5=data_bits;kx=total-i5;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rH:
   if not raw.startswith(ky):
    ok=False
   raw=raw[len(ky):]
   if not raw.endswith(ko):
    ok=False
   raw=raw[:len(raw)-len(ko)]if ko else raw
  if not eol:
   iF=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pf:
    ok=False
   iF=b"".join(rows)
  if iF!=s5:
   ok=False
  i4=bT(iF,alphabet_mode)
  if i4 is None:
   ok=False;i4=b""
  if i4!=payload:
   ok=False
  if len(i4)!=data_bytes:
   ok=False
  fork=i4
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gk=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gk-wlit*(t+1)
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
 elements=[];element_bases=[];l8=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;l8+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,l8))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kx/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kx\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pm=((0,n,"base32",data_mode,n,8*len(ky),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kz,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pf,len(ky),len(s5),pj,byte_pad,
  len(text),l9,pf,len(s5),len(ko),len(
  ko),len(text),line_size,data_mode,len(ky),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kz.encode()),tuple(kp.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ky)),("data_bytes",data_bytes),("lines",
  pf),("encoded_chars",len(s5)),("padding_count",pj),(
  "text_bytes",len(text)))
 return{"total":total,"header":kx,"preamble":kx,
  "payload":i5,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pm,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pj,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kx,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pj,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pj,"archive_pad_bytes":pj,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pf,len(s5),pj,l9)
  ,"trailer_hex":(tuple(ko),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ky),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ky),"main_block":len
  (ky),"file_block":len(ky),"archive_block_bytes":len(
  ky)+len(ko),"dir_offset":len(ky),
  "dir_length":pf,"offsets":(len(ky),),"header_bytes":
  ky,"base32_text":text,"base32_data":payload,"base32_encoded":
  s5}
_B16="0123456789ABCDEF"
ld="0123456789abcdef"
def fC(payload,alphabet_mode,i3,container_mode):
 pairs=[_B16[b>>4]+_B16[b&15]for b in payload]
 if alphabet_mode=="lower":
  s5="".join(p.lower()for p in pairs)
 elif alphabet_mode=="space":
  s5=" ".join(pairs)
 elif alphabet_mode=="colon":
  s5=":".join(pairs)
 elif alphabet_mode=="0x":
  s5="".join("0x"+p for p in pairs)
 else:
  s5="".join(pairs)
 raw=s5.encode()
 return raw,len(raw),0
def bS(s5,alphabet_mode):
 try:
  text=s5.decode("ascii")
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
 alphabet=ld if alphabet_mode=="lower"else _B16
 if len(text)%2:
  return None
 if any(c not in alphabet for c in text):
  return None
 return bytes(int(text[i:i+2],16)for i in range(0,len(text),2))
def jN(seq,line_size=64,alphabet_mode="primary",i3=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hT(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n5(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pI=(data_bits+7)//8;data_bytes=dict_bytes+pI
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pI*8-data_bits)).to_bytes(pI,"big")if pI else b""
  else:
   sym=bytes(pI)
  payload=dictionary+sym;byte_pad=pI*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kz=(f"-----begin {member_name}-----")
  kp=(f"-----end {member_name}-----")
 else:
  kz=(f"-----BEGIN {member_name}-----")
  kp=(f"-----END {member_name}-----")
 ky=kz.encode()+eol;ko=kp.encode()+eol
 s5,l9,pj=fC(payload,alphabet_mode,
  i3,container_mode)
 if line_size:
  lines=[s5[i:i+line_size]for i in range(0,len(s5),line_size)]
 else:
  lines=[s5]if s5 else[]
 pf=len(lines)
 rH=container_mode in("no_header_footer","header_footer_excluded")
 mz=b""if rH else ky
 mA=b""if rH else ko;body=b"".join(line+eol for line in lines)
 text=mz+body+mA
 split={"header":0 if rH else 8*len(kz),"header_crlf":0 if
  rH else 8*len(eol),"encoded_data_chars":8*l9,
  "padding_chars":8*pj,"encoded_line_crlfs":8*len(eol)*pf,
  "footer":0 if rH else 8*len(kp),"footer_crlf":0 if
  rH else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i5=data_bits;kx=total-i5;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rH:
   if not raw.startswith(ky):
    ok=False
   raw=raw[len(ky):]
   if not raw.endswith(ko):
    ok=False
   raw=raw[:len(raw)-len(ko)]if ko else raw
  if not eol:
   iF=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pf:
    ok=False
   iF=b"".join(rows)
  if iF!=s5:
   ok=False
  i4=bS(iF,alphabet_mode)
  if i4 is None:
   ok=False;i4=b""
  if i4!=payload:
   ok=False
  if len(i4)!=data_bytes:
   ok=False
  fork=i4
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gk=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gk-wlit*(t+1)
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
 elements=[];element_bases=[];l8=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;l8+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,l8))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kx/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kx\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pm=((0,n,"base16",data_mode,n,8*len(ky),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kz,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pf,len(ky),len(s5),pj,byte_pad,
  len(text),l9,pf,len(s5),len(ko),len(
  ko),len(text),line_size,data_mode,len(ky),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kz.encode()),tuple(kp.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ky)),("data_bytes",data_bytes),("lines",
  pf),("encoded_chars",len(s5)),("padding_count",pj),(
  "text_bytes",len(text)))
 return{"total":total,"header":kx,"preamble":kx,
  "payload":i5,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pm,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pj,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kx,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pj,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pj,"archive_pad_bytes":pj,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pf,len(s5),pj,l9)
  ,"trailer_hex":(tuple(ko),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ky),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ky),"main_block":len
  (ky),"file_block":len(ky),"archive_block_bytes":len(
  ky)+len(ko),"dir_offset":len(ky),
  "dir_length":pf,"offsets":(len(ky),),"header_bytes":
  ky,"base16_text":text,"base16_data":payload,"base16_encoded":
  s5}
def fJ(payload,alphabet_mode):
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
def fI(payload,alphabet_mode,i3,container_mode):
 groups=fJ(payload,alphabet_mode)
 if alphabet_mode=="space":
  s5=b" ".join(groups)
 else:
  s5=b"".join(groups)
 return s5,len(s5),0
def bY(s5,alphabet_mode):
 try:
  text=s5.decode("ascii")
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
   if fJ(raw,"primary")[0].decode()!=group:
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
def jT(seq,line_size=64,alphabet_mode="primary",i3=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hT(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n5(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pI=(data_bits+7)//8;data_bytes=dict_bytes+pI
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pI*8-data_bits)).to_bytes(pI,"big")if pI else b""
  else:
   sym=bytes(pI)
  payload=dictionary+sym;byte_pad=pI*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kz=(f"-----begin {member_name}-----")
  kp=(f"-----end {member_name}-----")
 else:
  kz=(f"-----BEGIN {member_name}-----")
  kp=(f"-----END {member_name}-----")
 if alphabet_mode=="adobe":
  kz="<~";kp="~>"
 ky=kz.encode()+eol;ko=kp.encode()+eol
 s5,l9,pj=fI(payload,alphabet_mode,
  i3,container_mode)
 if line_size:
  lines=[s5[i:i+line_size]for i in range(0,len(s5),line_size)]
 else:
  lines=[s5]if s5 else[]
 pf=len(lines)
 rH=container_mode in("no_header_footer","header_footer_excluded")
 mz=b""if rH else ky
 mA=b""if rH else ko;body=b"".join(line+eol for line in lines)
 text=mz+body+mA
 split={"header":0 if rH else 8*len(kz),"header_crlf":0 if
  rH else 8*len(eol),"encoded_data_chars":8*l9,
  "padding_chars":8*pj,"encoded_line_crlfs":8*len(eol)*pf,
  "footer":0 if rH else 8*len(kp),"footer_crlf":0 if
  rH else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i5=data_bits;kx=total-i5;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rH:
   if not raw.startswith(ky):
    ok=False
   raw=raw[len(ky):]
   if not raw.endswith(ko):
    ok=False
   raw=raw[:len(raw)-len(ko)]if ko else raw
  if not eol:
   iF=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pf:
    ok=False
   iF=b"".join(rows)
  if iF!=s5:
   ok=False
  i4=bY(iF,alphabet_mode)
  if i4 is None:
   ok=False;i4=b""
  if i4!=payload:
   ok=False
  if len(i4)!=data_bytes:
   ok=False
  fork=i4
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gk=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gk-wlit*(t+1)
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
 elements=[];element_bases=[];l8=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;l8+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,l8))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kx/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kx\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pm=((0,n,"base85",data_mode,n,8*len(ky),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kz,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pf,len(ky),len(s5),pj,byte_pad,
  len(text),l9,pf,len(s5),len(ko),len(
  ko),len(text),line_size,data_mode,len(ky),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kz.encode()),tuple(kp.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ky)),("data_bytes",data_bytes),("lines",
  pf),("encoded_chars",len(s5)),("padding_count",pj),(
  "text_bytes",len(text)))
 return{"total":total,"header":kx,"preamble":kx,
  "payload":i5,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pm,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pj,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kx,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pj,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pj,"archive_pad_bytes":pj,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pf,len(s5),pj,l9)
  ,"trailer_hex":(tuple(ko),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ky),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ky),"main_block":len
  (ky),"file_block":len(ky),"archive_block_bytes":len(
  ky)+len(ko),"dir_offset":len(ky),
  "dir_length":pf,"offsets":(len(ky),),"header_bytes":
  ky,"base85_text":text,"base85_data":payload,"base85_encoded":
  s5}
p9=("123456789ABCDEFGHJKLMNPQRSTUVWXYZ""abcdefghijkmnopqrstuvwxyz")
jp=("123456789abcdefghijkmnopqrstuvwxyz"
 "ABCDEFGHJKLMNPQRSTUVWXYZ")
jq=("rpshnaf39wBUDNEGHJKLM4PQRST7VWXYZ2bcde"
 "Cg65jkm8oFqi1tuvAxyz")
def d0(alphabet_mode):
 if alphabet_mode=="flickr":
  return jp
 if alphabet_mode=="ripple":
  return jq
 return p9
def fF(payload,alphabet_mode,i3,container_mode):
 alpha=d0(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,58);digits.append(alpha[rem])
 k2="".join(reversed(digits));s5=alpha[0]*zeros+k2
 if alphabet_mode=="space":
  groups=[s5[i:i+8]for i in range(0,len(s5),8)];s5=" ".join(groups)
 raw=s5.encode()
 return raw,len(raw)-zeros,zeros
def bV(s5,alphabet_mode):
 try:
  text=s5.decode("ascii")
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
 alpha=d0(alphabet_mode)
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
def jQ(seq,line_size=64,alphabet_mode="primary",i3=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hT(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n5(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pI=(data_bits+7)//8;data_bytes=dict_bytes+pI
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pI*8-data_bits)).to_bytes(pI,"big")if pI else b""
  else:
   sym=bytes(pI)
  payload=dictionary+sym;byte_pad=pI*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kz=(f"-----begin {member_name}-----")
  kp=(f"-----end {member_name}-----")
 else:
  kz=(f"-----BEGIN {member_name}-----")
  kp=(f"-----END {member_name}-----")
 ky=kz.encode()+eol;ko=kp.encode()+eol
 s5,l9,pj=fF(payload,alphabet_mode,
  i3,container_mode)
 if line_size:
  lines=[s5[i:i+line_size]for i in range(0,len(s5),line_size)]
 else:
  lines=[s5]if s5 else[]
 pf=len(lines)
 rH=container_mode in("no_header_footer","header_footer_excluded")
 mz=b""if rH else ky
 mA=b""if rH else ko;body=b"".join(line+eol for line in lines)
 text=mz+body+mA
 split={"header":0 if rH else 8*len(kz),"header_crlf":0 if
  rH else 8*len(eol),"encoded_data_chars":8*l9,
  "padding_chars":8*pj,"encoded_line_crlfs":8*len(eol)*pf,
  "footer":0 if rH else 8*len(kp),"footer_crlf":0 if
  rH else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i5=data_bits;kx=total-i5;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rH:
   if not raw.startswith(ky):
    ok=False
   raw=raw[len(ky):]
   if not raw.endswith(ko):
    ok=False
   raw=raw[:len(raw)-len(ko)]if ko else raw
  if not eol:
   iF=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pf:
    ok=False
   iF=b"".join(rows)
  if iF!=s5:
   ok=False
  i4=bV(iF,alphabet_mode)
  if i4 is None:
   ok=False;i4=b""
  if i4!=payload:
   ok=False
  if len(i4)!=data_bytes:
   ok=False
  fork=i4
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gk=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gk-wlit*(t+1)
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
 elements=[];element_bases=[];l8=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;l8+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,l8))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kx/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kx\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pm=((0,n,"base58",data_mode,n,8*len(ky),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kz,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pf,len(ky),len(s5),pj,byte_pad,
  len(text),l9,pf,len(s5),len(ko),len(
  ko),len(text),line_size,data_mode,len(ky),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kz.encode()),tuple(kp.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ky)),("data_bytes",data_bytes),("lines",
  pf),("encoded_chars",len(s5)),("padding_count",pj),(
  "text_bytes",len(text)))
 return{"total":total,"header":kx,"preamble":kx,
  "payload":i5,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pm,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pj,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kx,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pj,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pj,"archive_pad_bytes":pj,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pf,len(s5),pj,l9)
  ,"trailer_hex":(tuple(ko),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ky),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ky),"main_block":len
  (ky),"file_block":len(ky),"archive_block_bytes":len(
  ky)+len(ko),"dir_offset":len(ky),
  "dir_length":pf,"offsets":(len(ky),),"header_bytes":
  ky,"base58_text":text,"base58_data":payload,"base58_encoded":
  s5}
hA=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz")
li=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789")
lg=("abcdefghijklmnopqrstuvwxyz"
 "ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789")
def d4(alphabet_mode):
 if alphabet_mode=="upper":
  return li
 if alphabet_mode=="lower":
  return lg
 return hA
def fG(payload,alphabet_mode,i3,container_mode):
 alpha=d4(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,62);digits.append(alpha[rem])
 k2="".join(reversed(digits));s5=alpha[0]*zeros+k2
 if alphabet_mode=="space":
  groups=[s5[i:i+8]for i in range(0,len(s5),8)];s5=" ".join(groups)
 raw=s5.encode()
 return raw,len(raw)-zeros,zeros
def bW(s5,alphabet_mode):
 try:
  text=s5.decode("ascii")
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
 alpha=d4(alphabet_mode)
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
def jR(seq,line_size=64,alphabet_mode="primary",i3=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hT(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n5(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pI=(data_bits+7)//8;data_bytes=dict_bytes+pI
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pI*8-data_bits)).to_bytes(pI,"big")if pI else b""
  else:
   sym=bytes(pI)
  payload=dictionary+sym;byte_pad=pI*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kz=(f"-----begin {member_name}-----")
  kp=(f"-----end {member_name}-----")
 else:
  kz=(f"-----BEGIN {member_name}-----")
  kp=(f"-----END {member_name}-----")
 ky=kz.encode()+eol;ko=kp.encode()+eol
 s5,l9,pj=fG(payload,alphabet_mode,
  i3,container_mode)
 if line_size:
  lines=[s5[i:i+line_size]for i in range(0,len(s5),line_size)]
 else:
  lines=[s5]if s5 else[]
 pf=len(lines)
 rH=container_mode in("no_header_footer","header_footer_excluded")
 mz=b""if rH else ky
 mA=b""if rH else ko;body=b"".join(line+eol for line in lines)
 text=mz+body+mA
 split={"header":0 if rH else 8*len(kz),"header_crlf":0 if
  rH else 8*len(eol),"encoded_data_chars":8*l9,
  "padding_chars":8*pj,"encoded_line_crlfs":8*len(eol)*pf,
  "footer":0 if rH else 8*len(kp),"footer_crlf":0 if
  rH else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i5=data_bits;kx=total-i5;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rH:
   if not raw.startswith(ky):
    ok=False
   raw=raw[len(ky):]
   if not raw.endswith(ko):
    ok=False
   raw=raw[:len(raw)-len(ko)]if ko else raw
  if not eol:
   iF=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pf:
    ok=False
   iF=b"".join(rows)
  if iF!=s5:
   ok=False
  i4=bW(iF,alphabet_mode)
  if i4 is None:
   ok=False;i4=b""
  if i4!=payload:
   ok=False
  if len(i4)!=data_bytes:
   ok=False
  fork=i4
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gk=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gk-wlit*(t+1)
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
 elements=[];element_bases=[];l8=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;l8+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,l8))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kx/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kx\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pm=((0,n,"base62",data_mode,n,8*len(ky),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kz,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pf,len(ky),len(s5),pj,byte_pad,
  len(text),l9,pf,len(s5),len(ko),len(
  ko),len(text),line_size,data_mode,len(ky),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kz.encode()),tuple(kp.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ky)),("data_bytes",data_bytes),("lines",
  pf),("encoded_chars",len(s5)),("padding_count",pj),(
  "text_bytes",len(text)))
 return{"total":total,"header":kx,"preamble":kx,
  "payload":i5,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pm,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pj,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kx,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pj,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pj,"archive_pad_bytes":pj,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pf,len(s5),pj,l9)
  ,"trailer_hex":(tuple(ko),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ky),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ky),"main_block":len
  (ky),"file_block":len(ky),"archive_block_bytes":len(
  ky)+len(ko),"dir_offset":len(ky),
  "dir_length":pf,"offsets":(len(ky),),"header_bytes":
  ky,"base62_text":text,"base62_data":payload,"base62_encoded":
  s5}
le=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"" $%*+-./:")
def fE(payload,alphabet_mode,i3,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 chars=[];i=0
 while i+1<len(data):
  value=data[i]*256+data[i+1];digits=[value%45,(value//45)%45,value//2025]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(le[d]for d in digits);i+=2
 mB=len(chars);jd=0
 if i<len(data):
  digits=[data[i]%45,data[i]//45]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(le[d]for d in digits);jd=2
 s5="".join(chars)
 if alphabet_mode=="space":
  groups=[s5[j:j+8]for j in range(0,len(s5),8)];s5=" ".join(groups)
  if groups:
   mB+=len(groups)-1
 raw=s5.encode()
 return raw,mB,jd
def bU(s5,alphabet_mode):
 try:
  text=s5.decode("ascii")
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
 if any(c not in le for c in text):
  return None
 if len(text)%3==1:
  return None
 idx=[le.index(c)for c in text];raw=bytearray()
 q6=len(idx)-(2 if len(idx)%3==2 else 0)
 for j in range(0,q6,3):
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
def jP(seq,line_size=64,alphabet_mode="primary",i3=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hT(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n5(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pI=(data_bits+7)//8;data_bytes=dict_bytes+pI
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pI*8-data_bits)).to_bytes(pI,"big")if pI else b""
  else:
   sym=bytes(pI)
  payload=dictionary+sym;byte_pad=pI*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kz=(f"-----begin {member_name}-----")
  kp=(f"-----end {member_name}-----")
 else:
  kz=(f"-----BEGIN {member_name}-----")
  kp=(f"-----END {member_name}-----")
 ky=kz.encode()+eol;ko=kp.encode()+eol
 s5,l9,pj=fE(payload,alphabet_mode,
  i3,container_mode)
 if line_size:
  lines=[s5[i:i+line_size]for i in range(0,len(s5),line_size)]
 else:
  lines=[s5]if s5 else[]
 pf=len(lines)
 rH=container_mode in("no_header_footer","header_footer_excluded")
 mz=b""if rH else ky
 mA=b""if rH else ko;body=b"".join(line+eol for line in lines)
 text=mz+body+mA
 split={"header":0 if rH else 8*len(kz),"header_crlf":0 if
  rH else 8*len(eol),"full_pair_chars":8*l9,
  "final_single_byte_chars":8*pj,"encoded_line_crlfs":8*len(eol)*
  pf,"footer":0 if rH else 8*len(kp),"footer_crlf":
  0 if rH else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i5=data_bits;kx=total-i5;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rH:
   if not raw.startswith(ky):
    ok=False
   raw=raw[len(ky):]
   if not raw.endswith(ko):
    ok=False
   raw=raw[:len(raw)-len(ko)]if ko else raw
  if not eol:
   iF=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pf:
    ok=False
   iF=b"".join(rows)
  if iF!=s5:
   ok=False
  i4=bU(iF,alphabet_mode)
  if i4 is None:
   ok=False;i4=b""
  if i4!=payload:
   ok=False
  if len(i4)!=data_bytes:
   ok=False
  fork=i4
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gk=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gk-wlit*(t+1)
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
 elements=[];element_bases=[];l8=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;l8+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,l8))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kx/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kx\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pm=((0,n,"base45",data_mode,n,8*len(ky),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kz,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pf,len(ky),len(s5),pj,byte_pad,
  len(text),l9,pf,s5.count(b" "),len(ko),len
  (ko),len(text),line_size,data_mode,len(ky),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kz.encode()),tuple(kp.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ky)),("data_bytes",data_bytes),("lines",
  pf),("encoded_chars",len(s5)),("final_single_byte_chars",
  pj),("space_chars",s5.count(b" ")),("text_bytes",len(text))
  )
 return{"total":total,"header":kx,"preamble":kx,
  "payload":i5,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pm,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pj,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kx,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pj,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pj,"archive_pad_bytes":pj,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pf,len(s5),pj,l9)
  ,"trailer_hex":(tuple(ko),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ky),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ky),"main_block":len
  (ky),"file_block":len(ky),"archive_block_bytes":len(
  ky)+len(ko),"dir_offset":len(ky),
  "dir_length":pf,"offsets":(len(ky),),"header_bytes":
  ky,"base45_text":text,"space_chars":s5.count(b" "),
  "base45_data":payload,"base45_encoded":s5}
lq=("0123456789abcdefghijklmnopqrstu"
 "vwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ"".-:+=^!/*?&<>()[]{}@%$#")
def jH(payload,alphabet_mode,i3,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 pj=(-len(data))%4;padded=data+bytes(pj);chars=[]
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
  chars.extend(lq[d]for d in digits)
 s5="".join(chars)
 if alphabet_mode=="space":
  groups=[s5[j:j+8]for j in range(0,len(s5),8)];s5=" ".join(groups)
 raw=s5.encode()
 return raw,len(raw),pj
def cM(s5,alphabet_mode):
 try:
  text=s5.decode("ascii")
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
 if any(c not in lq for c in text):
  return None
 if len(text)%5!=0:
  return None
 idx=[lq.index(c)for c in text];raw=bytearray()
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
def sA(seq,line_size=64,alphabet_mode="primary",i3=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hT(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n5(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pI=(data_bits+7)//8;data_bytes=dict_bytes+pI
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pI*8-data_bits)).to_bytes(pI,"big")if pI else b""
  else:
   sym=bytes(pI)
  payload=dictionary+sym;byte_pad=pI*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kz=(f"-----begin {member_name}-----")
  kp=(f"-----end {member_name}-----")
 else:
  kz=(f"-----BEGIN {member_name}-----")
  kp=(f"-----END {member_name}-----")
 ky=kz.encode()+eol;ko=kp.encode()+eol
 s5,l9,pj=jH(payload,alphabet_mode,
  i3,container_mode)
 if line_size:
  lines=[s5[i:i+line_size]for i in range(0,len(s5),line_size)]
 else:
  lines=[s5]if s5 else[]
 pf=len(lines)
 rH=container_mode in("no_header_footer","header_footer_excluded")
 mz=b""if rH else ky
 mA=b""if rH else ko;body=b"".join(line+eol for line in lines)
 text=mz+body+mA
 split={"header":0 if rH else 8*len(kz),"header_crlf":0 if
  rH else 8*len(eol),"encoded_chars":8*l9,
  "encoded_line_crlfs":8*len(eol)*pf,"footer":0 if rH else 8
  *len(kp),"footer_crlf":0 if rH else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i5=data_bits;kx=total-i5;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rH:
   if not raw.startswith(ky):
    ok=False
   raw=raw[len(ky):]
   if not raw.endswith(ko):
    ok=False
   raw=raw[:len(raw)-len(ko)]if ko else raw
  if not eol:
   iF=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pf:
    ok=False
   iF=b"".join(rows)
  if iF!=s5:
   ok=False
  i4=cM(iF,alphabet_mode)
  if i4 is None:
   ok=False;i4=b""
  mj=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(i4)<mj:
   ok=False
  if any(i4[mj:]):
   ok=False
  i4=i4[:mj]
  if alphabet_mode=="check":
   if len(i4)<4:
    ok=False;i4=b""
   else:
    body,chk=(i4[:-4],i4[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    i4=body
  if i4!=payload:
   ok=False
  if len(i4)!=data_bytes:
   ok=False
  fork=i4
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gk=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gk-wlit*(t+1)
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
 elements=[];element_bases=[];l8=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;l8+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,l8))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kx/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kx\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pm=((0,n,"z85",data_mode,n,8*len(ky),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kz,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pf,len(ky),len(s5),pj,byte_pad,
  len(text),l9,pf,s5.count(b" "),len(ko),len
  (ko),len(text),line_size,data_mode,len(ky),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kz.encode()),tuple(kp.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ky)),("data_bytes",data_bytes),("lines",
  pf),("encoded_chars",len(s5)),("zero_pad_bytes",pj),
  ("space_chars",s5.count(b" ")),("text_bytes",len(text)))
 return{"total":total,"header":kx,"preamble":kx,
  "payload":i5,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pm,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pj,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kx,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pj,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pj,"archive_pad_bytes":pj,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pf,len(s5),pj,l9)
  ,"trailer_hex":(tuple(ko),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ky),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ky),"main_block":len
  (ky),"file_block":len(ky),"archive_block_bytes":len(
  ky)+len(ko),"dir_offset":len(ky),
  "dir_length":pf,"offsets":(len(ky),),"header_bytes":
  ky,"z85_text":text,"space_chars":s5.count(b" "),
  "z85_data":payload,"z85_encoded":s5}
gq=("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789!#$%&()*+,./:;<=>?""@[]^_`{|}~\"")
def gu(mode):
 if mode=="rev_alpha":
  return gq[::-1]
 return gq
def cV(data,mode):
 alpha=gu(mode);b=0;n=0;c13=0;c14=0;pairs=0;chars=[]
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
def fK(payload,alphabet_mode,i3,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 s5,stats=cV(data,alphabet_mode)
 if alphabet_mode=="space":
  groups=[s5[j:j+8]for j in range(0,len(s5),8)];s5=" ".join(groups)
 raw=s5.encode()
 return raw,len(raw),stats
def bZ(s5,alphabet_mode):
 try:
  text=s5.decode("ascii")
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
 alpha=gu(alphabet_mode)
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
 back=bytes(raw);again,_stats=cV(back,alphabet_mode)
 if again!=text:
  return None
 return back
def jU(seq,line_size=64,alphabet_mode="primary",i3=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hT(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n5(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pI=(data_bits+7)//8;data_bytes=dict_bytes+pI
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pI*8-data_bits)).to_bytes(pI,"big")if pI else b""
  else:
   sym=bytes(pI)
  payload=dictionary+sym;byte_pad=pI*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kz=(f"-----begin {member_name}-----")
  kp=(f"-----end {member_name}-----")
 else:
  kz=(f"-----BEGIN {member_name}-----")
  kp=(f"-----END {member_name}-----")
 ky=kz.encode()+eol;ko=kp.encode()+eol
 s5,l9,stats=fK(payload,alphabet_mode,
  i3,container_mode)
 (sN,sO,pair_count,final_n,final_b,pj)=stats
 if line_size:
  lines=[s5[i:i+line_size]for i in range(0,len(s5),line_size)]
 else:
  lines=[s5]if s5 else[]
 pf=len(lines)
 rH=container_mode in("no_header_footer","header_footer_excluded")
 mz=b""if rH else ky
 mA=b""if rH else ko;body=b"".join(line+eol for line in lines)
 text=mz+body+mA
 split={"header":0 if rH else 8*len(kz),"header_crlf":0 if
  rH else 8*len(eol),"encoded_chars":8*l9,
  "encoded_line_crlfs":8*len(eol)*pf,"footer":0 if rH else 8
  *len(kp),"footer_crlf":0 if rH else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i5=data_bits;kx=total-i5;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rH:
   if not raw.startswith(ky):
    ok=False
   raw=raw[len(ky):]
   if not raw.endswith(ko):
    ok=False
   raw=raw[:len(raw)-len(ko)]if ko else raw
  if not eol:
   iF=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pf:
    ok=False
   iF=b"".join(rows)
  if iF!=s5:
   ok=False
  i4=bZ(iF,alphabet_mode)
  if i4 is None:
   ok=False;i4=b""
  mj=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(i4)!=mj:
   ok=False
  if alphabet_mode=="check":
   if len(i4)<4:
    ok=False;i4=b""
   else:
    body,chk=(i4[:-4],i4[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    i4=body
  if i4!=payload:
   ok=False
  if len(i4)!=data_bytes:
   ok=False
  fork=i4
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gk=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gk-wlit*(t+1)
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
 elements=[];element_bases=[];l8=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;l8+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,l8))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kx/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kx\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pm=((0,n,"base91",data_mode,n,8*len(ky),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kz,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pf,len(ky),len(s5),pj,byte_pad,
  len(text),l9,pf,s5.count(b" "),len(ko),len
  (ko),len(text),line_size,data_mode,len(ky),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kz.encode()),tuple(kp.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ky)),("data_bytes",data_bytes),("lines",
  pf),("encoded_chars",len(s5)),("final_flush_chars",
  pj),("space_chars",s5.count(b" ")),("text_bytes",len(text))
  ,("chunk13_count",sN),("chunk14_count",sO),("pair_count",
  pair_count),("final_n",final_n),("final_b",final_b))
 return{"total":total,"header":kx,"preamble":kx,
  "payload":i5,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pm,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pj,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kx,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pj,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pj,"archive_pad_bytes":pj,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pf,len(s5),pj,l9)
  ,"trailer_hex":(tuple(ko),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ky),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ky),"main_block":len
  (ky),"file_block":len(ky),"archive_block_bytes":len(
  ky)+len(ko),"dir_offset":len(ky),
  "dir_length":pf,"offsets":(len(ky),),"header_bytes":
  ky,"base91_text":text,"space_chars":s5.count(b" "),
  "base91_data":payload,"base91_encoded":s5}
def jD(data,i,cur,limit,mode):
 b=data[i]
 if b in(32,9):
  if mode=="escape_ws"or i==len(data)-1:
   return 3
  nxt=jD(data,i+1,cur+1,limit,mode)
  return 3 if cur+1+nxt>limit else 1
 if(33<=b<=60 or 62<=b<=126)and not(mode=="escape_dot_dash"and b in(46,45
  )):
  return 1
 return 3
def nT(data,i,cur,limit,mode):
 b=data[i];ln=jD(data,i,cur,limit,mode)
 if ln==1:
  kind="litws"if b in(32,9)else"literal"
  return bytes([b]),kind
 fmt="=%02x"if mode=="lower_hex"else"=%02X";kind="escws"if b in(32,9)else"escaped"
 return(fmt%b).encode(),kind
def fT(data,mode,line_size,eol):
 limit=line_size-1 if line_size else 10**9;lines=[];cur=bytearray()
 counts={"literal":0,"escaped":0,"litws":0,"escws":0}
 for i in range(len(data)):
  while True:
   tok,kind=nT(data,i,len(cur),limit,mode)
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
def lG(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return fT(data,alphabet_mode,line_size,eol)
def eR(body,mode,line_size,eol,oR):
 if not body:
  return b""if not oR else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(oR):
   return None
  qK=[]
  for j,row in enumerate(rows):
   if line_size and len(row)>line_size:
    return None
   if j<len(rows)-1:
    if not row.endswith(b"="):
     return None
    sS=row[:-1]
   else:
    sS=row
   if sS[-1:]in(b" ",b"\t"):
    return None
   qK.append(sS)
 else:
  qK=[];pos=0
  for j,ln in enumerate(oR):
   sS=body[pos:pos+ln]
   if len(sS)!=ln:
    return None
   pos+=ln
   if j<len(oR)-1:
    if body[pos:pos+1]!=b"=":
     return None
    pos+=1
   if sS[-1:]in(b" ",b"\t"):
    return None
   qK.append(sS)
  if pos!=len(body):
   return None
 if[len(c)for c in qK]!=oR:
  return None
 text=b"".join(qK)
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
 back=bytes(out);again,_c,_s,_l=fT(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def tM(seq,line_size=76,alphabet_mode="primary",i3=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hT(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n5(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pI=(data_bits+7)//8;data_bytes=dict_bytes+pI
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pI*8-data_bits)).to_bytes(pI,"big")if pI else b""
  else:
   sym=bytes(pI)
  payload=dictionary+sym;byte_pad=pI*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kz=(f"-----begin {member_name}-----")
  kp=(f"-----end {member_name}-----")
 else:
  kz=(f"-----BEGIN {member_name}-----")
  kp=(f"-----END {member_name}-----")
 ky=kz.encode()+eol;ko=kp.encode()+eol
 s5,l9,stats,lines=lG(payload,alphabet_mode,
  line_size,eol)
 (oT,ox,kF,ke,pj,lw,
  max_line_len,mean_line_len)=stats
 pf=len(lines)
 rH=container_mode in("no_header_footer","header_footer_excluded")
 mz=b""if rH else ky
 mA=b""if rH else ko;body=s5+(eol if lines else b"")
 text=mz+body+mA
 split={"header":0 if rH else 8*len(kz),"header_crlf":0 if
  rH else 8*len(eol),"literal_chars":8*oT,"escaped_triplets"
  :24*ox,"literal_space_tab":8*kF,"escaped_space_tab":24*
  ke,"soft_breaks":8*pj,"soft_break_crlfs":8*len(eol)*
  pj,"final_crlf":8*len(eol)if lines else 0,"footer":0 if rH
  else 8*len(kp),"footer_crlf":0 if rH else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i5=data_bits;kx=total-i5;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rH:
   if not raw.startswith(ky):
    ok=False
   raw=raw[len(ky):]
   if not raw.endswith(ko):
    ok=False
   raw=raw[:len(raw)-len(ko)]if ko else raw
  iF=raw
  if iF!=body:
   ok=False
  i4=eR(iF,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if i4 is None:
   ok=False;i4=b""
  mj=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(i4)!=mj:
   ok=False
  if alphabet_mode=="check":
   if len(i4)<4:
    ok=False;i4=b""
   else:
    body,chk=(i4[:-4],i4[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    i4=body
  if i4!=payload:
   ok=False
  if len(i4)!=data_bytes:
   ok=False
  fork=i4
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gk=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gk-wlit*(t+1)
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
 elements=[];element_bases=[];l8=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;l8+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,l8))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kx/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kx\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pm=((0,n,"qp",data_mode,n,8*len(ky),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kz,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pf,len(ky),l9,pj,byte_pad,len
  (text),l9,pf,kF,len(ko),len(
  ko),len(text),line_size,data_mode,len(ky),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kz.encode()),tuple(kp.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ky)),("data_bytes",data_bytes),("lines",
  pf),("encoded_chars",l9),("soft_breaks",pj),(
  "literal_space_tab",kF),("text_bytes",len(text)),(
  "literal_count",oT),("escaped_count",ox),(
  "escaped_space_tab",ke),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":kx,"preamble":kx,
  "payload":i5,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pm,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pj,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kx,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pj,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pj,"archive_pad_bytes":pj,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pf,l9,pj,l9),
  "trailer_hex":(tuple(ko),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ky),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ky),"main_block":len
  (ky),"file_block":len(ky),"archive_block_bytes":len(
  ky)+len(ko),"dir_offset":len(ky),
  "dir_length":pf,"offsets":(len(ky),),"header_bytes":
  ky,"qp_text":text,"space_chars":kF,"qp_data":payload,
  "qp_encoded":s5}
lk=set(b"ABCDEFGHIJKLMNOPQRSTUVWXYZ"b"abcdefghijklmnopqrstuvwxyz"
 b"0123456789-._~")
qc=set(b"!$&'()*+,;=")
def hO(byte,mode):
 if mode=="escape_tilde"and byte==126:
  return False
 if byte in lk:
  return True
 if mode=="subdelims"and byte in qc:
  return True
 if mode=="path"and byte in(47,58):
  return True
 return False
def lF(byte,mode):
 if mode=="form_plus"and byte==32:
  return b"+","plus"
 if hO(byte,mode):
  return bytes([byte]),"literal"
 fmt="%%%02x"if mode=="lower_hex"else"%%%02X"
 return(fmt%byte).encode(),"escaped"
def eQ(data,mode,line_size,eol):
 lines=[];cur=bytearray();counts={"literal":0,"escaped":0,"space":0,"plus":0}
 for byte in data:
  tok,kind=lF(byte,mode)
  if line_size and cur and len(cur)+len(tok)>line_size:
   lines.append(bytes(cur));cur=bytearray()
  cur+=tok;counts[kind]+=1
  if kind=="plus":
   counts["literal"]+=1
  if byte==32:
   counts["space"]+=1
 if cur:
  lines.append(bytes(cur))
 pj=len(lines)-1 if lines else 0;body=eol.join(lines)
 encoded_chars=sum(len(r)for r in lines);phys=[len(r)for r in lines]
 stats=(counts["literal"],counts["escaped"],counts["space"],counts["plus"
  ],pj,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def jC(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return eQ(data,alphabet_mode,line_size,eol)
def eb(body,mode,line_size,eol,oR):
 if not body:
  return b""if not oR else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(oR):
   return None
  qK=rows
 else:
  qK=[];pos=0
  for ln in oR:
   sS=body[pos:pos+ln]
   if len(sS)!=ln:
    return None
   pos+=ln;qK.append(sS)
  if pos!=len(body):
   return None
 if[len(c)for c in qK]!=oR:
  return None
 for row in qK:
  if line_size and len(row)>line_size:
   return None
  if row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qK)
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
  elif hO(c,mode):
   out.append(c);i+=1
  else:
   return None
 back=bytes(out);again,_c,_s,_l=eQ(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def rT(seq,line_size=64,alphabet_mode="primary",i3=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hT(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n5(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pI=(data_bits+7)//8;data_bytes=dict_bytes+pI
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pI*8-data_bits)).to_bytes(pI,"big")if pI else b""
  else:
   sym=bytes(pI)
  payload=dictionary+sym;byte_pad=pI*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kz=(f"-----begin {member_name}-----")
  kp=(f"-----end {member_name}-----")
 else:
  kz=(f"-----BEGIN {member_name}-----")
  kp=(f"-----END {member_name}-----")
 ky=kz.encode()+eol;ko=kp.encode()+eol
 s5,l9,stats,lines=jC(payload,alphabet_mode,
  line_size,eol)
 (oT,ox,kF,ke,pj,lw,
  max_line_len,mean_line_len)=stats
 pf=len(lines)
 rH=container_mode in("no_header_footer","header_footer_excluded")
 mz=b""if rH else ky
 mA=b""if rH else ko;body=s5+(eol if lines else b"")
 text=mz+body+mA
 split={"header":0 if rH else 8*len(kz),"header_crlf":0 if
  rH else 8*len(eol),"literal_chars":8*oT,"percent_triplets"
  :24*ox,"line_crlfs":8*len(eol)*pj,"final_crlf":8*len(eol)
  if lines else 0,"footer":0 if rH else 8*len(kp),
  "footer_crlf":0 if rH else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i5=data_bits;kx=total-i5;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rH:
   if not raw.startswith(ky):
    ok=False
   raw=raw[len(ky):]
   if not raw.endswith(ko):
    ok=False
   raw=raw[:len(raw)-len(ko)]if ko else raw
  iF=raw
  if iF!=body:
   ok=False
  i4=eb(iF,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if i4 is None:
   ok=False;i4=b""
  mj=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(i4)!=mj:
   ok=False
  if alphabet_mode=="check":
   if len(i4)<4:
    ok=False;i4=b""
   else:
    body,chk=(i4[:-4],i4[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    i4=body
  if i4!=payload:
   ok=False
  if len(i4)!=data_bytes:
   ok=False
  fork=i4
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gk=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gk-wlit*(t+1)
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
 elements=[];element_bases=[];l8=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;l8+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,l8))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kx/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kx\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pm=((0,n,"pct",data_mode,n,8*len(ky),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kz,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pf,len(ky),l9,pj,byte_pad,len
  (text),l9,pf,kF,len(ko),len(
  ko),len(text),line_size,data_mode,len(ky),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kz.encode()),tuple(kp.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ky)),("data_bytes",data_bytes),("lines",
  pf),("encoded_chars",l9),("line_breaks",pj),(
  "space_count",kF),("text_bytes",len(text)),("literal_count",
  oT),("escaped_count",ox),("plus_count",ke),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len))
 return{"total":total,"header":kx,"preamble":kx,
  "payload":i5,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pm,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pj,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kx,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pj,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pj,"archive_pad_bytes":pj,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pf,l9,pj,l9),
  "trailer_hex":(tuple(ko),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ky),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ky),"main_block":len
  (ky),"file_block":len(ky),"archive_block_bytes":len(
  ky)+len(ko),"dir_offset":len(ky),
  "dir_length":pf,"offsets":(len(ky),),"header_bytes":
  ky,"pct_text":text,"space_chars":kF,"pct_data":
  payload,"pct_encoded":s5}
def hR(mode):
 if mode=="offset0200":
  return 0x200
 if mode=="basic":
  return 0
 return 0x100
def hQ(data,mode):
 offset=hR(mode)
 return"".join(chr(offset+byte)for byte in data)
def fS(data,mode):
 mapped=hQ(data,mode)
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
def ec(data,mode,line_size,eol):
 raw=fS(data,mode);mapped=hQ(data,mode)
 basic=sum(1 for ch in mapped if ord(ch)<128);rJ=len(mapped)-basic
 tg=raw.count(b"-");iH=raw.find(b"-")
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pj=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(basic,rJ,tg,iH,pj,encoded_chars,max(
  phys)if phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def hP(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return ec(data,alphabet_mode,line_size,eol)
def dp(body,mode,line_size,eol,oR):
 if not body:
  return b""if not oR else None
 qK=[];pos=0
 for idx,ln in enumerate(oR):
  sS=body[pos:pos+ln]
  if len(sS)!=ln:
   return None
  pos+=ln;qK.append(sS)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qK:
  if line_size and len(row)>line_size:
   return None
  if mode!="basic"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qK)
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
 offset=hR(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=ec(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def pp(seq,line_size=64,alphabet_mode="primary",i3=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hT(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n5(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pI=(data_bits+7)//8;data_bytes=dict_bytes+pI
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pI*8-data_bits)).to_bytes(pI,"big")if pI else b""
  else:
   sym=bytes(pI)
  payload=dictionary+sym;byte_pad=pI*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kz=(f"-----begin {member_name}-----")
  kp=(f"-----end {member_name}-----")
 else:
  kz=(f"-----BEGIN {member_name}-----")
  kp=(f"-----END {member_name}-----")
 ky=kz.encode()+eol;ko=kp.encode()+eol
 s5,l9,stats,lines=hP(payload,alphabet_mode,
  line_size,eol)
 (oT,ox,kF,ke,pj,lw,
  max_line_len,mean_line_len)=stats
 pf=len(lines)
 rH=container_mode in("no_header_footer","header_footer_excluded")
 mz=b""if rH else ky
 mA=b""if rH else ko;body=s5+(eol if lines else b"")
 text=mz+body+mA
 split={"header":0 if rH else 8*len(kz),"header_crlf":0 if
  rH else 8*len(eol),"punycode_body_chars":8*(l9-
  kF),"delimiter_hyphens":8*kF,"line_crlfs":8*len(eol)*
  pj,"final_crlf":8*len(eol)if lines else 0,"footer":0 if rH
  else 8*len(kp),"footer_crlf":0 if rH else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i5=data_bits;kx=total-i5;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rH:
   if not raw.startswith(ky):
    ok=False
   raw=raw[len(ky):]
   if not raw.endswith(ko):
    ok=False
   raw=raw[:len(raw)-len(ko)]if ko else raw
  iF=raw
  if iF!=body:
   ok=False
  i4=dp(iF,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if i4 is None:
   ok=False;i4=b""
  mj=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(i4)!=mj:
   ok=False
  if alphabet_mode=="check":
   if len(i4)<4:
    ok=False;i4=b""
   else:
    body,chk=(i4[:-4],i4[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    i4=body
  if i4!=payload:
   ok=False
  if len(i4)!=data_bytes:
   ok=False
  fork=i4
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gk=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gk-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];l8=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;l8+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,l8))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kx/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kx\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pm=((0,n,"puny",data_mode,n,8*len(ky),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kz,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pf,len(ky),l9,pj,byte_pad,len
  (text),l9,pf,kF,len(ko),len(
  ko),len(text),line_size,data_mode,len(ky),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kz.encode()),tuple(kp.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ky)),("data_bytes",data_bytes),("lines",
  pf),("encoded_chars",l9),("line_breaks",pj),(
  "delimiter_hyphens",kF),("text_bytes",len(text)),(
  "basic_count",oT),("nonbasic_count",ox),(
  "first_hyphen_pos",ke),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":kx,"preamble":kx,
  "payload":i5,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pm,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pj,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kx,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pj,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pj,"archive_pad_bytes":pj,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pf,l9,pj,l9),
  "trailer_hex":(tuple(ko),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ky),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ky),"main_block":len
  (ky),"file_block":len(ky),"archive_block_bytes":len(
  ky)+len(ko),"dir_offset":len(ky),
  "dir_length":pf,"offsets":(len(ky),),"header_bytes":
  ky,"puny_text":text,"hyphen_chars":kF,"puny_data":
  payload,"puny_encoded":s5}
def h4(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("basic","optional"):
  return 0
 return 0x100
def h3(data,mode):
 offset=h4(mode)
 return"".join(chr(offset+byte)for byte in data)
sF=set("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789'(),-./:? \t\r\n")
def hY(ch,mode):
 if mode=="optional":
  return ch in sF
 return ch.encode("utf-7")==ch.encode("ascii","ignore")and ord(ch)<128
def h0(mapped):
 import base64 as _b64;out=bytearray();i=0
 while i<len(mapped):
  ch=mapped[i]
  if ch=="+":
   out+=b"+-";i+=1
  elif ch in sF:
   out+=ch.encode();i+=1
  else:
   j=i
   while j<len(mapped)and mapped[j]not in sF and mapped[j]!="+":
    j+=1
   raw=mapped[i:j].encode("utf-16-be")
   out+=b"+"+_b64.b64encode(raw).rstrip(b"=")+b"-";i=j
 return bytes(out)
def fY(data,mode):
 mapped=h3(data,mode)
 if mode=="optional":
  return h0(mapped)
 raw=mapped.encode("utf-7")
 if mode=="imap":
  raw=raw.replace(b"/",b",")
 return raw
def lK(raw,mode):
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
def ek(data,mode,line_size,eol):
 raw=fY(data,mode);mapped=h3(data,mode)
 direct=sum(1 for ch in mapped if hY(ch,mode));t1=len(mapped)-direct
 starts,terms=lK(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pj=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(direct,t1,len(starts),starts[0]if starts else-1,pj,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,len(terms),tuple(starts),tuple(terms))
 return body,encoded_chars,stats,lines
def hZ(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return ek(data,alphabet_mode,line_size,eol)
def dw(body,mode,line_size,eol,oR):
 if not body:
  return b""if not oR else None
 qK=[];pos=0
 for idx,ln in enumerate(oR):
  sS=body[pos:pos+ln]
  if len(sS)!=ln:
   return None
  pos+=ln;qK.append(sS)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qK:
  if line_size and len(row)>line_size:
   return None
  if mode not in("basic","optional")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qK)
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
 offset=h4(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=ek(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def pR(seq,line_size=64,alphabet_mode="primary",i3=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hT(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n5(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pI=(data_bits+7)//8;data_bytes=dict_bytes+pI
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pI*8-data_bits)).to_bytes(pI,"big")if pI else b""
  else:
   sym=bytes(pI)
  payload=dictionary+sym;byte_pad=pI*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kz=(f"-----begin {member_name}-----")
  kp=(f"-----end {member_name}-----")
 else:
  kz=(f"-----BEGIN {member_name}-----")
  kp=(f"-----END {member_name}-----")
 ky=kz.encode()+eol;ko=kp.encode()+eol
 s5,l9,stats,lines=hZ(payload,alphabet_mode,
  line_size,eol)
 (oT,ox,kF,ke,pj,lw,
  max_line_len,mean_line_len,ny,pF,so)=stats
 pf=len(lines)
 rH=container_mode in("no_header_footer","header_footer_excluded")
 mz=b""if rH else ky
 mA=b""if rH else ko;body=s5+(eol if lines else b"")
 text=mz+body+mA
 split={"header":0 if rH else 8*len(kz),"header_crlf":0 if
  rH else 8*len(eol),"utf7_body_chars":8*(l9-kF-
  ny),"shift_starts":8*kF,"shift_terminators":8*
  ny,"line_crlfs":8*len(eol)*pj,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if rH else 8*len(kp),
  "footer_crlf":0 if rH else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i5=data_bits;kx=total-i5;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rH:
   if not raw.startswith(ky):
    ok=False
   raw=raw[len(ky):]
   if not raw.endswith(ko):
    ok=False
   raw=raw[:len(raw)-len(ko)]if ko else raw
  iF=raw
  if iF!=body:
   ok=False
  i4=dw(iF,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if i4 is None:
   ok=False;i4=b""
  mj=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(i4)!=mj:
   ok=False
  if alphabet_mode=="check":
   if len(i4)<4:
    ok=False;i4=b""
   else:
    body,chk=(i4[:-4],i4[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    i4=body
  if i4!=payload:
   ok=False
  if len(i4)!=data_bytes:
   ok=False
  fork=i4
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gk=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gk-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];l8=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;l8+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,l8))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kx/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kx\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pm=((0,n,"utf7",data_mode,n,8*len(ky),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kz,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pf,len(ky),l9,pj,byte_pad,len
  (text),l9,pf,kF,len(ko),len(
  ko),len(text),line_size,data_mode,len(ky),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kz.encode()),tuple(kp.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ky)),("data_bytes",data_bytes),("lines",
  pf),("encoded_chars",l9),("line_breaks",pj),(
  "shift_starts",kF),("text_bytes",len(text)),("direct_count",
  oT),("shifted_count",ox),("first_shift_pos",ke),
  ("max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "shift_terminators",ny),("shift_start_positions",pF),(
  "shift_terminator_positions",so))
 return{"total":total,"header":kx,"preamble":kx,
  "payload":i5,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pm,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pj,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kx,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pj,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pj,"archive_pad_bytes":pj,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pf,l9,pj,l9),
  "trailer_hex":(tuple(ko),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ky),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ky),"main_block":len
  (ky),"file_block":len(ky),"archive_block_bytes":len(
  ky)+len(ko),"dir_offset":len(ky),
  "dir_length":pf,"offsets":(len(ky),),"header_bytes":
  ky,"utf7_text":text,"shift_chars":kF,"utf7_data":
  payload,"utf7_encoded":s5}
def hX(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("xesc","chrprint"):
  return 0
 return 0x100
def hW(byte,mode):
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
def fX(data,mode):
 return"".join(hW(byte,mode)for byte in data).encode("ascii")
def lJ(raw,mode):
 hexset=set(b"0123456789ABCDEFabcdef");dist=[0]*16;esc=0;first= -1;oH=0;i=0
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
    oH+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 nZ=raw.count(92);u_count=raw.count(117)+raw.count(85)
 if mode=="chrprint":
  u_count=esc
 elif mode in("xesc","html"):
  u_count=0
 other=len(raw)-nZ-u_count-oH
 return(nZ,u_count,esc,first,oH,tuple(dist),other)
def ej(data,mode,line_size,eol):
 raw=fX(data,mode)
 (nZ,u_count,esc,first,oH,dist,other)=lJ(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pj=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(nZ,u_count,esc,first,pj,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oH,
  dist,other)
 return body,encoded_chars,stats,lines
def hV(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return ej(data,alphabet_mode,line_size,eol)
def dv(body,mode,line_size,eol,oR):
 if not body:
  return b""if not oR else None
 qK=[];pos=0
 for idx,ln in enumerate(oR):
  sS=body[pos:pos+ln]
  if len(sS)!=ln:
   return None
  pos+=ln;qK.append(sS)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qK:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qK)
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
 back=bytes(out);again,_c,_s,_l=ej(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def pP(seq,line_size=64,alphabet_mode="primary",i3=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hT(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n5(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pI=(data_bits+7)//8;data_bytes=dict_bytes+pI
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pI*8-data_bits)).to_bytes(pI,"big")if pI else b""
  else:
   sym=bytes(pI)
  payload=dictionary+sym;byte_pad=pI*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kz=(f"-----begin {member_name}-----")
  kp=(f"-----end {member_name}-----")
 else:
  kz=(f"-----BEGIN {member_name}-----")
  kp=(f"-----END {member_name}-----")
 ky=kz.encode()+eol;ko=kp.encode()+eol
 s5,l9,stats,lines=hV(payload,alphabet_mode,
  line_size,eol)
 (oT,ox,kF,ke,pj,lw,
  max_line_len,mean_line_len,ny,pF,so)=stats
 pf=len(lines)
 rH=container_mode in("no_header_footer","header_footer_excluded")
 mz=b""if rH else ky
 mA=b""if rH else ko;body=s5+(eol if lines else b"")
 text=mz+body+mA
 split={"header":0 if rH else 8*len(kz),"header_crlf":0 if
  rH else 8*len(eol),"backslash_chars":8*oT,"u_chars":8*
  ox,"hex_digit_chars":8*ny,"other_body_chars":8*so,
  "line_crlfs":8*len(eol)*pj,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if rH else 8*len(kp),"footer_crlf":0 if
  rH else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i5=data_bits;kx=total-i5;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rH:
   if not raw.startswith(ky):
    ok=False
   raw=raw[len(ky):]
   if not raw.endswith(ko):
    ok=False
   raw=raw[:len(raw)-len(ko)]if ko else raw
  iF=raw
  if iF!=body:
   ok=False
  i4=dv(iF,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if i4 is None:
   ok=False;i4=b""
  mj=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(i4)!=mj:
   ok=False
  if alphabet_mode=="check":
   if len(i4)<4:
    ok=False;i4=b""
   else:
    body,chk=(i4[:-4],i4[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    i4=body
  if i4!=payload:
   ok=False
  if len(i4)!=data_bytes:
   ok=False
  fork=i4
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gk=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gk-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];l8=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;l8+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,l8))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kx/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kx\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pm=((0,n,"uesc",data_mode,n,8*len(ky),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kz,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pf,len(ky),l9,pj,byte_pad,len
  (text),l9,pf,kF,len(ko),len(
  ko),len(text),line_size,data_mode,len(ky),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kz.encode()),tuple(kp.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ky)),("data_bytes",data_bytes),("lines",
  pf),("encoded_chars",l9),("line_breaks",pj),(
  "escape_count",kF),("text_bytes",len(text)),("backslash_count"
  ,oT),("u_count",ox),("first_escape_pos",ke),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",ny),("hex_digit_distribution",pF),(
  "other_body_chars",so))
 return{"total":total,"header":kx,"preamble":kx,
  "payload":i5,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pm,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pj,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kx,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pj,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pj,"archive_pad_bytes":pj,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pf,l9,pj,l9),
  "trailer_hex":(tuple(ko),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ky),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ky),"main_block":len
  (ky),"file_block":len(ky),"archive_block_bytes":len(
  ky)+len(ko),"dir_offset":len(ky),
  "dir_length":pf,"offsets":(len(ky),),"header_bytes":
  ky,"uesc_text":text,"escape_chars":kF,"uesc_data":
  payload,"uesc_encoded":s5}
def hI(byte,mode):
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
def fP(data,mode):
 return"".join(hI(byte,mode)for byte in data).encode("ascii")
def gA(mode):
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
def ly(raw,mode):
 dist=[0]*16;ent=0;first= -1;oH=0;amp=0;hash_count=0;x_count=0;semi=0
 pat=gA(mode);i=0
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
     oH+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-amp-hash_count-x_count-oH-semi
 return(amp,hash_count,ent,first,oH,tuple(dist),other,x_count,semi
  )
def d9(data,mode,line_size,eol):
 raw=fP(data,mode)
 (amp,hash_count,ent,first,oH,dist,other,x_count,semi)=ly(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pj=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(amp,hash_count,ent,first,pj,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oH,dist,
  other,x_count,semi)
 return body,encoded_chars,stats,lines
def hH(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return d9(data,alphabet_mode,line_size,eol)
def dn(body,mode,line_size,eol,oR):
 if not body:
  return b""if not oR else None
 qK=[];pos=0
 for idx,ln in enumerate(oR):
  sS=body[pos:pos+ln]
  if len(sS)!=ln:
   return None
  pos+=ln;qK.append(sS)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qK:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","css")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qK)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=gA(mode)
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
 back=bytes(out);again,_c,_s,_l=d9(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def oG(seq,line_size=64,alphabet_mode="primary",i3=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hT(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n5(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pI=(data_bits+7)//8;data_bytes=dict_bytes+pI
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pI*8-data_bits)).to_bytes(pI,"big")if pI else b""
  else:
   sym=bytes(pI)
  payload=dictionary+sym;byte_pad=pI*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kz=(f"-----begin {member_name}-----")
  kp=(f"-----end {member_name}-----")
 else:
  kz=(f"-----BEGIN {member_name}-----")
  kp=(f"-----END {member_name}-----")
 ky=kz.encode()+eol;ko=kp.encode()+eol
 s5,l9,stats,lines=hH(payload,alphabet_mode,
  line_size,eol)
 (oT,ox,kF,ke,pj,lw,
  max_line_len,mean_line_len,ny,pF,so,x_count,
  nq)=stats
 pf=len(lines)
 rH=container_mode in("no_header_footer","header_footer_excluded")
 mz=b""if rH else ky
 mA=b""if rH else ko;body=s5+(eol if lines else b"")
 text=mz+body+mA
 split={"header":0 if rH else 8*len(kz),"header_crlf":0 if
  rH else 8*len(eol),"ampersand_chars":8*oT,"hash_chars":8*
  ox,"x_chars":8*x_count,"hex_digit_chars":8*ny,
  "semicolon_chars":8*nq,"other_body_chars":8*so,
  "line_crlfs":8*len(eol)*pj,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if rH else 8*len(kp),"footer_crlf":0 if
  rH else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i5=data_bits;kx=total-i5;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rH:
   if not raw.startswith(ky):
    ok=False
   raw=raw[len(ky):]
   if not raw.endswith(ko):
    ok=False
   raw=raw[:len(raw)-len(ko)]if ko else raw
  iF=raw
  if iF!=body:
   ok=False
  i4=dn(iF,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if i4 is None:
   ok=False;i4=b""
  mj=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(i4)!=mj:
   ok=False
  if alphabet_mode=="check":
   if len(i4)<4:
    ok=False;i4=b""
   else:
    body,chk=(i4[:-4],i4[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    i4=body
  if i4!=payload:
   ok=False
  if len(i4)!=data_bytes:
   ok=False
  fork=i4
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gk=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gk-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];l8=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;l8+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,l8))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kx/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kx\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pm=((0,n,"hent",data_mode,n,8*len(ky),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kz,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pf,len(ky),l9,pj,byte_pad,len
  (text),l9,pf,kF,len(ko),len(
  ko),len(text),line_size,data_mode,len(ky),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kz.encode()),tuple(kp.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ky)),("data_bytes",data_bytes),("lines",
  pf),("encoded_chars",l9),("line_breaks",pj),(
  "entity_count",kF),("text_bytes",len(text)),("ampersand_count"
  ,oT),("hash_count",ox),("first_entity_pos",ke),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",ny),("hex_digit_distribution",pF),(
  "other_body_chars",so),("x_count",x_count),("semicolon_count",
  nq),("body_chars",l9))
 return{"total":total,"header":kx,"preamble":kx,
  "payload":i5,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pm,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pj,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kx,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pj,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pj,"archive_pad_bytes":pj,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pf,l9,pj,l9),
  "trailer_hex":(tuple(ko),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ky),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ky),"main_block":len
  (ky),"file_block":len(ky),"archive_block_bytes":len(
  ky)+len(ko),"dir_offset":len(ky),
  "dir_length":pf,"offsets":(len(ky),),"header_bytes":
  ky,"hent_text":text,"entity_chars":kF,"hent_data":
  payload,"hent_encoded":s5}
def jx(byte,mode):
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
def gv(data,mode):
 return"".join(jx(byte,mode)for byte in data).encode("ascii")
def hG(mode):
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
def nP(raw,mode):
 dist=[0]*16;ent=0;first= -1;oH=0;nZ=0;tl=0;space=0
 pat=hG(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);nZ+=token.count(92);space+=token.count(32)
   digits=m.group(1);lead=len(digits)-len(digits.lstrip(b"0"));tl+=lead
   for c in digits:
    oH+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-nZ-oH-space
 return(nZ,tl,ent,first,oH,tuple(dist),other,space,
  oH-tl)
def eI(data,mode,line_size,eol):
 raw=gv(data,mode)
 (nZ,tl,ent,first,oH,dist,other,space,r5)=nP(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pj=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(nZ,tl,ent,first,pj,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oH,
  dist,other,space,r5)
 return body,encoded_chars,stats,lines
def jw(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return eI(data,alphabet_mode,line_size,eol)
def d6(body,mode,line_size,eol,oR):
 if not body:
  return b""if not oR else None
 qK=[];pos=0
 for idx,ln in enumerate(oR):
  sS=body[pos:pos+ln]
  if len(sS)!=ln:
   return None
  pos+=ln;qK.append(sS)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qK:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","minimal","hex4","hex5","hex6space")and row[-
   1:]in(b" ",b"\t"):
   return None
 text=b"".join(qK)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=hG(mode)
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
 back=bytes(out);again,_c,_s,_l=eI(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def qO(seq,line_size=64,alphabet_mode="primary",i3=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hT(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n5(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pI=(data_bits+7)//8;data_bytes=dict_bytes+pI
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pI*8-data_bits)).to_bytes(pI,"big")if pI else b""
  else:
   sym=bytes(pI)
  payload=dictionary+sym;byte_pad=pI*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kz=(f"-----begin {member_name}-----")
  kp=(f"-----end {member_name}-----")
 else:
  kz=(f"-----BEGIN {member_name}-----")
  kp=(f"-----END {member_name}-----")
 ky=kz.encode()+eol;ko=kp.encode()+eol
 s5,l9,stats,lines=jw(payload,alphabet_mode,
  line_size,eol)
 (oT,ox,kF,ke,pj,lw,
  max_line_len,mean_line_len,ny,pF,so,x_count,
  nq)=stats
 pf=len(lines)
 rH=container_mode in("no_header_footer","header_footer_excluded")
 mz=b""if rH else ky
 mA=b""if rH else ko;body=s5+(eol if lines else b"")
 text=mz+body+mA
 split={"header":0 if rH else 8*len(kz),"header_crlf":0 if
  rH else 8*len(eol),"backslash_chars":8*oT,
  "leading_zero_hex_digit_chars":8*ox,"other_hex_digit_chars":8*
  nq,"space_chars":8*x_count,"other_body_chars":8*so,
  "line_crlfs":8*len(eol)*pj,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if rH else 8*len(kp),"footer_crlf":0 if
  rH else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i5=data_bits;kx=total-i5;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rH:
   if not raw.startswith(ky):
    ok=False
   raw=raw[len(ky):]
   if not raw.endswith(ko):
    ok=False
   raw=raw[:len(raw)-len(ko)]if ko else raw
  iF=raw
  if iF!=body:
   ok=False
  i4=d6(iF,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if i4 is None:
   ok=False;i4=b""
  mj=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(i4)!=mj:
   ok=False
  if alphabet_mode=="check":
   if len(i4)<4:
    ok=False;i4=b""
   else:
    body,chk=(i4[:-4],i4[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    i4=body
  if i4!=payload:
   ok=False
  if len(i4)!=data_bytes:
   ok=False
  fork=i4
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gk=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gk-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];l8=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;l8+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,l8))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kx/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kx\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pm=((0,n,"css",data_mode,n,8*len(ky),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kz,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pf,len(ky),l9,pj,byte_pad,len
  (text),l9,pf,kF,len(ko),len(
  ko),len(text),line_size,data_mode,len(ky),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kz.encode()),tuple(kp.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ky)),("data_bytes",data_bytes),("lines",
  pf),("encoded_chars",l9),("line_breaks",pj),(
  "escape_count",kF),("text_bytes",len(text)),("backslash_count"
  ,oT),("leading_zero_hex_digit_count",ox),(
  "first_escape_pos",ke),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",ny),(
  "hex_digit_distribution",pF),("other_body_chars",so),(
  "space_count",x_count),("other_hex_digit_count",nq),(
  "body_chars",l9))
 return{"total":total,"header":kx,"preamble":kx,
  "payload":i5,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pm,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pj,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kx,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pj,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pj,"archive_pad_bytes":pj,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pf,l9,pj,l9),
  "trailer_hex":(tuple(ko),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ky),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ky),"main_block":len
  (ky),"file_block":len(ky),"archive_block_bytes":len(
  ky)+len(ko),"dir_offset":len(ky),
  "dir_length":pf,"offsets":(len(ky),),"header_bytes":
  ky,"css_text":text,"escape_chars":kF,"css_data":
  payload,"css_encoded":s5}
def lC(byte,mode):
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
def hL(data,mode):
 return"".join(lC(byte,mode)for byte in data).encode("ascii")
def jA(mode):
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
def qp(raw,mode):
 dist=[0]*16;ent=0;first= -1;oH=0;nZ=0;u_count=0;brace=0;oz=0
 pat=jA(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);nZ+=token.count(92);u_count+=token.count(117)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    oz+=1
   for c in digits:
    oH+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-nZ-u_count-brace-oH
 return(nZ,u_count,ent,first,oH,tuple(dist),other,brace,
  oz)
def fQ(data,mode,line_size,eol):
 raw=hL(data,mode)
 (nZ,u_count,ent,first,oH,dist,other,brace,oz)=qp(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pj=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(nZ,u_count,ent,first,pj,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oH,
  dist,other,brace,oz)
 return body,encoded_chars,stats,lines
def lB(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return fQ(data,alphabet_mode,line_size,eol)
def eO(body,mode,line_size,eol,oR):
 if not body:
  return b""if not oR else None
 qK=[];pos=0
 for idx,ln in enumerate(oR):
  sS=body[pos:pos+ln]
  if len(sS)!=ln:
   return None
  pos+=ln;qK.append(sS)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qK:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qK)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=jA(mode)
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
 back=bytes(out);again,_c,_s,_l=fQ(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def tj(seq,line_size=64,alphabet_mode="primary",i3=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hT(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n5(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pI=(data_bits+7)//8;data_bytes=dict_bytes+pI
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pI*8-data_bits)).to_bytes(pI,"big")if pI else b""
  else:
   sym=bytes(pI)
  payload=dictionary+sym;byte_pad=pI*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kz=(f"-----begin {member_name}-----")
  kp=(f"-----end {member_name}-----")
 else:
  kz=(f"-----BEGIN {member_name}-----")
  kp=(f"-----END {member_name}-----")
 ky=kz.encode()+eol;ko=kp.encode()+eol
 s5,l9,stats,lines=lB(payload,alphabet_mode,
  line_size,eol)
 (oT,ox,kF,ke,pj,lw,
  max_line_len,mean_line_len,ny,pF,so,x_count,
  nq)=stats
 pf=len(lines)
 rH=container_mode in("no_header_footer","header_footer_excluded")
 mz=b""if rH else ky
 mA=b""if rH else ko;body=s5+(eol if lines else b"")
 text=mz+body+mA
 split={"header":0 if rH else 8*len(kz),"header_crlf":0 if
  rH else 8*len(eol),"backslash_chars":8*oT,"u_chars":8*
  ox,"brace_chars":8*x_count,"hex_digit_chars":8*ny,
  "other_body_chars":8*so,"line_crlfs":8*len(eol)*pj,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if rH else 8*
  len(kp),"footer_crlf":0 if rH else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i5=data_bits;kx=total-i5;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rH:
   if not raw.startswith(ky):
    ok=False
   raw=raw[len(ky):]
   if not raw.endswith(ko):
    ok=False
   raw=raw[:len(raw)-len(ko)]if ko else raw
  iF=raw
  if iF!=body:
   ok=False
  i4=eO(iF,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if i4 is None:
   ok=False;i4=b""
  mj=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(i4)!=mj:
   ok=False
  if alphabet_mode=="check":
   if len(i4)<4:
    ok=False;i4=b""
   else:
    body,chk=(i4[:-4],i4[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    i4=body
  if i4!=payload:
   ok=False
  if len(i4)!=data_bytes:
   ok=False
  fork=i4
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gk=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gk-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];l8=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;l8+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,l8))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kx/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kx\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pm=((0,n,"js",data_mode,n,8*len(ky),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kz,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pf,len(ky),l9,pj,byte_pad,len
  (text),l9,pf,kF,len(ko),len(
  ko),len(text),line_size,data_mode,len(ky),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kz.encode()),tuple(kp.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ky)),("data_bytes",data_bytes),("lines",
  pf),("encoded_chars",l9),("line_breaks",pj),(
  "escape_count",kF),("text_bytes",len(text)),("backslash_count"
  ,oT),("u_count",ox),("first_escape_pos",ke),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",ny),("hex_digit_distribution",pF),(
  "other_body_chars",so),("brace_count",x_count),(
  "first_hex_digit_one_count",nq),("body_chars",l9))
 return{"total":total,"header":kx,"preamble":kx,
  "payload":i5,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pm,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pj,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kx,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pj,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pj,"archive_pad_bytes":pj,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pf,l9,pj,l9),
  "trailer_hex":(tuple(ko),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ky),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ky),"main_block":len
  (ky),"file_block":len(ky),"archive_block_bytes":len(
  ky)+len(ko),"dir_offset":len(ky),
  "dir_length":pf,"offsets":(len(ky),),"header_bytes":
  ky,"js_text":text,"escape_chars":kF,"js_data":payload
  ,"js_encoded":s5}
def gH(byte,mode):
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
def eX(data,mode):
 return"".join(gH(byte,mode)for byte in data).encode("ascii")
def fV(mode):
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
def jE(raw,mode):
 dist=[0]*16;ent=0;first= -1;oH=0;nZ=0;x_count=0;brace=0;oz=0
 pat=fV(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);nZ+=token.count(92);x_count+=token.count(120)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    oz+=1
   for c in digits:
    oH+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-nZ-x_count-brace-oH
 return(nZ,x_count,ent,first,oH,tuple(dist),other,brace,
  oz)
def dr(data,mode,line_size,eol):
 raw=eX(data,mode)
 (nZ,x_count,ent,first,oH,dist,other,brace,oz)=jE(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pj=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(nZ,x_count,ent,first,pj,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oH,
  dist,other,brace,oz)
 return body,encoded_chars,stats,lines
def gG(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dr(data,alphabet_mode,line_size,eol)
def c8(body,mode,line_size,eol,oR):
 if not body:
  return b""if not oR else None
 qK=[];pos=0
 for idx,ln in enumerate(oR):
  sS=body[pos:pos+ln]
  if len(sS)!=ln:
   return None
  pos+=ln;qK.append(sS)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qK:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qK)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=fV(mode)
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
 back=bytes(out);again,_c,_s,_l=dr(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def nn(seq,line_size=64,alphabet_mode="primary",i3=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hT(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n5(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pI=(data_bits+7)//8;data_bytes=dict_bytes+pI
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pI*8-data_bits)).to_bytes(pI,"big")if pI else b""
  else:
   sym=bytes(pI)
  payload=dictionary+sym;byte_pad=pI*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kz=(f"-----begin {member_name}-----")
  kp=(f"-----end {member_name}-----")
 else:
  kz=(f"-----BEGIN {member_name}-----")
  kp=(f"-----END {member_name}-----")
 ky=kz.encode()+eol;ko=kp.encode()+eol
 s5,l9,stats,lines=gG(payload,alphabet_mode,
  line_size,eol)
 (oT,ox,kF,ke,pj,lw,
  max_line_len,mean_line_len,ny,pF,so,x_count,
  nq)=stats
 pf=len(lines)
 rH=container_mode in("no_header_footer","header_footer_excluded")
 mz=b""if rH else ky
 mA=b""if rH else ko;body=s5+(eol if lines else b"")
 text=mz+body+mA
 split={"header":0 if rH else 8*len(kz),"header_crlf":0 if
  rH else 8*len(eol),"backslash_chars":8*oT,"x_chars":8*
  ox,"brace_chars":8*x_count,"hex_digit_chars":8*ny,
  "other_body_chars":8*so,"line_crlfs":8*len(eol)*pj,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if rH else 8*
  len(kp),"footer_crlf":0 if rH else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i5=data_bits;kx=total-i5;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rH:
   if not raw.startswith(ky):
    ok=False
   raw=raw[len(ky):]
   if not raw.endswith(ko):
    ok=False
   raw=raw[:len(raw)-len(ko)]if ko else raw
  iF=raw
  if iF!=body:
   ok=False
  i4=c8(iF,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if i4 is None:
   ok=False;i4=b""
  mj=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(i4)!=mj:
   ok=False
  if alphabet_mode=="check":
   if len(i4)<4:
    ok=False;i4=b""
   else:
    body,chk=(i4[:-4],i4[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    i4=body
  if i4!=payload:
   ok=False
  if len(i4)!=data_bytes:
   ok=False
  fork=i4
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gk=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gk-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];l8=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;l8+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,l8))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kx/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kx\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pm=((0,n,"regex",data_mode,n,8*len(ky),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kz,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pf,len(ky),l9,pj,byte_pad,len
  (text),l9,pf,kF,len(ko),len(
  ko),len(text),line_size,data_mode,len(ky),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kz.encode()),tuple(kp.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ky)),("data_bytes",data_bytes),("lines",
  pf),("encoded_chars",l9),("line_breaks",pj),(
  "escape_count",kF),("text_bytes",len(text)),("backslash_count"
  ,oT),("x_count",ox),("first_escape_pos",ke),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",ny),("hex_digit_distribution",pF),(
  "other_body_chars",so),("brace_count",x_count),(
  "first_hex_digit_one_count",nq),("body_chars",l9))
 return{"total":total,"header":kx,"preamble":kx,
  "payload":i5,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pm,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pj,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kx,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pj,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pj,"archive_pad_bytes":pj,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pf,l9,pj,l9),
  "trailer_hex":(tuple(ko),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ky),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ky),"main_block":len
  (ky),"file_block":len(ky),"archive_block_bytes":len(
  ky)+len(ko),"dir_offset":len(ky),
  "dir_length":pf,"offsets":(len(ky),),"header_bytes":
  ky,"regex_text":text,"escape_chars":kF,"regex_data":
  payload,"regex_encoded":s5}
fy={}
def sD(n):
 if n<0x80:
  return 1
 if n<0x4000:
  return 2
 if n<0x200000:
  return 3
 if n<0x10000000:
  return 4
 return min(9,5+(max(0,n.bit_length()-28)+7)//8)
def hz(packed_bytes,n,coder="lzma2",pd="identifiers",bcj
 =False,kg=False,files=1,folders=None,g1=None,
 iI=None):
 if folders is None:
  folders=1;g1=[packed_bytes];iI=[n]
 pack=(1+sD(0)+sD(folders)+1+sum(sD(x)for x in
  g1)+1+1+4*folders+1)
 if coder=="lzma1":
  it=1+3+sD(5)+5
 elif coder=="copy":
  it=1+1
 else:
  it=1+1+sD(1)+1
 if bcj:
  it+=1+4
 unpack=(1+1+sD(folders)+1+folders*(sD(2 if bcj else 1)+
  it)+1+sum(sD(x)for x in iI)+(sD(n)if bcj
  else 0)+1+1+4*folders+1)
 if pd=="none":
  name_prop=0;name_bytes=0
 elif pd=="x":
  name_bytes=4;name_prop=1+sD(1+4*files)+1+4*files
 else:
  name_bytes=24;name_prop=1+sD(1+24*files)+1+24*files
 mr=(1+sD(files)+name_prop+(32 if kg else 0)+1)
 total=1+1+pack+unpack+1+mr+1
 return{"bytes":total,"pack":pack,"unpack":unpack,"files":mr,
  "name_bytes":name_bytes,"name_prop":name_prop}
def kZ(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,k6=False,r1=4,coder="lzma2",
 container_mode="primary",pd="identifiers",solid=None,bcj=False,
 kg=False):
 seq=list(seq);n=len(seq);distinct=hT(set(seq));v=len(distinct)
 wlit=max(1,n5(v))if v else 0
 op=chunk_size if coder=="lzma2"else max(1,n)
 lZ=[seq[i:i+op]for i in range(0,n,op)]if n else[];elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;eB=0
 lit_bits=rep_bits=exp_bits=0;uncomp_bits=0;fe=0;i2=0
 packed_bits=0;l8=0;decoded=[];ok=True;g1=[]
 for ci,chunk in enumerate(lZ):
  base=ci*op;m=len(chunk)
  if coder=="copy":
   payload=m*wlit;pad=(-payload)%8;kx=0;counts["uncompressed_chunk"]+=1
   l8+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    l8))
   element_bases.append(payload)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   uncomp_bits+=payload;i2+=pad;packed_bits+=payload+pad
   g1.append((payload+pad)//8)
   per_chunk.append((ci,m,"copy","copy",0,kx,payload,pad,0))
   decoded.extend(chunk)
   continue
  raw=[];i=0
  while i<m:
   ell,d=lE(chunk,i,window,max_len,overlap,k6)
   iD=ell<min_match
   if lazy and not iD and i+1<m:
    qY,_dn=lE(chunk,i+1,window,max_len,overlap,k6)
    if qY>=ell+1:
     iD=True
   if iD:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[1,1,1,1]if r1>0 else[];tokens=[];nz=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=2+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    rk=n5(ell)
    if r1>0 and arg in ring:
     slot=ring.index(arg);charge=4+rk;tkind="rep_match"
    else:
     slot= -1;charge=20+rk;tkind="explicit_match"
    if r1>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[r1:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   nz+=charge
  if coder=="lzma1":
   choice="lzma";kx=0;payload=nz+32;pad=(-payload)%8;tY=0
   reset="lzma1"
  else:
   iU=nz+32;rx=(-iU)%8;go=m*wlit
   nC=(-go)%8
   if 48+iU+rx<=24+go+nC:
    choice="lzma"
   else:
    choice="uncompressed"
   tY=(24+go+nC-(48+iU+rx))
   if choice=="lzma":
    kx=48;payload=iU;pad=rx;reset="dict+state+props"
   else:
    kx=24;payload=go;pad=nC;reset="uncompressed"
    tY= -tY
  chunk_headers+=kx;i2+=pad;packed_bits+=kx+payload+pad
  g1.append((kx+payload+pad+8)//8 if solid==
   "nonsolid"else 0)
  counts[choice+"_chunk"]+=1
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   kx,payload,pad,tY))
  if choice=="lzma":
   eB+=nz;fe+=32
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1
    if tkind=="literal":
     lit_bits+=charge
    elif tkind=="rep_match":
     rep_bits+=charge
    else:
     exp_bits+=charge
    l8+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,l8))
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
   uncomp_bits+=payload;l8+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    l8))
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
 if solid=="nonsolid"and len(lZ)>1:
  end_control=8*len(lZ)
 packed_bits+=end_control;packed_bytes=packed_bits//8;files=1
 if solid in("solid","nonsolid"):
  files=max(1,-(-n//4096))if n else 1
 if solid=="nonsolid":
  meta=hz(packed_bytes,n,coder=coder,pd=pd,bcj=
   bcj,kg=kg,files=files,folders=len(lZ)or 1,
   g1=g1 or[0],iI=[len(c)for c in
   lZ]or[0])
 else:
  meta=hz(packed_bytes,n,coder=coder,pd=pd,bcj=
   bcj,kg=kg,files=files)
 signature=256;hc=8*meta["bytes"]
 if container_mode=="encoded_header":
  td=meta["bytes"];g4=24+8*td+8
  enc=hz(g4//8,td);ot=1+enc["pack"]+enc["unpack"]+1
  hc=8*ot+g4
  meta=dict(meta,bytes=ot,encoded_header_packed=g4)
 elif container_mode=="no_signature":
  signature=0
 elif container_mode=="no_metadata":
  hc=0
 elif container_mode=="no_container":
  signature=0;hc=0
 hs=eB+uncomp_bits
 split={"signature":signature,"metadata":hc,"chunk_headers":
  chunk_headers,"tokens":hs,"end_marker":fe,
  "padding":i2,"end_control":end_control}
 total=sum(split.values());payload=hs+fe;header=total-payload
 fixed=total-hs
 if n:
  per=fixed/n
  for t in range(n):
   allocated[t]+=per
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(lZ),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"packed_bits":packed_bits,"packed_bytes":
  packed_bytes,"metadata":meta,"lit_bits":lit_bits,"rep_bits":rep_bits,
  "exp_bits":exp_bits,"uncomp_bits":uncomp_bits,"files":files,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
fy={}
def gJ(byte,mode):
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
def eY(data,mode):
 return"".join(gJ(byte,mode)for byte in data).encode("ascii")
def fW(mode):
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
def jF(raw,mode):
 dist=[0]*16;ent=0;first= -1;oH=0;dollar=0;quote=0;nZ=0;u_count=0
 zero=0;one=0;pat=fW(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);nZ+=token.count(92);u_count+=token.count(117)
   rest=token.replace(digits,b"",1);zero+=rest.count(48);one+=rest.count(49)
   for c in digits:
    oH+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-nZ-u_count-zero-one-oH
 return(dollar,quote,nZ,u_count,zero,one,ent,first,oH,tuple
  (dist),other)
def dt(data,mode,line_size,eol):
 raw=eY(data,mode)
 (dollar,quote,nZ,u_count,zero,one,ent,first,oH,dist,other)\
  =jF(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pj=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,nZ,u_count,zero,one,ent,first,pj,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,oH,dist,other)
 return body,encoded_chars,stats,lines
def gI(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dt(data,alphabet_mode,line_size,eol)
def c9(body,mode,line_size,eol,oR):
 if not body:
  return b""if not oR else None
 qK=[];pos=0
 for idx,ln in enumerate(oR):
  sS=body[pos:pos+ln]
  if len(sS)!=ln:
   return None
  pos+=ln;qK.append(sS)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qK:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qK)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=fW(mode)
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
 back=bytes(out);again,_c,_s,_l=dt(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def ns(seq,line_size=64,alphabet_mode="primary",i3=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hT(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n5(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pI=(data_bits+7)//8;data_bytes=dict_bytes+pI
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pI*8-data_bits)).to_bytes(pI,"big")if pI else b""
  else:
   sym=bytes(pI)
  payload=dictionary+sym;byte_pad=pI*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kz=(f"-----begin {member_name}-----")
  kp=(f"-----end {member_name}-----")
 else:
  kz=(f"-----BEGIN {member_name}-----")
  kp=(f"-----END {member_name}-----")
 ky=kz.encode()+eol;ko=kp.encode()+eol
 s5,l9,stats,lines=gI(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,oT,u_count,zero_count,one_count,
  kF,ke,pj,lw,max_line_len,mean_line_len
  ,ny,pF,so)=stats
 pf=len(lines)
 rH=container_mode in("no_header_footer","header_footer_excluded")
 mz=b""if rH else ky
 mA=b""if rH else ko;body=s5+(eol if lines else b"")
 text=mz+body+mA
 split={"header":0 if rH else 8*len(kz),"header_crlf":0 if
  rH else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*oT,"u_chars":8*u_count,
  "zero_chars":8*zero_count,"one_chars":8*one_count,"hex_digit_chars":8*
  ny,"other_body_chars":8*so,"line_crlfs":8*len(eol)*
  pj,"final_crlf":8*len(eol)if lines else 0,"footer":0 if rH
  else 8*len(kp),"footer_crlf":0 if rH else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i5=data_bits;kx=total-i5;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rH:
   if not raw.startswith(ky):
    ok=False
   raw=raw[len(ky):]
   if not raw.endswith(ko):
    ok=False
   raw=raw[:len(raw)-len(ko)]if ko else raw
  iF=raw
  if iF!=body:
   ok=False
  i4=c9(iF,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if i4 is None:
   ok=False;i4=b""
  mj=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(i4)!=mj:
   ok=False
  if alphabet_mode=="check":
   if len(i4)<4:
    ok=False;i4=b""
   else:
    body,chk=(i4[:-4],i4[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    i4=body
  if i4!=payload:
   ok=False
  if len(i4)!=data_bytes:
   ok=False
  fork=i4
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gk=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gk-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];l8=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;l8+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,l8))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kx/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kx\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pm=((0,n,"shell",data_mode,n,8*len(ky),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kz,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pf,len(ky),l9,pj,byte_pad,len
  (text),l9,pf,kF,len(ko),len(
  ko),len(text),line_size,data_mode,len(ky),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kz.encode()),tuple(kp.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ky)),("data_bytes",data_bytes),("lines",
  pf),("encoded_chars",l9),("line_breaks",pj),(
  "escape_count",kF),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",oT)
  ,("u_count",u_count),("zero_count",zero_count),("one_count",one_count),
  ("first_escape_pos",ke),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",ny),(
  "hex_digit_distribution",pF),("other_body_chars",so),(
  "body_chars",l9))
 return{"total":total,"header":kx,"preamble":kx,
  "payload":i5,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pm,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pj,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kx,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pj,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pj,"archive_pad_bytes":pj,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pf,l9,pj,l9),
  "trailer_hex":(tuple(ko),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ky),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ky),"main_block":len
  (ky),"file_block":len(ky),"archive_block_bytes":len(
  ky)+len(ko),"dir_offset":len(ky),
  "dir_length":pf,"offsets":(len(ky),),"header_bytes":
  ky,"shell_text":text,"escape_chars":kF,"shell_data":
  payload,"shell_encoded":s5}
hC=("primary","boundary","check","minimal","twodigit",
 "chrprint")
def gE(byte,mode):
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
def eP(data,mode):
 return"".join(gE(byte,mode)for byte in data).encode("ascii")
def fR(mode):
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
def jB(raw,mode):
 nh=mode in hC;dist=[0]*(8 if nh else 16);ent=0;first= -1
 dollar=0;quote=0;nZ=0;u_count=0;x_count=0;kK=0;oH=0
 pat=fR(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);nZ+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if nh:
    kK+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oH+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-nZ-u_count-x_count-kK-oH
 return(dollar,quote,nZ,u_count,x_count,kK,ent,first,
  oH,tuple(dist),other)
def do(data,mode,line_size,eol):
 raw=eP(data,mode)
 (dollar,quote,nZ,u_count,x_count,kK,ent,first,oH,
  dist,other)=jB(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=gE(byte,mode).encode("ascii")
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
 pj=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,nZ,u_count,x_count,kK,ent,first,
  pj,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,oH,dist,other)
 return body,encoded_chars,stats,lines
def gD(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return do(data,alphabet_mode,line_size,eol)
def cZ(body,mode,line_size,eol,oR):
 if not body:
  return b""if not oR else None
 qK=[];pos=0
 for idx,ln in enumerate(oR):
  sS=body[pos:pos+ln]
  if len(sS)!=ln:
   return None
  pos+=ln;qK.append(sS)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qK:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qK)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=fR(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in hC:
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
 back=bytes(out);again,_c,_s,_l=do(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def ng(seq,line_size=64,alphabet_mode="primary",i3=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hT(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n5(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pI=(data_bits+7)//8;data_bytes=dict_bytes+pI
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pI*8-data_bits)).to_bytes(pI,"big")if pI else b""
  else:
   sym=bytes(pI)
  payload=dictionary+sym;byte_pad=pI*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kz=(f"-----begin {member_name}-----")
  kp=(f"-----end {member_name}-----")
 else:
  kz=(f"-----BEGIN {member_name}-----")
  kp=(f"-----END {member_name}-----")
 ky=kz.encode()+eol;ko=kp.encode()+eol
 s5,l9,stats,lines=gD(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,oT,u_count,x_count,octal_digit_count,
  kF,ke,pj,lw,max_line_len,mean_line_len
  ,ny,pF,so)=stats
 pf=len(lines)
 rH=container_mode in("no_header_footer","header_footer_excluded")
 mz=b""if rH else ky
 mA=b""if rH else ko;body=s5+(eol if lines else b"")
 text=mz+body+mA
 split={"header":0 if rH else 8*len(kz),"header_crlf":0 if
  rH else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*oT,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  ny,"other_body_chars":8*so,"line_crlfs":8*len(eol)*
  pj,"final_crlf":8*len(eol)if lines else 0,"footer":0 if rH
  else 8*len(kp),"footer_crlf":0 if rH else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i5=data_bits;kx=total-i5;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rH:
   if not raw.startswith(ky):
    ok=False
   raw=raw[len(ky):]
   if not raw.endswith(ko):
    ok=False
   raw=raw[:len(raw)-len(ko)]if ko else raw
  iF=raw
  if iF!=body:
   ok=False
  i4=cZ(iF,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if i4 is None:
   ok=False;i4=b""
  mj=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(i4)!=mj:
   ok=False
  if alphabet_mode=="check":
   if len(i4)<4:
    ok=False;i4=b""
   else:
    body,chk=(i4[:-4],i4[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    i4=body
  if i4!=payload:
   ok=False
  if len(i4)!=data_bytes:
   ok=False
  fork=i4
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gk=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gk-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];l8=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;l8+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,l8))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kx/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kx\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pm=((0,n,"octal",data_mode,n,8*len(ky),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kz,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pf,len(ky),l9,pj,byte_pad,len
  (text),l9,pf,kF,len(ko),len(
  ko),len(text),line_size,data_mode,len(ky),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kz.encode()),tuple(kp.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ky)),("data_bytes",data_bytes),("lines",
  pf),("encoded_chars",l9),("line_breaks",pj),(
  "escape_count",kF),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",oT)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",ke),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  ny),("digit_distribution",pF),("other_body_chars",
  so),("body_chars",l9))
 return{"total":total,"header":kx,"preamble":kx,
  "payload":i5,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pm,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pj,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kx,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pj,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pj,"archive_pad_bytes":pj,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pf,l9,pj,l9),
  "trailer_hex":(tuple(ko),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ky),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ky),"main_block":len
  (ky),"file_block":len(ky),"archive_block_bytes":len(
  ky)+len(ko),"dir_offset":len(ky),
  "dir_length":pf,"offsets":(len(ky),),"header_bytes":
  ky,"octal_text":text,"escape_chars":kF,"octal_data":
  payload,"octal_encoded":s5}
dZ=("octalesc",)
def jz(byte,mode):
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
def gB(data,mode):
 return"".join(jz(byte,mode)for byte in data).encode("ascii")
def hJ(mode):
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
def nR(raw,mode):
 nh=mode in dZ;dist=[0]*(8 if nh else 16);ent=0
 first= -1;dollar=0;quote=0;nZ=0;u_count=0;x_count=0;kK=0;oH=0
 pat=hJ(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);nZ+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if nh:
    kK+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oH+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-nZ-u_count-x_count-kK-oH
 return(dollar,quote,nZ,u_count,x_count,kK,ent,first,
  oH,tuple(dist),other)
def eM(data,mode,line_size,eol):
 raw=gB(data,mode)
 (dollar,quote,nZ,u_count,x_count,kK,ent,first,oH,
  dist,other)=nR(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=jz(byte,mode).encode("ascii")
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
 pj=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,nZ,u_count,x_count,kK,ent,first,
  pj,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,oH,dist,other)
 return body,encoded_chars,stats,lines
def jy(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return eM(data,alphabet_mode,line_size,eol)
def ea(body,mode,line_size,eol,oR):
 if not body:
  return b""if not oR else None
 qK=[];pos=0
 for idx,ln in enumerate(oR):
  sS=body[pos:pos+ln]
  if len(sS)!=ln:
   return None
  pos+=ln;qK.append(sS)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qK:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qK)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=hJ(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in dZ:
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
 back=bytes(out);again,_c,_s,_l=eM(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def q9(seq,line_size=64,alphabet_mode="primary",i3=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hT(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n5(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pI=(data_bits+7)//8;data_bytes=dict_bytes+pI
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pI*8-data_bits)).to_bytes(pI,"big")if pI else b""
  else:
   sym=bytes(pI)
  payload=dictionary+sym;byte_pad=pI*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kz=(f"-----begin {member_name}-----")
  kp=(f"-----end {member_name}-----")
 else:
  kz=(f"-----BEGIN {member_name}-----")
  kp=(f"-----END {member_name}-----")
 ky=kz.encode()+eol;ko=kp.encode()+eol
 s5,l9,stats,lines=jy(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,oT,u_count,x_count,octal_digit_count,
  kF,ke,pj,lw,max_line_len,mean_line_len
  ,ny,pF,so)=stats
 pf=len(lines)
 rH=container_mode in("no_header_footer","header_footer_excluded")
 mz=b""if rH else ky
 mA=b""if rH else ko;body=s5+(eol if lines else b"")
 text=mz+body+mA
 split={"header":0 if rH else 8*len(kz),"header_crlf":0 if
  rH else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*oT,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  ny,"other_body_chars":8*so,"line_crlfs":8*len(eol)*
  pj,"final_crlf":8*len(eol)if lines else 0,"footer":0 if rH
  else 8*len(kp),"footer_crlf":0 if rH else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i5=data_bits;kx=total-i5;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rH:
   if not raw.startswith(ky):
    ok=False
   raw=raw[len(ky):]
   if not raw.endswith(ko):
    ok=False
   raw=raw[:len(raw)-len(ko)]if ko else raw
  iF=raw
  if iF!=body:
   ok=False
  i4=ea(iF,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if i4 is None:
   ok=False;i4=b""
  mj=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(i4)!=mj:
   ok=False
  if alphabet_mode=="check":
   if len(i4)<4:
    ok=False;i4=b""
   else:
    body,chk=(i4[:-4],i4[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    i4=body
  if i4!=payload:
   ok=False
  if len(i4)!=data_bytes:
   ok=False
  fork=i4
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gk=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gk-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];l8=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;l8+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,l8))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kx/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kx\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pm=((0,n,"hex",data_mode,n,8*len(ky),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kz,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pf,len(ky),l9,pj,byte_pad,len
  (text),l9,pf,kF,len(ko),len(
  ko),len(text),line_size,data_mode,len(ky),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kz.encode()),tuple(kp.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ky)),("data_bytes",data_bytes),("lines",
  pf),("encoded_chars",l9),("line_breaks",pj),(
  "escape_count",kF),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",oT)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",ke),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  ny),("digit_distribution",pF),("other_body_chars",
  so),("body_chars",l9))
 return{"total":total,"header":kx,"preamble":kx,
  "payload":i5,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pm,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pj,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kx,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pj,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pj,"archive_pad_bytes":pj,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pf,l9,pj,l9),
  "trailer_hex":(tuple(ko),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ky),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ky),"main_block":len
  (ky),"file_block":len(ky),"archive_block_bytes":len(
  ky)+len(ko),"dir_offset":len(ky),
  "dir_length":pf,"offsets":(len(ky),),"header_bytes":
  ky,"hex_text":text,"escape_chars":kF,"hex_data":
  payload,"hex_encoded":s5}
gr=("primary","boundary","check","minimal","prefix0b",
 "grouped","chrprint")
cE=("octalesc",)
def fN(byte,mode):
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
def d5(data,mode):
 return"".join(fN(byte,mode)for byte in data).encode("ascii")
def eG(mode):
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
def fL(m,mode):
 if mode=="grouped":
  return m.group(1)+m.group(2)
 return m.group(1)
def hE(raw,mode):
 jY=mode in gr;nh=mode in cE
 if jY:
  dist=[0]*2
 elif nh:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;b_count=0;one_count=0;nZ=0;zero_count=0;x_count=0
 kK=0;oH=0;ik=0;pat=eG(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=fL(m,mode);b_count+=token.count(98)
   nZ+=token.count(92);x_count+=token.count(120)
   if jY:
    ik+=len(digits);zero_count+=digits.count(48)
    one_count+=digits.count(49);dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif nh:
    kK+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oH+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-b_count-one_count-nZ-zero_count-x_count-kK\
  -oH
 return(b_count,one_count,nZ,zero_count,x_count,kK,ent,
  first,oH,tuple(dist),other,ik)
def cW(data,mode,line_size,eol):
 raw=d5(data,mode)
 (b_count,one_count,nZ,zero_count,x_count,kK,ent,first,
  oH,dist,other,ik)=hE(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=fN(byte,mode).encode("ascii")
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
 pj=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(b_count,one_count,nZ,zero_count,x_count,kK,ent,
  first,pj,encoded_chars,max(phys)if phys else 0,round(sum(phys)/
  len(phys),12)if phys else 0.0,oH,dist,other,ik)
 return body,encoded_chars,stats,lines
def fM(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cW(data,alphabet_mode,line_size,eol)
def cF(body,mode,line_size,eol,oR):
 if not body:
  return b""if not oR else None
 qK=[];pos=0
 for idx,ln in enumerate(oR):
  sS=body[pos:pos+ln]
  if len(sS)!=ln:
   return None
  pos+=ln;qK.append(sS)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qK:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qK)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=eG(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=fL(m,mode)
   if mode in gr:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in cE:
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
def jX(seq,line_size=64,alphabet_mode="primary",i3=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hT(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n5(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pI=(data_bits+7)//8;data_bytes=dict_bytes+pI
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pI*8-data_bits)).to_bytes(pI,"big")if pI else b""
  else:
   sym=bytes(pI)
  payload=dictionary+sym;byte_pad=pI*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kz=(f"-----begin {member_name}-----")
  kp=(f"-----end {member_name}-----")
 else:
  kz=(f"-----BEGIN {member_name}-----")
  kp=(f"-----END {member_name}-----")
 ky=kz.encode()+eol;ko=kp.encode()+eol
 s5,l9,stats,lines=fM(payload,alphabet_mode,
  line_size,eol)
 (b_count,one_count,oT,zero_count,x_count,octal_digit_count,
  kF,ke,pj,lw,max_line_len,mean_line_len
  ,ny,pF,so,binary_digit_count)=stats
 pf=len(lines)
 rH=container_mode in("no_header_footer","header_footer_excluded")
 mz=b""if rH else ky
 mA=b""if rH else ko;body=s5+(eol if lines else b"")
 text=mz+body+mA
 split={"header":0 if rH else 8*len(kz),"header_crlf":0 if
  rH else 8*len(eol),"b_chars":8*b_count,"one_bit_chars":8*
  one_count,"backslash_chars":8*oT,"zero_bit_chars":8*zero_count,
  "x_chars":8*x_count,"octal_digit_chars":8*octal_digit_count,
  "hex_digit_chars":8*ny,"other_body_chars":8*so,
  "line_crlfs":8*len(eol)*pj,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if rH else 8*len(kp),"footer_crlf":0 if
  rH else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i5=data_bits;kx=total-i5;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rH:
   if not raw.startswith(ky):
    ok=False
   raw=raw[len(ky):]
   if not raw.endswith(ko):
    ok=False
   raw=raw[:len(raw)-len(ko)]if ko else raw
  iF=raw
  if iF!=body:
   ok=False
  i4=cF(iF,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if i4 is None:
   ok=False;i4=b""
  mj=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(i4)!=mj:
   ok=False
  if alphabet_mode=="check":
   if len(i4)<4:
    ok=False;i4=b""
   else:
    body,chk=(i4[:-4],i4[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    i4=body
  if i4!=payload:
   ok=False
  if len(i4)!=data_bytes:
   ok=False
  fork=i4
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gk=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gk-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];l8=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;l8+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,l8))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kx/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kx\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pm=((0,n,"binary",data_mode,n,8*len(ky),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kz,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pf,len(ky),l9,pj,byte_pad,len
  (text),l9,pf,kF,len(ko),len(
  ko),len(text),line_size,data_mode,len(ky),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kz.encode()),tuple(kp.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ky)),("data_bytes",data_bytes),("lines",
  pf),("encoded_chars",l9),("line_breaks",pj),(
  "escape_count",kF),("text_bytes",len(text)),("b_count",b_count
  ),("one_count",one_count),("backslash_count",oT),("zero_count",
  zero_count),("x_count",x_count),("octal_digit_count",octal_digit_count)
  ,("first_escape_pos",ke),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",ny),(
  "digit_distribution",pF),("other_body_chars",so),(
  "body_chars",l9),("binary_digit_count",binary_digit_count))
 return{"total":total,"header":kx,"preamble":kx,
  "payload":i5,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pm,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pj,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kx,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pj,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pj,"archive_pad_bytes":pj,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pf,l9,pj,l9),
  "trailer_hex":(tuple(ko),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ky),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ky),"main_block":len
  (ky),"file_block":len(ky),"archive_block_bytes":len(
  ky)+len(ko),"dir_offset":len(ky),
  "dir_length":pf,"offsets":(len(ky),),"header_bytes":
  ky,"binary_text":text,"escape_chars":kF,"binary_data"
  :payload,"binary_encoded":s5}
fu=("primary","boundary","check","minimal","chrprint")
cm=("primary","boundary","check","minimal","chrprint",
 "dent")
b7=("binesc",)
cn=("octalesc",)
def eL(byte,mode):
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
def dl(data,mode):
 return"".join(eL(byte,mode)for byte in data).encode("ascii"
  )
def d7(mode):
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
def eJ(m,mode):
 return m.group(1)
def gw(raw,mode):
 iz=mode in cm;jY=mode in b7
 nh=mode in cn
 if iz:
  dist=[0]*10
 elif jY:
  dist=[0]*2
 elif nh:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;d_count=0;decimal_digit_count=0;nZ=0;binary_digit_count=0
 x_count=0;kK=0;oH=0;pat=d7(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=eJ(m,mode);d_count+=token.count(100)
   nZ+=token.count(92);x_count+=token.count(120)
   if iz:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif jY:
    binary_digit_count+=len(digits);dist[0]+=digits.count(48)
    dist[1]+=digits.count(49)
   elif nh:
    kK+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oH+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-d_count-decimal_digit_count-nZ-binary_digit_count-x_count\
  -kK-oH
 total_digit_count=decimal_digit_count+binary_digit_count+kK+oH
 return(d_count,decimal_digit_count,nZ,binary_digit_count,x_count,
  kK,ent,first,oH,tuple(dist),other,total_digit_count)
def cG(data,mode,line_size,eol):
 raw=dl(data,mode)
 (d_count,decimal_digit_count,nZ,binary_digit_count,x_count,
  kK,ent,first,oH,dist,other,total_digit_count)=gw(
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
 pj=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(d_count,decimal_digit_count,nZ,binary_digit_count,x_count,
  kK,ent,first,pj,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,oH,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def eK(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cG(data,alphabet_mode,line_size,eol)
def cu(body,mode,line_size,eol,oR):
 if not body:
  return b""if not oR else None
 qK=[];pos=0
 for idx,ln in enumerate(oR):
  sS=body[pos:pos+ln]
  if len(sS)!=ln:
   return None
  pos+=ln;qK.append(sS)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qK:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qK)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=d7(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=eJ(m,mode)
   if mode in fu:
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in b7:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in cn:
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
 back=bytes(out);again,_c,_s,_l=cG(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def iy(seq,line_size=64,alphabet_mode="primary",i3=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hT(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n5(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pI=(data_bits+7)//8;data_bytes=dict_bytes+pI
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pI*8-data_bits)).to_bytes(pI,"big")if pI else b""
  else:
   sym=bytes(pI)
  payload=dictionary+sym;byte_pad=pI*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kz=(f"-----begin {member_name}-----")
  kp=(f"-----end {member_name}-----")
 else:
  kz=(f"-----BEGIN {member_name}-----")
  kp=(f"-----END {member_name}-----")
 ky=kz.encode()+eol;ko=kp.encode()+eol
 s5,l9,stats,lines=eK(payload,alphabet_mode,
  line_size,eol)
 (d_count,decimal_digit_count,oT,binary_digit_count,x_count,
  octal_digit_count,kF,ke,pj,lw,
  max_line_len,mean_line_len,ny,pF,so,
  total_digit_count)=stats
 pf=len(lines)
 rH=container_mode in("no_header_footer","header_footer_excluded")
 mz=b""if rH else ky
 mA=b""if rH else ko;body=s5+(eol if lines else b"")
 text=mz+body+mA
 split={"header":0 if rH else 8*len(kz),"header_crlf":0 if
  rH else 8*len(eol),"d_chars":8*d_count,"decimal_digit_chars":8*
  decimal_digit_count,"backslash_chars":8*oT,"binary_digit_chars":
  8*binary_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*ny,"other_body_chars":8*
  so,"line_crlfs":8*len(eol)*pj,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if rH else 8*len(kp),
  "footer_crlf":0 if rH else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i5=data_bits;kx=total-i5;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rH:
   if not raw.startswith(ky):
    ok=False
   raw=raw[len(ky):]
   if not raw.endswith(ko):
    ok=False
   raw=raw[:len(raw)-len(ko)]if ko else raw
  iF=raw
  if iF!=body:
   ok=False
  i4=cu(iF,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if i4 is None:
   ok=False;i4=b""
  mj=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(i4)!=mj:
   ok=False
  if alphabet_mode=="check":
   if len(i4)<4:
    ok=False;i4=b""
   else:
    body,chk=(i4[:-4],i4[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    i4=body
  if i4!=payload:
   ok=False
  if len(i4)!=data_bytes:
   ok=False
  fork=i4
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gk=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gk-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];l8=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;l8+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,l8))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kx/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kx\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pm=((0,n,"decimal",data_mode,n,8*len(ky),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kz,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pf,len(ky),l9,pj,byte_pad,len
  (text),l9,pf,kF,len(ko),len(
  ko),len(text),line_size,data_mode,len(ky),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kz.encode()),tuple(kp.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ky)),("data_bytes",data_bytes),("lines",
  pf),("encoded_chars",l9),("line_breaks",pj),(
  "escape_count",kF),("text_bytes",len(text)),("d_count",d_count
  ),("decimal_digit_count",decimal_digit_count),("backslash_count",
  oT),("binary_digit_count",binary_digit_count),("x_count",x_count
  ),("octal_digit_count",octal_digit_count),("first_escape_pos",
  ke),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",ny),("digit_distribution",
  pF),("other_body_chars",so),("body_chars",l9),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":kx,"preamble":kx,
  "payload":i5,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pm,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pj,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kx,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pj,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pj,"archive_pad_bytes":pj,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pf,l9,pj,l9),
  "trailer_hex":(tuple(ko),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ky),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ky),"main_block":len
  (ky),"file_block":len(ky),"archive_block_bytes":len(
  ky)+len(ko),"dir_offset":len(ky),
  "dir_length":pf,"offsets":(len(ky),),"header_bytes":
  ky,"decimal_text":text,"escape_chars":kF,
  "decimal_data":payload,"decimal_encoded":s5}
fB=("primary","boundary","check","minimal","chrprint")
cr=("primary","boundary","check","minimal","chrprint")
bR=("descesc","dent")
b9=("binesc",)
ct=("octalesc",)
def eZ(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def eg(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def e1(byte,mode):
 if mode=="minimal":
  return"\\t"+eg(byte)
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
  return"\\t"+eZ(byte)
 return"\\t"+eZ(byte)
def du(data,mode):
 return"".join(e1(byte,mode)for byte in data).encode("ascii"
  )
def eh(mode):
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
def da(m,mode):
 return m.group(1)
def gL(raw,mode):
 jj=mode in cr
 iz=mode in bR
 jY=mode in b9;nh=mode in ct
 if jj:
  dist=[0]*3
 elif iz:
  dist=[0]*10
 elif jY:
  dist=[0]*2
 elif nh:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;t_count=0;ternary_digit_count=0;nZ=0;decimal_digit_count=0
 x_count=0;kK=0;oH=0;pat=eh(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=da(m,mode)
   t_count+=token.count(116);nZ+=token.count(92);x_count+=token.count(120)
   if jj:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif iz:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif jY:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif nh:
    kK+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oH+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-t_count-ternary_digit_count-nZ-decimal_digit_count\
  -x_count-kK-oH
 total_digit_count=ternary_digit_count+decimal_digit_count+kK+oH
 return(t_count,ternary_digit_count,nZ,decimal_digit_count,x_count
  ,kK,ent,first,oH,tuple(dist),other,total_digit_count)
def cL(data,mode,line_size,eol):
 raw=du(data,mode)
 (t_count,ternary_digit_count,nZ,decimal_digit_count,x_count,
  kK,ent,first,oH,dist,other,total_digit_count)=gL(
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
 pj=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(t_count,ternary_digit_count,nZ,decimal_digit_count,x_count
  ,kK,ent,first,pj,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,oH,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def e0(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cL(data,alphabet_mode,line_size,eol)
def cx(body,mode,line_size,eol,oR):
 if not body:
  return b""if not oR else None
 qK=[];pos=0
 for idx,ln in enumerate(oR):
  sS=body[pos:pos+ln]
  if len(sS)!=ln:
   return None
  pos+=ln;qK.append(sS)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qK:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qK)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=eh(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=da(m,mode)
   if mode in fB:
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
 back=bytes(out);again,_c,_s,_l=cL(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def ji(seq,line_size=64,alphabet_mode="primary",i3=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hT(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n5(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pI=(data_bits+7)//8;data_bytes=dict_bytes+pI
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pI*8-data_bits)).to_bytes(pI,"big")if pI else b""
  else:
   sym=bytes(pI)
  payload=dictionary+sym;byte_pad=pI*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kz=(f"-----begin {member_name}-----")
  kp=(f"-----end {member_name}-----")
 else:
  kz=(f"-----BEGIN {member_name}-----")
  kp=(f"-----END {member_name}-----")
 ky=kz.encode()+eol;ko=kp.encode()+eol
 s5,l9,stats,lines=e0(payload,alphabet_mode,
  line_size,eol)
 (t_count,ternary_digit_count,oT,decimal_digit_count,x_count,
  octal_digit_count,kF,ke,pj,lw,
  max_line_len,mean_line_len,ny,pF,so,
  total_digit_count)=stats
 pf=len(lines)
 rH=container_mode in("no_header_footer","header_footer_excluded")
 mz=b""if rH else ky
 mA=b""if rH else ko;body=s5+(eol if lines else b"")
 text=mz+body+mA
 split={"header":0 if rH else 8*len(kz),"header_crlf":0 if
  rH else 8*len(eol),"t_chars":8*t_count,"ternary_digit_chars":8*
  ternary_digit_count,"backslash_chars":8*oT,"decimal_digit_chars"
  :8*decimal_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*ny,"other_body_chars":8*
  so,"line_crlfs":8*len(eol)*pj,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if rH else 8*len(kp),
  "footer_crlf":0 if rH else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i5=data_bits;kx=total-i5;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rH:
   if not raw.startswith(ky):
    ok=False
   raw=raw[len(ky):]
   if not raw.endswith(ko):
    ok=False
   raw=raw[:len(raw)-len(ko)]if ko else raw
  iF=raw
  if iF!=body:
   ok=False
  i4=cx(iF,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if i4 is None:
   ok=False;i4=b""
  mj=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(i4)!=mj:
   ok=False
  if alphabet_mode=="check":
   if len(i4)<4:
    ok=False;i4=b""
   else:
    body,chk=(i4[:-4],i4[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    i4=body
  if i4!=payload:
   ok=False
  if len(i4)!=data_bytes:
   ok=False
  fork=i4
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gk=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gk-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];l8=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;l8+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,l8))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kx/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kx\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pm=((0,n,"ternary",data_mode,n,8*len(ky),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kz,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pf,len(ky),l9,pj,byte_pad,len
  (text),l9,pf,kF,len(ko),len(
  ko),len(text),line_size,data_mode,len(ky),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kz.encode()),tuple(kp.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ky)),("data_bytes",data_bytes),("lines",
  pf),("encoded_chars",l9),("line_breaks",pj),(
  "escape_count",kF),("text_bytes",len(text)),("t_count",t_count
  ),("ternary_digit_count",ternary_digit_count),("backslash_count",
  oT),("decimal_digit_count",decimal_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  ke),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",ny),("digit_distribution",
  pF),("other_body_chars",so),("body_chars",l9),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":kx,"preamble":kx,
  "payload":i5,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pm,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pj,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kx,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pj,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pj,"archive_pad_bytes":pj,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pf,l9,pj,l9),
  "trailer_hex":(tuple(ko),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ky),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ky),"main_block":len
  (ky),"file_block":len(ky),"archive_block_bytes":len(
  ky)+len(ko),"dir_offset":len(ky),
  "dir_length":pf,"offsets":(len(ky),),"header_bytes":
  ky,"ternary_text":text,"escape_chars":kF,
  "ternary_data":payload,"ternary_encoded":s5}
dk=("primary","boundary","check","minimal","chrprint")
bL=("primary","boundary","check","minimal",
 "chrprint")
bB=("ternesc",)
bA=("descesc","dent")
bF=("binesc",)
bM=("octalesc",)
def c4(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def cI(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def by(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def c6(byte,mode):
 if mode=="minimal":
  return"\\q"+cI(byte)
 if mode=="ternesc":
  return"\\t"+by(byte)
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
  return"\\q"+c4(byte)
 return"\\q"+c4(byte)
def cv(data,mode):
 return"".join(c6(byte,mode)for byte in data).encode(
  "ascii")
def cJ(mode):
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
def ca(m,mode):
 return m.group(1)
def ed(raw,mode):
 fn=mode in bL
 jj=mode in bB
 iz=mode in bA
 jY=mode in bF
 nh=mode in bM
 if fn:
  dist=[0]*4
 elif jj:
  dist=[0]*3
 elif iz:
  dist=[0]*10
 elif jY:
  dist=[0]*2
 elif nh:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;q_count=0;quaternary_digit_count=0;nZ=0;ternary_digit_count=0
 x_count=0;kK=0;oH=0;pat=cJ(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=ca(m,mode)
   q_count+=token.count(113);nZ+=token.count(92);x_count+=token.count(120)
   if fn:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif jj:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif iz:
    for c in digits:
     dist[c-48]+=1
   elif jY:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif nh:
    kK+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oH+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-q_count-quaternary_digit_count-nZ-ternary_digit_count\
  -x_count-kK-oH
 total_digit_count=quaternary_digit_count+ternary_digit_count+kK\
  +oH
 return(q_count,quaternary_digit_count,nZ,ternary_digit_count,
  x_count,kK,ent,first,oH,tuple(dist),other,
  total_digit_count)
def b1(data,mode,line_size,eol):
 raw=cv(data,mode)
 (q_count,quaternary_digit_count,nZ,ternary_digit_count,x_count,
  kK,ent,first,oH,dist,other,total_digit_count)=ed(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=c6(byte,mode).encode("ascii")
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
 pj=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(q_count,quaternary_digit_count,nZ,ternary_digit_count,
  x_count,kK,ent,first,pj,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oH,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def c5(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return b1(data,alphabet_mode,line_size,eol)
def bN(body,mode,line_size,eol,oR):
 if not body:
  return b""if not oR else None
 qK=[];pos=0
 for idx,ln in enumerate(oR):
  sS=body[pos:pos+ln]
  if len(sS)!=ln:
   return None
  pos+=ln;qK.append(sS)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qK:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qK)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=cJ(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=ca(m,mode)
   if mode in dk:
    value=int(digits,4)
   elif mode in bB:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in bF:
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
def fm(seq,line_size=64,alphabet_mode="primary",i3
 ="primary",line_mode="crlf",label_mode="primary",container_mode=
 "primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hT(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n5(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pI=(data_bits+7)//8;data_bytes=dict_bytes+pI
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pI*8-data_bits)).to_bytes(pI,"big")if pI else b""
  else:
   sym=bytes(pI)
  payload=dictionary+sym;byte_pad=pI*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kz=(f"-----begin {member_name}-----")
  kp=(f"-----end {member_name}-----")
 else:
  kz=(f"-----BEGIN {member_name}-----")
  kp=(f"-----END {member_name}-----")
 ky=kz.encode()+eol;ko=kp.encode()+eol
 s5,l9,stats,lines=c5(payload,alphabet_mode,
  line_size,eol)
 (q_count,quaternary_digit_count,oT,ternary_digit_count,x_count,
  octal_digit_count,kF,ke,pj,lw,
  max_line_len,mean_line_len,ny,pF,so,
  total_digit_count)=stats
 pf=len(lines)
 rH=container_mode in("no_header_footer","header_footer_excluded")
 mz=b""if rH else ky
 mA=b""if rH else ko;body=s5+(eol if lines else b"")
 text=mz+body+mA
 split={"header":0 if rH else 8*len(kz),"header_crlf":0 if
  rH else 8*len(eol),"q_chars":8*q_count,"quaternary_digit_chars":8
  *quaternary_digit_count,"backslash_chars":8*oT,
  "ternary_digit_chars":8*ternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*ny,
  "other_body_chars":8*so,"line_crlfs":8*len(eol)*pj,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if rH else 8*
  len(kp),"footer_crlf":0 if rH else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i5=data_bits;kx=total-i5;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rH:
   if not raw.startswith(ky):
    ok=False
   raw=raw[len(ky):]
   if not raw.endswith(ko):
    ok=False
   raw=raw[:len(raw)-len(ko)]if ko else raw
  iF=raw
  if iF!=body:
   ok=False
  i4=bN(iF,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if i4 is None:
   ok=False;i4=b""
  mj=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(i4)!=mj:
   ok=False
  if alphabet_mode=="check":
   if len(i4)<4:
    ok=False;i4=b""
   else:
    body,chk=(i4[:-4],i4[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    i4=body
  if i4!=payload:
   ok=False
  if len(i4)!=data_bytes:
   ok=False
  fork=i4
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gk=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gk-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];l8=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;l8+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,l8))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kx/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kx\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pm=((0,n,"quaternary",data_mode,n,8*len(ky),8*data_bytes
  ,byte_pad,data_bytes),)
 header_vals=(kz,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pf,len(ky),l9,pj,byte_pad,len
  (text),l9,pf,kF,len(ko),len(
  ko),len(text),line_size,data_mode,len(ky),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kz.encode()),tuple(kp.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ky)),("data_bytes",data_bytes),("lines",
  pf),("encoded_chars",l9),("line_breaks",pj),(
  "escape_count",kF),("text_bytes",len(text)),("q_count",q_count
  ),("quaternary_digit_count",quaternary_digit_count),("backslash_count",
  oT),("ternary_digit_count",ternary_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  ke),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",ny),("digit_distribution",
  pF),("other_body_chars",so),("body_chars",l9),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":kx,"preamble":kx,
  "payload":i5,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pm,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pj,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kx,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pj,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pj,"archive_pad_bytes":pj,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pf,l9,pj,l9),
  "trailer_hex":(tuple(ko),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ky),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ky),"main_block":len
  (ky),"file_block":len(ky),"archive_block_bytes":len(
  ky)+len(ko),"dir_offset":len(ky),
  "dir_length":pf,"offsets":(len(ky),),"header_bytes":
  ky,"quaternary_text":text,"escape_chars":kF,
  "quaternary_data":payload,"quaternary_encoded":s5}
fz=("primary","boundary","check","minimal","chrprint")
co=("primary","boundary","check","minimal","chrprint")
bC=("quatesc",)
bQ=("ternesc",)
bP=("descesc","dent")
b8=("binesc",)
cq=("octalesc",)
def eS(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def ee(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def bz(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def bO(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def eU(byte,mode):
 if mode=="minimal":
  return"\\5"+ee(byte)
 if mode=="quatesc":
  return"\\q"+bz(byte)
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
  return"\\5"+eS(byte)
 return"\\5"+eS(byte)
def dq(data,mode):
 return"".join(eU(byte,mode)for byte in data).encode("ascii"
  )
def ef(mode):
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
def c7(m,mode):
 return m.group(1)
def gF(raw,mode):
 i8=mode in co
 fn=mode in bC
 jj=mode in bQ
 iz=mode in bP
 jY=mode in b8;nh=mode in cq
 if i8:
  dist=[0]*5
 elif fn:
  dist=[0]*4
 elif jj:
  dist=[0]*3
 elif iz:
  dist=[0]*10
 elif jY:
  dist=[0]*2
 elif nh:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;five_count=0;senary_digit_count=0;nZ=0
 quaternary_digit_count=0;x_count=0;kK=0;oH=0
 pat=ef(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=c7(m,mode)
   if i8:
    five_count+=token.count(53)
   nZ+=token.count(92);x_count+=token.count(120)
   if i8:
    senary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif fn:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif jj:
    for c in digits:
     dist[c-48]+=1
   elif iz:
    for c in digits:
     dist[c-48]+=1
   elif jY:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif nh:
    kK+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oH+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-five_count-senary_digit_count-nZ-quaternary_digit_count\
  -x_count-kK-oH
 total_digit_count=senary_digit_count+quaternary_digit_count+kK+oH
 return(five_count,senary_digit_count,nZ,quaternary_digit_count,
  x_count,kK,ent,first,oH,tuple(dist),other,
  total_digit_count)
def cK(data,mode,line_size,eol):
 raw=dq(data,mode)
 (five_count,senary_digit_count,nZ,quaternary_digit_count,x_count,
  kK,ent,first,oH,dist,other,total_digit_count)=gF(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=eU(byte,mode).encode("ascii")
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
 pj=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(five_count,senary_digit_count,nZ,quaternary_digit_count,
  x_count,kK,ent,first,pj,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oH,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def eT(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cK(data,alphabet_mode,line_size,eol)
def cw(body,mode,line_size,eol,oR):
 if not body:
  return b""if not oR else None
 qK=[];pos=0
 for idx,ln in enumerate(oR):
  sS=body[pos:pos+ln]
  if len(sS)!=ln:
   return None
  pos+=ln;qK.append(sS)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qK:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qK)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=ef(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=c7(m,mode)
   if mode in fz:
    value=int(digits,5)
   elif mode in bC:
    value=int(digits,4)
   elif mode in bQ:
    value=int(digits,3)
   elif mode=="descesc":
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
def i7(seq,line_size=64,alphabet_mode="primary",i3=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hT(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n5(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pI=(data_bits+7)//8;data_bytes=dict_bytes+pI
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pI*8-data_bits)).to_bytes(pI,"big")if pI else b""
  else:
   sym=bytes(pI)
  payload=dictionary+sym;byte_pad=pI*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kz=(f"-----begin {member_name}-----")
  kp=(f"-----end {member_name}-----")
 else:
  kz=(f"-----BEGIN {member_name}-----")
  kp=(f"-----END {member_name}-----")
 ky=kz.encode()+eol;ko=kp.encode()+eol
 s5,l9,stats,lines=eT(payload,alphabet_mode,
  line_size,eol)
 (five_count,senary_digit_count,oT,quaternary_digit_count,x_count,
  octal_digit_count,kF,ke,pj,lw,
  max_line_len,mean_line_len,ny,pF,so,
  total_digit_count)=stats
 pf=len(lines)
 rH=container_mode in("no_header_footer","header_footer_excluded")
 mz=b""if rH else ky
 mA=b""if rH else ko;body=s5+(eol if lines else b"")
 text=mz+body+mA
 split={"header":0 if rH else 8*len(kz),"header_crlf":0 if
  rH else 8*len(eol),"five_chars":8*five_count,"senary_digit_chars"
  :8*senary_digit_count,"backslash_chars":8*oT,
  "quaternary_digit_chars":8*quaternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*ny,
  "other_body_chars":8*so,"line_crlfs":8*len(eol)*pj,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if rH else 8*
  len(kp),"footer_crlf":0 if rH else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i5=data_bits;kx=total-i5;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rH:
   if not raw.startswith(ky):
    ok=False
   raw=raw[len(ky):]
   if not raw.endswith(ko):
    ok=False
   raw=raw[:len(raw)-len(ko)]if ko else raw
  iF=raw
  if iF!=body:
   ok=False
  i4=cw(iF,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if i4 is None:
   ok=False;i4=b""
  mj=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(i4)!=mj:
   ok=False
  if alphabet_mode=="check":
   if len(i4)<4:
    ok=False;i4=b""
   else:
    body,chk=(i4[:-4],i4[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    i4=body
  if i4!=payload:
   ok=False
  if len(i4)!=data_bytes:
   ok=False
  fork=i4
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gk=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gk-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];l8=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;l8+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,l8))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kx/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kx\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pm=((0,n,"quinary",data_mode,n,8*len(ky),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kz,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pf,len(ky),l9,pj,byte_pad,len
  (text),l9,pf,kF,len(ko),len(
  ko),len(text),line_size,data_mode,len(ky),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kz.encode()),tuple(kp.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ky)),("data_bytes",data_bytes),("lines",
  pf),("encoded_chars",l9),("line_breaks",pj),(
  "escape_count",kF),("text_bytes",len(text)),("five_count",
  five_count),("senary_digit_count",senary_digit_count),(
  "backslash_count",oT),("quaternary_digit_count",
  quaternary_digit_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",ke),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  ny),("digit_distribution",pF),("other_body_chars",
  so),("body_chars",l9),("total_digit_count",
  total_digit_count))
 return{"total":total,"header":kx,"preamble":kx,
  "payload":i5,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pm,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pj,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kx,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pj,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pj,"archive_pad_bytes":pj,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pf,l9,pj,l9),
  "trailer_hex":(tuple(ko),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ky),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ky),"main_block":len
  (ky),"file_block":len(ky),"archive_block_bytes":len(
  ky)+len(ko),"dir_offset":len(ky),
  "dir_length":pf,"offsets":(len(ky),),"header_bytes":
  ky,"quinary_text":text,"escape_chars":kF,
  "quinary_data":payload,"quinary_encoded":s5}
def cd(seq,line_size=64,alphabet_mode="primary",
 i3="primary",line_mode="crlf",label_mode="primary",
 container_mode="primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hT(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,n5(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pI=(data_bits+7)//8;data_bytes=dict_bytes+pI
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pI*8-data_bits)).to_bytes(pI,"big")if pI else b""
  else:
   sym=bytes(pI)
  payload=dictionary+sym;byte_pad=pI*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kz=(f"-----begin {member_name}-----")
  kp=(f"-----end {member_name}-----")
 else:
  kz=(f"-----BEGIN {member_name}-----")
  kp=(f"-----END {member_name}-----")
 ky=kz.encode()+eol;ko=kp.encode()+eol
 s5,l9,stats,lines=bH(payload,
  alphabet_mode,line_size,eol)
 (x_marker_count,henaquadragesary_digit_count,oT,
  quadragesary_digit_count,x_count,octal_digit_count,kF,
  ke,pj,lw,max_line_len,mean_line_len,ny,
  pF,so,total_digit_count)=stats
 pf=len(lines)
 rH=container_mode in("no_header_footer","header_footer_excluded")
 mz=b""if rH else ky
 mA=b""if rH else ko;body=s5+(eol if lines else b"")
 text=mz+body+mA
 split={"header":0 if rH else 8*len(kz),"header_crlf":0 if
  rH else 8*len(eol),"x_marker_chars":8*x_marker_count,
  "henaquadragesary_digit_chars":8*henaquadragesary_digit_count,
  "backslash_chars":8*oT,"quadragesary_digit_chars":8*
  quadragesary_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*ny,"other_body_chars":8*
  so,"line_crlfs":8*len(eol)*pj,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if rH else 8*len(kp),
  "footer_crlf":0 if rH else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 i5=data_bits;kx=total-i5;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rH:
   if not raw.startswith(ky):
    ok=False
   raw=raw[len(ky):]
   if not raw.endswith(ko):
    ok=False
   raw=raw[:len(raw)-len(ko)]if ko else raw
  iF=raw
  if iF!=body:
   ok=False
  i4=bu(iF,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if i4 is None:
   ok=False;i4=b""
  mj=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(i4)!=mj:
   ok=False
  if alphabet_mode=="check":
   if len(i4)<4:
    ok=False;i4=b""
   else:
    body,chk=(i4[:-4],i4[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    i4=body
  if i4!=payload:
   ok=False
  if len(i4)!=data_bytes:
   ok=False
  fork=i4
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gk=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gk-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];l8=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;l8+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,l8))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kx/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kx\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pm=((0,n,"icosididary",data_mode,n,8*len(ky),8*
  data_bytes,byte_pad,data_bytes),)
 header_vals=(kz,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pf,len(ky),l9,pj,byte_pad,len
  (text),l9,pf,kF,len(ko),len(
  ko),len(text),line_size,data_mode,len(ky),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kz.encode()),tuple(kp.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ky)),("data_bytes",data_bytes),("lines",
  pf),("encoded_chars",l9),("line_breaks",pj),(
  "escape_count",kF),("text_bytes",len(text)),("x_marker_count",
  x_marker_count),("henaquadragesary_digit_count",
  henaquadragesary_digit_count),("backslase_count",oT),(
  "quadragesary_digit_count",quadragesary_digit_count),("x_count",x_count
  ),("octal_digit_count",octal_digit_count),("first_escape_pos",
  ke),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",ny),("digit_distribution",
  pF),("other_body_chars",so),("body_chars",l9),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":kx,"preamble":kx,
  "payload":i5,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pm,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pj,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kx,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pj,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pj,"archive_pad_bytes":pj,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pf,l9,pj,l9),
  "trailer_hex":(tuple(ko),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ky),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ky),"main_block":len
  (ky),"file_block":len(ky),"archive_block_bytes":len(
  ky)+len(ko),"dir_offset":len(ky),
  "dir_length":pf,"offsets":(len(ky),),"header_bytes":
  ky,"henaquadragesary_text":text,"escape_chars":kF,
  "henaquadragesary_data":payload,"henaquadragesary_encoded":s5}
def bJ(ids):
 key=tuple(ids)
 if key in fy:
  return fy[key]
 result=a4(list(ids));fy[key]=result
 return result
def a4(ids):
 freq=kq(ids);n,v=len(ids),len(freq);vk=vk_of(freq)
 freqs=list(freq.values());v1,v2=vk.get(1,0),vk.get(2,0)
 h=ey(freq)if n else 0.0;h_bits=h/math.log(2)
 ln_v=math.log(v)if v>1 else 0.0;even=ratio(h,ln_v)
 plugin=(r12(h),r12(h_bits),r12(h/math.log(10)),r12(math.exp(h))if n else
  0.0,r12(even),r12(1-even)if ln_v>0 else 0.0,r12(ln_v-h)if v else 0.0)
 core=cd(ids)
 dj=float(cd(ids,alphabet_mode=
  "quadragesc")["total"])
 b2=float(cd(ids,alphabet_mode=
  "enneatriacontesc")["total"])
 cj=float(cd(ids,alphabet_mode=
  "octatriacontesc")["total"])
 b4=float(cd(ids,alphabet_mode=
  "heptatriacontesc")["total"])
 cg=float(cd(ids,alphabet_mode=
  "hexatriacontesc")["total"])
 b5=float(cd(ids,alphabet_mode=
  "pentatriacontesc")["total"])
 b6=float(cd(ids,alphabet_mode=
  "tetratriacontesc")["total"])
 cD=float(cd(ids,alphabet_mode=
  "tritriacontesc")["total"])
 cP=float(cd(ids,alphabet_mode=
  "dotriacontesc")["total"])
 cz=float(cd(ids,alphabet_mode=
  "hentriacontesc")["total"])
 dX=float(cd(ids,alphabet_mode=
  "triacontesc")["total"])
 de=float(cd(ids,alphabet_mode=
  "enneaicosesc")["total"])
 dR=float(cd(ids,alphabet_mode=
  "octaicosesc")["total"])
 dg=float(cd(ids,alphabet_mode=
  "heptaicosesc")["total"])
 dM=float(cd(ids,alphabet_mode=
  "hexaicosesc")["total"])
 di=float(cd(ids,alphabet_mode=
  "pentaicosesc")["total"])
 cB=float(cd(ids,alphabet_mode=
  "icositetresc")["total"])
 dh=float(cd(ids,alphabet_mode=
  "icositriesc")["total"])
 dN=float(cd(ids,alphabet_mode=
  "icosididesc")["total"])
 dO=float(cd(ids,alphabet_mode=
  "icosihenesc")["total"])
 g5=float(cd(ids,alphabet_mode="icosaesc")[
  "total"])
 dC=float(cd(ids,alphabet_mode=
  "enneaesc")["total"])
 ew=float(cd(ids,alphabet_mode="octaesc"
  )["total"])
 dK=float(cd(ids,alphabet_mode=
  "heptaesc")["total"])
 ep=float(cd(ids,alphabet_mode="hexaesc"
  )["total"])
 dS=float(cd(ids,alphabet_mode=
  "pentaesc")["total"])
 dW=float(cd(ids,alphabet_mode=
  "tetraesc")["total"])
 fp=float(cd(ids,alphabet_mode="triesc")[
  "total"])
 fa=float(cd(ids,alphabet_mode="duoesc")[
  "total"])
 gp=float(cd(ids,alphabet_mode="unesc")[
  "total"])
 iZ=float(cd(ids,alphabet_mode="nonesc")[
  "total"])
 gc=float(cd(ids,alphabet_mode="octesc")[
  "total"])
 fo=float(cd(ids,alphabet_mode="septesc")
  ["total"])
 ja=float(cd(ids,alphabet_mode="senesc")[
  "total"])
 hh=float(i7(ids)["total"])
 ez=float(fm(ids)["total"])
 hr=float(ji(ids)["total"])
 gQ=float(iy(ids)["total"])
 il=float(jX(ids)["total"])
 oI=float(q9(ids)["total"]);kL=float(ng(ids)["total"])
 k1=float(ns(ids)["total"])
 kP=float(nn(ids)["total"]);rg=float(tj(ids)["total"])
 og=float(qO(ids)["total"]);mI=float(oG(ids)["total"])
 nB=float(pP(ids)["total"]);nF=float(pR(ids)["total"])
 nl=float(pp(ids)["total"]);pl=float(rT(ids)["total"])
 rX=float(tM(ids)["total"]);ii=float(jU(ids)["total"])
 pX=float(sA(ids)["total"])
 ib=float(jP(ids)["total"])
 ie=float(jR(ids)["total"])
 ic=float(jQ(ids)["total"])
 ih=float(jT(ids)["total"])
 h9=float(jN(ids)["total"])
 ia=float(jO(ids)["total"])
 ig=float(jS(ids)["total"])
 nJ=float(pW(ids)["total"]);pV=float(sy(ids)["total"])
 pS=float(su(ids)["total"]);oK=float(rb(ids)["total"])
 oJ=float(ra(ids)["total"]);oE=float(q7(ids)["total"])
 pT=float(sv(ids)["total"]);pk=float(rS(ids)["total"])
 p3=float(sC(ids)["total"]);nX=float(qz(ids)["total"])
 oQ=float(rm(ids)["total"]);nY=float(qA(ids)["total"])
 n4=float(qG(ids)["total"]);pu=float(rY(ids)["total"])
 qy=float(sK(ids)["total"]);l7=float(oe(ids)["total"])
 pL=float(sn(ids)["total"])
 jb=float(kZ(ids)["total"])
 p1=float(sB(ids)["total"]);nK=float(p2(ids)["total"])
 mC=float(oF(ids)["total"]);sz=float(ui(ids)["total"])
 j3=float(lS(ids)["total"]);o5=float(rA(ids)["total"])
 fZ=float(gM(ids,0.5)[0])if n else 0.0
 kH=float(mX(ids)["total"])
 mY=float(o3(ids)["total"]);mV=float(o0(ids)["total"])
 oZ=float(rw(ids)["total"]);mW=float(o1(ids)["total"])
 o2=float(ry(ids)["total"])
 je=float(k4(ids)["total"])
 oY=float(rt(ids)["total"]);nL=float(p4(ids)["total"])
 io=float(j2(ids)["total"])
 gR=float(iA(ids)["total"]);b_lz=float(core["total"])
 per_token=ratio(b_lz,n);occ_lengths=core["allocated"];s3=mc(ids)
 pm_c=tH(ids);gol=kt(ids);rans_c=pt(ids);tans_c=pK(ids)
 oP,_,_=iL(freq)
 mJ=float(sum(f*oP[x]for x,f in freq.items()))
 hn=float(sum(f*(0 if f==n else math.ceil(-math.log2(f/n)))for
  f in freq.values()))if n else 0.0
 tk=n*h_bits;_,rv=to(ids);bwt=qF(ids);ppm=rV(ids)
 ctw=qP(ids);rep=gg(ids);dmc=qV(ids)
 mZ=float(o4(ids)["total"])
 i1=[("henaquadragesary",b_lz),("quadragesary",
  dj),("enneatriacontary",b2),(
  "octatriacontary",cj),("heptatriacontary",
  b4),("hexatriacontary",cg),(
  "pentatriacontary",b5),("tetratriacontary",
  b6),("tritriacontary",cD),(
  "dotriacontary",cP),("hentriacontary",
  cz),("triacontary",dX),("enneaicosary"
  ,de),("octaicosary",dR),("heptaicosary",
  dg),("hexaicosary",dM),("pentaicosary",
  di),("icositetradary",cB),(
  "icositridary",dh),("icosididary",dN),(
  "icosihenary",dO),("icosary",g5),(
  "enneadecary",dC),("octodecary",ew),(
  "heptadecary",dK),("hexadecary",ep),(
  "pentadecary",dS),("tetradecary",dW),(
  "tridecary",fp),("duodecary",fa),("undecary",
  gp),("nonary",iZ),("octonary",gc),(
  "septenary",fo),("senary",ja),("quinary",
  hh),("quaternary",ez),("ternary",hr
  ),("decimal",gQ),("binary",il),("hex",oI),(
  "octal",kL),("shell",k1),("regex",kP),("js",
  rg),("css",og),("hent",mI),("uesc",nB),(
  "utf7",nF),("puny",nl),("pct",pl),("qp",rX
  ),("base91",ii),("z85",pX),("base45",ib),(
  "base62",ie),("base58",ic),("base85",ih),
  ("base16",h9),("base32",ia),("base64",ig)
  ,("yenc",nJ),("xxe",pV),("uue",pS),("hqx",
  oK),("hog",oJ),("grp",oE),("wad",pT),("pak"
  ,pk),("zoo",p3),("arc",nX),("lha",oQ),(
  "arj",nY),("cab",n4),("rar",pu),("ar",qy),(
  "cpio",l7),("tar",pL),("7z",jb),("zip",
  p1),("zlib",nK),("gzip",mC),("xz",sz),(
  "bzip2",j3),("lzx",o5),("lznt1",kH),("lzrw",
  mY),("lzjb",mV),("lzf",oZ),("lzma",mW),(
  "lzo",o2),("snappy",je),("lz4",oY),("zstd",
  nL),("brotli",io),("deflate",gR),("lzss",
  mZ),("lzw",float(rz(ids)["total"])),("lz77",mZ),(
  "adaptive_huffman",float(gN(ids))),("elias_delta",float(
  s3["totals"]["delta"])),("elias_gamma",float(s3["totals"][
  "gamma"])),("elias_omega",float(s3["totals"]["omega"])),(
  "package_merge",float(pm_c["total"])),("golomb",float(gol["total"])),(
  "huffman",mJ),("shannon_length",hn),("fixed_length",
  float(n*n5(v))if v>1 else 0.0),("byte_8n",float(8*n)),(
  "arithmetic_ideal",tk),("arithmetic_terminated",tk+2 if n
  else 0.0),("adaptive_arithmetic",fZ),("tans",tans_c[
  "total_bits"]),("rans",rans_c["total_bits"]),("dmc",dmc["total_bits"]),
  ("repair",rep["b_fixed"]),("ctw",ctw["total_bits"]),("ppm",ppm[
  "total_bits"]),("bwt_mtf",bwt["b_mtf"]),("lz78",rv)]
 j6=tuple((label,r12(other),r12(b_lz-other),r12(ratio(b_lz,other
  )),r12(other-b_lz),r12(ratio(other,b_lz)))for label,other in
  i1)
 elems=core["elements"];counts=core["counts"];oV=counts.get("literal",0)
 rep_n=0;mk=0;t5=oV;iT=core["archive_blocks"]
 gn=core["extra_n"];sP=core["chunks"]
 def pH(vals):
  return(r12(tw(vals)),r12(pa(vals)),min(vals)if vals else 0,
   max(vals)if vals else 0,r12(tI(vals)))
 def ol(vals):
  cnts=Counter(vals)
  return tuple((x,cnts[x],r12(ratio(cnts[x],len(vals))))for x in sorted(
   cnts))
 def l0(pairs):
  tot=sum(c for _lab,c in pairs)
  return tuple((lab,c,r12(ratio(c,tot)))for lab,c in pairs)
 lit_freq=core["lit_freq"];ro=[(x,lit_freq.get(x,0))for x in core["distinct"]]
 tm=sorted(ro,key=lambda r:(-r[1],repr(r[0])))[:10]
 mR=sorted(ro,key=lambda r:(r[1],repr(r[0])))[:10]
 width_v=n5(v)if v>1 else 0;header=core["header"];payload=core["payload"]
 split=core["split"]
 nu=tuple((label,bits,r12(ratio(bits,b_lz)))for label,bits in((
  "header",split["header"]),("header_crlf",split["header_crlf"]),(
  "x_marker_chars",split["x_marker_chars"]),(
  "henaquadragesary_digit_chars",split["henaquadragesary_digit_chars"]),(
  "backslash_chars",split["backslash_chars"]),("quadragesary_digit_chars"
  ,split["quadragesary_digit_chars"]),("x_chars",split["x_chars"]),(
  "octal_digit_chars",split["octal_digit_chars"]),("hex_digit_chars",
  split["hex_digit_chars"]),("other_body_chars",split["other_body_chars"]
  ),("line_crlfs",split["line_crlfs"]),("final_crlf",split["final_crlf"])
  ,("footer",split["footer"]),("footer_crlf",split["footer_crlf"]),))
 tY=tuple((label,r12(other),r12(other-b_lz),r12(ratio(other,b_lz)))
  for label,other in(("fixed_length",float(n*width_v)),("stored",float(8+
  8*n)),("byte_8n",float(8*n))))
 ml_vals=core["ml_vals"];of_vals=core["of_vals"];j4=[e[6]for e in elems]
 hg=(core["total"],r12(per_token),r12(ratio(payload,n)),r12(
  per_token-h_bits),r12(ratio(per_token,h_bits)),r12(ratio(h_bits,
  per_token)),r12(b_lz-tk),header,payload,r12(ratio(header,b_lz)),
  r12(ratio(payload,b_lz)),t5,oV,rep_n,mk,sP,
  iT,gn,n,r12(ratio(t5,n)),r12(ratio(n,n)),r12
  (ratio(rep_n+mk,t5)),pH(ml_vals),pH(of_vals)
  ,pH(j4),ol(ml_vals),ol(of_vals),ol
  (core["rep_slots"]),ol([e[2]for e in elems]),nu,(core[
  "wlit"],core["chunk_size"],core["window"]),(sP,iT,
  gn),(t5,sP,n),tuple(tm),tuple(mR),(
  core["decode_ok"],core["covered"],core["consumed"],core["trailing"]),
  tY,l0((("ml_2",sum(1 for x in ml_vals if x==2)),("ml_3",
  sum(1 for x in ml_vals if x==3)),("ml_4_6",sum(1 for x in ml_vals if 4
  <=x<=6)),("ml_7_12",sum(1 for x in ml_vals if 7<=x<=12)),("ml_13_32",
  sum(1 for x in ml_vals if 13<=x<=32)),("ml_33_plus",sum(1 for x in
  ml_vals if x>=33)))),l0((("of_1",sum(1 for x in of_vals if x==1
  )),("of_2",sum(1 for x in of_vals if x==2)),("of_3_4",sum(1 for x in
  of_vals if 3<=x<=4)),("of_5_8",sum(1 for x in of_vals if 5<=x<=8)),(
  "of_9_32",sum(1 for x in of_vals if 9<=x<=32)),("of_33_plus",sum(1 for
  x in of_vals if x>=33)))),tuple((lab,c,r12(ratio(c,tot)))for lab,c,tot
  in(("entry",sP,sP),("header_block",iT,sP),(
  "extra_block",gn,sP),("token",t5,t5),(
  "literal",oV,t5),("rep_match",rep_n,t5),(
  "explicit_match",mk,t5),("match",rep_n+mk,t5)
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
 k7=(list(elems[:10]),list(elems[max(0,len(elems)-10):]))
 ks=sorted({k for k in(1,2,4,8,16,32,64,128,256)if k<=n}|({n}if n else
  set()))
 kN,prev=[],None
 for k in ks:
  pc=cd(ids[:k]);pay_k=pc["total"];elem_k=len(pc["elements"])
  vals=(float(pay_k),ratio(pay_k,k),ratio(pay_k,k))
  if prev is None:
   sY=(0.0,)*6
  else:
   sY=(r12(vals[0]-prev[0]),r12(ratio(vals[0],prev[0])),r12(vals[1]-
    prev[1]),r12(ratio(vals[1],prev[1])),r12(vals[2]-prev[2]),r12(ratio(
    vals[2],prev[2])))
  kN.append((k,elem_k,pay_k,r12(vals[1]),r12(vals[2]))+sY);prev=vals
 b3=(hg,j6,k7,tuple(
  kN))
 primary=per_token
 def k8(label,seq=None,**kw):
  if seq is None:
   seq=ids
  seq=list(seq);c=cd(seq,**kw);bpt=ratio(c["total"],len(seq))
  return(label,c["total"],r12(bpt),c["header"],c["payload"],len(c[
   "elements"]),c["counts"].get("rep_match",0)+c["counts"].get(
   "explicit_match",0),c["counts"].get("uncompressed_chunk",0),r12(bpt-
   per_token),r12(ratio(bpt,per_token)),c["decode_ok"])
 hapax={x for x,f in freq.items()if f==1};dis={x for x,f in freq.items()if f<2}
 def lT(cap_k):
  seen=Counter();out=[]
  for x in ids:
   seen[x]+=1;out.append(x if seen[x]<=cap_k else"__overflow__")
  return out
 jk=[k8("line_76",line_size=76),k8("line_72",
  line_size=72),k8("no_wrapping",line_size=0),k8(
  "escape_boundary_60",alphabet_mode="boundary",line_size=60),k8
  ("minimal_henaquadragesary",alphabet_mode="minimal"),k8(
  "quadragesary_escape",alphabet_mode="quadragesc"),k8(
  "enneatriacontary_escape",alphabet_mode="enneatriacontesc"),k8
  ("octatriacontary_escape",alphabet_mode="octatriacontesc"),k8(
  "heptatriacontary_escape",alphabet_mode="heptatriacontesc"),k8
  ("hexatriacontary_escape",alphabet_mode="hexatriacontesc"),k8(
  "pentatriacontary_escape",alphabet_mode="pentatriacontesc"),k8
  ("tetratriacontary_escape",alphabet_mode="tetratriacontesc"),
  k8("tritriacontary_escape",alphabet_mode="tritriacontesc"),
  k8("dotriacontary_escape",alphabet_mode="dotriacontesc"),
  k8("hentriacontary_escape",alphabet_mode="hentriacontesc"),
  k8("triacontary_escape",alphabet_mode="triacontesc"),
  k8("enneaicosary_escape",alphabet_mode="enneaicosesc"),
  k8("octaicosary_escape",alphabet_mode="octaicosesc"),
  k8("heptaicosary_escape",alphabet_mode="heptaicosesc"),
  k8("hexaicosary_escape",alphabet_mode="hexaicosesc"),
  k8("pentaicosary_escape",alphabet_mode="pentaicosesc"),
  k8("icositetradary_escape",alphabet_mode="icositetresc"),
  k8("icositridary_escape",alphabet_mode="icositriesc"),
  k8("icosididary_escape",alphabet_mode="icosididesc"),
  k8("icosihenary_escape",alphabet_mode="icosihenesc"),
  k8("icosary_escape",alphabet_mode="icosaesc"),k8(
  "enneadecary_escape",alphabet_mode="enneaesc"),k8(
  "octodecary_escape",alphabet_mode="octaesc"),k8(
  "heptadecary_escape",alphabet_mode="heptaesc"),k8(
  "hexadecary_escape",alphabet_mode="hexaesc"),k8(
  "pentadecary_escape",alphabet_mode="pentaesc"),k8(
  "tetradecary_escape",alphabet_mode="tetraesc"),k8(
  "tridecary_escape",alphabet_mode="triesc"),k8(
  "duodecary_escape",alphabet_mode="duoesc"),k8(
  "undecary_escape",alphabet_mode="unesc"),k8("nonary_escape",
  alphabet_mode="nonesc"),k8("octonary_escape",alphabet_mode=
  "octesc"),k8("septenary_escape",alphabet_mode="septesc"),
  k8("senary_escape",alphabet_mode="senesc"),k8(
  "quinary_escape",alphabet_mode="quinesc"),k8(
  "quaternary_escape",alphabet_mode="quatesc"),k8(
  "ternary_escape",alphabet_mode="ternesc"),k8("decimal_escape",
  alphabet_mode="descesc"),k8("decimal_entity",alphabet_mode=
  "dent"),k8("binary_escape",alphabet_mode="binesc"),k8
  ("hex_escape",alphabet_mode="hexesc"),k8("octal_escape",
  alphabet_mode="octalesc"),k8("shell_escape",alphabet_mode=
  "shellesc"),k8("regex_escape",alphabet_mode="regexesc"),
  k8("js_escape",alphabet_mode="jsesc"),k8("css_escape"
  ,alphabet_mode="cssesc"),k8("html_entity",alphabet_mode="hent"
  ),k8("chr_printable",alphabet_mode="chrprint"),k8(
  "checksum_double_sha256",alphabet_mode="check"),k8("lf",
  line_mode="lf"),k8("longer_label",label_mode="longer"),
  k8("no_header_footer",container_mode="no_header_footer"),
  k8("header_footer_excluded",container_mode=
  "header_footer_excluded"),k8("crlfs_excluded",container_mode=
  "crlfs_excluded"),k8("container_excluded",container_mode=
  "data_only"),k8("data_8bit",data_mode="byte8"),k8(
  "data_utf8_newline",data_mode="utf8"),k8("data_dictionary",
  data_mode="dictionary"),k8("reversed",list(reversed(ids))),
  k8("hapax_merged",["__hapax__"if x in hapax else x for x in
  ids]),k8("hapax_removed",[x for x in ids if x not in hapax]),
  k8("dis_merged",["__dis__"if x in dis else x for x in ids])]
 for cap_k in(2,3,5):
  jk.append(k8(f"cap_{cap_k}_overflow",lT(
   cap_k)))
 half=n//2
 tD=[k8("first_half",ids[:half]),k8("second_half",
  ids[half:]),k8("even_positions",ids[1::2]),k8(
  "odd_positions",ids[0::2])]
 if hapax:
  oo=hT(hapax)[0];qW=[x for x in ids if x!=oo]
 else:
  qW=list(ids)
 s0=[]
 for x in ids:
  s0.append(x)
  if x in hapax:
   s0.append(x)
 kX=[k8("drop_one_hapax_type",qW),k8(
  "duplicate_hapax",s0)]
 variants=(tuple(jk),tuple(tD),tuple(kX))
 sgt=t0(freq)if n else{"h":0.0,"p0":0.0}
 sg=(sgt["h"]-sgt["p0"]*math.log(sgt["p0"]/v1)if sgt["p0"]>0 and v1
  >0 else sgt["h"])
 sb_h=np(freq)[0];katz_h=iN(freq)[0];jm_h=mf(jm_qs(freqs))
 kn_h,mkn_h,_=mO(freq);wb_h,pU,_=nH(freq)
 s7,r7,sd_b=e5(ids);huff_l=ratio(mJ,n)
 pC=ratio(hn,n);ta=float(n5(v))if v>1 else 0.0
 jI=(gM(ids,0.5)[0]/n if n else 0.0);lz_pt=ratio(rv,n)
 lz_c=len(mU(ids)["phrases"]);tq=lz_c*math.log2(n)/n if n>1 else 0.0
 ln2=math.log(2);ppm_pt=ratio(ppm["total_bits"],n)
 tJ=ratio(sum(ppm["escape_counts"].values()),n)
 s7=[("henaquadragesary",ratio(b_lz,n)*ln2),("quadragesary",ratio(
  dj,n)*ln2),("enneatriacontary",ratio(
  b2,n)*ln2),("octatriacontary",ratio(
  cj,n)*ln2),("heptatriacontary",ratio(
  b4,n)*ln2),("hexatriacontary",ratio(
  cg,n)*ln2),("pentatriacontary",ratio(
  b5,n)*ln2),("tetratriacontary",ratio(
  b6,n)*ln2),("tritriacontary",ratio(
  cD,n)*ln2),("dotriacontary",ratio(cP
  ,n)*ln2),("hentriacontary",ratio(cz,n)*ln2),(
  "triacontary",ratio(dX,n)*ln2),("enneaicosary",ratio(
  de,n)*ln2),("octaicosary",ratio(dR,n)*
  ln2),("heptaicosary",ratio(dg,n)*ln2),("hexaicosary",
  ratio(dM,n)*ln2),("pentaicosary",ratio(
  di,n)*ln2),("icositetradary",ratio(cB
  ,n)*ln2),("icositridary",ratio(dh,n)*ln2),(
  "icosididary",ratio(dN,n)*ln2),("icosihenary",ratio(
  dO,n)*ln2),("icosary",ratio(g5,n)*ln2),(
  "enneadecary",ratio(dC,n)*ln2),("octodecary",ratio(
  ew,n)*ln2),("heptadecary",ratio(dK,n)*ln2)
  ,("hexadecary",ratio(ep,n)*ln2),("pentadecary",ratio(
  dS,n)*ln2),("tetradecary",ratio(dW,n)*ln2
  ),("tridecary",ratio(fp,n)*ln2),("duodecary",ratio(
  fa,n)*ln2),("undecary",ratio(gp,n)*ln2),(
  "nonary",ratio(iZ,n)*ln2),("octonary",ratio(gc,n)
  *ln2),("septenary",ratio(fo,n)*ln2),("senary",ratio(
  ja,n)*ln2),("quinary",ratio(hh,n)*ln2),(
  "quaternary",ratio(ez,n)*ln2),("ternary",ratio(
  hr,n)*ln2),("decimal",ratio(gQ,n)*ln2),("binary",
  ratio(il,n)*ln2),("hex",ratio(oI,n)*ln2),("octal",
  ratio(kL,n)*ln2),("shell",ratio(k1,n)*ln2),("regex",
  ratio(kP,n)*ln2),("js",ratio(rg,n)*ln2),("css",ratio(
  og,n)*ln2),("hent",ratio(mI,n)*ln2),("uesc",ratio(
  nB,n)*ln2),("utf7",ratio(nF,n)*ln2),("puny",ratio(
  nl,n)*ln2),("pct",ratio(pl,n)*ln2),("qp",ratio(rX,
  n)*ln2),("base91",ratio(ii,n)*ln2),("z85",ratio(pX,n)*
  ln2),("base45",ratio(ib,n)*ln2),("base62",ratio(ie,
  n)*ln2),("base58",ratio(ic,n)*ln2),("base85",ratio(
  ih,n)*ln2),("base16",ratio(h9,n)*ln2),("base32",
  ratio(ia,n)*ln2),("base64",ratio(ig,n)*ln2),("yenc"
  ,ratio(nJ,n)*ln2),("xxe",ratio(pV,n)*ln2),("uue",ratio(
  pS,n)*ln2),("hqx",ratio(oK,n)*ln2),("hog",ratio(oJ
  ,n)*ln2),("grp",ratio(oE,n)*ln2),("wad",ratio(pT,n)*ln2),
  ("pak",ratio(pk,n)*ln2),("zoo",ratio(p3,n)*ln2),("arc",
  ratio(nX,n)*ln2),("lha",ratio(oQ,n)*ln2),("arj",ratio(
  nY,n)*ln2),("cab",ratio(n4,n)*ln2),("rar",ratio(pu
  ,n)*ln2),("ar",ratio(qy,n)*ln2),("cpio",ratio(l7,n)*ln2),
  ("tar",ratio(pL,n)*ln2),("7z",ratio(jb,n)*ln2),("zip",
  ratio(p1,n)*ln2),("zlib",ratio(nK,n)*ln2),("gzip",ratio(
  mC,n)*ln2),("xz",ratio(sz,n)*ln2),("bzip2",ratio(
  j3,n)*ln2),("lzx",ratio(o5,n)*ln2),("lznt1",ratio(
  kH,n)*ln2),("lzrw",ratio(mY,n)*ln2),("lzjb",ratio(
  mV,n)*ln2),("lzf",ratio(oZ,n)*ln2),("lzma",ratio(
  mW,n)*ln2),("lzo",ratio(o2,n)*ln2),("snappy",ratio(
  je,n)*ln2),("lz4",ratio(oY,n)*ln2),("zstd",ratio(
  nL,n)*ln2),("brotli",ratio(io,n)*ln2),("deflate",
  ratio(gR,n)*ln2),("lzss",ratio(mZ,n)*ln2),("lzw",
  ratio(rz(ids)["total"],n)*ln2),("lz77",ratio(mZ,n)*ln2),(
  "adaptive_huffman",ratio(gN(ids),n)*ln2),("elias_delta",
  ratio(s3["totals"]["delta"],n)*ln2),("elias_gamma",ratio(s3[
  "totals"]["gamma"],n)*ln2),("elias_omega",ratio(s3["totals"][
  "omega"],n)*ln2),("package_merge",ratio(pm_c["total"],n)*ln2),(
  "package_merge_l",10.0 if n else 0.0),("golomb",ratio(gol["total"],n)*
  ln2),("golomb_m",float(gol["m"])if n else 0.0),("tans",ratio(tans_c[
  "total_bits"],n)*ln2),("tans_e",float(tans_c["e"])if n else 0.0),(
  "rans",ratio(rans_c["total_bits"],n)*ln2),("rans_e",float(rans_c["e"])
  if n else 0.0),("dmc",ratio(dmc["total_bits"],n)*ln2),("dmc_states",
  float(len(dmc["states"]))if n else 0.0),("repair",rep["per_token"]*ln2)
  ,("repair_g_over_n",rep["g_over_n"]),("ctw",ratio(ctw["total_bits"],n)*
  ln2),("ppm",ppm_pt*ln2),("ppm_escapes_per_token",tJ),("bwt_mtf",
  bwt["per_token"]*ln2),("bwt_run_count_share",ratio(bwt["run_count"],bwt
  ["m"])),("lz78",lz_pt*ln2),("lz78_normalized_complexity",tq),(
  "huffman",huff_l*ln2),("shannon_length",pC*ln2),("fixed_length",
  ta*ln2),("arithmetic_ideal",h_bits*ln2),("arithmetic_terminated",
  ratio(tk+2,n)*ln2 if n else 0.0),("adaptive_arithmetic_alpha_0p5",
  jI*ln2),("simple_good_turing",sgt["h"]),(
  "simple_good_turing_full",sg),("stupid_backoff",sb_h),(
  "katz_backoff",katz_h),("jelinek_mercer",jm_h),("kneser_ney",kn_h),(
  "modified_kneser_ney",mkn_h),("witten_bell",wb_h),("witten_bell_full",
  pU),("perks",iB(freqs,ratio(1,v))[0]),("laplace",
  iB(freqs,1.0)[0]),("jeffreys",iB(freqs,0.5)[0]),(
  "wolpert_wolf",iB(freqs,1/math.sqrt(n)if n else 0.0)[0]),(
  "nsb",tB(freqs)["primary"])]+s7
 nm={"package_merge_l","golomb_m","tans_e","rans_e","simpson",
  "gini_simpson","berger_parker","lz78_normalized_complexity",
  "bwt_run_count_share","ppm_escapes_per_token","repair_g_over_n",
  "dmc_states"}
 tZ=sd_b/ln2;entropy_comp=[]
 for label,val in s7:
  val_b=val if label in nm else val/ln2
  entropy_comp.append((label,r12(val_b),r12(val_b-h_bits),r12(ratio(val_b
   ,h_bits)),r12(val_b-per_token),r12(ratio(val_b,per_token)),r12(ratio(
   val_b-h_bits,tZ)),r12(ratio(val_b-per_token,tZ))))
 exp_h=math.exp(h)if n else 0.0;two_lz=2.0**min(per_token,1000.0)if n else 0.0
 richness_comp=[(label,r12(val),r12(val-exp_h),r12(ratio(val,exp_h)),r12(
  val-two_lz),r12(ratio(val,two_lz)))for label,val in r7]
 shares=(r12(ratio(v1,v)),r12(ratio(v2,v)),r12(ratio(v-v1,v)),r12(ratio(
  v1,n)),r12(ratio(2*v2,n)))
 first_pos={}
 for _i,_x in enumerate(ids,1):
  first_pos.setdefault(_x,_i)
 spectrum=[];qQ=oh=sV=cum_lz=0.0
 for k in range(1,11):
  group=[x for x in freq if freq[x]==k];count=len(group);qQ+=ratio(count,v)
  oh+=ratio(k*count,n)
  oC=(count*(k/n)*(-math.log(k/n))/h if n and h>0 else 0.0);sV+=oC
  idx=[i for i,x in enumerate(ids)if freq[x]==k]
  ru=ratio(sum(occ_lengths[i]for i in idx),b_lz);cum_lz+=ru
  spectrum.append((k,count,r12(ratio(count,v)),r12(ratio(k*count,n)),r12(
   qQ),r12(oh),r12(oC),r12(sV),r12(ru),r12
   (cum_lz),r12(tw([occ_lengths[i]for i in idx])),r12(tw([
   first_pos[x]for x in group]))))
 gt=[x for x in freq if freq[x]>10]
 gt_ent=sum((freq[x]/n)*(-math.log(freq[x]/n))/h for x in gt)if n and h>0 else 0.0
 gt_idx=[i for i,x in enumerate(ids)if freq[x]>10]
 gt_lz=ratio(sum(occ_lengths[i]for i in gt_idx),b_lz)
 spectrum.append(("gt10",len(gt),r12(ratio(len(gt),v)),r12(ratio(sum(freq
  [x]for x in gt),n)),r12(ratio(v,v)),r12(ratio(n,n)),r12(gt_ent),r12(
  sV+gt_ent),r12(gt_lz),r12(cum_lz+gt_lz),r12(tw([occ_lengths[i
  ]for i in gt_idx])),r12(tw([first_pos[x]for x in gt]))))
 od=(h_bits,per_token)
 iC=hT(x for x,f in freq.items()if f>=3);per_id=[]
 tO,tN={},{}
 for ident in iC:
  f=freq[ident];p=ratio(f,n);pA= -math.log2(p)if p>0 else 0.0
  term= -p*math.log(p)if p>0 else 0.0;tE=list(ids);tE.remove(ident)
  sr=[x for x in ids if x!=ident]
  def leave(seq):
   se=kq(seq)
   hb=(ey(se)/math.log(2)if seq else 0.0)
   vals=(hb,ratio(cd(seq)["total"],len(seq)))
   out=[r12(x)for x in vals]
   for val,base in zip(vals,od):
    out.append(r12(val-base));out.append(r12(ratio(val,base)))
   return tuple(out),vals
  occ,rM=leave(tE);typ,sq=leave(sr)
  tO[ident]=sq[1]-od[1];tN[ident]=rM[1]-od[1]
  lN=sum(occ_lengths[i]for i,x in enumerate(ids)if x==ident)
  per_id.append((ident,f,r12(p),r12(pA),r12(term),r12(ratio(term,h
   )),core["covering_counts"].get(ident,0),core["covered_counts"].get(
   ident,0),r12(lN),r12(ratio(lN,b_lz)))+occ+typ)
 if iC:
  n0=[lambda d:d< -0.1,lambda d:-0.1<=d< -0.01,lambda d:-0.01<=d<0
   ,lambda d:0<=d<0.01,lambda d:0.01<=d<0.1,lambda d:d>=0.1]
  sL=[hT(x for x in iC if test(tO[x]))for
   test in n0]
  os=sorted(iC,key=lambda x:(-freq[x],repr(x)))
  qX=sorted(iC,key=lambda x:(freq[x],repr(x)))
  def entry(x):
   p=ratio(freq[x],n)
   return(x,freq[x],r12(-math.log2(p))if p>0 else 0.0,r12(sum(occ_lengths
    [i]for i,y in enumerate(ids)if y==x)),r12(tO[x]),r12(tN[x])
    )
  eligible=(len(iC),stats4([tO[x]for x in iC]),
   stats4([tN[x]for x in iC]),[(len(bd),bd)for bd in
   sL],[entry(x)for x in os[:10]],[entry(x)for x in qX[
   :10]],per_id)
 else:
  eligible=(0,(0.0,)*4,(0.0,)*4,[(0,[])]*6,[],[],[])
 if n and v:
  vals=list(freq.values())
  summary=[r12(v/n),r12(n/v),r12(pa(vals)),r12(tI(vals))]
  bands={"above_mean":hT(x for x,f in freq.items()if f*v>n),
   "at_mean":hT(x for x,f in freq.items()if f*v==n),
   "below_mean":hT(x for x,f in freq.items()if f*v<n)}
 else:
  summary=[0.0,0.0,0.0,0.0];bands={"above_mean":[],"at_mean":[],"below_mean":[]}
 return{"plugin":plugin,"henaquadragesary":b3,
  "primary":r12(primary),"variants":variants,"entropy_comp":entropy_comp,
  "richness_comp":richness_comp,"shares":shares,"spectrum":spectrum,
  "eligible":eligible,"summary":summary,"bands":bands}
def nA(ids):
 freq=kq(ids);n=len(ids)
 if not n:
  return[0.0,0.0,0.0]
 desc=sorted(freq.values(),reverse=True)
 return[r12(sum(desc[:min(k,len(desc))])/n)for k in(1,5,10)]
def om():
 return[p.read_text(errors="replace")for p in sorted(REPO.rglob("*.md"))]
def ka():
 out=[]
 for text in om():
  out+=re.findall(r"analyze_results identifier-henaquadragesary-escape",
   text,flags=re.IGNORECASE)
 return out
def e9():
 return sum(len(re.findall(r"identifier-henaquadragesary-escape",t,flags=
  re.IGNORECASE))for t in om())
def test_analyze_results_identifier_henaquadragesary_escape_total():
 ids=dQ();assert len(ids)==EXPECTED_TOTAL
 assert len(set(ids))==EXPECTED_DISTINCT
def test_analyze_results_identifier_henaquadragesary_escape_maximum():
 ids=dQ()
 assert max(kq(ids).values())==EXPECTED_MAX_FREQUENCY
 assert h8(ids,EXPECTED_MAX_FREQUENCY)==EXPECTED_MAX_SORTED
def test_analyze_results_identifier_henaquadragesary_escape_minimum():
 ids=dQ()
 assert min(kq(ids).values())==EXPECTED_MIN_FREQUENCY
 assert h8(ids,EXPECTED_MIN_FREQUENCY)==EXPECTED_MIN_SORTED
def test_analyze_results_identifier_henaquadragesary_escape_plugin():
 tL=bJ(dQ())
 assert tL["plugin"]==EXPECTED_PLUGIN;h=EXPECTED_PLUGIN[0]
 assert abs(EXPECTED_PLUGIN[1]-h/math.log(2))<1e-9
 assert abs(EXPECTED_PLUGIN[3]-math.exp(h))<1e-9
def test_analyze_results_identifier_henaquadragesary_escape_primary():
 tL=bJ(dQ())
 assert tL["henaquadragesary"]==EXPECTED_HENAQUADRAGESARY
 assert tL["primary"]==EXPECTED_PRIMARY;prim=EXPECTED_HENAQUADRAGESARY[0]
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
  "henaquadragesary_digit_chars","backslash_chars",
  "quadragesary_digit_chars","x_chars","octal_digit_chars",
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
 assert sum(prim[42][22][17][1])==2*prim[42][23];assert len(prim[42][22][17][1])==41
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
 assert prim[42][39]==(0,11,0);assert len(EXPECTED_HENAQUADRAGESARY[1])==120
 assert EXPECTED_HENAQUADRAGESARY[1][0][0]=="henaquadragesary"
 assert EXPECTED_HENAQUADRAGESARY[1][1][0]=="quadragesary"
 assert EXPECTED_HENAQUADRAGESARY[1][2][0]=="enneatriacontary"
 assert EXPECTED_HENAQUADRAGESARY[1][3][0]=="octatriacontary"
 assert EXPECTED_HENAQUADRAGESARY[1][4][0]=="heptatriacontary"
 assert EXPECTED_HENAQUADRAGESARY[1][5][0]=="hexatriacontary"
 assert EXPECTED_HENAQUADRAGESARY[1][6][0]=="pentatriacontary"
 assert EXPECTED_HENAQUADRAGESARY[1][7][0]=="tetratriacontary"
 assert EXPECTED_HENAQUADRAGESARY[1][8][0]=="tritriacontary"
 assert EXPECTED_HENAQUADRAGESARY[1][9][0]=="dotriacontary"
 assert EXPECTED_HENAQUADRAGESARY[1][10][0]=="hentriacontary"
 assert EXPECTED_HENAQUADRAGESARY[1][11][0]=="triacontary"
 assert EXPECTED_HENAQUADRAGESARY[1][12][0]=="enneaicosary"
 assert EXPECTED_HENAQUADRAGESARY[1][13][0]=="octaicosary"
 assert EXPECTED_HENAQUADRAGESARY[1][14][0]=="heptaicosary"
 assert EXPECTED_HENAQUADRAGESARY[1][15][0]=="hexaicosary"
 assert EXPECTED_HENAQUADRAGESARY[1][16][0]=="pentaicosary"
 assert EXPECTED_HENAQUADRAGESARY[1][17][0]=="icositetradary"
 assert EXPECTED_HENAQUADRAGESARY[1][18][0]=="icositridary"
 assert EXPECTED_HENAQUADRAGESARY[1][19][0]=="icosididary"
 assert EXPECTED_HENAQUADRAGESARY[1][20][0]=="icosihenary"
 assert EXPECTED_HENAQUADRAGESARY[1][21][0]=="icosary"
 assert EXPECTED_HENAQUADRAGESARY[1][22][0]=="enneadecary"
 assert EXPECTED_HENAQUADRAGESARY[1][23][0]=="octodecary"
 assert EXPECTED_HENAQUADRAGESARY[1][24][0]=="heptadecary"
 assert EXPECTED_HENAQUADRAGESARY[1][25][0]=="hexadecary"
 assert EXPECTED_HENAQUADRAGESARY[1][26][0]=="pentadecary"
 assert EXPECTED_HENAQUADRAGESARY[1][27][0]=="tetradecary"
 assert EXPECTED_HENAQUADRAGESARY[1][28][0]=="tridecary"
 assert EXPECTED_HENAQUADRAGESARY[1][29][0]=="duodecary"
 assert EXPECTED_HENAQUADRAGESARY[1][30][0]=="undecary"
 assert EXPECTED_HENAQUADRAGESARY[1][31][0]=="nonary"
 assert EXPECTED_HENAQUADRAGESARY[1][32][0]=="octonary"
 assert EXPECTED_HENAQUADRAGESARY[1][33][0]=="septenary"
 assert EXPECTED_HENAQUADRAGESARY[1][34][0]=="senary"
 assert EXPECTED_HENAQUADRAGESARY[1][35][0]=="quinary"
 assert EXPECTED_HENAQUADRAGESARY[1][36][0]=="quaternary"
 assert EXPECTED_HENAQUADRAGESARY[1][37][0]=="ternary"
 assert EXPECTED_HENAQUADRAGESARY[1][38][0]=="decimal"
 assert EXPECTED_HENAQUADRAGESARY[1][39][0]=="binary"
 assert EXPECTED_HENAQUADRAGESARY[1][40][0]=="hex"
 assert EXPECTED_HENAQUADRAGESARY[1][41][0]=="octal"
 assert EXPECTED_HENAQUADRAGESARY[1][42][0]=="shell"
 assert EXPECTED_HENAQUADRAGESARY[1][43][0]=="regex"
 assert EXPECTED_HENAQUADRAGESARY[1][44][0]=="js"
 assert EXPECTED_HENAQUADRAGESARY[1][45][0]=="css"
 assert EXPECTED_HENAQUADRAGESARY[1][46][0]=="hent"
 assert EXPECTED_HENAQUADRAGESARY[1][47][0]=="uesc"
 assert EXPECTED_HENAQUADRAGESARY[1][48][0]=="utf7"
 assert EXPECTED_HENAQUADRAGESARY[1][49][0]=="puny"
 assert EXPECTED_HENAQUADRAGESARY[1][50][0]=="pct"
 assert EXPECTED_HENAQUADRAGESARY[1][51][0]=="qp"
 assert EXPECTED_HENAQUADRAGESARY[1][52][0]=="base91"
 assert EXPECTED_HENAQUADRAGESARY[1][53][0]=="z85"
 assert EXPECTED_HENAQUADRAGESARY[1][54][0]=="base45"
 assert EXPECTED_HENAQUADRAGESARY[1][55][0]=="base62"
 assert EXPECTED_HENAQUADRAGESARY[1][56][0]=="base58"
 assert EXPECTED_HENAQUADRAGESARY[1][57][0]=="base85"
 assert EXPECTED_HENAQUADRAGESARY[1][58][0]=="base16"
 assert EXPECTED_HENAQUADRAGESARY[1][59][0]=="base32"
 assert EXPECTED_HENAQUADRAGESARY[1][60][0]=="base64"
 assert EXPECTED_HENAQUADRAGESARY[1][61][0]=="yenc"
 assert EXPECTED_HENAQUADRAGESARY[1][62][0]=="xxe"
 assert EXPECTED_HENAQUADRAGESARY[1][63][0]=="uue"
 assert EXPECTED_HENAQUADRAGESARY[1][64][0]=="hqx"
 assert EXPECTED_HENAQUADRAGESARY[1][65][0]=="hog"
 assert EXPECTED_HENAQUADRAGESARY[1][66][0]=="grp"
 assert EXPECTED_HENAQUADRAGESARY[1][67][0]=="wad"
 assert EXPECTED_HENAQUADRAGESARY[1][68][0]=="pak"
 assert EXPECTED_HENAQUADRAGESARY[1][69][0]=="zoo"
 assert EXPECTED_HENAQUADRAGESARY[1][70][0]=="arc"
 assert EXPECTED_HENAQUADRAGESARY[1][71][0]=="lha"
 assert EXPECTED_HENAQUADRAGESARY[1][72][0]=="arj"
 assert EXPECTED_HENAQUADRAGESARY[1][73][0]=="cab"
 assert EXPECTED_HENAQUADRAGESARY[1][74][0]=="rar"
 assert EXPECTED_HENAQUADRAGESARY[1][75][0]=="ar"
 assert EXPECTED_HENAQUADRAGESARY[1][76][0]=="cpio"
 assert EXPECTED_HENAQUADRAGESARY[1][77][0]=="tar"
 assert EXPECTED_HENAQUADRAGESARY[1][78][0]=="7z"
 assert EXPECTED_HENAQUADRAGESARY[1][79][0]=="zip"
 assert EXPECTED_HENAQUADRAGESARY[1][80][0]=="zlib"
 assert EXPECTED_HENAQUADRAGESARY[1][81][0]=="gzip"
 assert prim[42][22][7][0]=="x_marker_count"
 assert prim[42][22][8][0]=="henaquadragesary_digit_count"
 assert prim[42][22][9][0]=="backslase_count"
 assert prim[42][22][10][0]=="quadragesary_digit_count"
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
 assert EXPECTED_HENAQUADRAGESARY[1][82][0]=="xz"
 for row in EXPECTED_HENAQUADRAGESARY[1]:
  assert abs(row[2]-(prim[0]-row[1]))<1e-9;assert abs(row[4]-(row[1]-prim[0]))<1e-9
 token=EXPECTED_HENAQUADRAGESARY[2];assert len(token[0])==min(10,prim[11]+prim[17])
 assert len(token[1])==min(10,prim[11]+prim[17])
 for elem in token[0]+token[1]:
  assert elem[2]in("literal","rep_match","explicit_match","uncompressed")
  assert elem[6]>0
  if elem[2]=="literal":
   assert elem[4]==1
  elif elem[2]in("rep_match","explicit_match"):
   assert elem[4]>=2;assert elem[5]>=1
def test_analyze_results_identifier_henaquadragesary_escape_prefix():
 rows=EXPECTED_HENAQUADRAGESARY[3];prim=EXPECTED_HENAQUADRAGESARY[0]
 assert rows[-1][0]==EXPECTED_TOTAL;assert rows[-1][2]==prim[0]
 for row in rows:
  assert abs(row[3]-row[2]/row[0])<1e-9;assert abs(row[4]-row[2]/row[0])<1e-9
def test_analyze_results_identifier_henaquadragesary_escape_variants():
 tL=bJ(dQ())
 assert tL["variants"]==EXPECTED_VARIANTS;rows=EXPECTED_VARIANTS[0]
 assert len(rows)==70
 for row in rows:
  assert row[3]+row[4]==row[1];assert row[5]>=row[7]
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
  assert row[10]is True or(row[0]=="data_8bit"and EXPECTED_DISTINCT>256),row[
   0]
def test_analyze_results_identifier_henaquadragesary_escape_nv_sens():
 nv=EXPECTED_VARIANTS[1]
 assert[r[0]for r in nv]==["first_half","second_half","even_positions",
  "odd_positions"]
 for row in nv:
  assert row[3]+row[4]==row[1];assert row[10]is True
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
 sens=EXPECTED_VARIANTS[2];assert len(sens)==2
 for row in sens:
  assert row[10]is True;assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_henaquadragesary_escape_comp():
 tL=bJ(dQ())
 assert tL["entropy_comp"]==EXPECTED_ENTROPY_COMP
 assert len(EXPECTED_ENTROPY_COMP)==153
 assert[r[0]for r in EXPECTED_ENTROPY_COMP[:6]]==["henaquadragesary",
  "quadragesary","enneatriacontary","octatriacontary","heptatriacontary",
  "hexatriacontary"]
 for row in EXPECTED_ENTROPY_COMP:
  assert abs(row[2]-(row[1]-EXPECTED_PLUGIN[1]))<1e-9
  assert abs(row[4]-(row[1]-EXPECTED_PRIMARY))<1e-9
 assert tL["richness_comp"]==EXPECTED_RICHNESS_COMP
 assert len(EXPECTED_RICHNESS_COMP)==14;assert tL["shares"]==EXPECTED_SHARES
 assert abs(EXPECTED_RICHNESS_COMP[-1][1]-EXPECTED_DISTINCT/
  EXPECTED_TOTAL)<1e-9
def test_analyze_results_identifier_henaquadragesary_escape_spectrum():
 tL=bJ(dQ())
 assert tL["spectrum"]==EXPECTED_SPECTRUM
 assert[r[0]for r in EXPECTED_SPECTRUM]==list(range(1,11))+["gt10"]
 assert sum(r[1]for r in EXPECTED_SPECTRUM)==EXPECTED_DISTINCT
 assert EXPECTED_SPECTRUM[-1][4]==1.0;assert EXPECTED_SPECTRUM[-1][5]==1.0
 assert EXPECTED_SPECTRUM[-1][9]==1.0
def test_analyze_results_identifier_henaquadragesary_escape_eligible():
 tL=bJ(dQ())
 assert tL["eligible"]==EXPECTED_ELIGIBLE
def test_analyze_results_identifier_henaquadragesary_escape_elig_ids():
 qC=[]
 for count,band in EXPECTED_ELIGIBLE[3]:
  assert count==len(band);assert band==sorted(band);qC+=band
 assert len(EXPECTED_ELIGIBLE[3])==6;assert len(qC)==EXPECTED_ELIGIBLE[0]
 assert len(set(qC))==len(qC);per_id=EXPECTED_ELIGIBLE[6]
 assert[e[0]for e in per_id]==sorted(qC);assert all(e[1]>=3 for e in per_id)
 for entry in per_id:
  assert len(entry)==22;assert abs(entry[2]-entry[1]/EXPECTED_TOTAL)<1e-9
  assert abs(entry[3]+math.log2(entry[2]))<1e-9;assert entry[6]>=1
  assert entry[7]<=entry[1];assert entry[8]>=0.0;assert 0.0<=entry[9]<=1.0
  assert abs(entry[14]-(entry[11]-EXPECTED_PRIMARY))<1e-9
  assert abs(entry[20]-(entry[17]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_henaquadragesary_escape_elig_order():
 top_f=[e[1]for e in EXPECTED_ELIGIBLE[4]]
 qE=[e[1]for e in EXPECTED_ELIGIBLE[5]]
 assert top_f==sorted(top_f,reverse=True);assert qE==sorted(qE)
 for stats in EXPECTED_ELIGIBLE[1:3]:
  assert stats[2]<=stats[1]<=stats[3];assert stats[2]<=stats[0]<=stats[3]
def test_analyze_results_identifier_henaquadragesary_escape_summary():
 tL=bJ(dQ())
 assert tL["summary"]==EXPECTED_SUMMARY
 assert abs(EXPECTED_SUMMARY[0]-EXPECTED_DISTINCT/EXPECTED_TOTAL)<1e-9
 assert abs(EXPECTED_SUMMARY[1]-EXPECTED_TOTAL/EXPECTED_DISTINCT)<1e-9
def test_analyze_results_identifier_henaquadragesary_escape_bands():
 tL=bJ(dQ())
 assert tL["bands"]==EXPECTED_BANDS
 counts={k:len(v)for k,v in EXPECTED_BANDS.items()}
 assert counts==EXPECTED_BAND_COUNTS;assert sum(counts.values())==EXPECTED_DISTINCT
def test_analyze_results_identifier_henaquadragesary_escape_top_shares():
 ids=dQ();assert nA(ids)==EXPECTED_TOP_SHARES
 assert EXPECTED_TOP_SHARES[0]<=EXPECTED_TOP_SHARES[1]
 assert EXPECTED_TOP_SHARES[1]<=EXPECTED_TOP_SHARES[2]
def test_analyze_results_identifier_henaquadragesary_escape_top10():
 freq=kq(dQ())
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_TOP10
def test_analyze_results_identifier_henaquadragesary_escape_bottom10():
 freq=kq(dQ())
 ranked=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_BOTTOM10
def test_analyze_results_identifier_henaquadragesary_escape_dist():
 freq=kq(dQ())
 dist=dict(sorted(Counter(freq.values()).items()));assert dist==EXPECTED_FOF
 assert sum(dist.values())==EXPECTED_DISTINCT
 assert sum(f*c for f,c in dist.items())==EXPECTED_TOTAL
def test_analyze_results_identifier_henaquadragesary_escape_probes():
 gamma=0.5772156649015328606;assert abs(sZ(1)+gamma)<1e-9
 assert abs(sp(1)-math.pi**2/6)<1e-9;assert f9(5)=="00101"
 assert f5(5)=="01101";assert gd(4)=="101000"
 assert cY(1)==[0];assert cY(2)==[1]
 assert cY(3)==[0,0];assert cY(4)==[1,0]
 assert e2(0)==8
 assert bH(b"","primary",64,b"\r\n")==(b"",0,(0,0,0
  ,0,0,0,0,-1,0,0,0,0.0,0,(0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
  0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0),0,0),[])
 assert bH(b"\x00","primary",64,b"\r\n")[0]==b"\\x00"
 assert bH(b"Hello","primary",64,b"\r\n")[0]==b"\\x1V\\x2J\\x2Q"b"\\x2Q\\x2T"
 assert bH(b"\x00\xff","primary",64,b"\r\n")[0]==b"\\x00\\x69"
 assert bH(b"\x00\x01\x0a\xff","minimal",64,b"\r\n"
  )[0]==b"\\x0\\x1\\xA\\x69"
 assert bH(b"\x00\xff","heptaicosesc",64,b"\r\n")[0
  ]==b"\\a00\\a9C"
 assert bu(b"\\a00\\a9C\r\n","heptaicosesc",64
  ,b"\r\n",[8])==b"\x00\xff"
 assert bu(b"\\a9D\r\n","heptaicosesc",64,
  b"\r\n",[4])is None
 assert bH(b"\x00\xff","quadragesc",64,b"\r\n")[0]\
  ==b"\\x00\\x6F"
 assert bu(b"\\x00\\x6F\r\n","quadragesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bu(b"\\x6G\r\n","quadragesc",64,
  b"\r\n",[4])is None
 assert bH(b"\x00\xff","enneatriacontesc",64,
  b"\r\n")[0]==b"\\x00\\x6L"
 assert bu(b"\\x00\\x6L\r\n",
  "enneatriacontesc",64,b"\r\n",[8])==b"\x00\xff"
 assert bu(b"\\x6M\r\n","enneatriacontesc",64,
  b"\r\n",[4])is None
 assert bH(b"\x00\xff","octatriacontesc",64,b"\r\n"
  )[0]==b"\\x00\\x6R"
 assert bu(b"\\x00\\x6R\r\n","octatriacontesc"
  ,64,b"\r\n",[8])==b"\x00\xff"
 assert bu(b"\\x6S\r\n","octatriacontesc",64,
  b"\r\n",[4])is None
 assert bH(b"\x00\xff","heptatriacontesc",64,
  b"\r\n")[0]==b"\\x00\\x6X"
 assert bu(b"\\x00\\x6X\r\n",
  "heptatriacontesc",64,b"\r\n",[8])==b"\x00\xff"
 assert bu(b"\\x6Y\r\n","heptatriacontesc",64,
  b"\r\n",[4])is None
 assert bH(b"\x00\xff","hexatriacontesc",64,b"\r\n"
  )[0]==b"\\x00\\x73"
 assert bu(b"\\x00\\x73\r\n","hexatriacontesc"
  ,64,b"\r\n",[8])==b"\x00\xff"
 assert bu(b"\\x74\r\n","hexatriacontesc",64,
  b"\r\n",[4])is None
 assert bH(b"\x00\xff","pentatriacontesc",64,
  b"\r\n")[0]==b"\\x00\\x7A"
 assert bu(b"\\x00\\x7A\r\n",
  "pentatriacontesc",64,b"\r\n",[8])==b"\x00\xff"
 assert bu(b"\\x7B\r\n","pentatriacontesc",64,
  b"\r\n",[4])is None
 assert bH(b"\x00\xff","tetratriacontesc",64,
  b"\r\n")[0]==b"\\v00\\v7H"
 assert bu(b"\\v00\\v7H\r\n",
  "tetratriacontesc",64,b"\r\n",[8])==b"\x00\xff"
 assert bu(b"\\v7I\r\n","tetratriacontesc",64,
  b"\r\n",[4])is None
 assert bH(b"\x00\xff","tritriacontesc",64,b"\r\n")[
  0]==b"\\b00\\b7O"
 assert bu(b"\\b00\\b7O\r\n","tritriacontesc",
  64,b"\r\n",[8])==b"\x00\xff"
 assert bu(b"\\b7P\r\n","tritriacontesc",64,
  b"\r\n",[4])is None
 assert bH(b"\x00\xff","dotriacontesc",64,b"\r\n")[
  0]==b"\\r00\\r7V"
 assert bu(b"\\r00\\r7V\r\n","dotriacontesc",
  64,b"\r\n",[8])==b"\x00\xff"
 assert bu(b"\\r80\r\n","dotriacontesc",64,
  b"\r\n",[4])is None
 assert bH(b"\x00\xff","hentriacontesc",64,b"\r\n")[
  0]==b"\\f00\\f87"
 assert bu(b"\\f00\\f87\r\n","hentriacontesc",
  64,b"\r\n",[8])==b"\x00\xff"
 assert bu(b"\\f88\r\n","hentriacontesc",64,
  b"\r\n",[4])is None
 assert bH(b"\x00\xff","triacontesc",64,b"\r\n")[0]\
  ==b"\\m00\\m8F"
 assert bu(b"\\m00\\m8F\r\n","triacontesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bu(b"\\m8G\r\n","triacontesc",64,
  b"\r\n",[4])is None
 assert bH(b"\x00\xff","enneaicosesc",64,b"\r\n")[0
  ]==b"\\l00\\l8N"
 assert bu(b"\\l00\\l8N\r\n","enneaicosesc",64
  ,b"\r\n",[8])==b"\x00\xff"
 assert bu(b"\\l8O\r\n","enneaicosesc",64,
  b"\r\n",[4])is None
 assert bH(b"\x00\xff","octaicosesc",64,b"\r\n")[0]\
  ==b"\\j00\\j93"
 assert bu(b"\\j00\\j93\r\n","octaicosesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bu(b"\\j94\r\n","octaicosesc",64,
  b"\r\n",[4])is None
 assert bH(b"\x00\xff","hexaicosesc",64,b"\r\n")[0]\
  ==b"\\z00\\z9L"
 assert bu(b"\\z00\\z9L\r\n","hexaicosesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bu(b"\\z9M\r\n","hexaicosesc",64,
  b"\r\n",[4])is None
 assert bH(b"\x00\xff","pentaicosesc",64,b"\r\n")[0
  ]==b"\\y00\\yA5"
 assert bu(b"\\y00\\yA5\r\n","pentaicosesc",64
  ,b"\r\n",[8])==b"\x00\xff"
 assert bu(b"\\yA6\r\n","pentaicosesc",64,
  b"\r\n",[4])is None
 assert bH(b"\x00\xff","icositetresc",64,b"\r\n")[0
  ]==b"\\k00\\kAF"
 assert bu(b"\\k00\\kAF\r\n","icositetresc",64
  ,b"\r\n",[8])==b"\x00\xff"
 assert bu(b"\\kB0\r\n","icositetresc",64,
  b"\r\n",[4])is None
 assert bH(b"\x00\xff","icositriesc",64,b"\r\n")[0]\
  ==b"\\g00\\gB2"
 assert bu(b"\\g00\\gB2\r\n","icositriesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bu(b"\\gB3\r\n","icositriesc",64,
  b"\r\n",[4])is None
 assert bH(b"\x00\xff","icosididesc",64,b"\r\n")[0]\
  ==b"\\v00\\vBD"
 assert bu(b"\\v00\\vBD\r\n","icosididesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bu(b"\\vBE\r\n","icosididesc",64,
  b"\r\n",[4])is None
 assert bH(b"\x00\xff","icosihenesc",64,b"\r\n")[0]\
  ==b"\\w00\\wC3"
 assert bu(b"\\w00\\wC3\r\n","icosihenesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bu(b"\\wC4\r\n","icosihenesc",64,
  b"\r\n",[4])is None
 assert bH(b"\x00\xff","icosaesc",64,b"\r\n")[0]==b"\\i00\\iCF"
 assert bu(b"\\i00\\iCF\r\n","icosaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bu(b"\\iCG\r\n","icosaesc",64,b"\r\n",
  [4])is None
 assert bH(b"\x00\xff","enneaesc",64,b"\r\n")[0]==b"\\n00\\nD8"
 assert bu(b"\\n00\\nD8\r\n","enneaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bu(b"\\nD9\r\n","enneaesc",64,b"\r\n",
  [4])is None
 assert bH(b"\x00\xff","octaesc",64,b"\r\n")[0]==b"\\o00\\oE3"
 assert bu(b"\\o00\\oE3\r\n","octaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bu(b"\\oE4\r\n","octaesc",64,b"\r\n",[
  4])is None
 assert bH(b"\x00\xff","heptaesc",64,b"\r\n")[0]==b"\\e00\\eF0"
 assert bu(b"\\e00\\eF0\r\n","heptaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bu(b"\\eF1\r\n","heptaesc",64,b"\r\n",
  [4])is None
 assert bH(b"\x00\xff","hexaesc",64,b"\r\n")[0]==b"\\h00\\hFF"
 assert bu(b"\\h00\\hFF\r\n","hexaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bu(b"\\hff\r\n","hexaesc",64,b"\r\n",[
  4])is None
 assert bH(b"\x00\xff","pentaesc",64,b"\r\n")[0]==b"\\p000\\p120"
 assert bu(b"\\p000\\p120\r\n","pentaesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bu(b"\\p121\r\n","pentaesc",64,b"\r\n"
  ,[5])is None
 assert bH(b"\x00\xff","tetraesc",64,b"\r\n")[0]==b"\\q000\\q143"
 assert bu(b"\\q000\\q143\r\n","tetraesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bu(b"\\q144\r\n","tetraesc",64,b"\r\n"
  ,[5])is None
 assert bH(b"\x00\xff","triesc",64,b"\r\n")[0]==b"\\t000\\t168"
 assert bu(b"\\t000\\t168\r\n","triesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bu(b"\\t169\r\n","triesc",64,b"\r\n",[
  5])is None
 assert bH(b"\x00\xff","duoesc",64,b"\r\n")[0]==b"\\d000\\d193"
 assert bH(b"\x00\xff","unesc",64,b"\r\n")[0]==b"\\u000\\u212"
 assert bH(b"\x00\xff","nonesc",64,b"\r\n")[0]==b"\\9000\\9313"
 assert bH(b"\x00\xff","octesc",64,b"\r\n")[0]==b"\\8000\\8377"
 assert bH(b"\x00\xff","septesc",64,b"\r\n")[0]==b"\\7000\\7513"
 assert bH(b"\x00\xff","ternesc",64,b"\r\n")[0]==b"\\t000000\\t100110"
 assert bH(b"Hi&<>$'\\\x00","chrprint",64,b"\r\n")[
  0]==b"Hi&<>$'\\x2A\\x00"
 assert bu(b"\\x00\r\n","primary",64,b"\r\n",[
  4])==b"\x00"
 assert bu(b"\\x1V\\x2J\r\n","primary",64,
  b"\r\n",[8])==b"He"
 assert bu(b"\\x69\r\n","primary",64,b"\r\n",[
  4])==b"\xff"
 assert bu(b"\\x0a\r\n","primary",64,b"\r\n",[
  4])==b"$"
 assert bu(b"\\x0b\r\n","primary",64,b"\r\n",[
  4])==b"%"
 assert bu(b"\\x0c\r\n","primary",64,b"\r\n",[
  4])==b"&"
 assert bu(b"\\x0d\r\n","primary",64,b"\r\n",[
  4])==b"'"
 assert bu(b"\\x0e\r\n","primary",64,b"\r\n",[
  4])==b"("
 assert bu(b"\\x0f\r\n","primary",64,b"\r\n",[
  4])is None
 assert bu(b"\\x0g\r\n","primary",64,b"\r\n",[
  4])is None
 assert bu(b"\\x0h\r\n","primary",64,b"\r\n",[
  4])is None
 assert bu(b"\\x0i\r\n","primary",64,b"\r\n",[
  4])is None
 assert bu(b"\\x0j\r\n","primary",64,b"\r\n",[
  4])is None
 assert bu(b"\\x0k\r\n","primary",64,b"\r\n",[
  4])is None
 assert bu(b"\\x0l\r\n","primary",64,b"\r\n",[
  4])is None
 assert bu(b"\\x0m\r\n","primary",64,b"\r\n",[
  4])is None
 assert bu(b"\\x0n\r\n","primary",64,b"\r\n",[
  4])is None
 assert bu(b"\\x0o\r\n","primary",64,b"\r\n",[
  4])is None
 assert bu(b"\\x0p\r\n","primary",64,b"\r\n",[
  4])is None
 assert bu(b"\\x0q\r\n","primary",64,b"\r\n",[
  4])is None
 assert bu(b"\\x0r\r\n","primary",64,b"\r\n",[
  4])is None
 assert bu(b"\\x0s\r\n","primary",64,b"\r\n",[
  4])is None
 assert bu(b"\\x0t\r\n","primary",64,b"\r\n",[
  4])is None
 assert bu(b"\\x0u\r\n","primary",64,b"\r\n",[
  4])is None
 assert bu(b"\\x0v\r\n","primary",64,b"\r\n",[
  4])is None
 assert bu(b"\\x0w\r\n","primary",64,b"\r\n",[
  4])is None
 assert bu(b"\\x0x\r\n","primary",64,b"\r\n",[
  4])is None
 assert bu(b"\\x0y\r\n","primary",64,b"\r\n",[
  4])is None
 assert bu(b"\\x0z\r\n","primary",64,b"\r\n",[
  4])is None
 assert bu(b"\\x6A\r\n","primary",64,b"\r\n",[
  4])is None
 assert bu(b"\\xee\r\n","primary",64,b"\r\n",[
  4])is None
 assert bu(b"\\x0Z\r\n","primary",64,b"\r\n",[
  4])==b"#"
 assert bu(b"\\v00\r\n","primary",64,b"\r\n",[
  4])is None
 assert bu(b"x00\r\n","primary",64,b"\r\n",[3]
  )is None
 assert bu(b"\\x0\r\n","primary",64,b"\r\n",[3
  ])is None
 assert bu(b"\\x0\\x1\\xA\\x69\r\n","minimal",
  64,b"\r\n",[13])==b"\x00\x01\x0a\xff"
 assert bu(b"\\x00\r\n","minimal",64,b"\r\n",[
  4])is None
 assert bu(b"\\d000\\d193\r\n","duoesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bu(b"\\d194\r\n","duoesc",64,b"\r\n",[
  5])is None
 assert bu(b"\\u000\\u212\r\n","unesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bu(b"\\u213\r\n","unesc",64,b"\r\n",[5
  ])is None
 assert bu(b"\\9000\\9313\r\n","nonesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bu(b"\\9314\r\n","nonesc",64,b"\r\n",[
  5])is None
 assert bu(b"\\8000\\8377\r\n","octesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bu(b"\\8400\r\n","octesc",64,b"\r\n",[
  5])is None
 assert bu(b"\\7000\\7513\r\n","septesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bu(b"\\7514\r\n","septesc",64,b"\r\n",
  [5])is None
 assert bu(b"\\t000000\\t100110\r\n","ternesc"
  ,64,b"\r\n",[16])==b"\x00\xff"
 assert bu(b"\\t100111\r\n","ternesc",64,
  b"\r\n",[8])is None
 assert bH(b"\x00\xff","quinesc",64,b"\r\n")[0]==b"\\50000\\52010"
 assert bu(b"\\50000\\52010\r\n","quinesc",64,
  b"\r\n",[12])==b"\x00\xff"
 assert bH(b"\x00\xff","quatesc",64,b"\r\n")[0]==b"\\q0000\\q3333"
 assert bu(b"\\q0000\\q3333\r\n","quatesc",64,
  b"\r\n",[12])==b"\x00\xff"
 assert bu(b"Hi&<>$'\\x2A\\x00\r\n","chrprint"
  ,64,b"\r\n",[15])==b"Hi&<>$'\\\x00"
 assert bu(b"\\x00 \r\n","primary",64,b"\r\n",
  [5])is None
 assert bu(b"\\x00\t\r\n","primary",64,b"\r\n"
  ,[5])is None
 assert bu(b"\xff\\n00\r\n","primary",64,
  b"\r\n",[5])is None
 n6=bH(b"foob","check",64,b"\r\n")
 rZ=bu(n6[0]+b"\r\n","check",64,
  b"\r\n",[len(r)for r in n6[3]])
 assert rZ[:4]==b"foob";assert len(rZ)==8
 single=cd(["a","a","a","a","a"])
 assert single["decode_ok"]is True;assert single["chunks"]==1
 assert single["total"]==sum(single["split"].values())
 assert single["header"]+single["payload"]==single["total"]
 assert single["header_vals"][1]=="IDENTIFIERS";assert single["header_vals"][2]==64
 assert single["header_bytes"]==(b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["henaquadragesary_text"].startswith(
  b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["henaquadragesary_text"].endswith(
  b"-----END IDENTIFIERS-----\r\n")
 assert single["fields"][7]==("x_marker_count",single["data_bytes"])
 assert single["fields"][8]==("henaquadragesary_digit_count",2*single[
  "data_bytes"])
 assert single["fields"][9]==("backslase_count",single["data_bytes"])
 assert single["fields"][10]==("quadragesary_digit_count",0)
 assert single["fields"][11]==("x_count",0)
 assert single["fields"][12]==("octal_digit_count",0)
 assert single["fields"][16]==("hex_digit_count",0)
 assert single["fields"][20]==("total_digit_count",2*single["data_bytes"]
  )
 assert single["fields"][5][1]==single["data_bytes"]
 assert single["fields"][13][1]==0;assert single["fields"][14][1]<=64
 pair=cd(["a","b","a","b","a","b"])
 assert pair["decode_ok"]is True;assert pair["wlit"]==1
 seq=["_a"]*20+["B"]*5+["c","d","e"];core=cd(seq)
 assert core["decode_ok"]is True;assert core["covered"]==len(seq)
 assert core["trailing"]==0;assert core["header"]+core["payload"]==core["total"]
 rq=cd([f"x{i}"for i in range(70)])
 assert rq["chunks"]==1;assert rq["decode_ok"]is True
 for kw in({"line_size":76},{"line_size":72},{"line_size":0},{
  "alphabet_mode":"boundary","line_size":60},{"alphabet_mode":"minimal"},
  {"alphabet_mode":"quadragesc"},{"alphabet_mode":"enneatriacontesc"},{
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
  assert cd(seq,**kw)["decode_ok"]is True,kw
 assert i7(seq)["decode_ok"]is True
 assert fm(seq)["decode_ok"]is True
 assert ji(seq)["decode_ok"]is True
 assert ns(seq)["decode_ok"]is True
 assert nn(seq)["decode_ok"]is True;assert tj(seq)["decode_ok"]is True
 assert qO(seq)["decode_ok"]is True;assert oG(seq)["decode_ok"]is True
 assert pp(seq)["decode_ok"]is True;assert rT(seq)["decode_ok"]is True
 assert jU(seq)["decode_ok"]is True;assert sA(seq)["decode_ok"]is True
 assert jP(seq)["decode_ok"]is True
 assert jP(seq)["decode_ok"]is True
 assert jR(seq)["decode_ok"]is True;assert sv(seq)["decode_ok"]is True
 assert rS(seq)["decode_ok"]is True;assert qz(seq)["decode_ok"]is True
 assert qA(seq)["decode_ok"]is True;assert qG(seq)["decode_ok"]is True
 assert rY(seq)["decode_ok"]is True;assert sK(seq)["decode_ok"]is True
 assert oe(seq)["decode_ok"]is True
 assert kZ(seq)["decode_ok"]is True;assert sB(seq)["decode_ok"]is True
 assert p2(seq)["decode_ok"]is True;assert oF(seq)["decode_ok"]is True
 assert ui(seq)["decode_ok"]is True;assert lS(seq)["decode_ok"]is True
 assert rA(seq)["decode_ok"]is True;assert mX(seq)["decode_ok"]is True
 assert o0(seq)["decode_ok"]is True;assert rw(seq)["decode_ok"]is True
 assert o1(seq)["decode_ok"]is True;assert ry(seq)["decode_ok"]is True
 assert k4(seq)["decode_ok"]is True;assert rt(seq)["decode_ok"]is True
 assert p4(seq)["decode_ok"]is True
 assert j2(seq)["decode_ok"]is True
 assert iA(seq)["decode_ok"]is True
 assert o4(seq)["decode_ok"]is True;assert sJ(seq)["decode_ok"]is True
 assert gN(seq)==sJ(seq)["total"];empty=bJ([])
 assert empty["primary"]==0.0;assert empty["eligible"][0]==0
 assert empty["summary"]==[0.0,0.0,0.0,0.0];assert empty["henaquadragesary"][3]==()
 r3=bJ(["a"]*20);assert r3["eligible"][0]==1
 assert r3["plugin"][0]==0.0;assert r3["primary"]>0.0
 pb=["a","b","a","c","a","b"];mixed=bJ(pb)
 assert mixed["primary"]>0.0
 h_bits= -(0.5*math.log2(0.5)+(1/3)*math.log2(1/3)+(1/6)*math.log2(1/6))
 assert abs(mixed["plugin"][1]-h_bits)<1e-9;assert tH(seq)["decode_ok"]is True
 assert kt(seq)["decode_ok"]is True
 assert pK(seq)["decode_ok"]is True;assert pt(seq)["decode_ok"]is True
 assert mc(seq)["decode_ok"]is True;assert rz(seq)["decode_ok"]is True
def test_analyze_results_identifier_henaquadragesary_escape_first_last():
 ids=dQ();assert ids[:10]==EXPECTED_FIRST10
 assert ids[-10:]==EXPECTED_LAST10
 digest=hashlib.sha256(repr(ids).encode()).hexdigest();assert digest==EXPECTED_SHA256
 assert ka()==EXPECTED_DOC_ANCHORS
 assert e9()==EXPECTED_DOC_OCCURRENCES
