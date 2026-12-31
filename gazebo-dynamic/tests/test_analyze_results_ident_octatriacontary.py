"""Static parity contract (#9674): scripts/analyze_results.py identifier-octatriacontary-escape
item-sequence codelength profile vs documented
anchors (none invented); assumptions in PR body.
EXPECTED tables and comparator core segment live in
analyze_results_ident_octatriacontary_expected.py (split to stay under the 1048576-byte
inventory threshold)."""
import ast
import hashlib
import heapq
import math
import re
from collections import Counter
from pathlib import Path
from analyze_results_ident_octatriacontary_expected import (
    EXPECTED_TOTAL,
    EXPECTED_DISTINCT,
    EXPECTED_MAX_FREQUENCY,
    EXPECTED_MAX_SORTED,
    EXPECTED_MIN_FREQUENCY,
    EXPECTED_MIN_SORTED,
    EXPECTED_PLUGIN,
    EXPECTED_OCTATRIACONTARY,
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
    bI,
    bm,
    aw,
    aN,
    av,
    aQ,
    al,
    ap,
    an,
    ad,
    ah,
    ae,
    af,
    aK,
    ay,
    am,
    ax,
    aL,
    aM,
    bc,
    aI,
    aV,
    aJ,
    aU,
    aO,
    aP,
    a3,
    a1,
    a7,
    bk,
    a6,
    a2,
    bl,
    be,
    aW,
    bf,
    bb,
    bj,
    bn,
    bC,
    by,
    aa,
    ag,
    ab,
    ar,
    aE,
    aq,
    aH,
    ai,
    ao,
    ak,
    ac,
    aB,
    au,
    aj,
    at,
    aC,
    aD,
    a8,
    az,
    aS,
    aA,
    aR,
    aF,
    aG,
    a0,
    aX,
    a5,
    bg,
    a4,
    aZ,
    bh,
    a9,
    aT,
    ba,
    bE,
    bw,
    bz,
    bq,
    b1,
    bp,
    bD,
    bo,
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
def dF():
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
def kd(ids):
 return Counter(ids)
def hU(ids,target):
 return sorted(x for x,f in kd(ids).items()if f==target)
def oY(vals):
 if not vals:
  return 0.0
 vals=sorted(vals);h=(len(vals)-1)*0.5;lo,hi=math.floor(h),math.ceil(h)
 return vals[lo]+(h-lo)*(vals[hi]-vals[lo])
def tk(vals):
 return sum(vals)/len(vals)if vals else 0.0
def tw(vals):
 if not vals:
  return 0.0
 mu=tk(vals)
 return math.sqrt(sum((v-mu)**2 for v in vals)/len(vals))
def stats4(vals):
 if not vals:
  return(0.0,0.0,0.0,0.0)
 return(r12(tk(vals)),r12(oY(vals)),r12(min(vals)),r12(max(
  vals)))
def vk_of(freq):
 return Counter(f for f in freq.values()if f>0)
def em(freq):
 freq={x:f for x,f in freq.items()if f>0};n=sum(freq.values())
 if not n:
  return 0.0
 return-sum((f/n)*math.log(f/n)for f in freq.values())
def sN(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result-=1.0/x;x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(math.log(x)-0.5*inv-inv2/12.0+inv2**2/120.0-inv2**3/252.0)
 return result
def sd(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result+=1.0/(x*x);x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(inv+0.5*inv2+inv*inv2/6.0-inv2**2*inv/30.0+inv2**3*inv/42.0)
 return result
ALPHAS=[10**(-3+0.25*j)for j in range(17)]
def tp(freqs,n=None,v=None,js=None,oK=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 if js is None:
  js=list(range(17))
 if oK is None:
  oK=[0.0]*len(js)
 rows=[]
 for j,lp in zip(js,oK):
  a=ALPHAS[j];big_a=n+v*a
  if big_a>0 and v>0:
   e_val=sN(big_a+1)-sum(((f+a)/big_a)*sN(f+a+1)for f in freqs)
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
 primary=sum(r["w"]*r["e"]for r in rows);tg=rows[0]if rows else None
 for r in rows:
  if tg is None or r["w"]>tg["w"]:
   tg=r
 return{"rows":rows,"primary":primary,"map":tg,"n":n,"v":v}
ja=0.5772156649015328606
def ea(k):
 qW=sum(1/j for j in range(1,k));psi_k= -ja+qW
 alt=sum(((-1)**(j-1))/j for j in range(1,k))
 q1=(math.log(2)-((-1)**(k-1))*(math.log(2)-alt))
 return-psi_k+((-1)**k)*q1
def ee(freq):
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
def eT(ids):
 freq=kd(ids);n,v=len(ids),len(freq)
 l0=("miller_madow","panzeri_treves","grassberger",
  "hausser_strimmer","chao_shen","basharin_sd","jackknife_entropy",
  "simpson","gini_simpson","renyi_2","berger_parker")
 kG=("chao1","chao1_bc","zelterman","chao_bunge10","chao_lee",
  "efron_thisted10","good_toulmin10","jackknife1","jackknife2",
  "bootstrap","good_turing_v_over_c","margalef","menhinick","ttr")
 if not n or not v:
  return([(label,0.0)for label in l0],[(label,0.0)for label in
   kG],0.0)
 vk=vk_of(freq);v1,v2=vk.get(1,0),vk.get(2,0);h=em(freq)
 corr=(v-1)/(2*n);s_val=sum(n/f for f in freq.values())
 tt=h+corr+(s_val-1)/(12*n*n)
 grassberger=sum((f/n)*(math.log(n)+ea(f))for f in freq.
  values())
 qA=1-v1/n;h_cs=0.0
 for f in freq.values():
  ph=qA*f/n;denom=1-(1-ph)**n
  if ph>0 and denom>0:
   h_cs-=ph*math.log(ph)/denom
 m2=sum((f/n)*math.log(f/n)**2 for f in freq.values());q_var=max(m2-h*h,0.0)
 sd_b=math.sqrt(q_var/n+(v-1)/(2*n*n))
 if n>=2:
  rf=0.0
  for ident,f in freq.items():
   tE=dict(freq);tE[ident]-=1;rf+=(f/n)*em(tE)
  oB=n*h-(n-1)*rf
 else:
  oB=h
 ps=[f/n for f in freq.values()];simpson=sum(p*p for p in ps)
 sV=[("miller_madow",h+corr),("panzeri_treves",tt),(
  "grassberger",grassberger),("hausser_strimmer",ee(freq)),
  ("chao_shen",h_cs),("basharin_sd",sd_b),("jackknife_entropy",oB)
  ,("simpson",simpson),("gini_simpson",1-simpson),("renyi_2",-math.log(
  simpson)if simpson>0 else 0.0),("berger_parker",max(ps)),]
 chao1=(v+v1**2/(2*v2)if v2>0 else v+v1*(v1-1)/2);chao1_bc=v+v1*(v1-1)/(2*(v2+1))
 lam_z=2*v2/v1 if v1 else 0.0;q_z=1-math.exp(-lam_z)
 zelterman=v/q_z if q_z>0 else float(v);n_rare=sum(k*vk.get(k,0)for k in range(1,11))
 q_rare=sum(k*k*vk.get(k,0)for k in range(1,11))
 theta=(1-v1*q_rare/n_rare**2 if n_rare else 0.0)
 tL=sum(1 for f in freq.values()if f>10)
 sK=sum(1 for f in freq.values()if 2<=f<=10)
 lI=(tL+sK/theta if theta>0 else float(v))
 if qA>0 and n>1:
  kk=sum(f*(f-1)for f in freq.values());gamma2=max(v/qA*kk/(n*(n-1))-1.0,0.0)
  chao_lee=v/qA+v1/qA*gamma2
 else:
  chao_lee=float(v)
 s10=v+sum(((-1)**(k+1))*vk.get(k,0)for k in range(1,11));jack1=v+v1*(n-1)/n
 jack2=(v+v1*(2*n-3)/n-v2*(n-2)**2/(n*(n-1))if n>=2 else 0.0)
 bootstrap=v+sum((1-f/n)**n for f in freq.values())
 kg=(v/qA if qA>0 else float(v))
 rV=[("chao1",chao1),("chao1_bc",chao1_bc),("zelterman",zelterman),
  ("chao_bunge10",lI),("chao_lee",chao_lee),("efron_thisted10",
  float(s10)),("good_toulmin10",float(s10)),("jackknife1",jack1),(
  "jackknife2",jack2),("bootstrap",bootstrap),("good_turing_v_over_c",
  kg),("margalef",(v-1)/math.log(n)if n>1 else 0.0),("menhinick"
  ,v/math.sqrt(n)),("ttr",v/n),]
 return sV,rV,sd_b
def io(freqs,beta,n=None,v=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 big_a=n+v*beta
 if big_a<=0 or not freqs:
  return 0.0,0.0,big_a
 h_val=sN(big_a+1)-sum(((f+beta)/big_a)*sN(f+beta+1)for f in
  freqs)
 hq= -sum(((f+beta)/big_a)*math.log((f+beta)/big_a)for f in freqs if f+
  beta>0)
 return h_val,hq,big_a
def hk(freqs,tF):
 freqs=[f for f in freqs if f>0];n=sum(freqs)
 if not n or tF>=1:
  return 0.0
 return-sum((1-tF)*(f/n)*math.log((1-tF)*(f/n))for f in freqs)
def t4(freqs,tF,split):
 base=hk(freqs,tF)
 if tF>0 and split>0:
  return base+tF*math.log(split/tF)
 return base
def nu(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values());n=sum(freqs)
 if not n:
  return 0.0,0.0,0.0
 v1=sum(1 for f in freqs if f==1);tF=v1/(n+v1)if n+v1>0 else 0.0
 return(hk(freqs,tF),t4(freqs,tF,v1),tF)
def l3(qs):
 return-sum(q*math.log(q)for q in qs if q>0)
def jX(ps,qs):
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
def kn_qs(freqs,qH=0.75,lam=None,lower=None):
 freqs=[f for f in freqs if f>0];n,v=sum(freqs),len(freqs)
 if not n or not v:
  return[],0.0
 if lam is None:
  lam=qH*v/n
 if lower is None:
  lower=[1/v]*v
 qs=[max(f-qH,0.0)/n+lam*u for f,u in zip(freqs,lower)]
 return qs,lam
def g0(freq):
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
 _,_,_,_,c1,c2,c3=g0(freq)
 def disc(f):
  return c1 if f==1 else c2 if f==2 else c3
 lam=sum(disc(f)for f in freqs)/n;qs=[max(f-disc(f),0.0)/n+lam/v for f in freqs]
 return qs,lam
def mC(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0,0.0
 qs,lam=kn_qs(freqs);qms,_=mkn_qs(freq)
 return l3(qs),l3(qms),lam
def iC(freq):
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
def mB(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0
 return(l3(jm_qs(freqs)),iC(freq))
def q3(freq,pA=5,qH=0.75,lower=None,n_q=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"alpha":0.0,"r":0.0,"qs":[],"seen":[],"sum_seen":0.0}
 seen=[f>pA for f in freqs];sL=n if n_q is None else n_q
 qs=[(f-qH)/sL if s else 0.0 for f,s in zip(freqs,seen)]
 sum_seen=sum(q for q,s in zip(qs,seen)if s);tF=1.0-sum_seen
 if not any(not s for s in seen):
  alpha=0.0
  if sum_seen>0:
   qs=[q/sum_seen if s else 0.0 for q,s in zip(qs,seen)];sum_seen=sum(qs)
 else:
  if lower is None:
   u_val=1.0/(v if v_u is None else v_u)if(v if v_u is None else v_u)else 0.0
   lower=[u_val]*v
  tQ=sum(u for u,s in zip(lower,seen)if not s)
  alpha=tF/tQ if tQ else 0.0
  qs=[q if s else alpha*u for q,s,u in zip(qs,seen,lower)]
 return{"h":l3(qs),"alpha":alpha,"r":tF,"qs":qs,"seen":seen,
  "sum_seen":sum_seen}
def iB(freq):
 raw=q3(freq)
 return raw["h"],raw["alpha"],raw["r"]
def sb_raw(freq,pA=5,alpha=0.4,lower=None,n_s=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"z":0.0,"qs":[],"rs":[],"seen":[]}
 seen=[f>pA for f in freqs];sL=n if n_s is None else n_s
 if lower is None:
  vv=v if v_u is None else v_u;u_val=1.0/vv if vv else 0.0;lower=[u_val]*v
 rs=[f/sL if s and sL else alpha*u if not s else 0.0 for f,s,u
  in zip(freqs,seen,lower)]
 z=sum(rs);qs=[r/z if z else 0.0 for r in rs]
 return{"h":l3(qs),"z":z,"qs":qs,"rs":rs,"seen":seen}
def nd(freq):
 raw=sb_raw(freq)
 return raw["h"],raw["z"]
def f7(freq,kmax=10,sj=False,use_z=True,kR=
 None):
 freq={x:f for x,f in freq.items()if f>0};vk=vk_of(freq)
 rz=sorted(k for k,c in vk.items()if c>0);z_of_k={}
 for idx,k in enumerate(rz):
  q=rz[idx-1]if idx else 0;t=(rz[idx+1]if idx+1<len(rz)else 2*k-q)
  z_of_k[k]=ratio(2*vk[k],t-q)
 ks=[k for k in rz if kmax is None or k<=kmax]
 if not ks:
  return ks,z_of_k,0.0,0.0,0.0,[]
 ys=[math.log(z_of_k[k])if use_z and z_of_k[k]>0 else math.log(vk[k])if
  not use_z else 0.0 for k in ks]
 xs=[math.log(k)for k in ks]
 if kR is not None:
  b=kR;a=tk([y-b*x for x,y in zip(xs,ys)])
 elif len(ks)<2:
  b,a=0.0,ys[0]
 else:
  ws=[vk[k]if sj else 1.0 for k in ks];sw=sum(ws)
  mx=sum(w*x for w,x in zip(ws,xs))/sw;my=sum(w*y for w,y in zip(ws,ys))/sw
  denom=sum(w*(x-mx)**2 for w,x in zip(ws,xs))
  b=(sum(w*(x-mx)*(y-my)for w,x,y in zip(ws,xs,ys))/denom if denom else
   0.0)
  a=my-b*mx
 residuals=[y-(a+b*x)for x,y in zip(xs,ys)];my=tk(ys)
 ss_tot=sum((y-my)**2 for y in ys);ss_res=sum(r*r for r in residuals)
 r2=1-ss_res/ss_tot if ss_tot>0 else 0.0
 return ks,z_of_k,a,b,r2,residuals
def po(k,b):
 if k<1:
  return 0.0
 return(k+1)*(1+1/k)**b
def tO(freq,kmax=10,sj=False,use_z=True,kR=None,
 tF=None,qH="smoothed"):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 ks,z_of_k,a,b,r2,residuals=f7(freq,kmax=kmax,sj=
  sj,use_z=use_z,kR=kR)
 if not n or not v:
  return{"h":0.0,"p0":0.0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":z_of_k,
   "residuals":residuals,"qs":[],"fstars":[],"sum_fstar":0.0}
 vk=vk_of(freq);v1=vk.get(1,0);p0=ratio(v1,n)if tF is None else tF
 def qT(k):
  if qH=="none":
   return float(k)
  if qH=="raw_turing"and vk.get(k+1,0)>0 and vk.get(k,0):
   return(k+1)*vk[k+1]/vk[k]
  return po(k,b)
 fstars=[qT(f)for f in freqs];sum_fstar=sum(fstars)
 qs=[(1-p0)*fs/sum_fstar if sum_fstar else 0.0 for fs in fstars]
 return{"h":l3(qs),"p0":p0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":
  z_of_k,"residuals":residuals,"qs":qs,"fstars":fstars,"sum_fstar":
  sum_fstar}
def kO(freq):
 raw=tO(freq)
 return raw["h"],raw["p0"],raw["a"],raw["b"]
def eh(ids):
 left={x:set()for x in set(ids)};right={x:set()for x in set(ids)}
 for prev,cur in zip(ids,ids[1:]):
  left[cur].add(prev);right[prev].add(cur)
 return({x:len(s)for x,s in left.items()},{x:len(s)for x,s in right.items
  ()})
def iz(t5):
 items=sorted(t5.items())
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
def cE(lengths):
 out={};code,prev=0,0
 for ident,length in sorted(lengths.items(),key=lambda kv:(kv[1],kv[0])):
  code<<=(length-prev);out[ident]=format(code,"b").zfill(length);code+=1;prev=length
 return out
def i0(freq):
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
def e5(freq):
 freq={x:f for x,f in freq.items()if f>0};n,v=sum(freq.values()),len(freq)
 if not n or not v:
  return(0.0,0.0,0.0,0)
 lengths,_,_=iz(freq);h_bits=em(freq)/math.log(2)
 length=sum(f*lengths[x]for x,f in freq.items())/n
 return(length,h_bits,length-h_bits,max(lengths.values()))
def gA(ids,alpha,ks=()):
 v=len(set(ids));counts={};total=0.0;prefix={};wanted=set(ks)
 for t,ident in enumerate(ids,start=1):
  before=counts.get(ident,0.0)+alpha;denom=(t-1)+alpha*v
  if denom>0 and before>0:
   total-=math.log2(before/denom)
  counts[ident]=counts.get(ident,0.0)+1
  if t in wanted:
   prefix[t]=total
 return total,prefix
def nT(x):
 return math.ceil(math.log2(x))if x>1 else 0
def mI(seq):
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
def tc(seq,nt=None):
 parse=mI(seq);v=(len(set(seq))if nt is None else nt)
 literal=nT(max(v,1))
 bits=sum(nT(max(b,1))+literal for b in parse["bounds"])
 if parse["incomplete"]is not None:
  bits+=nT(max(parse["dict_size"],1))
 return parse,float(bits)
def td(seq):
 n=len(seq);freq=kd(seq)
 h_bits=(em(freq)/math.log(2)if n else 0.0);parse,bits=tc(seq)
 c=len(parse["phrases"]);norm=(c*math.log2(n)/n if n>1 else 0.0)
 return(h_bits,c,bits,ratio(bits,n),norm)
def nj(x):
 return(1,x)if isinstance(x,str)else(0,x)
def kM(seq):
 sent="__sentinel__";ty=set(seq)
 while sent in ty:
  sent+="_"
 return sent
def i5(ranks):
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
def cX(ranks):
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
def mY(seq,alphabet):
 lst=list(alphabet);out=[]
 for x in seq:
  idx=lst.index(x);out.append(idx)
  if idx:
   lst.pop(idx);lst.insert(0,x)
 return out
def tK(seq):
 runs=[]
 for x in seq:
  if runs and runs[-1][0]==x:
   runs[-1]=(x,runs[-1][1]+1)
  else:
   runs.append((x,1))
 return runs
def cG(counts,total):
 if not total:
  return 0.0
 return-sum((c/total)*math.log2(c/total)for c in counts if c)
def qt(seq,g8="first",rt=None):
 seq=list(seq);n=len(seq);alphabet=sorted(set(seq),key=nj)
 if g8=="none":
  sent=None;ext=seq;rank={x:i for i,x in enumerate(alphabet)}
  order=cX([rank[x]for x in ext])
  last=[ext[i-1]for i in order]if n else[];primary_index=order.index(0)if n else 0
 else:
  sent=kM(seq);ext=seq+[sent]
  if g8=="last":
   rank={x:i for i,x in enumerate(alphabet)};rank[sent]=len(alphabet)
  else:
   rank={sent:0};rank.update({x:i+1 for i,x in enumerate(alphabet)})
  order=i5([rank[x]for x in ext]);last=[ext[i-1]for i in order]
  primary_index=order.index(0)
 m=len(ext);runs=tK(last)
 if rt is not None:
  iM=list(rt)
 elif sent is not None:
  iM=[sent]+alphabet
 else:
  iM=alphabet
 mtf=mY(last,iM)
 h_mtf_bits=cG(Counter(mtf).values(),m);b_mtf=m*h_mtf_bits
 h_l_bits=cG(Counter(last).values(),m);starts={}
 for pos,x in enumerate(sorted(last,key=lambda y:rank[y])):
  starts.setdefault(x,pos)
 seen=Counter();lf=[]
 for x in last:
  lf.append(starts[x]+seen[x]);seen[x]+=1
 nZ=[];idx=primary_index
 for _ in range(m):
  nZ.append(last[idx]);idx=lf[idx]
 tD=nZ[::-1]
 return{"n":n,"m":m,"sentinel":sent,"primary_index":primary_index,"last":
  last,"runs":runs,"run_count":len(runs),"mtf":mtf,"zero_share":ratio(mtf
  .count(0),m),"h_mtf_bits":h_mtf_bits,"b_mtf":b_mtf,"per_token":ratio(
  b_mtf,n),"h_l_bits":h_l_bits,"b_bwt0":m*h_l_bits,"lf":lf,"inverse_ok":
  tD==ext,}
def rJ(seq,oX=2,method="C",nq=True,rq=None):
 seq=list(seq);n=len(seq);t0=len(set(seq))
 t1=(t0 if rq is None else rq)
 contexts={o:{}for o in range(oX+1)};bits=[];probs=[];coded=[]
 escape_counts=Counter()
 for t,x in enumerate(seq):
  prob=1.0;kA=None
  for order in range(oX,-1,-1):
   if order>t:
    escape_counts[order]+=1
    continue
   ctx=tuple(seq[t-order:t])if order else();sH=contexts[order].get(ctx)
   if not sH:
    escape_counts[order]+=1
    continue
   total=sum(sH.values());distinct=len(sH);c=sH.get(x,0)
   if c>0:
    if method=="A":
     factor=c/(total+1)
    elif method=="B":
     factor=(c-0.5)/total
    elif method=="D":
     factor=(2*c-1)/(2*total)
    else:
     factor=c/(total+distinct)
    prob*=factor;kA=order
    break
   if method=="A":
    factor=1/(total+1)
   elif method in("B","D"):
    factor=distinct/(2*total)
   else:
    factor=distinct/(total+distinct)
   prob*=factor;escape_counts[order]+=1
  if kA is None:
   kA= -1;prob*=(1/t1 if t1>0 else 1.0)
  probs.append(prob);bits.append(-math.log2(prob)if prob>0 else 0.0)
  coded.append(kA)
  if nq or kA<0:
   top=oX
  else:
   top=kA
  for order in range(min(top,t)+1):
   ctx=tuple(seq[t-order:t])if order else()
   sH=contexts[order].setdefault(ctx,Counter());sH[x]+=1
 return{"bits":bits,"probs":probs,"coded":coded,"escape_counts":
  escape_counts,"contexts":contexts,"total_bits":sum(bits)}
def oL(a,b):
 m=max(a,b)
 return m+math.log(math.exp(a-m)+math.exp(b-m))
def qD(seq,oW=2,alpha=0.5,prior=0.5,lC=None):
 seq=list(seq);n=len(seq);t0=len(set(seq))
 tZ=(t0 if lC is None else lC);nodes={};bits=[];probs=[]
 kt_bits=[[],[],[]]
 def to(ctx):
  node=nodes.get(ctx)
  if node is None:
   node={"counts":Counter(),"total":0,"log_pe":0.0,"log_pw":0.0,
    "sum_child":0.0}
   nodes[ctx]=node
  return node
 for t,x in enumerate(seq):
  path=[tuple(seq[t-d:t])if d else()for d in range(min(oW,t)+1)]
  for ctx in path:
   to(ctx)
  for d in range(3):
   ctx=(tuple(seq[t-d:t])if d and t>=d else());node=nodes.get(ctx)
   c=node["counts"].get(x,0)if node else 0;total=node["total"]if node else 0
   q=((c+alpha)/(total+alpha*tZ)if tZ>0 else 1.0)
   kt_bits[d].append(-math.log2(q)if q>0 else 0.0)
  kH=nodes[()]["log_pw"]
  for ctx in path:
   node=nodes[ctx]
   if tZ>0:
    node["log_pe"]+=math.log((node["counts"].get(x,0)+alpha)/(node[
     "total"]+alpha*tZ))
  nW=None;nV=None
  for depth in range(len(path)-1,-1,-1):
   node=nodes[path[depth]];old_pw=node["log_pw"]
   if depth==oW:
    new_pw=node["log_pe"]
   else:
    if nW is not None:
     node["sum_child"]+=(nV-nW)
    new_pw=oL(math.log(prior)+node["log_pe"],math.log(1-prior)+
     node["sum_child"])
   node["log_pw"]=new_pw;nW,nV=old_pw,new_pw
  delta=nodes[()]["log_pw"]-kH;probs.append(math.exp(delta))
  bits.append(-delta/math.log(2))
  for ctx in path:
   node=nodes[ctx];node["counts"][x]+=1;node["total"]+=1
 return{"bits":bits,"probs":probs,"total_bits":sum(bits),"nodes":nodes,
  "kt_bits":kt_bits}
def rw(node,depth,oW=2,prior=0.5):
 if depth==oW:
  return 1.0
 return math.exp(math.log(prior)+node["log_pe"]-node["log_pw"])
def kE(seq,tie="min_repr",lS="overlap",pA=2,cap=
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
  if lS=="nonoverlap":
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
  if best<pA:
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
def gI(sym,rules):
 if sym[0]=="T":
  return[sym[1]]
 a,b=rules[sym[1]]
 return gI(a,rules)+gI(b,rules)
def f4(seq,**kw):
 seq=list(seq);n=len(seq);v=len(set(seq));core=kE(seq,**kw)
 r_count=len(core["rules"]);m=len(core["final"]);g=m+2*r_count;alphabet=v+r_count
 b_fixed=float(g*nT(alphabet))if alphabet>1 else 0.0
 return{"core":core,"n":n,"v":v,"r_count":r_count,"m":m,"g":g,"alphabet":
  alphabet,"b_fixed":b_fixed,"per_token":ratio(b_fixed,n),"g_over_n":
  ratio(g,n)}
def qJ(seq,alpha0=0.5,pA=4,beta=0.5,guard=True,reset=True):
 seq=list(seq);v=len(set(seq))
 def o1(b,total):
  return{"b":b,"e":{},"C":total,"next":{},"default":0,"tc":{},"visits":0}
 states=[o1(alpha0,v*alpha0)];current=0;clones=0;bits=[];probs=[];coded_at=[]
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
  cY=states[dest]["visits"]-(1 if dest==current else 0);cloned=False
  if st["tc"][x]>=pA and(not guard or cY>st["tc"][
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
def pb(vals,q):
 if not vals:
  return 0.0
 s=sorted(vals)
 if len(s)==1:
  return float(s[0])
 pos=q*(len(s)-1);lo=math.floor(pos);hi=math.ceil(pos)
 if lo==hi:
  return float(s[int(pos)])
 return s[lo]+(s[hi]-s[lo])*(pos-lo)
def hH(syms):
 try:
  return sorted(syms)
 except TypeError:
  return sorted(syms,key=repr)
def p3(freq,m,alloc="primary"):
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
def pe(seq,m=None,alloc="primary",fO="asc",sZ=
 False,lower=1<<23,flush=4):
 seq=list(seq);freq=kd(seq);n,v=len(seq),len(freq)
 if m is None:
  m=4096 if v<=4096 else 1
  while m<2*v:
   m<<=1
 elif m<v:
  m=1
  while m<2*v:
   m<<=1
 mbits=int(math.log2(m))if m>0 else 0
 if fO=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=hH(freq)
 q=p3(freq,m,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/m)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/m)*math.log2(q[x]/m)for x in alphabet)if v else 0.0)
 o3=(list(range(n))if sZ else list(range(n-1,-1,-1)));state=lower
 emitted=[];rows=[]
 for pos in o3:
  x=seq[pos];before=state;qq,cc=q[x],cum[x];x_max=((lower>>mbits)<<8)*qq;cnt=0
  while state>=x_max:
   emitted.append(state&255);state>>=8;cnt+=1
  state=((state//qq)<<mbits)+(state%qq)+cc
  rows.append((pos+1,x,qq,cc,before,cnt,state))
 x_final=state;sP=len(emitted)
 if not n:
  total_bits=0.0
 elif flush is None:
  total_bits=8*sP+math.log2(x_final)
 else:
  total_bits=float(8*(sP+flush))
 stack=list(emitted);dstate=x_final;decoded=[];r5=[None]*m if v else[]
 for x in alphabet:
  for slot in range(cum[x],cum[x]+q[x]):
   r5[slot]=x
 ok=True
 for _ in range(n):
  slot=dstate&(m-1);x=r5[slot]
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
 qP=list(reversed(seq))if sZ else list(seq)
 decode_ok=bool(ok and decoded==qP)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"m":m,"mbits":
  mbits,"lower":lower,"ideal":ideal,"cross":cross,"h_q":h_q,"x_final":
  x_final,"emitted":emitted,"e":sP,"total_bits":total_bits,"rows":
  rows,"decode_ok":decode_ok,"decode_final":dstate,"consumed":sP-len
  (stack),"decoded":decoded}
def hI(slot,table_l,r_bits,spread):
 if spread=="bitrev":
  rank=0;x=slot
  for _ in range(r_bits):
   rank=(rank<<1)|(x&1);x>>=1
  return rank
 return(slot*spread)%table_l
def py(seq,table_l=None,alloc="primary",fO="asc",
 sZ=False,end_state=None,i3=None,spread=2654435761):
 seq=list(seq);freq=kd(seq);n,v=len(seq),len(freq)
 if table_l is None:
  table_l=4096 if v<=4096 else 1
  while table_l<2*v:
   table_l<<=1
 elif table_l<v:
  table_l=1
  while table_l<2*v:
   table_l<<=1
 r_bits=int(math.log2(table_l))if table_l>0 else 0
 if fO=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=hH(freq)
 q=p3(freq,table_l,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/table_l)*math.log2(q[x]/table_l)for x in alphabet)if v
  else 0.0)
 ends=[cum[x]+q[x]for x in alphabet];slot_symbol=[];slot_rank=[]
 for slot in range(table_l):
  rank=hI(slot,table_l,r_bits,spread);slot_rank.append(rank)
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
 o3=(list(range(n))if sZ else list(range(n-1,-1,-1)));cur=end_state
 emitted=[];rows=[];nb_by_pos=[0]*n
 for pos in o3:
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
 initial=cur;sP=sum(nb_by_pos)
 if i3 is None:
  i3=r_bits
 total_bits=float(i3+sP)if n else 0.0;stack=list(emitted)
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
 qP=list(reversed(seq))if sZ else list(seq)
 decode_ok=bool(ok and decoded==qP and dstate==end_state and not
  stack)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"l":table_l,"r":
  r_bits,"ideal":ideal,"cross":cross,"h_q":h_q,"slot_symbol":slot_symbol,
  "slot_rank":slot_rank,"slots_of":slots_of,"slot_j":slot_j,"slot_t":
  slot_t,"slot_nb":slot_nb,"initial":initial,"end_state":end_state,
  "emitted":emitted,"e":sP,"total_bits":total_bits,"rows":rows,
  "nb_by_pos":nb_by_pos,"decode_ok":decode_ok,"decode_final":dstate,
  "consumed":sP if decode_ok else 0,"decoded":decoded,"visits":
  visits,"spread":spread}
def gR(m):
 b=0 if m==1 else(m-1).bit_length()
 return b,(1<<b)-m
def gQ(n,m):
 q,rem=divmod(n,m)
 if m==1:
  return q+1
 b,cutoff=gR(m)
 return q+1+(b-1 if rem<cutoff else b)
def e3(n,m,unary="zeros_one"):
 q,rem=divmod(n,m)
 if unary=="ones_zero":
  prefix="1"*q+"0"
 else:
  prefix="0"*q+"1"
 if m==1:
  return prefix
 b,cutoff=gR(m)
 if rem<cutoff:
  return prefix+(format(rem,f"0{b-1}b")if b>1 else"")
 return prefix+format(rem+cutoff,f"0{b}b")
def g5(ids,freq,mode="freq_desc"):
 if mode=="id_asc":
  return hH(freq)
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
def kf(ids,pd="freq_desc",sY=None,unary="zeros_one"):
 ids=list(ids);freq=kd(ids);order=g5(ids,freq,pd)
 ranks={x:i for i,x in enumerate(order)};occ_ranks=[ranks[x]for x in ids]
 if sY is not None:
  m_star=sY
 elif ids:
  m_star=min(range(1,65),key=lambda m:(sum(gQ(r,m)for r in
   occ_ranks),m))
 else:
  m_star=1
 lengths=[gQ(r,m_star)for r in occ_ranks]
 codewords={x:e3(ranks[x],m_star,unary)for x in order}
 bits="".join(codewords[x]for x in ids);decoded=[];pos=0
 b,cutoff=gR(m_star);ok=True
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
def e0(v):
 return 2*(v.bit_length()-1)+1
def eZ(v):
 fl=v.bit_length()-1
 return e0(fl+1)+fl
def e1(v):
 total=1;k=v
 while k>1:
  bits=k.bit_length();total+=bits;k=bits-1
 return total
def gM(v):
 a,b=1,2;k=2
 while b<=v:
  a,b=b,a+b;k+=1
 return k
def fX(v):
 fl=v.bit_length()-1
 return"0"*fl+format(v,"b")
def fT(v):
 fl=v.bit_length()-1;suffix=(format(v-(1<<fl),f"0{fl}b")if fl else"")
 return fX(fl+1)+suffix
def f1(v):
 groups=[];k=v
 while k>1:
  groups.append(format(k,"b"));k=len(groups[-1])-1
 return"".join(reversed(groups))+"0"
def c5(v):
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
def ga(v):
 return"0"*(v-1)+"1"
i9=(("delta",fT,eZ),("gamma",
 fX,e0),("omega",f1,e1)
 ,("fibonacci",c5,gM),("unary",ga,
 lambda v:v))
def gl(bits,pos):
 z=0
 while pos<len(bits)and bits[pos]=="0":
  z+=1;pos+=1
 if pos+z+1>len(bits):
  return None,pos
 return int(bits[pos:pos+z+1],2),pos+z+1
def gk(bits,pos):
 head,pos=gl(bits,pos)
 if head is None:
  return None,pos
 fl=head-1
 if pos+fl>len(bits):
  return None,pos
 suffix=int(bits[pos:pos+fl],2)if fl else 0
 return(1<<fl)+suffix,pos+fl
def gm(bits,pos):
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
fd={"delta":gk,"gamma":gl,"omega":
 gm}
def lY(ids,pd="freq_desc",offset=0):
 ids=list(ids);freq=kd(ids);order=g5(ids,freq,pd)
 ranks={x:i+1 for i,x in enumerate(order)};coded={x:ranks[x]+offset for x in order}
 totals,codewords,lengths={},{},{}
 for label,cw_fn,len_fn in i9:
  codewords[label]={x:cw_fn(coded[x])for x in order}
  lengths[label]={x:len_fn(coded[x])for x in order}
  totals[label]=sum(lengths[label][x]for x in ids)
 occ_lengths=[lengths["delta"][x]for x in ids];decode={}
 for label in("delta","gamma","omega"):
  bits="".join(codewords[label][x]for x in ids);inv={coded[x]:x for x in order}
  decoded,pos,ok=[],0,True
  for _ in ids:
   value,pos=fd[label](bits,pos)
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
def m7(freq,limit=10,oC=False,r8=False,
 fY=False):
 freq={x:f for x,f in freq.items()if f>0};v=len(freq)
 if not v:
  return{},True,limit
 feasible=v<=(1<<limit);used=limit if feasible else nT(v)
 if v==1:
  return{next(iter(freq)):1},feasible,used
 asc=hH(freq);rank={x:i for i,x in enumerate(asc)}
 def tR(x):
  return-rank[x]if r8 else rank[x]
 tS=[(freq[x],0,tR(x),x)for x in asc]
 tS.sort(key=lambda t:(t[0],t[1],t[2]))
 if fY:
  queue=sorted(tS,key=lambda t:(-t[0],repr(t[3])))
 else:
  queue=list(tS)
 for _level in range(used,1,-1):
  rE=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];rE.append((a[0]+b[0],1,len(rE),(a,b)))
  merged=tS+rE
  merged.sort(key=lambda t:(t[0],-t[1]if oC else t[1],t[2]));queue=merged
 lengths={x:0 for x in freq}
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*v-2]:
  count(item)
 return lengths,feasible,used
def tv(ids,limit=10,**kw):
 ids=list(ids);freq=kd(ids)
 lengths,feasible,used=m7(freq,limit,**kw);codewords={}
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
pS="\uffffNYT"
def p2(counts,distinct,m0,kl,gV):
 rank={x:i for i,x in enumerate(distinct)};heap=[]
 for x in distinct:
  if x in counts or gV is not None:
   weight=counts.get(x,0)+(gV or 0.0)
   heap.append((weight,0,x,rank[x],("leaf",x)))
 if kl:
  heap.append((m0,0,pS,len(distinct),("leaf",pS)))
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
def k8(seq,bitstring,distinct,width,mz,m0,
 nc,gV):
 counts={};pos=0;decoded=[];v=len(distinct)
 for _ in range(len(seq)):
  s5=(nc or gV is not None or len(counts)<v)
  root,_paths,su=p2(counts,distinct,m0,s5,
   gV)
  if root is None:
   return False,pos,len(bitstring)-pos
  node=root
  while node[0]!="leaf":
   if pos>=len(bitstring):
    return False,pos,0
   bit=bitstring[pos];pos+=1;node=node[1]if bit=="0"else node[2]
  if node[1]==pS:
   if width:
    chunk=bitstring[pos:pos+width]
    if len(chunk)<width:
     return False,pos,0
    pos+=width;idx=int(chunk,2)
   else:
    idx=0
   if idx>=len(mz):
    return False,pos,len(bitstring)-pos
   symbol=mz[idx]
  else:
   symbol=node[1]
  decoded.append(symbol);counts[symbol]=counts.get(symbol,0)+1
 ok=decoded==list(seq)and pos==len(bitstring)
 return ok,pos,len(bitstring)-pos
def sx(seq,m0=1.0,nc=False,km="id_asc",
 kX=False,hj=False,gV=None):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct)
 if kX:
  width=nT(v+1)
 else:
  width=nT(v)
 if km=="first":
  mz=[]
  for x in seq:
   if x not in mz:
    mz.append(x)
 else:
  mz=list(distinct)
 q0={x:i for i,x in enumerate(mz)};counts={};rows=[];nP=[]
 attributed={};first_pos={};first_bits={};split=[0,0,0];new_count=0;repeat_count=0
 cum=0
 for pos,x in enumerate(seq,1):
  kI=x in counts;ii=counts.get(x,0)
  if hj:
   counts[x]=ii+1
  s5=(nc or gV is not None or len(counts)<v)
  _root,paths,su=p2(counts,distinct,m0,s5,
   gV)
  if kI:
   repeat_count+=1
  else:
   new_count+=1;first_pos[x]=pos
  if gV is not None or kI or hj:
   code=paths[x]
   if kI:
    split[2]+=len(code)
   else:
    split[0]+=len(code)
  else:
   ry=paths[pS];fixed=format(q0[x],"b").zfill(width)if width else""
   code=ry+fixed;split[0]+=len(ry);split[1]+=width
  if not kI:
   first_bits[x]=len(code)
  cum+=len(code);nP.append(code);attributed[x]=attributed.get(x,0)+len(code)
  rows.append((pos,x,kI,ii,code,len(code),cum))
  if not hj:
   counts[x]=ii+1
 bitstring="".join(nP)
 gU=(nc or gV is not None or len(counts)<v)
 _root,final_paths,final_depths=p2(counts,distinct,m0,
  gU,gV)
 if hj:
  decode_ok=False;consumed=0;trailing=len(bitstring)
 elif seq:
  decode_ok,consumed,trailing=k8(seq,bitstring,distinct,width,
   mz,m0,nc,gV)
 else:
  decode_ok,consumed,trailing=True,0,0
 return{"total":cum,"rows":rows,"bitstring":bitstring,"occ_lengths":[r[5]
  for r in rows],"attributed":attributed,"first_pos":first_pos,
  "first_bits":first_bits,"split":tuple(split),"new_count":new_count,
  "repeat_count":repeat_count,"final_paths":final_paths,"final_depths":
  final_depths,"decode_ok":decode_ok,"consumed":consumed,"trailing":
  trailing,"width":width,"distinct":distinct}
def gB(seq):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct);width=nT(v)
 rank={x:i for i,x in enumerate(distinct)};counts={};total=0;pop=heapq.heappop
 push=heapq.heappush;s3=heapq.heapify
 for x in seq:
  nyt=x not in counts;leaves=[(c,0,s,rank[s],s==x)for s,c in counts.items()]
  if len(counts)<v:
   leaves.append((1.0,0,pS,v,nyt))
  s3(leaves);seqn=v+1;depth=0
  while len(leaves)>1:
   w1,h1,m1,_a,c1=pop(leaves);w2,h2,m2,_b,c2=pop(leaves);qx=c1 or c2
   if qx:
    depth+=1
   push(leaves,(w1+w2,1+(h1 if h1>h2 else h2),m1 if m1<m2 else m2,seqn,
    qx))
   seqn+=1
  total+=depth+(width if nyt else 0);counts[x]=counts.get(x,0)+1
 return total
def lr(seq,i,window,max_len,overlap,kU):
 n=len(seq);qp,best_d=0,0;ti=min(max_len,n-i)
 for d in range(1,min(window,i)+1):
  ell=0;limit=ti if overlap else min(ti,d)
  while ell<limit and seq[i+ell]==seq[i-d+ell]:
   ell+=1
  if ell>qp or(kU and ell==qp and ell>0):
   qp,best_d=ell,d
   if qp==ti and not kU:
    break
 return qp,best_d
def oS(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,kU=False,iD=True,mV=True,gY=
 "sorted",width_v=None):
 seq=list(seq);n=len(seq);v=len(set(seq))if width_v is None else width_v
 width=nT(v)if v>1 else 0;mG=(1 if iD else 0)+width
 n5=nT(window)if window>1 else 0
 q5=nT(max_len-min_match+1)if max_len>=min_match else 0;tokens=[]
 allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter();cum=0;i=0
 while i<n:
  ell,d=lr(seq,i,window,max_len,overlap,kU)
  iq=ell<min_match
  if lazy and not iq and i+1<n:
   qM,ss=lr(seq,i+1,window,max_len,overlap,kU
    )
   if qM>=ell+1:
    iq=True
  if iq:
   charge=mG;cum+=charge
   tokens.append((i+1,"literal",seq[i],1,charge,cum,(seq[i],)));allocated[i]+=charge
   lit_counts[seq[i]]+=1;i+=1
  else:
   charge=((1 if mV else 0)+n5+q5);cum+=charge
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
def hB(seq,order):
 freq=kd(seq)
 if order=="freq_desc":
  return[x for x,_f in sorted(freq.items(),key=lambda kv:(-kv[1],repr(kv[
   0])))]
 if order=="first":
  seen=[]
  for x in seq:
   if x not in seen:
    seen.append(x)
  return seen
 return hH(freq)
def mO(codes,initial,offset=0,cap=None,qv=None,mW=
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
  out.extend(cur);skip=(mW is not None and len(prev)>=mW)
  if not skip:
   if cap is not None and qv=="freeze"and next_code>=cap:
    pass
   else:
    dictionary[next_code]=prev+(cur[0],);next_code+=1
    if cap is not None and qv=="reset"and next_code>=cap and cap>len(
     initial):
     dictionary={offset+i:(x,)for i,x in enumerate(initial)}
     next_code=offset+len(initial)
  prev=cur
 return{"ok":ok,"out":out,"kwkwk":kwkwk,"final_size":len(dictionary),
  "next_code":next_code}
def rm(seq,order="sorted",offset=0,cap=None,qv=None,
 mW=None,nw="primary",width_v=None):
 seq=list(seq);n=len(seq);initial=hB(seq,order);v=len(initial)
 dictionary={(x,):offset+i for i,x in enumerate(initial)};next_code=offset+v;raw=[]
 additions=[]
 if n:
  w=(seq[0],);start=1
  for i in range(1,n):
   c=seq[i]
   if mW is not None and len(w)>=mW:
    raw.append((start,dictionary[w],w,next_code));w=(c,);start=i+1
   elif w+(c,)in dictionary:
    w=w+(c,)
   else:
    raw.append((start,dictionary[w],w,next_code))
    if cap is not None and qv=="freeze"and next_code>=cap:
     pass
    else:
     phrase=w+(c,);dictionary[phrase]=next_code
     additions.append((next_code,phrase,len(phrase),len(raw)));next_code+=1
     if cap is not None and qv=="reset"and next_code>=cap and cap>v:
      dictionary={(x,):offset+j for j,x in enumerate(initial)};next_code=offset+v
    w=(c,);start=i+1
  raw.append((start,dictionary[w],w,next_code))
 final_size=len(dictionary);widths=[]
 for _start,code,sv,tn in raw:
  if nw=="fixed_final":
   width=nT(max(2,final_size))
  elif nw=="fixed_initial":
   vv=v if width_v is None else width_v;width=max(1,nT(vv))
  elif nw=="code_value":
   width=max(1,code.bit_length())
  elif v<=1:
   width=1
  elif offset:
   width=max(1,nT(tn+1))
  else:
   width=max(1,nT(tn))
  widths.append(width)
 emissions=[];allocated=[0.0]*n;contain_counts=Counter();multi_counts=Counter();cum=0
 for idx,((start,code,phrase,tn),width)in enumerate(zip(raw,widths),
  1):
  cum+=width;emissions.append((idx,start,code,phrase,len(phrase),width,cum,tn))
  for j,x in enumerate(phrase):
   allocated[start-1+j]+=width/len(phrase)
   if len(phrase)>1:
    multi_counts[x]+=1
  for x in set(phrase):
   contain_counts[x]+=1
 dec=mO([e[2]for e in emissions],initial,offset=offset,cap=cap,
  qv=qv,mW=mW)
 return{"total":cum,"emissions":emissions,"additions":additions,
  "allocated":allocated,"contain_counts":contain_counts,"multi_counts":
  multi_counts,"final_size":final_size,"final_next_code":next_code,
  "decode_ok":dec["ok"]and dec["out"]==seq,"covered":len(dec["out"]),
  "trailing":0,"kwkwk":dec["kwkwk"],"decoder_final_size":dec["final_size"
  ]}
def cx(freq,alphabet,limit=15):
 used=[x for x in alphabet if freq.get(x,0)>0];lengths={x:0 for x in alphabet}
 m=len(used)
 if not m:
  return lengths
 if m==1:
  lengths[used[0]]=1
  return lengths
 feasible=m<=(1<<limit);nr=limit if feasible else nT(m)
 order={x:i for i,x in enumerate(alphabet)}
 tS=sorted([(freq[x],0,order[x],x)for x in used],key=lambda t:(t[0],
  t[1],t[2]))
 queue=list(tS)
 for _level in range(nr,1,-1):
  rE=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];rE.append((a[0]+b[0],1,len(rE),(a,b)))
  queue=sorted(tS+rE,key=lambda t:(t[0],t[1],t[2]))
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*m-2]:
  count(item)
 return lengths
def lc(lengths,alphabet):
 codes={};code,prev=0,0
 for x in sorted((x for x in alphabet if lengths.get(x,0)>0),key=lambda x
  :(lengths[x],alphabet.index(x))):
  ln=lengths[x];code<<=(ln-prev);codes[x]=format(code,"b").zfill(ln);code+=1;prev=ln
 return codes
def im(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,kU=False,header_mode="primary",j0=4,ro=15,
 qS=False,mh=False,qw=False,iF=False,
 dx=None):
 seq=list(seq);n=len(seq);distinct=hH(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if iF:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lr(seq,i,window,max_len,overlap,kU)
  iq=ell<min_match
  if lazy and not iq and i+1<n:
   qM,_dn=lr(seq,i+1,window,max_len,overlap,kU)
   if qM>=ell+1:
    iq=True
  if iq:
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
 if qw:
  alphabet=(distinct+len_syms+[("dist",d)for d in dist_alphabet]+[("eob",
   )])
  freq=Counter(ll_freq)
  for d,c in dist_freq.items():
   freq[("dist",d)]+=c
  lengths=cx(freq,alphabet,ro)
  ll_lengths={x:lengths[x]for x in ll_alphabet}
  dist_lengths={d:lengths[("dist",d)]for d in dist_alphabet}
  codes=lc(lengths,alphabet)
  rb={x:codes[x]for x in ll_alphabet if x in codes}
  lX={d:codes[("dist",d)]for d in dist_alphabet if("dist",d)in
   codes}
 else:
  if qS:
   w_ll=nT(v+16)if v+16>1 else 1;ll_lengths={x:w_ll for x in ll_alphabet}
  else:
   ll_lengths=cx(ll_freq,ll_alphabet,ro)
  if mh:
   dist_lengths={d:6 for d in dist_alphabet}
  else:
   dist_lengths=cx(dist_freq,dist_alphabet,ro)
  rb=lc(ll_lengths,ll_alphabet)
  lX=lc(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 elif header_mode=="three_only":
  header=3
 elif qw:
  header=3+j0*len(alphabet)
 else:
  mH=(len(ll_alphabet)if dx is None else
   dx)
  header=(3+j0*mH+j0*window)
 tokens=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;lD=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   ll_len=ll_lengths[arg];d_len=0;charge=ll_len;shown=arg
   lD.append(rb[arg]);lit_counts[arg]+=1;covering_counts[arg]+=1
  else:
   ll_len=ll_lengths[("len",ell)];d_len=dist_lengths[arg];charge=ll_len+d_len
   shown=(ell,arg);lD.append(rb[("len",ell)])
   lD.append(lX[arg])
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
 lD.append(rb[("eob",)]);bits="".join(lD)
 rev_ll={c:x for x,c in rb.items()}
 rT={c:x for x,c in lX.items()}
 max_ll=max((len(c)for c in rev_ll),default=0)
 max_d=max((len(c)for c in rT),default=0);decoded=[];pos=0;ok=True;trailing=0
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
    if bits[pos:end]in rT:
     hit_d=bits[pos:end]
     break
   if hit_d is None:
    ok=False
    break
   pos+=len(hit_d);d=rT[hit_d]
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
def ev(seq,pos,gN,mode):
 if mode=="single":
  return 0
 if gN:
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
  if gN:
   return 0
  return 1 if base in(1,2)else 2
 if mode=="eight":
  return 2*base+(pos%2)
 raise ValueError(mode)
def cN(mode):
 return{"primary":4,"single":1,"two":3,"eight":8}[mode]
def jQ(seq,window=128,max_len=24,min_match=2,overlap=True,lazy=
 False,kU=False,ih="primary",pk=4,j0=4
 ,header_mode="primary",ro=15,iF=False):
 seq=list(seq);n=len(seq);distinct=hH(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if iF:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lr(seq,i,window,max_len,overlap,kU)
  iq=ell<min_match
  if lazy and not iq and i+1<n:
   qM,_dn=lr(seq,i+1,window,max_len,overlap,kU)
   if qM>=ell+1:
    iq=True
  if iq:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 ig=[];tu=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   tu.append((start,arg))
  else:
   pr=tu[0][0]if tu else start
   ig.append((pr,list(tu),ell,arg));tu=[]
 if tu:
  ig.append((tu[0][0],list(tu),0,0))
 n_ctx=cN(ih);lit_freq=[Counter()for _ in range(n_ctx)]
 lit_contexts={};gN=True
 for _start,lits,_ell,_d in ig:
  for pos1,sym in lits:
   ctx=ev(seq,pos1-1,gN,ih);gN=False
   lit_contexts[pos1]=ctx;lit_freq[ctx][sym]+=1
 lit_lengths=[cx(lit_freq[c],distinct,64 if ro is
  None else ro)for c in range(n_ctx)]
 oG=[lc(lit_lengths[c],distinct)for c in range(n_ctx)]
 nY=sorted({(len(lits),ell)for _s,lits,ell,_d in ig})
 cmd_alphabet=nY+[("eob",)];cmd_freq=Counter()
 for _s,lits,ell,_d in ig:
  cmd_freq[(len(lits),ell)]+=1
 cmd_freq[("eob",)]+=1
 cmd_lengths=cx(cmd_freq,cmd_alphabet,64 if ro is
  None else ro)
 nX=lc(cmd_lengths,cmd_alphabet)
 dist_alphabet=([("short",k)for k in range(pk)]+[("dist",d)for d
  in range(1,window+1)])
 dist_freq=Counter();ring=[];ring_hits=[0]*pk;explicit=0;ic=[]
 for _s,_lits,ell,d in ig:
  if not ell:
   ic.append(None)
   continue
  if pk and d in ring:
   slot=ring.index(d);sym=("short",slot);ring_hits[slot]+=1
  else:
   sym=("dist",d);explicit+=1
  dist_freq[sym]+=1;ic.append(sym)
  if pk:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:pk]
 dist_lengths=cx(dist_freq,dist_alphabet,64 if ro
  is None else ro)
 lX=lc(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 else:
  header=(6+2+j0*(n_ctx*v+len(cmd_alphabet)+len(dist_alphabet))+
   10*(len(cmd_alphabet)-1))
 commands=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;lD=[]
 for idx,(start,lits,ell,d)in enumerate(ig,1):
  pair=(len(lits),ell);sF=cmd_lengths[pair];lD.append(nX[pair])
  q9=[];contexts=[]
  for pos1,sym in lits:
   ctx=lit_contexts[pos1];contexts.append(ctx);ln=lit_lengths[ctx][sym]
   q9.append(ln);lD.append(oG[ctx][sym]);allocated[pos1-1]+=ln
   lit_counts[sym]+=1
  qI=0
  if ell:
   sym_d=ic[idx-1];qI=dist_lengths[sym_d]
   lD.append(lX[sym_d]);lR=start+len(lits)
   for j in range(ell):
    allocated[lR-1+j]+=(sF+qI)/ell
    covered_counts[seq[lR-1+j]]+=1
  charge=sF+sum(q9)+qI;payload+=charge
  commands.append((idx,start,len(lits),ell,d,tuple(contexts),sF,
   qI,tuple(q9),sum(q9),charge,payload))
  ij=[sym for _p,sym in lits]
  if ell:
   cs=start+len(lits);ij+=seq[cs-1:cs-1+ell]
  for x in set(ij):
   covering_counts[x]+=1
 eob_len=cmd_lengths[("eob",)];payload+=eob_len
 lD.append(nX[("eob",)]);bits="".join(lD)
 tG={c:x for x,c in nX.items()}
 tH=[{c:x for x,c in codes.items()}for codes in oG]
 rT={c:x for x,c in lX.items()}
 th=max((len(c)for c in tG),default=0)
 tj=[max((len(c)for c in rev),default=0)for rev in tH]
 rp=max((len(c)for c in rT),default=0)
 def rO(rev,pos,maxlen):
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];pos=0;ok=True;trailing=0;qG=[];dp=True
 while True:
  sym,pos2=rO(tG,pos,th)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   trailing=len(bits)-pos
   break
  ins,ell=sym
  for _ in range(ins):
   if ih=="single":
    ctx=0
   elif dp:
    base=0;ctx=(2*base+(len(decoded)%2)if ih=="eight"else base)
   else:
    prev=decoded[-1]
    if isinstance(prev,str)and prev.startswith("_"):
     base=1
    elif isinstance(prev,str)and prev[:1].isupper():
     base=2
    else:
     base=3
    if ih=="primary":
     ctx=base
    elif ih=="two":
     ctx=1 if base in(1,2)else 2
    else:
     ctx=2*base+(len(decoded)%2)
   dp=False;lit,pos2=rO(tH[ctx],pos,tj[ctx])
   if lit is None:
    ok=False
    break
   pos=pos2;decoded.append(lit)
  if not ok:
   break
  if ell:
   dsym,pos2=rO(rT,pos,rp)
   if dsym is None:
    ok=False
    break
   pos=pos2
   if dsym[0]=="short":
    if dsym[1]>=len(qG):
     ok=False
     break
    d=qG[dsym[1]]
   else:
    d=dsym[1]
   if d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
   if pk:
    qG=[d]+[x for x in qG if x!=d];qG=qG[:pk]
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
def le(t5,alphabet,table_l):
 v=len(alphabet)
 if not v:
  return{}
 q={x:1 for x in alphabet};rest=table_l-v
 tV=sum(t5.get(x,0)for x in alphabet)
 if rest<=0 or tV<=0:
  return q
 raw={x:rest*t5.get(x,0)/tV for x in alphabet}
 base={x:math.floor(raw[x])for x in alphabet}
 for x in alphabet:
  q[x]+=base[x]
 rem=rest-sum(base.values())
 order=sorted(alphabet,key=lambda x:(-(raw[x]-base[x]),-t5.get(x,0),
  repr(x)))
 for x in order[:rem]:
  q[x]+=1
 return q
def pR(seq,window=128,max_len=24,min_match=3,overlap=True,lazy=
 False,kU=False,pk=3,fse_l=4096,iE="fse",
 j0=4,header_mode="primary",ro=15,iF=False):
 seq=list(seq);n=len(seq);distinct=hH(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if iF:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lr(seq,i,window,max_len,overlap,kU)
  iq=ell<min_match
  if lazy and not iq and i+1<n:
   qM,_dn=lr(seq,i+1,window,max_len,overlap,kU)
   if qM>=ell+1:
    iq=True
  if iq:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 r1=[];tu=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   tu.append((start,arg))
  else:
   pu=tu[0][0]if tu else start
   r1.append((pu,list(tu),ell,arg));tu=[]
 if tu:
  r1.append((tu[0][0],list(tu),0,0))
 gW=[];kp=[]
 for _s,lits,_ell,_d in r1:
  for pos1,sym in lits:
   gW.append(pos1);kp.append(sym)
 lit_n=len(kp);lit_freq=Counter(kp);table_l=fse_l
 while table_l<max(2,v):
  table_l<<=1
 r_bits=int(math.log2(table_l));q=le(lit_freq,distinct,table_l);cum={};run=0
 for x in distinct:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in distinct};nb_by_pos={}
 if iE=="huffman":
  lit_lengths=cx(lit_freq,distinct,64 if ro is
   None else ro)
  for pos1,sym in zip(gW,kp):
   nb_by_pos[pos1]=lit_lengths[sym]
  renorm_bits=sum(nb_by_pos.values());final_bits=0;lit_bits=renorm_bits
  ke=list(kp);fse_ok=True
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
   x=kp[idx];found=None
   for nb in range(r_bits+1):
    t=cur>>nb
    if q[x]<=t<2*q[x]and nb==r_bits-(t.bit_length()-1):
     found=(t-q[x],nb,t)
     break
   if found is None:
    raise ValueError("FSE encode state")
   j,nb,t=found;emitted.append(cur-(t<<nb));nb_by_pos[gW[idx]]=nb
   cur=table_l+slots_of[x][j]
  initial=cur;renorm_bits=sum(nb_by_pos.values());final_bits=r_bits if lit_n else 0
  lit_bits=renorm_bits+final_bits;stack=list(emitted);dstate=initial;ke=[]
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
   ke.append(x);t=slot_t[slot];nb=slot_nb[slot]
   value=stack.pop()if stack else 0;dstate=(t<<nb)+value
  fse_ok=bool(fse_ok and ke==kp and dstate==table_l and
   not stack)
 ll_values=sorted({len(lits)for _s,lits,_e,_d in r1})
 ll_alphabet=ll_values+[("eob",)]
 ll_freq=Counter(len(lits)for _s,lits,_e,_d in r1);ll_freq[("eob",)]+=1
 ml_alphabet=sorted({ell for _s,_l,ell,_d in r1 if ell})
 ml_freq=Counter(ell for _s,_l,ell,_d in r1 if ell);ring=[]
 ring_hits=[0]*pk;explicit=0;repeat_n=0;nf=[]
 for _s,_lits,ell,d in r1:
  if not ell:
   nf.append(None)
   continue
  if pk and d in ring:
   slot=ring.index(d);sym=("R",slot+1);ring_hits[slot]+=1;repeat_n+=1
  else:
   sym=("OF",d);explicit+=1
  nf.append(sym)
  if pk:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:pk]
 m5={s for s in nf if s}
 of_alphabet=([("R",k+1)for k in range(pk)if("R",k+1)in m5
  ]+sorted((s for s in m5 if s[0]=="OF"),key=lambda s:s[1]))
 of_freq=Counter(s for s in nf if s)
 limit=64 if ro is None else ro
 ll_lengths=cx(ll_freq,ll_alphabet,limit)
 ml_lengths=cx(ml_freq,ml_alphabet,limit)
 of_lengths=cx(of_freq,of_alphabet,limit)
 rb=lc(ll_lengths,ll_alphabet)
 rr=lc(ml_lengths,ml_alphabet)
 rB=lc(of_lengths,of_alphabet)
 du=sum(1 for s in of_alphabet if s[0]=="OF")
 if header_mode=="excluded":
  header=0
 else:
  header=(8+j0*(v+len(ll_alphabet)+len(ml_alphabet)+len(
   of_alphabet))+6*(len(ll_values)+len(ml_alphabet))+8*du)
 sequences=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 rZ=0;lU=0;lD=[];j6=ratio(final_bits,lit_n)
 for idx,(start,lits,ell,d)in enumerate(r1,1):
  ll=len(lits);ll_len=ll_lengths[ll];ml_len=ml_lengths[ell]if ell else 0
  of_sym=nf[idx-1];of_len=of_lengths[of_sym]if ell else 0
  lit_nb=sum(nb_by_pos[pos1]for pos1,_sym in lits)
  for pos1,_sym in lits:
   allocated[pos1-1]+=nb_by_pos[pos1]+j6
  if ell:
   lR=start+ll
   for j in range(ell):
    allocated[lR-1+j]+=(ll_len+ml_len+of_len)/ell
    covered_counts[seq[lR-1+j]]+=1
  charge=lit_nb+ll_len+ml_len+of_len;lU+=charge
  rZ+=ll_len+ml_len+of_len;lD.append(rb[ll])
  if ell:
   lD.append(rr[ell]);lD.append(rB[of_sym])
  lP=(of_sym[0]+str(of_sym[1])if of_sym and of_sym[0]=="R"else d)
  sequences.append((idx,start,ll,ell,d,lP,lit_nb,ll_len,ml_len,
   of_len,charge,lU))
  ij=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;ij+=seq[cs-1:cs-1+ell]
  for x in set(ij):
   covering_counts[x]+=1
 eob_len=ll_lengths[("eob",)];rZ+=eob_len;lD.append(rb[("eob",)])
 bits="".join(lD);payload=lit_bits+rZ
 rev_ll={c:x for x,c in rb.items()};rev_ml={c:x for x,c in rr.items()}
 rev_of={c:x for x,c in rB.items()}
 def rO(rev,pos):
  maxlen=max((len(c)for c in rev),default=0)
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];oI=list(ke);pos=0;ok=fse_ok;qG=[]
 while ok:
  sym,pos2=rO(rev_ll,pos)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   break
  ll=sym
  if ll>len(oI):
   ok=False
   break
  decoded.extend(oI[:ll]);oI=oI[ll:]
  if len(decoded)==n:
   continue
  if len(decoded)>n:
   ok=False
   break
  ml,pos2=rO(rev_ml,pos)
  if ml is None:
   ok=False
   break
  pos=pos2;of_sym,pos2=rO(rev_of,pos)
  if of_sym is None:
   ok=False
   break
  pos=pos2
  if of_sym[0]=="R":
   if of_sym[1]-1>=len(qG):
    ok=False
    break
   d=qG[of_sym[1]-1]
  else:
   d=of_sym[1]
  if d>len(decoded)or not d:
   ok=False
   break
  for _ in range(ml):
   decoded.append(decoded[-d])
  if pk:
   qG=[d]+[x for x in qG if x!=d];qG=qG[:pk]
 trailing=len(bits)-pos;consumed=lit_bits+pos
 ok=bool(ok and decoded==seq and not oI and pos==rZ==len(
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
def rg(seq,window=256,max_len=64,min_match=4,overlap=True,lazy=
 False,kU=False,iO=16,iE="fixed",nm=
 8,header_mode="primary",iF=False):
 seq=list(seq);n=len(seq);distinct=hH(set(seq));v=len(distinct)
 width_v=max(1,nT(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if iF:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lr(seq,i,window,max_len,overlap,kU)
  iq=ell<min_match
  if lazy and not iq and i+1<n:
   qM,_dn=lr(seq,i+1,window,max_len,overlap,kU)
   if qM>=ell+1:
    iq=True
  if iq:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 r1=[];tu=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   tu.append((start,arg))
  else:
   pu=tu[0][0]if tu else start
   r1.append((pu,list(tu),ell,arg));tu=[]
 if tu:
  r1.append((tu[0][0],list(tu),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in r1 for _p,sym in lits)
 if iE=="huffman":
  lit_lengths=cx(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def ol(x):
  return 0 if x<15 else(x-15)//255+1
 header=0 if header_mode=="excluded"else 64;sequences=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();lU=0
 split={"token":0,"ll_ext":0,"ml_ext":0,"offset":0,"literal":0}
 for idx,(start,lits,ell,d)in enumerate(r1,1):
  ll=len(lits);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
  ll_ext=8*ol(ll);ml_ext=8*ol(ell-4)if ell else 0
  rC=iO if ell else 0
  charge=(nm+ll_ext+ml_ext+rC+lit_bits);lU+=charge
  split["token"]+=nm;split["ll_ext"]+=ll_ext;split["ml_ext"]+=ml_ext
  split["offset"]+=rC;split["literal"]+=lit_bits
  for pos1,sym in lits:
   allocated[pos1-1]+=lit_lengths[sym]
  if ell:
   lR=start+ll;per=(nm+ll_ext+ml_ext+rC)/ell
   for j in range(ell):
    allocated[lR-1+j]+=per;covered_counts[seq[lR-1+j]]+=1
  sequences.append((idx,start,ll,ell,d,nm,lit_bits,ll_ext,ml_ext,
   rC,charge,lU))
  ij=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;ij+=seq[cs-1:cs-1+ell]
  for x in set(ij):
   covering_counts[x]+=1
 payload=lU;decoded=[]
 oI=[sym for _s,lits,_e,_d in r1 for _p,sym in lits];ok=True
 for _start,lits,ell,d in r1:
  ll=len(lits)
  if ll>len(oI):
   ok=False
   break
  decoded.extend(oI[:ll]);oI=oI[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=header+payload;ok=bool(ok and decoded==seq and not oI)
 return{"total":total,"header":header,"payload":payload,"sequences":
  sequences,"raw":raw,"allocated":allocated,"lit_freq":lit_freq,
  "lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def kS(seq,window=65536,max_len=64,min_match=4,overlap=True,lazy
 =False,kU=False,n0="cheapest",iE="fixed",
 g2="primary",r9="primary",iF=False):
 seq=list(seq);n=len(seq);distinct=hH(set(seq));v=len(distinct)
 width_v=max(1,nT(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if iF:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lr(seq,i,window,max_len,overlap,kU)
  iq=ell<min_match
  if lazy and not iq and i+1<n:
   qM,_dn=lr(seq,i+1,window,max_len,overlap,kU)
   if qM>=ell+1:
    iq=True
  if iq:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 oc=[];tu=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   tu.append((start,arg))
  else:
   if tu:
    oc.append((tu[0][0],list(tu),0,0));tu=[]
   oc.append((start,[],ell,arg))
 if tu:
  oc.append((tu[0][0],list(tu),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in oc for _p,sym in lits)
 if iE=="huffman":
  lit_lengths=cx(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def px(ll):
  if r9=="extended":
   return 2
  if ll-1<60:
   return 1
  return min(5,1+max(1,(ll-1).bit_length()//8+(1 if(ll-1).bit_length()%8
   else 0)))
 def jV(ell,d):
  if n0=="copy2":
   return 24,"copy_2"
  if n0=="copy4":
   return 40,"copy_4"
  if 4<=ell<=11 and d<2048:
   return 16,"copy_1"
  if d<65536:
   return 24,"copy_2"
  return 40,"copy_4"
 preamble=0
 if g2!="excluded":
  varint=max(1,(n.bit_length()+6)//7 if n else 1);preamble=8*varint
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 lU=0
 split={"preamble":preamble,"literal_tag":0,"literal_payload":0,"copy_1":
  0,"copy_2":0,"copy_4":0}
 for idx,(start,lits,ell,d)in enumerate(oc,1):
  if lits:
   ll=len(lits);tag=8*px(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;lU+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    lU))
   ij=[sym for _p,sym in lits]
  else:
   charge,label=jV(ell,d);lU+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,lU))
   ij=seq[start-1:start-1+ell]
  for x in set(ij):
   covering_counts[x]+=1
 payload=lU;decoded=[]
 oI=[sym for _s,lits,_e,_d in oc for _p,sym in lits];ok=True
 for _start,lits,ell,d in oc:
  ll=len(lits)
  if ll>len(oI):
   ok=False
   break
  decoded.extend(oI[:ll]);oI=oI[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=preamble+payload;ok=bool(ok and decoded==seq and not oI)
 return{"total":total,"header":preamble,"preamble":preamble,"payload":
  payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq":
  lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def rl(seq,window=65536,max_len=64,min_match=3,overlap=True,lazy=
 False,kU=False,n0="cheapest",iE="fixed",
 header_mode="primary",r9="primary",iF=False):
 seq=list(seq);n=len(seq);distinct=hH(set(seq));v=len(distinct)
 width_v=max(1,nT(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if iF:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lr(seq,i,window,max_len,overlap,kU)
  iq=ell<min_match
  if lazy and not iq and i+1<n:
   qM,_dn=lr(seq,i+1,window,max_len,overlap,kU)
   if qM>=ell+1:
    iq=True
  if iq:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 oc=[];tu=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   tu.append((start,arg))
  else:
   if tu:
    oc.append((tu[0][0],list(tu),0,0));tu=[]
   oc.append((start,[],ell,arg))
 if tu:
  oc.append((tu[0][0],list(tu),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in oc for _p,sym in lits)
 if iE=="huffman":
  lit_lengths=cx(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def px(ll):
  if r9=="extended":
   return 2
  if ll<=18:
   return 1
  return 1+(ll-18+254)//255
 def jV(ell,d):
  if n0=="medium":
   return 24,"medium_copy"
  if n0=="long":
   extra=(max(0,ell-33)+254)//255
   return 24+8*extra,"long_copy"
  if ell<=8 and d<=16384:
   return 16,"short_copy"
  if ell<=33 and d<=49151:
   return 24,"medium_copy"
  extra=(max(0,ell-33)+254)//255
  return 24+8*extra,"long_copy"
 mq=0
 if header_mode!="excluded":
  mq=48
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 lU=0
 split={"header":mq//2,"literal_tag":0,"literal_payload":0,
  "short_copy":0,"medium_copy":0,"long_copy":0,"eos":mq//2}
 for idx,(start,lits,ell,d)in enumerate(oc,1):
  if lits:
   ll=len(lits);tag=8*px(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;lU+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    lU))
   ij=[sym for _p,sym in lits]
  else:
   charge,label=jV(ell,d);lU+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,lU))
   ij=seq[start-1:start-1+ell]
  for x in set(ij):
   covering_counts[x]+=1
 payload=lU;decoded=[]
 oI=[sym for _s,lits,_e,_d in oc for _p,sym in lits];ok=True
 for _start,lits,ell,d in oc:
  ll=len(lits)
  if ll>len(oI):
   ok=False
   break
  decoded.extend(oI[:ll]);oI=oI[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=mq+payload;ok=bool(ok and decoded==seq and not oI)
 return{"total":total,"header":mq,"preamble":mq,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def oP(seq,window=4096,max_len=273,min_match=2,overlap=True,lazy=
 False,kU=False,rP=4,iE="fixed",header_mode=
 "primary",iF=False):
 seq=list(seq);n=len(seq);distinct=hH(set(seq));v=len(distinct)
 width_v=max(1,nT(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if iF:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lr(seq,i,window,max_len,overlap,kU)
  iq=ell<min_match
  if lazy and not iq and i+1<n:
   qM,_dn=lr(seq,i+1,window,max_len,overlap,kU)
   if qM>=ell+1:
    iq=True
  if iq:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 lit_freq=Counter(arg for _s,kind,arg,_e in raw if kind=="literal")
 if iE=="huffman":
  lit_lengths=cx(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 104
 end_marker=0 if header_mode=="excluded"else 32;mp=header+end_marker
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 lU=0
 split={"header":header,"literal":0,"rep_match":0,"explicit_match":0,
  "end_marker":end_marker}
 ring=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   charge=2+lit_lengths[arg];pj= -1;d=0;split["literal"]+=charge
   allocated[start-1]+=charge;ij=[arg]
  else:
   d=arg;q6=nT(ell)
   if rP>0 and d in ring:
    pj=ring.index(d);charge=4+q6;split["rep_match"]+=charge
   else:
    pj= -1;charge=20+q6;split["explicit_match"]+=charge
   if rP>0:
    if d in ring:
     ring.remove(d)
    ring.insert(0,d);del ring[rP:]
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   ij=seq[start-1:start-1+ell]
  lU+=charge
  elements.append((idx,kind,start,ell,d,pj,charge,lU))
  for x in set(ij):
   covering_counts[x]+=1
 payload=lU;decoded=[];ok=True
 for _s,kind,arg,ell in raw:
  if kind=="literal":
   decoded.append(arg)
  else:
   if not arg or arg>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-arg])
 total=mp+payload;ok=bool(ok and decoded==seq)
 return{"total":total,"header":mp,"preamble":mp,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "ring":list(ring),"covered_counts":covered_counts,"covering_counts":
  covering_counts,"distinct":distinct,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0}
def rj(seq,window=8192,max_len=262,min_match=3,overlap=True,lazy=
 False,kU=False,tI=32,iE="fixed",header_mode=
 "primary",pA=8,iF=False):
 seq=list(seq);n=len(seq);distinct=hH(set(seq));v=len(distinct)
 width_v=max(1,nT(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if iF:
   raw.append(("literal",i));i+=1
   continue
  ell,d=lr(seq,i,window,max_len,overlap,kU)
  iq=ell<min_match
  if lazy and not iq and i+1<n:
   qM,_dn=lr(seq,i+1,window,max_len,overlap,kU)
   if qM>=ell+1:
    iq=True
  if iq:
   raw.append(("literal",i));i+=1
  else:
   raw.append(("match",i,d,ell));i+=ell
 grouped=[];j=0
 while j<len(raw):
  if raw[j][0]=="match":
   grouped.append(raw[j]);j+=1
   continue
  start=raw[j][1];run=0
  while(j<len(raw)and raw[j][0]=="literal"and run<tI):
   run+=1;j+=1
  grouped.append(("literal",start,run))
 lit_freq=Counter()
 for item in grouped:
  if item[0]=="literal":
   for x in seq[item[1]:item[1]+item[2]]:
    lit_freq[x]+=1
 if iE=="huffman":
  lit_lengths=cx(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;elements=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();lU=0
 split={"control":0,"literal_payload":0,"short_match":0,"long_match":0}
 for idx,item in enumerate(grouped,1):
  if item[0]=="literal":
   _k,start,ll=item;iT=sum(lit_lengths[x]for x in seq[start:start+ll])
   charge=8+iT;split["control"]+=8;split["literal_payload"]+=iT
   per=charge/ll
   for t in range(ll):
    allocated[start+t]+=per
   ij=seq[start:start+ll]
   elements.append((idx,"literal",start+1,ll,0,charge,lU+charge))
  else:
   _k,start,d,ell=item
   if ell<=pA:
    charge=16;split["short_match"]+=charge
   else:
    charge=24;split["long_match"]+=charge
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   ij=seq[start:start+ell]
   elements.append((idx,"match",start+1,ell,d,charge,lU+charge))
  lU+=charge
  for x in set(ij):
   covering_counts[x]+=1
 payload=lU;decoded=[];ok=True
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
def oO(seq,window=1024,max_len=10,min_match=3,overlap=True,lazy=
 False,kU=False,block=8,iE="fixed",header_mode=
 "primary",match_charge=16,iF=False):
 seq=list(seq);n=len(seq);distinct=hH(set(seq));v=len(distinct)
 width_v=max(1,nT(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if iF:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=lr(seq,i,window,max_len,overlap,kU)
  iq=ell<min_match
  if lazy and not iq and i+1<n:
   qM,_dn=lr(seq,i+1,window,max_len,overlap,kU)
   if qM>=ell+1:
    iq=True
  if iq:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if iE=="huffman":
  lit_lengths=cx(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;s6=len(raw)
 blocks=(s6+block-1)//block if s6 else 0;full_blocks=s6//block
 partial_items=s6%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();lU=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  jO=block if idx<=full_blocks*block else partial_items
  mU=8.0/jO if jO else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+mU
   allocated[start]+=charge;ij=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+mU;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   ij=seq[start:start+ell]
  lU+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),lU if lU!=int(lU)else int(
   lU)))
  for x in set(ij):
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
def oR(seq,window=4096,max_len=18,min_match=3,overlap=True,lazy=
 False,kU=False,block=8,iE="fixed",header_mode=
 "primary",match_charge=16,iF=False):
 seq=list(seq);n=len(seq);distinct=hH(set(seq));v=len(distinct)
 width_v=max(1,nT(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if iF:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=lr(seq,i,window,max_len,overlap,kU)
  iq=ell<min_match
  if lazy and not iq and i+1<n:
   qM,_dn=lr(seq,i+1,window,max_len,overlap,kU)
   if qM>=ell+1:
    iq=True
  if iq:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if iE=="huffman":
  lit_lengths=cx(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;s6=len(raw)
 blocks=(s6+block-1)//block if s6 else 0;full_blocks=s6//block
 partial_items=s6%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();lU=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  jO=block if idx<=full_blocks*block else partial_items
  mU=8.0/jO if jO else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+mU
   allocated[start]+=charge;ij=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+mU;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   ij=seq[start:start+ell]
  lU+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),lU if lU!=int(lU)else int(
   lU)))
  for x in set(ij):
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
def hA(pos):
 for limit,bits in((16,12),(32,11),(64,10),(128,9),(256,8),(512,7),(1024,
  6),(2048,5)):
  if pos<limit:
   return bits
 return 4
def mL(seq,window=4096,chunk_size=4096,min_match=3,overlap=True,
 lazy=False,kU=False,block=8,iE="fixed",header_mode=
 "primary",match_charge=16,iF=False,dv=None):
 seq=list(seq);n=len(seq);distinct=hH(set(seq));v=len(distinct)
 width_v=max(1,nT(v))if v>1 else 1
 chunks=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[];raw=[]
 for ci,chunk in enumerate(chunks):
  base=ci*chunk_size;i=0
  while i<len(chunk):
   if iF:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
    continue
   lb=dv if dv else hA(i);cap=(1<<lb)+2
   eff_w=min(window,i,1<<(16-lb))
   ell,d=lr(chunk,i,eff_w,cap,overlap,kU);iq=ell<min_match
   if lazy and not iq and i+1<len(chunk):
    lb2=dv if dv else hA(i+1)
    qM,_dn=lr(chunk,i+1,min(window,i+1,1<<(16-lb2)),(1<<lb2
     )+2,overlap,kU)
    if qM>=ell+1:
     iq=True
   if iq:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
   else:
    raw.append((ci,"match",base+i,i,ell,d,lb));i+=ell
 lit_freq=Counter()
 for _ci,kind,start,_pos,_ell,_d,_lb in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if iE=="huffman":
  lit_lengths=cx(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 16*len(chunks)
 e8=[0]*len(chunks)
 for item in raw:
  e8[item[0]]+=1
 blocks=sum((c+block-1)//block for c in e8)
 full_blocks=sum(c//block for c in e8)
 partial_blocks=sum(1 for c in e8 if c%block)
 partial_items=e8[-1]%block if e8 else 0;qz=Counter()
 jP=[];mA=[]
 for item in raw:
  ci=item[0];iU=qz[ci];qz[ci]+=1;bi=iU//block
  mA.append((ci,bi))
 jN=Counter(mA);block_starts=[];kJ=set()
 for item,key in zip(raw,mA):
  if key not in kJ:
   kJ.add(key);block_starts.append(item[2]+1)
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 lU=0.0
 split={"chunk_header":header,"flag_mask":8*blocks,"literal":0,"match":0}
 f3=[0]*len(chunks)
 for idx,(ci,kind,start,pos,ell,d,lb)in enumerate(raw,1):
  mU=8.0/jN[mA[idx-1]]
  iy=(16.0/e8[ci]if header else 0.0)
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base
   charge=base+mU+iy;allocated[start]+=charge
   ij=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+mU+iy
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   ij=seq[start:start+ell]
  f3[ci]+=base;lU+=charge
  elements.append((idx,ci,kind,start+1,pos,ell,d,lb,charge if charge!=int
   (charge)else int(charge),lU if lU!=int(lU)else
   int(lU)))
  for x in set(ij):
   covering_counts[x]+=1
 for ci in range(len(chunks)):
  sA=(e8[ci]+block-1)//block
  f3[ci]+=8*sA+(16 if header else 0)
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
 per_chunk=tuple((ci,min(chunk_size,n-ci*chunk_size),e8[ci],
  sum(1 for r in raw if r[0]==ci and r[1]=="literal"),sum(1 for r in raw
  if r[0]==ci and r[1]=="match"),f3[ci])for ci in range(len(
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
def nG(of,ring,kF):
 if kF and of in ring:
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
 if kF:
  ring[:]=[of,ring[0],ring[1]]
 return slot,extra,value
def rn(seq,window=32768,block_size=32768,min_match=2,max_len=257,
 overlap=True,lazy=False,kU=False,kF=True,iE=
 "huffman",header_mode="primary",l9=0,iF=False):
 seq=list(seq);n=len(seq);distinct=hH(set(seq));v=len(distinct)
 q0={x:i for i,x in enumerate(distinct)}
 width_v=max(1,nT(v))if v>1 else 1
 lF=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 raw=[]
 for bi,block in enumerate(lF):
  base=bi*block_size;ring=[1,1,1];i=0
  while i<len(block):
   if iF:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,q0[block[i]],None
     ))
    i+=1
    continue
   ell,d=lr(block,i,window,max_len,overlap,kU)
   iq=ell<min_match
   if lazy and not iq and i+1<len(block):
    qM,_dn=lr(block,i+1,window,max_len,overlap,kU)
    if qM>=ell+1:
     iq=True
   if iq:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,q0[block[i]],None
     ))
    i+=1
   else:
    slot,extra,value=nG(d,ring,kF);lh=min(ell-2,7)
    ls=ell-10 if ell>=10 else None
    raw.append((bi,"match",base+i,ell,d,slot,lh,extra,value,v+slot*8+lh,
     ls))
    i+=ell
 lit_freq=Counter()
 for item in raw:
  if item[1]=="literal":
   lit_freq[seq[item[2]]]+=1
 e7=[0]*len(lF)
 for item in raw:
  e7[item[0]]+=1
 iJ=[];fZ=[];block_headers=[]
 for bi in range(len(lF)):
  items=[r for r in raw if r[0]==bi];oV=Counter(r[9]for r in items)
  q7=Counter(r[10]for r in items if r[10]is not None)
  ml,_,_=iz(oV);ll,_,_=iz(q7)
  iJ.append(ml);fZ.append(ll)
  block_headers.append(0 if header_mode=="excluded"else 24+4*len(
   oV)+4*len(q7))
 header=sum(block_headers);elements=[];element_bases=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();lU=0.0
 split={"block_header":header,"main_tree":0,"length_tree":0,
  "extra_offset":0}
 f2=list(block_headers)
 for idx,(bi,kind,start,ell,d,slot,lh,extra,_value,sym,ls)in enumerate(
  raw,1):
  if kind=="literal"and iE=="fixed":
   oU=width_v
  else:
   oU=iJ[bi][sym]
  kn=fZ[bi][ls]if ls is not None else 0
  l8=extra+(l9 if kind=="match"and slot>=3 else 0)
  split["main_tree"]+=oU;split["length_tree"]+=kn
  split["extra_offset"]+=l8;jJ=oU+kn+l8
  element_bases.append(jJ)
  iy=(block_headers[bi]/e7[bi]if e7[
   bi]else 0.0)
  charge=jJ+iy
  if kind=="literal":
   allocated[start]+=charge;ij=seq[start:start+1]
  else:
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   ij=seq[start:start+ell]
  f2[bi]+=jJ;lU+=charge
  elements.append((idx,bi,kind,start+1,ell,d,slot,lh,extra,charge if
   charge!=int(charge)else int(charge),lU if lU!=int(
   lU)else int(lU)))
  for x in set(ij):
   covering_counts[x]+=1
 payload=split["main_tree"]+split["length_tree"]+split["extra_offset"];decoded=[]
 ok=True
 for bi,block in enumerate(lF):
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
     if kF:
      ring[:]=[of,ring[0],ring[1]]
    else:
     e=slot-3;of=(1<<e)+value
     if kF:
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
 per_block=tuple((bi,min(block_size,n-bi*block_size),e7[bi],
  sum(1 for r in raw if r[0]==bi and r[1]=="literal"),sum(1 for r in raw
  if r[0]==bi and r[1]=="match"),f2[bi])for bi in range(len(
  lF)))
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"raw":raw,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"width_v":width_v,"split":
  split,"blocks":len(lF),"block_size":block_size,"window":window,
  "min_match":min_match,"max_len":max_len,"block_headers":block_headers,
  "main_distinct":sum(len(x)for x in iJ),"length_distinct":sum(
  len(x)for x in fZ),"covered_counts":covered_counts,
  "covering_counts":covering_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "per_block":per_block}
def cO(tJ):
 bits=bin(tJ+1)[3:]
 return[int(ch)for ch in reversed(bits)]
def lG(seq,block_size=4096,tW=True,tX=True,tY=True
 ,f5=False,group_size=50,header_mode="primary",j9=
 False):
 seq=list(seq);n=len(seq);distinct=hH(set(seq))
 lF=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 elements=[];element_bases=[];element_ends=[];allocated=[0.0]*n
 covering_counts=Counter();covered_counts=Counter()
 split={"block_header":0,"selector":0,"table_header":0,"coded":0};block_headers=[]
 block_overheads=[];per_block=[];tl=[];zero_runs=[];huff_lengths=[]
 counts=Counter();a_sizes=[];ix=0;lU=0.0;decoded=[];ok=True
 for bi,block in enumerate(lF):
  base=bi*block_size;fQ=hH(set(block));sent=kM(block)
  if f5:
   alphabet=[sent]+fQ
  else:
   alphabet=fQ+[sent]
  a_size=len(alphabet);a_sizes.append(a_size)
  rank={x:i for i,x in enumerate(alphabet)}
  if tW:
   ext=block+[sent];order=cX([rank[x]for x in ext])
   last=[ext[i-1]for i in order];primary_index=order.index(0)
   jW=[base+i-1 if i else None for i in order]
  else:
   ext=list(block);last=list(block);primary_index=0
   jW=[base+j for j in range(len(block))]
  if tX:
   mtf=mY(last,alphabet)
  else:
   mtf=[]
  tl.extend(mtf)
  eS=([ln for val,ln in tK(mtf)if val==0]if tX
   else[])
  zero_runs.extend(eS);coded=[]
  if tX:
   j=0
   while j<len(mtf):
    if mtf[j]==0 and tY:
     tJ=1
     while j+tJ<len(mtf)and mtf[j+tJ]==0:
      tJ+=1
     cover=tuple(range(j,j+tJ))
     for sym in cO(tJ):
      coded.append((sym,"runa"if sym==0 else"runb",cover))
     j+=tJ
    elif mtf[j]==0:
     coded.append((0,"zero",(j,)));j+=1
    else:
     coded.append((mtf[j]+1,"nonzero",(j,)));j+=1
   eob=a_size+1;jT=a_size+2
  else:
   for j,x in enumerate(last):
    coded.append((rank[x],"bwt",(j,)))
   eob=a_size;jT=a_size+1
  coded.append((eob,"eob",()));freq=Counter(sym for sym,_k,_c in coded)
  if j9:
   width=max(1,nT(jT))if jT>1 else 1
   lengths={sym:(width if freq.get(sym)else 0)for sym in range(
    jT)}
   nk=0
  else:
   lengths=cx(freq,list(range(jT)),20);nk=5
   rK=lengths[0]
   for sym in range(jT):
    nk+=1+2*abs(lengths[sym]-rK);rK=lengths[sym]
  huff_lengths.extend(lengths[sym]for sym in range(jT))
  groups= -(-len(coded)//group_size);ix+=groups;g7=3+15+groups
  kh=0 if header_mode=="excluded"else 48+16+16*(-(-a_size//16))
  lQ=sum(lengths[sym]for sym,_k,_c in coded)
  rD=(kh+g7+nk);block_headers.append(kh)
  block_overheads.append(rD);split["block_header"]+=kh
  split["selector"]+=g7;split["table_header"]+=nk
  split["coded"]+=lQ
  per_block.append((bi,len(block),a_size,primary_index,len(
   eS),len(coded),groups,rD+lQ))
  spread=(rD+lengths[eob])/len(block)
  for t in range(len(block)):
   allocated[base+t]+=spread
  for sym,kind,cover in coded:
   counts[kind]+=1;element_bases.append(lengths[sym])
   if kind=="eob":
    element_ends.append(len(block))
   else:
    element_ends.append(max(cover)+1)
   charge=lengths[sym]+rD/len(coded);lU+=charge
   elements.append((len(elements)+1,bi,sym,kind,charge if charge!=int(
    charge)else int(charge),lU if lU!=int(lU)else
    int(lU)))
   if kind=="eob":
    continue
   share=lengths[sym]/len(cover);pm=set()
   for j in cover:
    pos=jW[j]
    if pos is None:
     for t in range(len(block)):
      allocated[base+t]+=share/len(block)
    else:
     allocated[pos]+=share;pm.add(seq[pos])
   for x in pm:
    covering_counts[x]+=1
  if tX:
   for j,v in enumerate(mtf):
    if v==0 and jW[j]is not None:
     covered_counts[seq[jW[j]]]+=1
  tS=[sym for sym,_k,_c in coded]
  if j9:
   bitstr="".join(format(sym,"b").zfill(width)for sym in tS)
   got=[int(bitstr[i:i+width],2)for i in range(0,len(bitstr),width)]
   consumed=len(bitstr)
  else:
   codes=lc(lengths,list(range(jT)))
   bitstr="".join(codes[sym]for sym in tS)
   rev={c:sym for sym,c in codes.items()};got=[];cur=""
   for ch in bitstr:
    cur+=ch
    if cur in rev:
     got.append(rev[cur]);cur=""
   consumed=len(bitstr)-len(cur)
   if cur:
    ok=False
  if got!=tS or consumed!=lQ:
   ok=False
  if tX:
   tm=[];tu=[]
   for sym in got:
    if sym==eob:
     break
    if tY and sym in(0,1):
     tu.append(sym)
     continue
    if tu:
     tJ=sum((d+1)*(1<<k)for k,d in enumerate(tu))
     tm.extend([0]*tJ);tu=[]
    tm.append(0 if sym==0 else sym-1)
   if tu:
    tJ=sum((d+1)*(1<<k)for k,d in enumerate(tu))
    tm.extend([0]*tJ)
   lst=list(alphabet);q4=[]
   for idx in tm:
    x=lst[idx];q4.append(x)
    if idx:
     lst.pop(idx);lst.insert(0,x)
  else:
   q4=[alphabet[sym]for sym in got if sym!=eob]
  if tW:
   starts={}
   for pos,x in enumerate(sorted(q4,key=lambda y:rank[y])):
    starts.setdefault(x,pos)
   seen=Counter();lf=[]
   for x in q4:
    lf.append(starts[x]+seen[x]);seen[x]+=1
   nZ=[];idx=primary_index
   for _ in range(len(q4)):
    nZ.append(q4[idx]);idx=lf[idx]
   tD=nZ[::-1];nQ=tD[:-1]
   if tD!=ext:
    ok=False
  else:
   nQ=q4
  if nQ!=block:
   ok=False
  decoded.extend(nQ)
 header=split["block_header"];total=sum(split.values());payload=total-header
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"element_ends":
  element_ends,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"blocks":len(lF),"block_size":block_size,"group_size":
  group_size,"block_headers":block_headers,"block_overheads":
  block_overheads,"per_block":tuple(per_block),"mtf":tl,"zero_runs":
  zero_runs,"huff_lengths":huff_lengths,"counts":counts,"a_sizes":a_sizes
  ,"groups":ix,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def eQ(value):
 return 8*(-(-max(1,value.bit_length())//7))
def t6(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,kU=False,rP=4,d8=
 False,dJ=True,lL="choice",container_mode=
 "primary",gX=2):
 seq=list(seq);n=len(seq);distinct=hH(set(seq));v=len(distinct)
 wlit=max(1,nT(v))if v else 0
 lN=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[
  ]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;chunk_payloads=0;lU=0;decoded=[]
 ok=True
 for ci,chunk in enumerate(lN):
  base=ci*chunk_size;m=len(chunk);raw=[];i=0
  while i<m:
   ell,d=lr(chunk,i,window,max_len,overlap,kU)
   iq=ell<min_match
   if lazy and not iq and i+1<m:
    qM,_dn=lr(chunk,i+1,window,max_len,overlap,kU)
    if qM>=ell+1:
     iq=True
   if iq:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[];tokens=[];nm=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=gX+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    q6=nT(ell)
    if rP>0 and arg in ring:
     slot=ring.index(arg);charge=4+q6;tkind="rep_match"
    else:
     slot= -1;charge=20+q6;tkind="explicit_match"
    if rP>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[rP:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   nm+=charge
  props=8 if(dJ or ci==0)else 0;kr=40+props
  iI=nm+32;hg=24;gc=m*wlit
  if lL=="uncompressed":
   choice="uncompressed"
  elif lL=="lzma":
   choice="lzma"
  else:
   choice=("lzma"if kr+iI<=hg+
    gc else"uncompressed")
  if d8 or ci==0:
   reset="dict+state+props"
  elif dJ:
   reset="state+props"
  else:
   reset="none"
  if choice=="lzma":
   kh=kr;iT=iI
  else:
   kh=hg;iT=gc;reset="uncompressed"
  chunk_headers+=kh;chunk_payloads+=iT
  tM=(hg+gc-kh-iT)
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   kh,iT,tM))
  counts[choice+"_chunk"]+=1;spread=kh/m
  for t in range(m):
   allocated[base+t]+=spread
  if choice=="lzma":
   lZ=32/m
   for t in range(m):
    allocated[base+t]+=lZ
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1;lU+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,lU))
    element_bases.append(charge);ij=chunk[start:start+ell];per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    for x in set(ij):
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
   lU+=iT
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,
    iT,lU))
   element_bases.append(iT)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   out=list(chunk)
  if out!=chunk:
   ok=False
  decoded.extend(out)
 end_control=8;block_padding=(-(64+chunk_headers+chunk_payloads+end_control))%32
 lJ=64
 unpadded= -(-(64+chunk_headers+chunk_payloads+end_control+lJ)//8
  )
 varints=(eQ(1),eQ(unpadded),eQ(n)
  )
 oA=8+sum(varints);mw=oA+(-oA)%32+32
 split={"stream_header":96,"block_header":64,"chunk_headers":
  chunk_headers,"chunk_payloads":chunk_payloads,"end_control":end_control
  ,"block_padding":block_padding,"check":lJ,"index":mw,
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
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(lN),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"unpadded":unpadded,"varints":varints,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
fi=(3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,
 83,99,115,131,163,195,227,258)
es=(0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,
 0)
er=(1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,
 769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577)
dM=(0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11
 ,12,12,13,13)
def dT(ml):
 if ml<=3:
  return 257,3,0
 if ml>=258:
  return 285,258,0
 for idx in range(len(fi)-1):
  if fi[idx]<=ml<fi[idx+1]:
   return(257+idx,fi[idx],es[idx])
 return 285,258,0
def db(of):
 of=min(max(of,1),32768)
 for idx in range(len(er)-1):
  if er[idx]<=of<er[idx+1]:
   return(idx,er[idx],dM[idx])
 return(29,er[29],dM[29])
def nE(lengths):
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
def ot(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,kU=False,lE="dynamic",container_mode="primary",
 ku=None,dw=0):
 seq=list(seq);n=len(seq);distinct=hH(set(seq));v=len(distinct)
 wlit=max(1,nT(v))if v else 0
 if ku:
  chunks=[seq[i:i+ku]for i in range(0,n,ku)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"gzip_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 lU=0;decoded=[];ok=True;qR=tuple(0 for _ in range(286))
 me=tuple(0 for _ in range(30));qQ=tuple(0 for _ in range(19))
 on=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*ku if ku else 0);m=len(chunk)
  fS=hH(set(chunk))
  sym_of={x:i for i,x in enumerate(fS)};raw=[]
  if lE=="stored":
   raw=[]
  elif lE=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=lr(chunk,i,window,max_len,overlap,kU);emit=ell<min_match
    if lazy and not emit and i+1<m:
     qM,_dn=lr(chunk,i+1,window,max_len,overlap,kU
      )
     if qM>=ell+1:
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
    ll_freq[dT(ell)[0]]+=1;dist_freq[db(arg)[0]]+=1
  if lE!="stored":
   ll_freq[256]+=1
  if lE in("dynamic","static"):
   iG=cx(ll_freq,list(range(286)),15)
   fU=cx(dist_freq,list(range(30)),15)
  elif lE=="fixed":
   iG={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   fU={x:5 for x in range(30)}
  else:
   iG={x:0 for x in range(286)};fU={x:0 for x in range(30)}
  tb=[iG[x]for x in range(286)]
  n6=[fU[x]for x in range(30)]
  if lE in("dynamic","static"):
   rle=nE(tb+n6);sE=Counter(sym for sym,_t,_e in rle)
   ib=cx(sE,list(range(19)),7)
   table=sum(ib[sym]+extra for sym,_t,extra in rle);block_header=74
  elif lE=="fixed":
   rle=[];ib={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];ib={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   qR=tuple(tb);me=tuple(n6)
   qQ=tuple(ib[x]for x in range(19));on=list(rle)
  nm=0;mX=0;iK=0
  if lE=="stored":
   nm=m*wlit;lU+=nm
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,nm,
    lU))
   element_bases.append(nm)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=iG[sym_of[arg]];mX+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=dT(ell);dsym,_db,dextra=db(arg)
     charge=(iG[lsym]+lextra+fU[dsym]+dextra);iK+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     ij=chunk[start:start+ell]
     for x in set(ij):
      covering_counts[x]+=1
     for x in ij:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    nm+=charge;lU+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     lU))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  qO=(0 if lE=="stored"else iG[256])
  if lE!="stored":
   lU+=qO
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,qO,
    lU))
   element_bases.append(qO);counts["eob"]+=1
  if lE=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+nm+qO))%8
  gzip_header=80+dw;trailer=64;hc=table
  if container_mode=="no_container":
   gzip_header=0;trailer=0
  elif container_mode=="no_header":
   gzip_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   hc=0
  iL=(gzip_header+block_header+hc+nm+
   qO+padding+trailer)
  split["gzip_header"]+=gzip_header;split["block_header"]+=block_header
  split["table"]+=hc;split["tokens"]+=nm;split["eob"]+=qO
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,mX+iK,mX,iK
   ,gzip_header,block_header,hc,nm,qO,padding,
   trailer,iL))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":qR
  ,"dist_lengths":me,"cl_lengths":qQ,"rle":on,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def pP(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,kU=False,lE="dynamic",container_mode="primary",
 ku=None,dw=0,cinfo=7,flevel=2,fdict=False):
 seq=list(seq);n=len(seq);distinct=hH(set(seq));v=len(distinct)
 wlit=max(1,nT(v))if v else 0
 if ku:
  chunks=[seq[i:i+ku]for i in range(0,n,ku)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"zlib_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 lU=0;decoded=[];ok=True;qR=tuple(0 for _ in range(286))
 me=tuple(0 for _ in range(30));qQ=tuple(0 for _ in range(19))
 on=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*ku if ku else 0);m=len(chunk)
  fS=hH(set(chunk))
  sym_of={x:i for i,x in enumerate(fS)};raw=[]
  if lE=="stored":
   raw=[]
  elif lE=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=lr(chunk,i,window,max_len,overlap,kU);emit=ell<min_match
    if lazy and not emit and i+1<m:
     qM,_dn=lr(chunk,i+1,window,max_len,overlap,kU
      )
     if qM>=ell+1:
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
    ll_freq[dT(ell)[0]]+=1;dist_freq[db(arg)[0]]+=1
  if lE!="stored":
   ll_freq[256]+=1
  if lE in("dynamic","static"):
   iG=cx(ll_freq,list(range(286)),15)
   fU=cx(dist_freq,list(range(30)),15)
  elif lE=="fixed":
   iG={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   fU={x:5 for x in range(30)}
  else:
   iG={x:0 for x in range(286)};fU={x:0 for x in range(30)}
  tb=[iG[x]for x in range(286)]
  n6=[fU[x]for x in range(30)]
  if lE in("dynamic","static"):
   rle=nE(tb+n6);sE=Counter(sym for sym,_t,_e in rle)
   ib=cx(sE,list(range(19)),7)
   table=sum(ib[sym]+extra for sym,_t,extra in rle);block_header=74
  elif lE=="fixed":
   rle=[];ib={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];ib={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   qR=tuple(tb);me=tuple(n6)
   qQ=tuple(ib[x]for x in range(19));on=list(rle)
  nm=0;mX=0;iK=0
  if lE=="stored":
   nm=m*wlit;lU+=nm
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,nm,
    lU))
   element_bases.append(nm)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=iG[sym_of[arg]];mX+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=dT(ell);dsym,_db,dextra=db(arg)
     charge=(iG[lsym]+lextra+fU[dsym]+dextra);iK+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     ij=chunk[start:start+ell]
     for x in set(ij):
      covering_counts[x]+=1
     for x in ij:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    nm+=charge;lU+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     lU))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  qO=(0 if lE=="stored"else iG[256])
  if lE!="stored":
   lU+=qO
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,qO,
    lU))
   element_bases.append(qO);counts["eob"]+=1
  if lE=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+nm+qO))%8
  zlib_header=16+dw;trailer=32;hc=table
  if container_mode=="no_container":
   zlib_header=0;trailer=0
  elif container_mode=="no_header":
   zlib_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   hc=0
  iL=(zlib_header+block_header+hc+nm+
   qO+padding+trailer)
  split["zlib_header"]+=zlib_header;split["block_header"]+=block_header
  split["table"]+=hc;split["tokens"]+=nm;split["eob"]+=qO
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,mX+iK,mX,iK
   ,zlib_header,block_header,hc,nm,qO,padding,
   trailer,iL))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":qR
  ,"dist_lengths":me,"cl_lengths":qQ,"rle":on,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,"cmf"
  :(cinfo<<4)|8,"flg":((flevel<<6)|(32 if fdict else 0)|((-(((cinfo<<4)|8
  )*256+(flevel<<6)+(32 if fdict else 0)))%31))}
def sn(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,kU=False,lE="dynamic",container_mode="primary",
 ku=None,dw=0):
 seq=list(seq);n=len(seq);distinct=hH(set(seq));v=len(distinct)
 wlit=max(1,nT(v))if v else 0
 if ku:
  chunks=[seq[i:i+ku]for i in range(0,n,ku)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"local_header":0,"central_directory":0,"eocd":0,"extra":0,
  "block_header":0,"table":0,"tokens":0,"eob":0,"padding":0}
 lU=0;decoded=[];ok=True;qR=tuple(0 for _ in range(286))
 me=tuple(0 for _ in range(30));qQ=tuple(0 for _ in range(19))
 on=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*ku if ku else 0);m=len(chunk)
  fS=hH(set(chunk))
  sym_of={x:i for i,x in enumerate(fS)};raw=[]
  if lE=="stored":
   raw=[]
  elif lE=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=lr(chunk,i,window,max_len,overlap,kU);emit=ell<min_match
    if lazy and not emit and i+1<m:
     qM,_dn=lr(chunk,i+1,window,max_len,overlap,kU
      )
     if qM>=ell+1:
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
    ll_freq[dT(ell)[0]]+=1;dist_freq[db(arg)[0]]+=1
  if lE!="stored":
   ll_freq[256]+=1
  if lE in("dynamic","static"):
   iG=cx(ll_freq,list(range(286)),15)
   fU=cx(dist_freq,list(range(30)),15)
  elif lE=="fixed":
   iG={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   fU={x:5 for x in range(30)}
  else:
   iG={x:0 for x in range(286)};fU={x:0 for x in range(30)}
  tb=[iG[x]for x in range(286)]
  n6=[fU[x]for x in range(30)]
  if lE in("dynamic","static"):
   rle=nE(tb+n6);sE=Counter(sym for sym,_t,_e in rle)
   ib=cx(sE,list(range(19)),7)
   table=sum(ib[sym]+extra for sym,_t,extra in rle);block_header=74
  elif lE=="fixed":
   rle=[];ib={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];ib={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   qR=tuple(tb);me=tuple(n6)
   qQ=tuple(ib[x]for x in range(19));on=list(rle)
  nm=0;mX=0;iK=0
  if lE=="stored":
   nm=m*wlit;lU+=nm
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,nm,
    lU))
   element_bases.append(nm)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=iG[sym_of[arg]];mX+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=dT(ell);dsym,_db,dextra=db(arg)
     charge=(iG[lsym]+lextra+fU[dsym]+dextra);iK+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     ij=chunk[start:start+ell]
     for x in set(ij):
      covering_counts[x]+=1
     for x in ij:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    nm+=charge;lU+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     lU))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  qO=(0 if lE=="stored"else iG[256])
  if lE!="stored":
   lU+=qO
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,qO,
    lU))
   element_bases.append(qO);counts["eob"]+=1
  if lE=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+nm+qO))%8
  local_header=328;central_directory=456;eocd=176 if mi==0 else 0
  extra=dw if mi==0 else 0;hc=table
  if container_mode=="no_container":
   local_header=0;central_directory=0;eocd=0;extra=0
  elif container_mode=="no_local":
   local_header=0
  elif container_mode=="no_cd":
   central_directory=0
  elif container_mode=="no_eocd":
   eocd=0
  elif container_mode=="no_table":
   hc=0
  iL=(local_header+central_directory+eocd+extra+block_header+
   hc+nm+qO+padding)
  split["local_header"]+=local_header;split["central_directory"]+=central_directory
  split["eocd"]+=eocd;split["extra"]+=extra;split["block_header"]+=block_header
  split["table"]+=hc;split["tokens"]+=nm;split["eob"]+=qO
  split["padding"]+=padding;counts["member"]+=1;counts["rle"]+=len(rle)
  per_member.append((mi,m,mX+iK,mX,iK
   ,local_header,block_header,hc,nm,qO,padding,
   central_directory,eocd,extra,iL))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":qR
  ,"dist_lengths":me,"cl_lengths":qQ,"rle":on,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "container":(split["local_header"]+split["central_directory"]+split[
  "eocd"]+split["extra"]),"filename_len":11,"entries":len(chunks),
  "method":(0 if lE=="stored"else 8)}
jh=(("name",100),("mode",8),("uid",8),("gid",8),("size",12),(
 "mtime",12),("chksum",8),("typeflag",1),("linkname",100),("magic",6),(
 "version",2),("uname",32),("gname",32),("devmajor",8),("devminor",8),(
 "prefix",155),("padding",12))
def ju(name,size,fmt="ustar",typeflag=b"0",prefix=b""):
 magic=b"ustar "if fmt=="gnu"else b"ustar\x00"
 version=b" \x00"if fmt=="gnu"else b"00"
 parts=[name,b"0000644\x00",b"0000000\x00",b"0000000\x00",("%011o\x00"%
  size).encode(),b"00000000000\x00",b"        ",typeflag,b"",magic,
  version,b"",b"",b"0000000\x00",b"0000000\x00",prefix,b""]
 out=b""
 for(_label,width),val in zip(jh,parts):
  out+=val[:width].ljust(width,b"\x00")
 assert len(out)==512
 return out
def gy(header):
 return sum(header)
def sb(seq,blocking=20,end_blocks=2,record_padding=True,fmt="ustar"
 ,container_mode="primary",data_mode="wlit",l5=None):
 seq=list(seq);n=len(seq);distinct=hH(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nT(v))if v else 0
 if l5:
  chunks=[seq[i:i+l5]for i in range(0,n,l5)]or[[]]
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
 gK=0;j3=0
 if fmt in("pax","longname"):
  gK=1;j3=1024
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();o7=[]
 eV=0;gD=0;fR=0;kh=0;eW=0
 lU=0;decoded=[];ok=True;iu=None;mf=0;rI=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m
  elif data_mode=="utf8":
   data_bytes=sum(len(str(x).encode())+1 for x in chunk);data_bits=8*data_bytes
  elif data_mode=="dictionary":
   r7=m*wlit;data_bytes=dict_bytes+(r7+7)//8;data_bits=r7
  else:
   data_bits=m*wlit;data_bytes=(data_bits+7)//8
  byte_pad=data_bytes*8-data_bits if data_mode in("wlit","dictionary")else 0
  if data_mode=="dictionary":
   byte_pad=(data_bytes-dict_bytes)*8-data_bits
  h8=((data_bytes+511)//512)*512 if data_bytes else 0
  nR=h8-data_bytes
  hdr=ju(name if fmt!="longname"else b"identifiers",data_bytes,
   fmt="gnu"if fmt=="gnu"else"ustar",prefix=prefix)
  if ei==0:
   iu=hdr;mf=data_bytes
  kh+=4096;eW+=8*h8;eV+=data_bits
  gD+=byte_pad;fR+=nR;counts["entry"]+=1
  counts["literal"]+=m;counts["data_block"]+=h8//512
  o7.append((ei,m,fmt,data_mode,m,4096,8*h8,8*nR+
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   lU+=wlit if data_mode in("wlit","dictionary")else 8
   charge=wlit if data_mode in("wlit","dictionary")else 8
   elements.append((len(elements)+1,ei,"literal",rI+t+1,1,(x,index[
    x]),charge,lU))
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
  rI+=m
 qN=8*512*end_blocks
 subtotal_bytes=512*gK+(512 if gK else 0)+sum(512+(
  (r[8]+511)//512)*512 if r[8]else 512 for r in o7)+512*end_blocks
 if record_padding and blocking:
  record_bytes=(-subtotal_bytes)%(512*blocking)
 else:
  record_bytes=0
 kC=8*record_bytes;l8=8*j3;oi=len(chunks)
 split={"header_name":800*oi,"header_rest":3296*oi,
  "extra_entry":l8,"data_bits":eV,"dictionary":8*
  dict_bytes*oi if data_mode=="dictionary"else 0,"byte_padding":
  gD,"block_padding":8*(sum((((r[8]+511)//512)*512-r[8])if r[8
  ]else 0 for r in o7)),"end_blocks":qN,"record_padding":
  kC}
 if data_mode in("byte8","utf8"):
  pass
 total=sum(split.values());payload=eV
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
 checksum=gy(iu)if iu else 0;total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":oi,
  "chunk_size":l5 or 0,"window":blocking,"per_chunk":tuple(
  o7),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":eW,"packed_bytes":
  eW//8,"metadata":{"bytes":total_bytes,"pack":oi,
  "unpack":end_blocks,"files":oi+gK,"name_bytes":len(
  name)},"lit_bits":eV,"rep_bits":gD,"exp_bits":
  split["block_padding"],"uncomp_bits":kC,"files":oi+
  gK,"fixed":fixed,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"checksum":checksum
  ,"checksum_octal":"%06o"%checksum,"data_bytes":mf,
  "data_blocks_bytes":((mf+511)//512)*512 if mf else 0,
  "total_bytes":total_bytes,"blocking":blocking,"end_blocks":end_blocks,
  "record_bytes":record_bytes,"subtotal_bytes":subtotal_bytes,
  "dict_bytes":dict_bytes,"decode_ok":ok,"covered":len(decoded),
  "consumed":total if ok else 0,"trailing":0}
ho=(("magic",6),("ino",8),("mode",8),("uid",8),("gid",8),(
 "nlink",8),("mtime",8),("filesize",8),("devMajor",8),("devMinor",8),(
 "rdevMajor",8),("rdevMinor",8),("namesize",8),("check",8))
def ht(name,size,fmt="newc",ino=1,mode=0o100644,nlink=1,check=0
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
def nC(fmt,mr,ru):
 total=mr+ru+1
 if fmt in("newc","newc_crc"):
  return(-total)%4
 if fmt=="binary":
  return total%2
 return 0
def fC(fmt,data_bytes):
 if fmt in("newc","newc_crc"):
  return(-data_bytes)%4
 if fmt=="binary":
  return data_bytes%2
 return 0
def n2(seq,fmt="newc",trailer=True,archive_block=512,o0=
 "primary",extra_entry=None,container_mode="primary",data_mode="wlit",
 l5=None):
 seq=list(seq);n=len(seq);distinct=hH(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nT(v))if v else 0
 if l5:
  chunks=[seq[i:i+l5]for i in range(0,n,l5)]or[[]]
 else:
  chunks=[seq]
 if o0=="short":
  name=b"x"
 elif o0=="long":
  name=b"a"*101
 else:
  name=b"identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();o7=[]
 eV=0;gD=0;lU=0;decoded=[];ok=True;rI=0
 split={"header_magic":0,"header_fields":0,"name":0,"name_padding":0,
  "extra_entry":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0,"trailer_header":0,"trailer_name":0,"trailer_padding":
  0,"archive_padding":0}
 mg=();mf=0;j7=0;fW=0;subtotal_bytes=0
 def j3(kind):
  if kind=="directory":
   return(b"d",0o040755,b"",2)
  if kind=="symlink":
   return(b"link",0o120777,b"identifiers",2)
  return(name,0o100644,b"",1)
 def nJ(kind):
  nonlocal subtotal_bytes;ename,emode,edata,eino=j3(kind)
  hdr,_vals=ht(ename,len(edata),fmt=fmt,ino=eino,mode=emode)
  npad=nC(fmt,len(hdr),len(ename));dpad=fC(fmt,len(edata))
  tU=len(hdr)+len(ename)+1+npad+len(edata)+dpad;split["extra_entry"]+=8*tU
  subtotal_bytes+=tU;counts["extra_entry"]+=1
 if extra_entry in("directory","symlink"):
  nJ(extra_entry)
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pw=(data_bits+7)//8;data_bytes=dict_bytes+pw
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
  hdr,vals=ht(name,data_bytes,fmt=fmt,check=check)
  npad=nC(fmt,len(hdr),len(name));dpad=fC(fmt,data_bytes)
  if ei==0:
   mg=vals;mf=data_bytes;j7=check;fW=dpad
  tf=6 if fmt!="binary"else 2;split["header_magic"]+=8*tf
  split["header_fields"]+=8*(len(hdr)-tf);split["name"]+=8*(len(name)+1)
  split["name_padding"]+=8*npad;split["data_bits"]+=data_bits
  split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
  split["byte_padding"]+=byte_pad;split["data_padding"]+=8*dpad
  jZ=len(hdr)+len(name)+1+npad+data_bytes+dpad;subtotal_bytes+=jZ
  eV+=data_bits;gD+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  o7.append((ei,m,fmt,data_mode,m,8*(len(hdr)+len(name)+1+npad),8*
   (data_bytes+dpad),byte_pad+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lU+=charge
   elements.append((len(elements)+1,ei,"literal",rI+t+1,1,(x,index[
    x]),charge,lU))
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
  rI+=m
 if extra_entry=="hardlink":
  nJ("hardlink")
 trailer_vals=()
 if trailer:
  thdr,trailer_vals=ht(b"TRAILER!!!",0,fmt=fmt,ino=0,mode=0)
  tpad=nC(fmt,len(thdr),10);split["trailer_header"]=8*len(thdr)
  split["trailer_name"]=8*11;split["trailer_padding"]=8*tpad
  subtotal_bytes+=len(thdr)+11+tpad
 if archive_block:
  jx=(-subtotal_bytes)%archive_block
 else:
  jx=0
 split["archive_padding"]=8*jx;total=sum(split.values())
 iT=eV
 if container_mode=="data_only":
  total=iT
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
 header=total-iT
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);oi=len(chunks)
 extra_n=counts.get("extra_entry",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  iT,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  oi,"chunk_size":l5 or 0,"window":archive_block,
  "per_chunk":tuple(o7),"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*(mf+fW),
  "packed_bytes":mf+fW,"metadata":{"bytes":
  total_bytes,"pack":oi,"unpack":1 if trailer else 0,"files":
  oi+extra_n+(1 if trailer else 0),"name_bytes":len(name)},
  "lit_bits":eV,"rep_bits":gD,"exp_bits":split[
  "data_padding"],"uncomp_bits":split["archive_padding"],"files":
  oi+extra_n,"extra_n":extra_n,"archive_blocks":total_bytes//512
  if archive_block==512 else(total_bytes+511)//512,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":j7,"check_hex":"%08x"%j7,
  "data_bytes":mf,"data_padded_bytes":mf+fW,
  "total_bytes":total_bytes,"archive_block":archive_block,"trailer":1 if
  trailer else 0,"archive_pad_bytes":jx,"subtotal_bytes":
  subtotal_bytes,"dict_bytes":dict_bytes,"header_vals":mg,
  "header_hex":tuple("%08x"%x for x in mg),"trailer_vals":
  trailer_vals,"trailer_hex":tuple("%08x"%x for x in trailer_vals),
  "magic":"070702"if fmt=="newc_crc"else"070707"if fmt in("odc","binary")
  else"070701","namesize":len(name)+1,"mode":0o100644,
  "header_name_padded":o7[0][5]//8 if o7 else 0,
  "trailer_padded":(split["trailer_header"]+split["trailer_name"]+split[
  "trailer_padding"])//8,"decode_ok":ok,"covered":len(decoded),"consumed"
  :total if ok else 0,"trailing":0}
kZ=(("name",16),("mtime",12),("uid",6),("gid",6),("mode",8),(
 "size",10),("end_magic",2))
nA=b"!<arch>\n"
fe=b"!<thin>\n"
def k9(name_field,size,mtime=0,uid=0,gid=0,mode="100644"):
 vals=(name_field,mtime,uid,gid,mode,size,"`\n")
 renders=(name_field.ljust(16),str(mtime).ljust(12),str(uid).ljust(6),str
  (gid).ljust(6),mode.ljust(8),str(size).ljust(10),"`\n")
 hdr="".join(renders).encode();assert len(hdr)==60,renders
 return hdr,vals,renders
def hr(data_bytes):
 return data_bytes%2
def sy(seq,fmt="primary",o0="primary",extra_member=None,
 container_mode="primary",data_mode="wlit",l5=None,nonzero=False):
 seq=list(seq);n=len(seq);distinct=hH(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nT(v))if v else 0
 if l5:
  chunks=[seq[i:i+l5]for i in range(0,n,l5)]or[[]]
 else:
  chunks=[seq]
 if o0=="short":
  member_name="x/"
 elif o0=="no_slash":
  member_name="identifiers"
 elif o0=="long":
  member_name="a"*101
 else:
  member_name="identifiers/"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();o7=[]
 eV=0;gD=0;lU=0;decoded=[];ok=True;rI=0
 split={"global_magic":64,"header_name":0,"header_mtime":0,"header_uid":0
  ,"header_gid":0,"header_mode":0,"header_size":0,"header_end_magic":0,
  "extra_member":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0}
 mg=();gO=();mf=0;fW=0;ma=()
 gL=();mtime,uid,gid=(1,1000,1000)if nonzero else(0,0,0)
 def nK(kT):
  nonlocal ma,gL
  hdr,vals,renders=k9("//",len(kT),mtime=mtime,uid=uid,
   gid=gid)
  dpad=hr(len(kT));tU=60+len(kT)+dpad
  split["extra_member"]+=8*tU;counts["extra_member"]+=1;ma=vals
  gL=renders
 if fmt=="gnu"or o0=="long":
  nK((member_name+"\n").encode())
 if extra_member=="symbol_table":
  hdr,vals,renders=k9("/",4,mtime=mtime,uid=uid,gid=gid)
  split["extra_member"]+=8*(60+4);counts["extra_member"]+=1;ma=vals
  gL=renders
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pw=(data_bits+7)//8;data_bytes=dict_bytes+pw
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
   name_field="#1/11";nh=data_bytes+11;split["extra_member"]+=88
   dpad=hr(nh)
  elif fmt=="gnu"or o0=="long":
   name_field="/0";nh=data_bytes;dpad=hr(data_bytes)
  else:
   name_field=member_name;nh=data_bytes;dpad=hr(data_bytes)
  if fmt=="thin":
   dpad=0
  hdr,vals,renders=k9(name_field,nh,mtime=mtime,uid=uid,
   gid=gid)
  if ei==0:
   mg=vals;gO=renders;mf=data_bytes;fW=dpad
  split["header_name"]+=128;split["header_mtime"]+=96;split["header_uid"]+=48
  split["header_gid"]+=48;split["header_mode"]+=64;split["header_size"]+=80
  split["header_end_magic"]+=16
  if fmt=="thin":
   split["data_bits"]+=0;split["byte_padding"]+=0
  else:
   split["data_bits"]+=data_bits
   split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
   split["byte_padding"]+=byte_pad
  split["data_padding"]+=8*dpad;eV+=data_bits
  gD+=byte_pad if fmt!="thin"else 0;counts["entry"]+=1
  counts["literal"]+=m;stored=0 if fmt=="thin"else data_bytes
  o7.append((ei,m,fmt,data_mode,m,480,8*(stored+dpad),(byte_pad if
   fmt!="thin"else 0)+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lU+=charge
   elements.append((len(elements)+1,ei,"literal",rI+t+1,1,(x,index[
    x]),charge,lU))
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
  rI+=m
 total=sum(split.values());iT=0 if fmt=="thin"else eV
 if container_mode=="data_only":
  total=iT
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
 header=total-iT
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);oi=len(chunks)
 extra_n=counts.get("extra_member",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  iT,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  oi,"chunk_size":l5 or 0,"window":68,"per_chunk":tuple(
  o7),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*((0 if fmt=="thin"else mf)+
  fW),"packed_bytes":(0 if fmt=="thin"else mf)+
  fW,"metadata":{"bytes":total_bytes,"pack":oi,
  "unpack":extra_n,"files":oi+extra_n,"name_bytes":len(member_name
  )},"lit_bits":eV,"rep_bits":gD,"exp_bits":split
  ["data_padding"],"uncomp_bits":split["extra_member"],"files":oi+
  extra_n,"extra_n":extra_n,"archive_blocks":oi+extra_n,"fixed":
  header,"covering_counts":covering_counts,"covered_counts":
  covered_counts,"distinct":distinct,"check":mf,"check_hex":str(
  mf).ljust(10),"data_bytes":mf,"data_padded_bytes":
  mf+fW,"total_bytes":total_bytes,"archive_block":2,
  "trailer":0,"archive_pad_bytes":fW,"subtotal_bytes":
  total_bytes,"dict_bytes":dict_bytes,"header_vals":mg,
  "header_hex":gO,"trailer_vals":ma,"trailer_hex":
  gL,"magic":"!<thin>"if fmt=="thin"else"!<arch>","namesize":
  len(member_name),"mode":"100644","header_name_padded":60,
  "trailer_padded":8,"member_name":member_name,"end_magic":(0x60,0x0A),
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
fn=(0x52,0x61,0x72,0x21,0x1A,0x07,0x01,0x00)
et=(0x52,0x61,0x72,0x21,0x1A,0x07,0x00)
def nI(value):
 out=[];value=int(value)
 while True:
  byte=value&0x7F;value>>=7
  if value:
   out.append(byte|0x80)
  else:
   out.append(byte)
   return bytes(out)
def hG(value):
 return len(nI(value))
def lw(data):
 crc=0xFFFFFFFF
 for byte in data:
  crc^=byte
  for _ in range(8):
   crc=(crc>>1)^(0xEDB88320 if crc&1 else 0)
 return crc^0xFFFFFFFF
def lv(fields):
 size=len(fields);body=nI(size)+fields;crc=lw(body)
 return crc.to_bytes(4,"little")+body,crc,size
def eK(solid=False):
 fields=(nI(1)+nI(0)+nI(1 if solid else 0))
 return lv(fields)
def fI():
 fields=(nI(5)+nI(0)+nI(0))
 return lv(fields)
def eJ(name,data_bytes,sg=None):
 if sg is None:
  sg=data_bytes
 name_b=name.encode();vals=(2,2,data_bytes,0,sg,32,0,2,len(name_b))
 fields=b"".join(nI(x)for x in vals)+name_b;block,crc,size=lv(fields)
 renders=tuple(tuple(nI(x))for x in vals)+(tuple(name_b),)
 widths=(("crc32",4),("header_size",hG(size)),("type",1),(
  "header_flags",1),("data_size",hG(data_bytes)),("file_flags",
  1),("unpacked_size",hG(sg)),("attributes",1),(
  "compression_info",1),("host_os",1),("name_length",hG(len(
  name_b))),("name",len(name_b)))
 return block,crc,size,vals,renders,widths
def rM(seq,rar4=False,solid=False,extra_block=None,o0=
 "primary",container_mode="primary",data_mode="wlit",l5=None,
 ha=False):
 seq=list(seq);n=len(seq);distinct=hH(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nT(v))if v else 0
 if l5 or ha:
  size=l5 or 4096;chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if o0=="short":
  member_name="x"
 elif o0=="long":
  member_name="a"*101
 elif o0=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();o7=[]
 eV=0;gD=0;lU=0;decoded=[];ok=True;rI=0
 split={"signature":0,"main_header":0,"file_crc":0,"file_header_size":0,
  "file_type":0,"file_header_flags":0,"file_data_size":0,"file_flags":0,
  "file_unpacked":0,"file_attributes":0,"file_compression":0,"file_host":
  0,"file_name_length":0,"file_name":0,"extra_block":0,"data_bits":0,
  "dictionary":0,"byte_padding":0,"end_header":0}
 j5={"recovery":24,"encryption":32,"comment":16}
 extra_n=1 if extra_block else 0
 if extra_block:
  split["extra_block"]+=8*j5[extra_block];counts["extra_member"]+=1
 first={};t3=len(chunks)if ha else 1;pq=7 if rar4 else 8
 mR=13 if rar4 else 8;split["signature"]+=8*pq*t3
 split["main_header"]+=8*mR*t3;split["end_header"]+=64*t3
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pw=(data_bits+7)//8;data_bytes=dict_bytes+pw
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
  directory=o0=="directory";stored=0 if directory else data_bytes
  sg=0 if directory else data_bytes
  block,crc,hsize,vals,renders,widths=eJ(member_name,stored,
   sg)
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
  eV+=data_bits;gD+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  o7.append((ei,m,"rar4"if rar4 else"rar5",data_mode,m,8*len(block
   ),8*stored,byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lU+=charge
   elements.append((len(elements)+1,ei,"literal",rI+t+1,1,(x,index[
    x]),charge,lU))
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
  rI+=m
 total=sum(split.values())
 iT=0 if o0=="directory"else eV
 if container_mode=="data_only":
  total=iT
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_signature":
  total-=split["signature"];split["signature"]=0
 elif container_mode=="no_headers":
  n9=("main_header","file_crc","file_header_size","file_type",
   "file_header_flags","file_data_size","file_flags","file_unpacked",
   "file_attributes","file_compression","file_host","file_name_length",
   "file_name","extra_block","end_header")
  total-=sum(split[k]for k in n9)
  for k in n9:
   split[k]=0
 elif container_mode=="no_end":
  total-=split["end_header"];split["end_header"]=0
 header=total-iT
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);oi=len(chunks);total_bytes=total//8
 main_block,main_crc,mT=eK(solid)
 og,sT,oh=fI()
 return{"total":total,"header":header,"preamble":header,"payload":
  iT,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  oi,"chunk_size":(l5 or 4096)if(l5 or
  ha)else 0,"window":51,"per_chunk":tuple(o7),"counts":
  counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*first["stored"],"packed_bytes":first["stored"],
  "metadata":{"bytes":total_bytes,"pack":oi,"unpack":extra_n,
  "files":oi+extra_n,"name_bytes":len(member_name)},"lit_bits":
  eV,"rep_bits":gD,"exp_bits":split["extra_block"
  ],"uncomp_bits":split["dictionary"],"files":oi+extra_n,"extra_n"
  :extra_n,"archive_blocks":oi+extra_n,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":first["data_bytes"],"check_hex":tuple(
  nI(first["data_bytes"])),"data_bytes":first["data_bytes"],
  "data_padded_bytes":first["stored"],"total_bytes":total_bytes,
  "archive_block":2+oi+extra_n+(2*(t3-1)if ha else
  0),"trailer":8,"archive_pad_bytes":0,"subtotal_bytes":total_bytes,
  "dict_bytes":dict_bytes,"header_vals":first["vals"]+(first["hsize"],
  first["crc"],1 if solid else 0,main_crc,mT,sT,oh),
  "header_hex":first["renders"],"trailer_vals":(5,0,0,oh,sT),
  "trailer_hex":tuple(tuple(nI(x))for x in(5,0,0)),"magic":
  et if rar4 else fn,"namesize":len(member_name)
  ,"mode":32,"header_name_padded":first["block_bytes"],"trailer_padded":8
  ,"member_name":member_name,"end_magic":(5,0,0),"fields":first["widths"]
  ,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
ff=tuple(b"MSCF")
def p9(value):
 return int(value).to_bytes(2,"little")
def qa(value):
 return int(value).to_bytes(4,"little")
def qu(seq,hf=0,reserved_area=False,o9=False,
 set_id=0,oz=0,o0="primary",container_mode="primary",
 data_mode="wlit",l5=None,ka=None,block_size=32768):
 seq=list(seq);n=len(seq);distinct=hH(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nT(v))if v else 0
 size=l5 or ka
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if o0=="short":
  member_name="x"
 elif o0=="long":
  member_name="a"*101
 elif o0=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 directory=o0=="directory";files=len(chunks)
 folders=files if ka else 1
 j3=12 if reserved_area else 24 if o9 else 0
 extra_n=1 if reserved_area else 2 if o9 else 0
 flags=0x0004 if reserved_area else 0x0003 if o9 else 0
 coff_files=36+j3+8*folders;ia=16+len(member_name)+1
 data_start=coff_files+ia*files;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();o7=[];lM=[];eV=0
 gD=0;lU=0;decoded=[];ok=True;rI=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pw=(data_bits+7)//8;data_bytes=dict_bytes+pw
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
  lM.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"blocks":blocks,"byte_pad":byte_pad,"payload":payload}
   )
  eV+=data_bits;gD+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  o7.append((ei,m,"cab",data_mode,m,8*ia,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lU+=charge
   elements.append((len(elements)+1,ei,"literal",rI+t+1,1,(x,index[
    x]),charge,lU))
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
  rI+=m
 total_blocks=sum(r["blocks"]for r in lM)
 i4=sum(r["stored"]for r in lM)
 total_bytes=data_start+i4+8*total_blocks;folder_starts=[]
 cursor=data_start
 if ka:
  for row in lM:
   folder_starts.append(cursor);cursor+=8*row["blocks"]+row["stored"]
 else:
  folder_starts=[data_start]
 cH=[r["blocks"]for r in lM]if ka else[
  total_blocks]
 split={"cfheader_signature":32,"cfheader_reserved1":32,
  "cfheader_cb_cabinet":32,"cfheader_reserved2":32,"cfheader_coff_files":
  32,"cfheader_reserved3":32,"cfheader_version_minor":8,
  "cfheader_version_major":8,"cfheader_c_folders":16,"cfheader_c_files":
  16,"cfheader_flags":16,"cfheader_set_id":16,"cfheader_i_cabinet":16,
  "reserved_area":8*12 if reserved_area else 0,"prev_next_strings":8*24
  if o9 else 0,"cffolder_coff_cab_start":32*folders,
  "cffolder_c_cf_data":16*folders,"cffolder_type_compress":16*folders,
  "cffile_cb_file":32*files,"cffile_uoff_folder_start":32*files,
  "cffile_i_folder":16*files,"cffile_date":16*files,"cffile_time":16*
  files,"cffile_attribs":16*files,"cffile_name":8*len(member_name)*files,
  "cffile_nul":8*files,"extra_entry":0,"cfdata_headers":64*total_blocks,
  "data_bits":0 if directory else eV,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":gD}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());iT=0 if directory else eV
 if container_mode=="data_only":
  total=iT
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
 header=total-iT
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lM[0]
 j8=min(block_size,first["stored"])
 archive_blocks=1+folders+files+total_blocks
 header_vals=(0,total_bytes,0,coff_files,0,3,1,folders,files,flags,set_id
  ,oz,folder_starts[0],total_blocks,hf,first["stored"],
  0,0,0x0021,0,0x20)
 header_hex=(tuple(b"MSCF"),tuple(qa(total_bytes)),tuple(qa(
  coff_files)),tuple(qa(folder_starts[0])),tuple(p9(
  total_blocks)),tuple(p9(hf)),tuple(qa(first[
  "stored"])),tuple(member_name.encode()),(0,))
 fields=(("cfheader",36),("cffolder",8),("cffile_fixed",16),("name",len(
  member_name)),("nul",1),("cfdata_header",8))
 return{"total":total,"header":header,"preamble":header,"payload":
  iT,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":block_size,"per_chunk":tuple(o7)
  ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*i4,"packed_bytes":i4,"metadata":{
  "bytes":total_bytes,"pack":folders,"unpack":total_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":eV,"rep_bits":
  gD,"exp_bits":split["reserved_area"]+split[
  "prev_next_strings"],"uncomp_bits":split["dictionary"],"files":files,
  "extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(qa(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  i4,"total_bytes":total//8,"trailer":8,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0,j8,j8,first["blocks"]),
  "trailer_hex":(tuple(qa(0)),tuple(p9(j8)),tuple(
  p9(j8))),"magic":ff,"namesize":len(
  member_name),"mode":0x20,"header_name_padded":ia,
  "trailer_padded":8,"member_name":member_name,"end_magic":(hf
  ,flags,coff_files),"fields":fields,"decode_ok":ok,"covered":len(decoded
  ),"consumed":total if ok else 0,"trailing":0,"folders":folders,
  "folder_starts":tuple(folder_starts),"folder_blocks":tuple(
  cH),"data_start":data_start,"coff_files":coff_files,
  "total_blocks":total_blocks}
sq=(0x60,0xEA)
def p7(value):
 return int(value).to_bytes(2,"little")
def p8(value):
 return int(value).to_bytes(4,"little")
def p6(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def qm(seq,method=0,oo=None,extended=False,eR=0
 ,file_comment=0,o0="primary",container_mode="primary",data_mode=
 "wlit",l5=None):
 seq=list(seq);n=len(seq);distinct=hH(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nT(v))if v else 0
 size=l5
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if o0=="short":
  member_name="x"
 elif o0=="long":
  member_name="a"*101
 elif o0=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 hT="identifiers.arj";directory=o0=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);mS={"volume":0x04,"chapter":0x08}.get(oo,0)
 file_flags=0x01 if oo=="garble"else 0
 extra_n=((1 if extended else 0)+(1 if eR else 0)+(1 if
  file_comment else 0))
 main_block=(34+len(hT)+1+eR+1+4+2+(16 if extended
  else 0))
 file_block=(34+len(member_name)+1+file_comment+1+4+2);elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();o7=[];lM=[];eV=0
 gD=0;lU=0;decoded=[];ok=True;rI=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pw=(data_bits+7)//8;data_bytes=dict_bytes+pw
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
  lM.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  eV+=data_bits;gD+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  o7.append((ei,m,"arj",data_mode,m,8*file_block,8*stored,byte_pad
   if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lU+=charge
   elements.append((len(elements)+1,ei,"literal",rI+t+1,1,(x,index[
    x]),charge,lU))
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
  rI+=m
 i4=sum(r["stored"]for r in lM)
 total_bytes=main_block+files*file_block+i4+4
 split={"main_header_id":16,"main_basic_size":16,"main_first_size":8,
  "main_archiver_version":8,"main_min_version":8,"main_host_os":8,
  "main_arj_flags":8,"main_security_version":8,"main_file_type":8,
  "main_reserved":8,"main_time_created":32,"main_time_modified":32,
  "main_archive_size":32,"main_security_offset":32,"main_filespec_pos":16
  ,"main_security_length":16,"main_encryption_version":8,
  "main_last_chapter":8,"main_name":8*len(hT),"main_name_nul":8
  ,"main_comment":8*eR,"main_comment_nul":8,"main_crc":32,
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
  directory else eV,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":gD,
  "end_marker_id":16,"end_marker_size":16}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());iT=0 if directory else eV
 if container_mode=="data_only":
  total=iT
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
 header=total-iT
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lM[0];archive_blocks=files+2
 mQ=(p7(0xEA60)+p7(30)+bytes([30,11,1,2,mS,0,
  2,0])+p8(0)+p8(0)+p8(total_bytes)+p8(0)+
  p7(0)+p7(0)+bytes([0,0]))
 assert len(mQ)==34
 main_crc=p6(mQ+hT.encode()+b"\x00"+b"c"*
  eR+b"\x00")
 mc=(p7(0xEA60)+p7(30)+bytes([30,11,1,2,file_flags,
  method,1 if directory else 0,0])+p8(0)+p8(first["stored"])+
  p8(first["stored"])+p8(p6(first["payload"]))+p7
  (0)+p7(0x20)+p7(0))
 assert len(mc)==34
 file_crc=p6(mc+member_name.encode()+b"\x00"+b"c"*
  file_comment+b"\x00")
 header_vals=(0xEA60,30,30,11,1,2,mS,0,2,0,0,0,total_bytes,0,0,0,
  0,0,main_crc,16 if extended else 0,0xEA60,30,30,11,1,2,file_flags,
  method,1 if directory else 0,0,0,first["stored"],first["stored"],
  p6(first["payload"]),0,0x20,0,file_crc,0)
 header_hex=(tuple(mQ),tuple(hT.encode()),(0,),tuple(
  p8(main_crc)),tuple(mc),tuple(member_name.encode()),(0,),
  tuple(p8(file_crc)),tuple(p7(0xEA60)+p7(0)))
 fields=(("main_header",main_block),("file_header",file_block),(
  "end_marker",4))
 return{"total":total,"header":header,"preamble":header,"payload":
  iT,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":114,"per_chunk":tuple(o7),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*i4,"packed_bytes":i4,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":eV,"rep_bits":
  gD,"exp_bits":split["main_comment"]+split["file_comment"]+
  split["main_extended_data"],"uncomp_bits":split["dictionary"],"files":
  files,"extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(p8(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  i4,"total_bytes":total//8,"trailer":4,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0xEA60,0,method,mS,file_flags),"trailer_hex":(
  tuple(p7(0xEA60)),tuple(p7(0)),tuple(p8(main_crc))),
  "magic":sq,"namesize":len(member_name),"mode":0x20,
  "header_name_padded":file_block,"trailer_padded":4,"member_name":
  member_name,"end_magic":(method,mS,file_flags),"fields":fields,
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0,"main_block":main_block,"file_block":file_block,"main_crc"
  :main_crc,"file_crc":file_crc}
jg="-lh0-"
def qe(value):
 return int(value).to_bytes(2,"little")
def qf(value):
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
def gp(mode):
 if mode=="extended16":
  return bytes(16)
 if mode=="directory":
  return b"\x02identifiers/\x00"
 if mode=="comment16":
  return b"\x3f"+b"c"*16+b"\x00"
 return b""
def q8(seq,method="-lh0-",level=1,gJ=None,o0=
 "primary",container_mode="primary",data_mode="wlit",l5=None):
 seq=list(seq);n=len(seq);distinct=hH(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nT(v))if v else 0
 size=l5
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if o0=="short":
  member_name="x"
 elif o0=="long":
  member_name="a"*101
 elif o0=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 directory=o0=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extended_data=gp(gJ)
 extra_n=1 if gJ else 0
 if level==0:
  header_block=22+len(member_name)
 elif level==2:
  header_block=28+len(member_name)
 else:
  header_block=27+len(member_name)
 header_block+=len(extended_data)
 dy=(20+len(member_name)if level==0 else 25+len(
  member_name))
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();o7=[]
 lM=[];eV=0;gD=0;lU=0;decoded=[];ok=True
 rI=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pw=(data_bits+7)//8;data_bytes=dict_bytes+pw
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
  lM.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  eV+=data_bits;gD+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  o7.append((ei,m,"lha",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lU+=charge
   elements.append((len(elements)+1,ei,"literal",rI+t+1,1,(x,index[
    x]),charge,lU))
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
  rI+=m
 i4=sum(r["stored"]for r in lM)
 total_bytes=files*header_block+i4+1;s1=0 if level==0 else 1
 split={"header_size":(16 if level==2 else 8)*files,"header_checksum":8*
  files,"method_id":40*files,"compressed_size":32*files,"original_size":
  32*files,"timestamp":32*files,"file_attribute":8*files,"level":8*files,
  "filename_length":8*files,"filename":8*len(member_name)*files,"crc16":
  16*s1*files,"os_id":8*s1*files,"extended_size":16*s1*
  files,"extended_data":8*len(extended_data)*files,"extra_entry":0,
  "data_bits":0 if directory else eV,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":gD,"end_marker":8}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());iT=0 if directory else eV
 if container_mode=="data_only":
  total=iT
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
 header=total-iT
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lM[0];archive_blocks=files+1
 crc16=lq(first["payload"])
 body=(method.encode()+qf(first["stored"])+qf(first["stored"]
  )+qf(0)+bytes([0x20,level,len(member_name)])+member_name.encode()
  )
 if level:
  body+=(qe(crc16)+b"U"+qe(len(extended_data)))
 assert len(body)==dy;checksum=sum(body)%256
 nh=(qe(dy)if level==2 else bytes([
  dy]))
 header_bytes=(nh+bytes([checksum])+body+extended_data)
 assert len(header_bytes)==header_block
 header_vals=(dy,checksum,method,first["stored"],first[
  "stored"],0,0x20,level,len(member_name),crc16 if level else 0,0x55 if
  level else 0,len(extended_data)if level else 0,total_bytes,files,
  header_block,1)
 header_hex=(tuple(nh),(checksum,),tuple(method.encode()),tuple(
  qf(first["stored"])),tuple(member_name.encode()),tuple(qe(
  crc16)),(0x55,)if level else(),tuple(qe(len(extended_data))),(0,)
  )
 fields=(("header",header_block),("end_marker",1))
 return{"total":total,"header":header,"preamble":header,"payload":
  iT,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":39,"per_chunk":tuple(o7),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*i4,"packed_bytes":i4,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":eV,"rep_bits":
  gD,"exp_bits":split["extended_data"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(method.encode()),"data_bytes":first["data_bytes"],
  "data_padded_bytes":i4,"total_bytes":total//8,"trailer":1,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,level,len(
  extended_data),files),"trailer_hex":((0,),tuple(method.encode()),tuple(
  qe(crc16))),"magic":tuple(method.encode()),"namesize":len(
  member_name),"mode":0x20,"header_name_padded":header_block,
  "trailer_padded":1,"member_name":member_name,"end_magic":(method,level,
  len(extended_data)),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "header_checksum":checksum,"crc16":crc16,"header_bytes":header_bytes}
jc=2
jb=0x1A
def p4(value):
 return int(value).to_bytes(2,"little")
def p5(value):
 return int(value).to_bytes(4,"little")
def la(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def ql(seq,method=2,o0="primary",container_mode="primary",
 data_mode="wlit",l5=None):
 seq=list(seq);n=len(seq);distinct=hH(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nT(v))if v else 0
 size=l5
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if o0=="short":
  member_name="x"
 elif o0=="long13":
  member_name="a"*13
 elif o0=="truncated":
  member_name=("a"*101)[:13]
 elif o0=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 mb=member_name[:13];tq=13-len(mb)
 directory=o0=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=29;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();o7=[];lM=[];eV=0
 gD=0;lU=0;decoded=[];ok=True;rI=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pw=(data_bits+7)//8;data_bytes=dict_bytes+pw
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
  lM.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  eV+=data_bits;gD+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  o7.append((ei,m,"arc",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lU+=charge
   elements.append((len(elements)+1,ei,"literal",rI+t+1,1,(x,index[
    x]),charge,lU))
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
  rI+=m
 i4=sum(r["stored"]for r in lM)
 total_bytes=files*header_block+i4+2
 split={"marker":8*files,"method":8*files,"filename":8*len(mb)*
  files,"nul_padding":8*tq*files,"compressed_size":32*files,
  "dos_date":16*files,"dos_time":16*files,"crc16":16*files,
  "original_size":32*files,"extra_entry":0,"data_bits":0 if directory
  else eV,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":gD,
  "end_marker":16}
 total=sum(split.values());iT=0 if directory else eV
 if container_mode=="data_only":
  total=iT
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
 header=total-iT
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lM[0];archive_blocks=files+1
 crc16=la(first["payload"]);field=mb.encode()+bytes(tq)
 assert len(field)==13
 header_bytes=(bytes([0x1A,method])+field+p5(first["stored"])+
  p4(0x0021)+p4(0)+p4(crc16)+p5(first["stored"]))
 assert len(header_bytes)==header_block;checksum=crc16
 header_vals=(0x1A,method,mb,first["stored"],0x0021,0,crc16,first
  ["stored"],total_bytes,files,header_block,2,len(mb),tq,13,
  method)
 header_hex=((0x1A,),(method,),tuple(field),tuple(p5(first["stored"
  ])),tuple(p4(0x0021)),tuple(p4(crc16)),tuple(p5(first
  ["stored"])),(0x1A,0),(13,))
 fields=(("header",header_block),("end_marker",2))
 return{"total":total,"header":header,"preamble":header,"payload":
  iT,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":31,"per_chunk":tuple(o7),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*i4,"packed_bytes":i4,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":eV,"rep_bits":
  gD,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":i4,"total_bytes":total//8,"trailer":2,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0x1A,0,method,tq,files),
  "trailer_hex":((0x1A,0),tuple(field),tuple(p4(crc16))),"magic":(
  0x1A,method),"namesize":len(mb),"mode":method,
  "header_name_padded":header_block,"trailer_padded":2,"member_name":
  member_name,"end_magic":(method,len(mb),tq),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc16":
  crc16,"header_bytes":header_bytes}
ji=0
p1=0xFDC4A7DC
def qi(value):
 return int(value).to_bytes(2,"little")
def qj(value):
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
def lA(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def so(seq,method=0,o0="primary",container_mode="primary",
 data_mode="wlit",l5=None,eR=0,gH=0,
 t2=0,deleted=0):
 seq=list(seq);n=len(seq);distinct=hH(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nT(v))if v else 0
 size=l5
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if o0=="short":
  member_name="x"
 elif o0=="long13":
  member_name="a"*13
 elif o0=="truncated":
  member_name=("a"*101)[:13]
 else:
  member_name="identifiers"
 mb=member_name[:13];tq=13-len(mb);directory=False;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks)
 extra_n=((1 if eR else 0)+(1 if gH else 0)+(1 if
  t2 else 0))
 header_block=56;archive_block_bytes=34;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();o7=[];lM=[];eV=0
 gD=0;lU=0;decoded=[];ok=True;rI=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pw=(data_bits+7)//8;data_bytes=dict_bytes+pw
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
  lM.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  eV+=data_bits;gD+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  o7.append((ei,m,"zoo",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lU+=charge
   elements.append((len(elements)+1,ei,"literal",rI+t+1,1,(x,index[
    x]),charge,lU))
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
  rI+=m
 i4=sum(r["stored"]for r in lM)
 j3=eR+files*(gH+t2)
 total_bytes=archive_block_bytes+eR+files*header_block+j3\
  -eR+i4
 split={"archive_tag":32,"first_offset":32,"zero":32,"major_version":8,
  "minor_version":8,"archive_comment_offset":32,"archive_comment_length":
  16,"reserved":96,"archive_padding":16,"entry_tag":32*files,
  "next_offset":32*files,"entry_offset":32*files,"dos_date":16*files,
  "dos_time":16*files,"crc16":16*files,"original_size":32*files,
  "compressed_size":32*files,"entry_major":8*files,"entry_minor":8*files,
  "deleted":8*files,"structure":8*files,"entry_comment_offset":32*files,
  "entry_comment_length":16*files,"filename":8*len(mb)*files,
  "nul_padding":8*tq*files,"variable_dir_length":8*files,"timezone":
  8*files,"crc32":32*files,"entry_padding":8*files,"extra_entry":8*
  j3,"data_bits":0 if directory else eV,
  "dictionary":8*dict_bytes if data_mode=="dictionary"and not directory
  else 0,"byte_padding":gD}
 total=sum(split.values());iT=0 if directory else eV
 hS=tuple(k for k in split if k in("archive_tag","first_offset"
  ,"zero","major_version","minor_version","archive_comment_offset",
  "archive_comment_length","reserved","archive_padding"))
 l4=tuple(k for k in split if k not in hS and k not in(
  "extra_entry","data_bits","dictionary","byte_padding"))
 if container_mode=="data_only":
  total=iT
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in hS)
  for k in hS:
   split[k]=0
 elif container_mode=="no_entry_header":
  total-=sum(split[k]for k in l4)
  for k in l4:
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
 header=total-iT
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lM[0];archive_blocks=files+1
 crc16=lz(first["payload"]);field=mb.encode()+bytes(tq)
 assert len(field)==13;first_offset=archive_block_bytes+eR;offsets=[]
 pos=first_offset
 for r in lM:
  offsets.append(pos);pos+=header_block+t2+gH+r["stored"]
 assert pos==total_bytes,(pos,total_bytes);crc16=lz(first["payload"])
 crc32=lA(first["payload"])
 cD=archive_block_bytes if eR else 0
 dt=(offsets[0]+header_block+t2 if gH else
  0)
 next_offset=offsets[1]if files>1 else 0
 gC=(qj(p1)+qj(first_offset)+qj(0)+
  bytes([2,10])+qj(cD)+qi(eR)+
  bytes(12)+bytes(2))
 assert len(gC)==34
 jZ=(qj(p1)+qj(next_offset)+qj(offsets[0
  ])+qi(0x0021)+qi(0)+qi(crc16)+qj(first["stored"
  ])+qj(first["stored"])+bytes([2,10,deleted,0])+qj(
  dt)+qi(gH)+field+bytes([t2,0])+
  qj(crc32)+bytes(1))
 assert len(jZ)==header_block;header_bytes=gC+jZ
 checksum=crc16
 header_vals=(p1,first_offset,0,2,10,cD,
  eR,12,p1,next_offset,offsets[0],0x0021,0,crc16,first
  ["stored"],first["stored"],2,10,deleted,0,dt,
  gH,mb,t2,0,crc32,total_bytes,files,
  archive_block_bytes,header_block,len(mb),tq,13,method)
 header_hex=(tuple(qj(p1)),tuple(qj(first_offset)),
  tuple(qj(0)),(2,),(10,),tuple(qj(cD)),
  tuple(qi(eR)),tuple(bytes(12)),tuple(bytes(2)),tuple
  (qj(p1)),tuple(qj(next_offset)),tuple(qj(
  offsets[0])),tuple(qi(0x0021)),tuple(qi(0)),tuple(qi(
  crc16)),tuple(qj(first["stored"])),tuple(qj(first["stored"]
  )),(2,),(10,),(deleted,),(0,),tuple(qj(dt)),tuple(
  qi(gH)),tuple(field),(t2,),(0,),tuple(qj(
  crc32)),tuple(bytes(1)))
 fields=(("archive_header",archive_block_bytes),("entry_header",
  header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  iT,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":90,"per_chunk":tuple(o7),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*i4,"packed_bytes":i4,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":eV,"rep_bits":
  gD,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":i4,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,deleted,tq,files)
  ,"trailer_hex":((0,),tuple(field),tuple(qi(crc16))),"magic":(
  p1,),"namesize":len(mb),"mode":method,
  "header_name_padded":header_block,"trailer_padded":0,"member_name":
  member_name,"end_magic":(method,len(mb),tq),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc32":
  crc32,"archive_block_bytes":archive_block_bytes,"first_offset":
  first_offset,"offsets":tuple(offsets),"crc16":crc16,"header_bytes":
  header_bytes}
k4=b"PACK"
def qg(value):
 return int(value).to_bytes(4,"little")
def rG(seq,o0="primary",container_mode="primary",data_mode=
 "wlit",l5=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=hH(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nT(v))if v else 0
 size=l5
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if o0=="short":
  member_name="x"
 elif o0=="long56":
  member_name="a"*56
 elif o0=="truncated":
  member_name=("a"*101)[:56]
 else:
  member_name="identifiers"
 mb=member_name[:56];tq=56-len(mb);dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=64;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();o7=[]
 lM=[];eV=0;gD=0;lU=0;decoded=[];ok=True
 rI=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pw=(data_bits+7)//8;data_bytes=dict_bytes+pw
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
  lM.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  eV+=data_bits;gD+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  o7.append((ei,m,"pak",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lU+=charge
   elements.append((len(elements)+1,ei,"literal",rI+t+1,1,(x,index[
    x]),charge,lU))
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
  rI+=m
 i4=sum(r["stored"]for r in lM);j3=0
 total_bytes=archive_block_bytes+i4+files*header_block
 split={"magic":32,"directory_offset":32,"directory_length":32,"filename"
  :8*len(mb)*files,"nul_padding":8*tq*files,"file_offset":32
  *files,"file_length":32*files,"extra_entry":0,"data_bits":
  eV,"dictionary":8*dict_bytes if data_mode=="dictionary"
  else 0,"byte_padding":gD}
 total=sum(split.values());iT=eV
 hS=("magic","directory_offset","directory_length")
 l4=("filename","nul_padding","file_offset","file_length")
 if container_mode=="data_only":
  total=iT
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in hS)
  for k in hS:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in l4)
  for k in l4:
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
 header=total-iT
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lM[0];archive_blocks=files+1
 field=mb.encode()+bytes(tq);assert len(field)==56
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in lM:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in lM:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 gC=(k4+qg(dir_offset)+qg(dir_length))
 assert len(gC)==12
 jZ=(field+qg(offsets[0])+qg(first["stored"]))
 assert len(jZ)==header_block;header_bytes=gC+jZ
 header_vals=("PACK",dir_offset,dir_length,mb,offsets[0],first[
  "stored"],total_bytes,files,archive_block_bytes,header_block,len(
  mb),tq,56,0,layout,data_mode)
 header_hex=(tuple(k4),tuple(qg(dir_offset)),tuple(qg
  (dir_length)),tuple(field),tuple(qg(offsets[0])),tuple(qg(
  first["stored"])))
 fields=(("archive_header",archive_block_bytes),("directory",header_block
  ))
 return{"total":total,"header":header,"preamble":header,"payload":
  iT,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":76,"per_chunk":tuple(o7),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*i4,"packed_bytes":i4,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":eV,"rep_bits":
  gD,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":i4,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,tq,files),
  "trailer_hex":((0,),tuple(field)),"magic":("PACK",),"namesize":len(
  mb),"mode":0,"header_name_padded":header_block,"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(mb),tq),
  "fields":fields,"decode_ok":ok,"covered":len(decoded),"consumed":total
  if ok else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"crc32":0,"archive_block_bytes":
  archive_block_bytes,"dir_offset":dir_offset,"dir_length":dir_length,
  "offsets":tuple(offsets),"header_bytes":header_bytes}
k6=b"PWAD"
def qh(value):
 return int(value).to_bytes(4,"little")
def si(seq,o0="primary",mP="primary",container_mode=
 "primary",data_mode="wlit",l5=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=hH(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nT(v))if v else 0
 size=l5
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if o0=="short":
  member_name="X"
 elif o0=="lower":
  member_name="identifi"
 elif o0=="truncated":
  member_name="identifiers".upper()[:8]
 else:
  member_name="IDENTIFI"
 mb=member_name[:8];tq=8-len(mb)
 magic=b"IWAD"if mP=="iwad"else k6;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();o7=[]
 lM=[];eV=0;gD=0;lU=0;decoded=[];ok=True
 rI=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pw=(data_bits+7)//8;data_bytes=dict_bytes+pw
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
  lM.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  eV+=data_bits;gD+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  o7.append((ei,m,"wad",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lU+=charge
   elements.append((len(elements)+1,ei,"literal",rI+t+1,1,(x,index[
    x]),charge,lU))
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
  rI+=m
 i4=sum(r["stored"]for r in lM);j3=0
 total_bytes=archive_block_bytes+i4+files*header_block
 split={"magic":32,"numlumps":32,"infotableofs":32,"filepos":32*files,
  "size":32*files,"name_field":8*len(mb)*files,"nul_padding":8*
  tq*files,"extra_entry":0,"data_bits":eV,"dictionary":
  8*dict_bytes if data_mode=="dictionary"else 0,"byte_padding":
  gD}
 total=sum(split.values());iT=eV
 hS=("magic","numlumps","infotableofs")
 l4=("filepos","size","name_field","nul_padding")
 if container_mode=="data_only":
  total=iT
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in hS)
  for k in hS:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in l4)
  for k in l4:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_filepos_size":
  drop=("filepos","size");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-iT
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lM[0];archive_blocks=files+1
 field=mb.encode()+bytes(tq);assert len(field)==8
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in lM:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in lM:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 gC=(magic+qh(files)+qh(dir_offset))
 assert len(gC)==12
 jZ=(qh(offsets[0])+qh(first["stored"])+field)
 assert len(jZ)==header_block;header_bytes=gC+jZ
 header_vals=(magic.decode(),files,dir_offset,mb,offsets[0],first
  ["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  mb),tq,8,0,layout,data_mode)
 header_hex=(tuple(magic),tuple(qh(files)),tuple(qh(
  dir_offset)),tuple(qh(offsets[0])),tuple(qh(first["stored"]
  )),tuple(field))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  iT,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":28,"per_chunk":tuple(o7),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*i4,"packed_bytes":i4,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":eV,"rep_bits":
  gD,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":i4,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,tq,files),
  "trailer_hex":((0,),tuple(field)),"magic":(magic.decode(),),"namesize":
  len(mb),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  mb),tq),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
fh=b"KenSilverman"
def qb(value):
 return int(value).to_bytes(4,"little")
def qV(seq,o0="primary",r4="primary",container_mode=
 "primary",data_mode="wlit",l5=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=hH(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nT(v))if v else 0
 size=l5
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if o0=="short":
  member_name="X.DAT"
 elif o0=="lower":
  member_name="identifi.dat"
 elif o0=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFI.DAT"
 mb=member_name[:12];tq=12-len(mb)
 signature=b"kensilverman"if r4=="lower_sig"else fh;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=16;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();o7=[]
 lM=[];eV=0;gD=0;lU=0;decoded=[];ok=True
 rI=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pw=(data_bits+7)//8;data_bytes=dict_bytes+pw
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
  lM.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  eV+=data_bits;gD+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  o7.append((ei,m,"grp",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lU+=charge
   elements.append((len(elements)+1,ei,"literal",rI+t+1,1,(x,index[
    x]),charge,lU))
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
  rI+=m
 i4=sum(r["stored"]for r in lM);j3=0
 total_bytes=archive_block_bytes+i4+files*header_block
 split={"signature":96,"numfiles":32,"name_field":8*len(mb)*files
  ,"nul_padding":8*tq*files,"size":32*files,"extra_entry":0,
  "data_bits":eV,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":gD}
 total=sum(split.values());iT=eV
 hS=("signature","numfiles");l4=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=iT
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in hS)
  for k in hS:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in l4)
  for k in l4:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-iT
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lM[0];archive_blocks=files+1
 field=mb.encode()+bytes(tq);assert len(field)==12
 if layout=="dir_after":
  offsets=[];pos=16
  for r in lM:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=16;offsets=[];pos=16+files*header_block
  for r in lM:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 gC=(signature+qb(files));assert len(gC)==16
 jZ=(field+qb(first["stored"]));assert len(jZ)==header_block
 header_bytes=gC+jZ
 header_vals=(signature.decode(),files,dir_offset,mb,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  mb),tq,12,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(qb(files)),tuple(qb(
  dir_offset)),tuple(field),tuple(qb(first["stored"])),tuple(
  qb(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  iT,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":32,"per_chunk":tuple(o7),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*i4,"packed_bytes":i4,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":eV,"rep_bits":
  gD,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":i4,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,tq,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(mb),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  mb),tq),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
fj=b"DHF"
def qc(value):
 return int(value).to_bytes(4,"little")
def qY(seq,o0="primary",r4="primary",container_mode=
 "primary",data_mode="wlit",l5=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=hH(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nT(v))if v else 0
 size=l5
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if o0=="short":
  member_name="X.DAT"
 elif o0=="lower":
  member_name="identifiers.d"
 elif o0=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFIERS.D"
 mb=member_name[:13];tq=13-len(mb)
 signature=b"dhf"if r4=="lower_sig"else fj;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=17;archive_block_bytes=7;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();o7=[]
 lM=[];eV=0;gD=0;lU=0;decoded=[];ok=True
 rI=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pw=(data_bits+7)//8;data_bytes=dict_bytes+pw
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
  lM.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  eV+=data_bits;gD+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  o7.append((ei,m,"hog",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lU+=charge
   elements.append((len(elements)+1,ei,"literal",rI+t+1,1,(x,index[
    x]),charge,lU))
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
  rI+=m
 i4=sum(r["stored"]for r in lM);j3=0
 total_bytes=archive_block_bytes+i4+files*header_block
 split={"signature":24,"numfiles":32,"name_field":8*len(mb)*files
  ,"nul_padding":8*tq*files,"size":32*files,"extra_entry":0,
  "data_bits":eV,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":gD}
 total=sum(split.values());iT=eV
 hS=("signature","numfiles");l4=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=iT
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in hS)
  for k in hS:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in l4)
  for k in l4:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-iT
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lM[0];archive_blocks=files+1
 field=mb.encode()+bytes(tq);assert len(field)==13
 if layout=="dir_after":
  offsets=[];pos=7
  for r in lM:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=7;offsets=[];pos=7+files*header_block
  for r in lM:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 gC=(signature+qc(files));assert len(gC)==7
 jZ=(field+qc(first["stored"]));assert len(jZ)==header_block
 header_bytes=gC+jZ
 header_vals=(signature.decode(),files,dir_offset,mb,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  mb),tq,13,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(qc(files)),tuple(qc(
  dir_offset)),tuple(field),tuple(qc(first["stored"])),tuple(
  qc(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  iT,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":24,"per_chunk":tuple(o7),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*i4,"packed_bytes":i4,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":eV,"rep_bits":
  gD,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":i4,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,tq,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(mb),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  mb),tq),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
jf=b"(This file must be converted with BinHex 4.0)"
gg=("!\"#$%&'()*+,-012345689@ABCDEFGHIJKLMN"
 "PQRSTUVXYZ[`abcdefhijklmpqr")
assert len(gg)==64
assert len(jf)==45
def li(data):
 crc=0
 for byte in data:
  crc^=byte<<8
  for _ in range(8):
   crc=((crc<<1)^0x1021)&0xFFFF if crc&0x8000 else(crc<<1)&0xFFFF
 return crc
def eB(data):
 out=bytearray();escaped=0
 for byte in data:
  out.append(byte)
  if byte==0x90:
   out.append(0);escaped+=1
 return bytes(out),escaped
def hy(data):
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
def lj(data,rY):
 out=bytearray();i=0
 while i<len(data):
  byte=data[i]
  if byte==0x90:
   if i+1>=len(data):
    return None
   nxt=data[i+1]
   if nxt==0:
    out.append(0x90);i+=2
   elif rY and out:
    out.extend([out[-1]]*nxt);i+=2
   else:
    return None
  else:
   out.append(byte);i+=1
 return bytes(out)
def qZ(seq,jz="primary",line_mode="lf",wrap=64,o0=
 "primary",pC="primary",g6="empty",rX="escape",
 container_mode="primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hH(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nT(v))if v else 0
 if o0=="short":
  member_name="X.DAT"
 elif o0=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 pB="BINA"if pC=="bina_muse"else"TEXT"
 sI="MUSE"if pC=="bina_muse"else"????";dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pw=(data_bits+7)//8;data_bytes=dict_bytes+pw
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pw*8-data_bits)).to_bytes(pw,"big")if pw else b""
  else:
   sym=bytes(pw)
  payload=dictionary+sym;byte_pad=pw*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 rR=payload if g6=="copy"else b"";name_bytes=member_name.encode()
 ms=(bytes([len(name_bytes)])+name_bytes+bytes([0])+pB.
  encode()+sI.encode()+(0).to_bytes(2,"big")+data_bytes.to_bytes(4,
  "big")+len(rR).to_bytes(4,"big"))
 mo=li(ms);qF=li(payload)
 iX=li(rR);header=ms+mo.to_bytes(2,"big")
 assert len(header)==22+len(name_bytes)
 if container_mode=="no_header":
  binary=(payload+qF.to_bytes(2,"big")+rR+iX.
   to_bytes(2,"big"))
 elif container_mode=="no_crcs":
  binary=ms+payload+rR
 else:
  binary=(header+payload+qF.to_bytes(2,"big")+rR+iX
   .to_bytes(2,"big"))
 h5=len(binary)
 if rX=="run":
  rle,escaped=hy(binary)
 else:
  rle,escaped=eB(binary)
 pl=len(rle);encoded_chars=(8*pl+5)//6
 rF=encoded_chars*6-8*pl
 acc=int.from_bytes(rle,"big")<<rF if pl else 0;chars=[]
 for pos in range(encoded_chars):
  shift=6*(encoded_chars-1-pos);chars.append(gg[(acc>>shift)&63])
 sS="".join(chars).encode();assert len(sS)==encoded_chars
 width=wrap if wrap else max(1,encoded_chars)
 lines=[sS[i:i+width]for i in range(0,encoded_chars,width)]or[b""]
 mD=len(lines)if encoded_chars else 0
 if not encoded_chars:
  lines=[]
 eol=b"\r\n"if line_mode=="crlf"else b"\n";banner=jf
 if jz in("no_banner","banner_excluded"):
  jA=b"";jy=0;fP=0
 elif jz=="banner_no_lf":
  jA=banner;jy=8*len(banner);fP=0
 else:
  jA=banner+eol;jy=8*len(banner);fP=8*len(eol)
 if jz=="colons_lfs_excluded":
  text=banner+sS
  split={"banner":jy,"banner_lf":0,"opening_colon":0,
   "encoded_chars":8*encoded_chars,"line_lfs":0,"closing_colon":0,
   "final_lf":0}
 else:
  body=eol.join(lines)
  if lines:
   body+=eol
  text=(jA+b":"+body+b":"+eol)
  split={"banner":jy,"banner_lf":fP,"opening_colon":
   8,"encoded_chars":8*encoded_chars,"line_lfs":8*len(eol)*mD,
   "closing_colon":8,"final_lf":8*len(eol)}
 total=sum(split.values());assert total==8*len(text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split};split["encoded_chars"]=0
 iT=data_bits;kh=total-iT;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if jz not in("no_banner","banner_excluded",
   "colons_lfs_excluded"):
   if jz=="banner_no_lf":
    assert raw.startswith(banner);raw=raw[len(banner):]
   else:
    assert raw.startswith(banner+eol);raw=raw[len(banner)+len(eol):]
  elif jz=="colons_lfs_excluded":
   assert raw.startswith(banner);raw=raw[len(banner):]
  if jz!="colons_lfs_excluded":
   assert raw.startswith(b":");assert raw.endswith(b":"+eol);raw=raw[1:-1-len(eol)]
   raw=raw.replace(eol,b"")
  if raw!=sS:
   ok=False
  rev={c:i for i,c in enumerate(gg)};value=0
  for byte in raw:
   value=(value<<6)|rev[chr(byte)]
  if rF and value&((1<<rF)-1):
   ok=False
  rW=(value>>rF).to_bytes(pl,"big")if pl else b""
  if rW!=rle:
   ok=False
  jK=lj(rW,rX=="run")
  if jK!=binary:
   ok=False
  if container_mode=="no_header":
   fork=jK[:data_bytes]if jK else b""
   rest=jK[data_bytes:]if jK else b""
   if len(rest)!=4+len(rR):
    ok=False
   elif int.from_bytes(rest[:2],"big")!=qF:
    ok=False
   elif rest[2:2+len(rR)]!=rR:
    ok=False
   elif int.from_bytes(rest[2+len(rR):],"big")!=iX:
    ok=False
  elif container_mode=="no_crcs":
   fork=jK[len(ms):len(ms)+data_bytes]if jK else b""
   if jK[:len(ms)]!=ms:
    ok=False
  else:
   if jK[:len(header)]!=header:
    ok=False
   fork=jK[len(header):len(header)+data_bytes]if jK else b""
   tail=jK[len(header)+data_bytes:]if jK else b""
   if len(tail)!=4+len(rR):
    ok=False
   elif int.from_bytes(tail[:2],"big")!=qF:
    ok=False
   elif tail[2:2+len(rR)]!=rR:
    ok=False
   elif int.from_bytes(tail[2+len(rR):],"big")!=iX:
    ok=False
   if li(ms)!=mo:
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
    packed=int.from_bytes(sym,"big");f8=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f8-wlit*(t+1)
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
 elements=[];element_bases=[];lU=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lU+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lU))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kh/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kh\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 o7=((0,n,"hqx",data_mode,n,8*len(header),8*data_bytes,byte_pad,
  data_bytes),)
 header_vals=(jf.decode(),member_name,0,pB,sI,0,
  data_bytes,len(rR),mo,qF,iX,h5,
  pl,escaped,encoded_chars,mD,rF,len(text),wrap,
  data_mode,len(header),byte_pad)
 header_hex=(tuple(name_bytes),tuple(pB.encode()),tuple(sI.
  encode()),tuple(mo.to_bytes(2,"big")),tuple(qF.to_bytes(2
  ,"big")),tuple(iX.to_bytes(2,"big")))
 fields=(("banner",45),("header",len(header)),("data_fork",data_bytes),(
  "resource_fork",len(rR)),("encoded_chars",encoded_chars),("lines"
  ,mD))
 return{"total":total,"header":kh,"preamble":kh,
  "payload":iT,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":0,"window":wrap,"per_chunk":o7,
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*pl,"packed_bytes":pl,"metadata":{"bytes":
  len(text),"pack":1,"unpack":2,"files":1,"name_bytes":len(member_name)},
  "lit_bits":data_bits,"rep_bits":byte_pad,"exp_bits":8*escaped,
  "uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,"archive_blocks":2,
  "fixed":kh,"covering_counts":Counter(seq),"covered_counts":
  Counter(),"distinct":distinct,"check":h5,"check_hex":tuple(
  name_bytes),"data_bytes":data_bytes,"data_padded_bytes":data_bytes,
  "total_bytes":total//8 if container_mode!="data_only"else data_bytes,
  "trailer":0,"subtotal_bytes":h5,"archive_pad_bytes":rF,
  "archive_block":2,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(mo,qF,
  iX,escaped),"trailer_hex":(tuple(mo.to_bytes(2,"big")
  ),tuple(name_bytes)),"magic":(jf.decode(),),"namesize":len(
  member_name),"mode":0,"header_name_padded":len(header),"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(member_name),0),
  "fields":fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,
  "consumed":total if ok else 0,"trailing":0,"header_block":len(header),
  "main_block":len(header),"file_block":len(header),"crc32":0,
  "archive_block_bytes":41,"dir_offset":len(header),"dir_length":
  mD,"offsets":(len(header),),"header_bytes":header,"hqx_text":
  text,"hqx_binary":binary,"hqx_rle":rle,"hqx_encoded":sS}
def dm(data,pN):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];spaces=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    spaces+=1;out.append(96 if pN=="backtick"else 32)
   else:
    out.append(32+group)
 return bytes(out),pad,spaces
def dl(chars,pN):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if byte==32 or byte==96:
    group=0;want=96 if pN=="backtick"else 32
    if byte!=want:
     return None
   else:
    group=byte-32
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def sh(seq,o8="644",o0="primary",line_mode="lf",
 pN="space",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=hH(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nT(v))if v else 0
 if o0=="short":
  member_name="X.DAT"
 elif o0=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=o8;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pw=(data_bits+7)//8;data_bytes=dict_bytes+pw
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pw*8-data_bits)).to_bytes(pw,"big")if pw else b""
  else:
   sym=bytes(pw)
  payload=dictionary+sym;byte_pad=pw*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
 kj=f"begin {perm} {member_name}";ki=kj.encode()+eol
 pM=b"`"if pN=="backtick"else b" ";zero_line=pM+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 mZ=len(chunks);gG=[];oq=0;space_count=0;lW=[]
 for chunk in chunks:
  enc,pad,spaces=dm(chunk,pN);oq+=pad
  space_count+=spaces;gG.append(enc)
  if container_mode=="length_excluded":
   lW.append(enc)
  else:
   lW.append(bytes([32+len(chunk)])+enc)
 sS=b"".join(gG);encoded_chars=len(sS)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 rv=container_mode in("no_header_end","header_end_excluded")
 mj=b""if rv else ki;mk=b""if rv else end_line
 body=b"".join(line+eol for line in lW)
 text=mj+body+zero_line+mk
 split={"header":0 if rv else 8*len(kj),"header_lf":0 if
  rv else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*mZ,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*mZ,"zero_line":8*len(zero_line),
  "end_line":0 if rv else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iT=data_bits;kh=total-iT;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rv:
   if not raw.startswith(ki):
    ok=False
   raw=raw[len(ki):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  iS=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=pM:
    length=raw[0]-32;sR=4*((length+2)//3)
    lK=dl(raw[1:1+sR],pN)
    if lK is None or length<1:
     ok=False
     break
    parts.append(lK[:length]);raw=raw[1+sR:]
   if raw!=pM:
    ok=False
   iS=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=pM:
    ok=False;eU=lines
   else:
    eU=lines[:-1]
   if len(eU)!=mZ:
    ok=False
   parts=[]
   for line in eU:
    if container_mode=="length_excluded":
     lK=dl(line,pN)
     if lK is None:
      ok=False;lK=b""
     parts.append(lK)
    else:
     if not line:
      ok=False
      continue
     length=line[0]-32
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     lK=dl(line[1:],pN)
     if lK is None:
      ok=False;lK=b""
     parts.append(lK[:length])
   iS=b"".join(parts)
   if container_mode=="length_excluded":
    iS=iS[:data_bytes]
  if iS!=payload:
   ok=False
  fork=iS
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f8=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f8-wlit*(t+1)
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
 elements=[];element_bases=[];lU=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lU+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lU))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kh/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kh\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 o7=((0,n,"uue",data_mode,n,8*len(ki),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kj,member_name,int(perm),pN,chunk_size,
  data_bytes,mZ,len(ki),encoded_chars,oq,byte_pad
  ,len(text),mZ,mZ,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(ki),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(kj.encode()),tuple(pM),tuple(b"end"))
 fields=(("header",len(ki)),("data_bytes",data_bytes),("chunks",
  mZ),("encoded_chars",encoded_chars),("length_chars",mZ)
  ,("text_bytes",len(text)))
 return{"total":total,"header":kh,"preamble":kh,
  "payload":iT,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":o7,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oq,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kh,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oq,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oq,"archive_pad_bytes":oq,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(mZ,encoded_chars,oq,
  space_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode()
  )),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(ki),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ki),"main_block":len
  (ki),"file_block":len(ki),"crc32":0,
  "archive_block_bytes":len(ki)+len(zero_line)+len(end_line),
  "dir_offset":len(ki),"dir_length":mZ,"offsets":(len(
  ki),),"header_bytes":ki,"uue_text":text,"uue_data":
  payload,"uue_encoded":sS}
hl=(b"+-0123456789ABCDEFGHIJKLMNOPQR"
 b"STUVWXYZabcdefghijklmnopqrstuv"b"wxyz")
def do(data,alphabet_mode):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];kY=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    kY+=1
   if alphabet_mode=="uue":
    out.append(32+group)
   else:
    out.append(hl[group])
 return bytes(out),pad,kY
def dn(chars,alphabet_mode):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if alphabet_mode=="uue":
    group=byte-32
   elif byte in hl:
    group=hl.index(byte)
   else:
    return None
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def sk(seq,o8="644",o0="primary",line_mode="lf",
 alphabet_mode="xxe",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=hH(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nT(v))if v else 0
 if o0=="short":
  member_name="X.DAT"
 elif o0=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=o8;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pw=(data_bits+7)//8;data_bytes=dict_bytes+pw
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pw*8-data_bits)).to_bytes(pw,"big")if pw else b""
  else:
   sym=bytes(pw)
  payload=dictionary+sym;byte_pad=pw*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
 kj=f"begin {perm} {member_name}";ki=kj.encode()+eol
 pM=b" "if alphabet_mode=="uue"else b"+";zero_line=pM+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 mZ=len(chunks);gG=[];oq=0;zero_count=0;lW=[]
 for chunk in chunks:
  enc,pad,zeros=do(chunk,alphabet_mode);oq+=pad
  zero_count+=zeros;gG.append(enc)
  if container_mode=="length_excluded":
   lW.append(enc)
  else:
   if alphabet_mode=="uue":
    ko=bytes([32+len(chunk)])
   else:
    ko=hl[len(chunk):len(chunk)+1]
   lW.append(ko+enc)
 sS=b"".join(gG);encoded_chars=len(sS)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 rv=container_mode in("no_header_end","header_end_excluded")
 mj=b""if rv else ki;mk=b""if rv else end_line
 body=b"".join(line+eol for line in lW)
 text=mj+body+zero_line+mk
 split={"header":0 if rv else 8*len(kj),"header_lf":0 if
  rv else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*mZ,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*mZ,"zero_line":8*len(zero_line),
  "end_line":0 if rv else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iT=data_bits;kh=total-iT;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rv:
   if not raw.startswith(ki):
    ok=False
   raw=raw[len(ki):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  iS=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=pM:
    if alphabet_mode=="uue":
     length=raw[0]-32
    elif raw[0]in hl:
     length=hl.index(raw[0])
    else:
     length= -1
    sR=4*((length+2)//3)
    lK=dn(raw[1:1+sR],alphabet_mode)
    if lK is None or length<1:
     ok=False
     break
    parts.append(lK[:length]);raw=raw[1+sR:]
   if raw!=pM:
    ok=False
   iS=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=pM:
    ok=False;eU=lines
   else:
    eU=lines[:-1]
   if len(eU)!=mZ:
    ok=False
   parts=[]
   for line in eU:
    if container_mode=="length_excluded":
     lK=dn(line,alphabet_mode)
     if lK is None:
      ok=False;lK=b""
     parts.append(lK)
    else:
     if not line:
      ok=False
      continue
     if alphabet_mode=="uue":
      length=line[0]-32
     elif line[0]in hl:
      length=hl.index(line[0])
     else:
      length= -1
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     lK=dn(line[1:],alphabet_mode)
     if lK is None:
      ok=False;lK=b""
     parts.append(lK[:length])
   iS=b"".join(parts)
   if container_mode=="length_excluded":
    iS=iS[:data_bytes]
  if iS!=payload:
   ok=False
  fork=iS
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f8=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f8-wlit*(t+1)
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
 elements=[];element_bases=[];lU=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lU+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lU))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kh/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kh\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 o7=((0,n,"xxe",data_mode,n,8*len(ki),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kj,member_name,int(perm),alphabet_mode,chunk_size,
  data_bytes,mZ,len(ki),encoded_chars,oq,byte_pad
  ,len(text),mZ,mZ,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(ki),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(kj.encode()),tuple(pM),tuple(b"end"))
 fields=(("header",len(ki)),("data_bytes",data_bytes),("chunks",
  mZ),("encoded_chars",encoded_chars),("length_chars",mZ)
  ,("text_bytes",len(text)))
 return{"total":total,"header":kh,"preamble":kh,
  "payload":iT,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":o7,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oq,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kh,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oq,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oq,"archive_pad_bytes":oq,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(mZ,encoded_chars,oq,
  zero_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode())
  ),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(ki),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ki),"main_block":len
  (ki),"file_block":len(ki),"crc32":0,
  "archive_block_bytes":len(ki)+len(zero_line)+len(end_line),
  "dir_offset":len(ki),"dir_length":mZ,"offsets":(len(
  ki),),"header_bytes":ki,"xxe_text":text,"xxe_data":
  payload,"xxe_encoded":sS,"xxe_alphabet":hl}
def hR(payload,line_size,j1,container_mode):
 qB={0,10,13,61}
 if j1=="tab":
  qB=qB|{9}
 emitted=bytearray();pE=0;sW=0;line_start_escapes=0
 for byte in payload:
  c=(byte+42)%256;qn=len(emitted)%line_size==0
  mE=(qn and c in(32,46)and j1!="no_line_start")
  if container_mode=="escapes_excluded":
   emitted.append(c);pE+=1
  elif c in qB or mE:
   emitted.append(61);emitted.append((c+64)%256);sW+=1
   if mE and c not in qB:
    line_start_escapes+=1
  else:
   emitted.append(c);pE+=1
 return(bytes(emitted),pE,sW,line_start_escapes)
def cl(emitted,container_mode):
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
def pK(seq,line_size=128,o0="primary",line_mode="crlf",
 j1="primary",header_mode="primary",container_mode="primary",
 data_mode="wlit"):
 import binascii;seq=list(seq);n=len(seq);distinct=hH(set(seq))
 v=len(distinct);index={x:i for i,x in enumerate(distinct)}
 wlit=max(1,nT(v))if v else 0
 if o0=="short":
  member_name="X.DAT"
 elif o0=="lower":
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
  pw=(data_bits+7)//8;data_bytes=dict_bytes+pw
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pw*8-data_bits)).to_bytes(pw,"big")if pw else b""
  else:
   sym=bytes(pw)
  payload=dictionary+sym;byte_pad=pw*8-data_bits
 else:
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
  kj=(f"=ybegin part=1 total=1 "f"line={line_size} size={
   data_bytes} "f"name={member_name}")
 else:
  kj=(f"=ybegin line={line_size} "f"size={data_bytes} "f"name={
   member_name}")
 kc=(f"=yend size={data_bytes} "f"crc32={crc32:08x}")
 if header_mode=="pcrc32":
  kc+=f" pcrc32={crc32:08x}"
 ki=kj.encode()+eol;kb=kc.encode()+eol
 emitted,pE,sW,line_start_escapes=hR(payload,
  line_size,j1,container_mode)
 lines=[emitted[i:i+line_size]for i in range(0,len(emitted),line_size)]
 o2=len(lines)
 rv=container_mode in("no_header_footer","header_footer_excluded")
 mj=b""if rv else ki
 mk=b""if rv else kb;body=b"".join(line+eol for line in lines)
 text=mj+body+mk
 split={"header":0 if rv else 8*len(kj),"header_crlf":0 if
  rv else 8*len(eol),"unescaped_bytes":8*pE,
  "escape_introducers":8*(sW-line_start_escapes),"escaped_bytes":8*(
  sW-line_start_escapes),"line_start_escapes":16*line_start_escapes,
  "encoded_line_crlfs":8*len(eol)*o2,"footer":0 if rv else 8
  *len(kc),"footer_crlf":0 if rv else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iT=data_bits;kh=total-iT;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rv:
   if not raw.startswith(ki):
    ok=False
   if f"size={data_bytes}"not in kj:
    ok=False
   raw=raw[len(ki):]
   if not raw.endswith(kb):
    ok=False
   if f"crc32={crc32:08x}"not in kc:
    ok=False
   raw=raw[:len(raw)-len(kb)]if kb else raw
  if container_mode=="escapes_excluded":
   parts=[];pos=0;pg=len(emitted)
   while pg>0:
    take=min(line_size,pg);parts.append(raw[pos:pos+take]);pos+=take
    if raw[pos:pos+len(eol)]!=eol:
     ok=False
    pos+=len(eol);pg-=take
   if pos!=len(raw):
    ok=False
   ir=b"".join(parts)
  elif not eol:
   ir=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=o2:
    ok=False
   ir=b"".join(rows)
  if ir!=emitted:
   ok=False
  iS=cl(ir,container_mode)
  if iS is None:
   ok=False;iS=b""
  if iS!=payload:
   ok=False
  if binascii.crc32(iS)&0xFFFFFFFF!=crc32:
   ok=False
  fork=iS
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f8=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f8-wlit*(t+1)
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
 elements=[];element_bases=[];lU=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lU+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lU))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kh/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kh\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 o7=((0,n,"yenc",data_mode,n,8*len(ki),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kj,member_name,line_size,j1,line_size,
  data_bytes,o2,len(ki),len(emitted),sW,byte_pad,len
  (text),pE,o2,len(emitted),len(kb),len(
  kb),len(text),line_size,data_mode,len(ki),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"=ybegin"),tuple(str(
  line_size).encode()),tuple(kj.encode()),tuple(kc.
  encode()),tuple(b"=yend"))
 fields=(("header",len(ki)),("data_bytes",data_bytes),("lines",
  o2),("emitted_bytes",len(emitted)),("escape_count",sW),(
  "text_bytes",len(text)))
 return{"total":total,"header":kh,"preamble":kh,
  "payload":iT,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  o7,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*sW,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,
  "archive_blocks":2,"fixed":kh,"covering_counts":Counter(seq),
  "covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+sW,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+sW,"archive_pad_bytes":sW,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(o2,len(emitted),sW,
  line_start_escapes),"trailer_hex":(tuple(kb),tuple(member_name
  .encode())),"magic":("=ybegin",),"namesize":len(member_name),"mode":
  line_size,"header_name_padded":len(ki),"trailer_padded":0,
  "member_name":member_name,"end_magic":(0,len(member_name),0),"fields":
  fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":
  total if ok else 0,"trailing":0,"header_block":len(ki),
  "main_block":len(ki),"file_block":len(ki),"crc32":
  crc32,"archive_block_bytes":len(ki)+len(kb),
  "dir_offset":len(ki),"dir_length":o2,"offsets":(len(
  ki),),"header_bytes":ki,"yenc_text":text,"yenc_data":
  payload,"yenc_emitted":emitted,"yenc_crc32":crc32}
pX=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789+/")
pY=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789-_")
def fv(payload,alphabet_mode,iR,container_mode):
 alphabet=pY if alphabet_mode=="urlsafe"else pX;chars=[]
 for i in range(0,len(payload),3):
  group=payload[i:i+3];value=int.from_bytes(group.ljust(3,b"\x00"),"big")
  take=len(group)+1
  for shift in(18,12,6,0)[:take]:
   chars.append(alphabet[(value>>shift)&63])
 lV=len(chars);m6=(-lV)%4
 if iR=="none"or container_mode=="padding_excluded":
  o4=0
 else:
  o4=m6
 sS=("".join(chars)+"="*o4).encode()
 return sS,lV,o4
def bR(sS,alphabet_mode):
 alphabet=pY if alphabet_mode=="urlsafe"else pX
 try:
  text=sS.decode("ascii")
 except Exception:
  return None
 r6=text.rstrip("=");o4=len(text)-len(r6)
 if o4>2 or"="in r6:
  return None
 if o4 and len(text)%4:
  return None
 if len(r6)%4==1:
  return None
 if any(c not in alphabet for c in r6):
  return None
 padded=r6+"="*((-len(r6))%4);out=bytearray()
 for i in range(0,len(padded),4):
  group=padded[i:i+4];value=0
  for c in group:
   value=(value<<6)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(3,"big");take=3-group.count("=");out+=raw[:take]
 return bytes(out)
def jG(seq,line_size=64,alphabet_mode="primary",iR=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hH(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nT(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pw=(data_bits+7)//8;data_bytes=dict_bytes+pw
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pw*8-data_bits)).to_bytes(pw,"big")if pw else b""
  else:
   sym=bytes(pw)
  payload=dictionary+sym;byte_pad=pw*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kj=(f"-----begin {member_name}-----")
  kc=(f"-----end {member_name}-----")
 else:
  kj=(f"-----BEGIN {member_name}-----")
  kc=(f"-----END {member_name}-----")
 ki=kj.encode()+eol;kb=kc.encode()+eol
 sS,lV,o4=fv(payload,alphabet_mode,
  iR,container_mode)
 if line_size:
  lines=[sS[i:i+line_size]for i in range(0,len(sS),line_size)]
 else:
  lines=[sS]if sS else[]
 o2=len(lines)
 rv=container_mode in("no_header_footer","header_footer_excluded")
 mj=b""if rv else ki
 mk=b""if rv else kb;body=b"".join(line+eol for line in lines)
 text=mj+body+mk
 split={"header":0 if rv else 8*len(kj),"header_crlf":0 if
  rv else 8*len(eol),"encoded_data_chars":8*lV,
  "padding_chars":8*o4,"encoded_line_crlfs":8*len(eol)*o2,
  "footer":0 if rv else 8*len(kc),"footer_crlf":0 if
  rv else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iT=data_bits;kh=total-iT;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rv:
   if not raw.startswith(ki):
    ok=False
   raw=raw[len(ki):]
   if not raw.endswith(kb):
    ok=False
   raw=raw[:len(raw)-len(kb)]if kb else raw
  if not eol:
   it=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=o2:
    ok=False
   it=b"".join(rows)
  if it!=sS:
   ok=False
  iS=bR(it,alphabet_mode)
  if iS is None:
   ok=False;iS=b""
  if iS!=payload:
   ok=False
  if len(iS)!=data_bytes:
   ok=False
  fork=iS
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f8=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f8-wlit*(t+1)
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
 elements=[];element_bases=[];lU=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lU+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lU))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kh/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kh\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 o7=((0,n,"base64",data_mode,n,8*len(ki),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kj,member_name,line_size,alphabet_mode,line_size,
  data_bytes,o2,len(ki),len(sS),o4,byte_pad,
  len(text),lV,o2,len(sS),len(kb),len(
  kb),len(text),line_size,data_mode,len(ki),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kj.encode()),tuple(kc.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ki)),("data_bytes",data_bytes),("lines",
  o2),("encoded_chars",len(sS)),("padding_count",o4),(
  "text_bytes",len(text)))
 return{"total":total,"header":kh,"preamble":kh,
  "payload":iT,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  o7,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o4,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kh,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o4,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o4,"archive_pad_bytes":o4,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(o2,len(sS),o4,lV)
  ,"trailer_hex":(tuple(kb),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ki),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ki),"main_block":len
  (ki),"file_block":len(ki),"archive_block_bytes":len(
  ki)+len(kb),"dir_offset":len(ki),
  "dir_length":o2,"offsets":(len(ki),),"header_bytes":
  ki,"base64_text":text,"base64_data":payload,"base64_encoded":
  sS}
pV=("ABCDEFGHIJKLMNOPQRSTUVWXYZ234567")
pT=("0123456789ABCDEFGHIJKLMNOPQRSTUV")
nB={0:0,1:2,2:4,3:5,4:7,5:8}
pU={0:0,2:6,4:4,5:3,7:1}
def fq(payload,alphabet_mode,iR,container_mode):
 alphabet=pT if alphabet_mode=="hex"else pV;chars=[]
 for i in range(0,len(payload),5):
  group=payload[i:i+5];value=int.from_bytes(group.ljust(5,b"\x00"),"big")
  take=nB[len(group)]
  for shift in(35,30,25,20,15,10,5,0)[:take]:
   chars.append(alphabet[(value>>shift)&31])
 lV=len(chars);m6=(-lV)%8
 if iR=="none"or container_mode=="padding_excluded":
  o4=0
 else:
  o4=m6
 sS=("".join(chars)+"="*o4).encode()
 return sS,lV,o4
def bN(sS,alphabet_mode):
 alphabet=pT if alphabet_mode=="hex"else pV
 try:
  text=sS.decode("ascii").upper()
 except Exception:
  return None
 r6=text.rstrip("=");o4=len(text)-len(r6)
 if"="in r6:
  return None
 rem=len(r6)%8
 if rem not in pU:
  return None
 if o4 and(len(text)%8 or o4!=pU[rem]):
  return None
 if any(c not in alphabet for c in r6):
  return None
 padded=r6+"="*((-len(r6))%8);out=bytearray()
 for i in range(0,len(padded),8):
  group=padded[i:i+8];value=0
  for c in group:
   value=(value<<5)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(5,"big");take=(8-group.count("="))*5//8;out+=raw[:take]
 return bytes(out)
def jC(seq,line_size=64,alphabet_mode="primary",iR=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hH(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nT(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pw=(data_bits+7)//8;data_bytes=dict_bytes+pw
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pw*8-data_bits)).to_bytes(pw,"big")if pw else b""
  else:
   sym=bytes(pw)
  payload=dictionary+sym;byte_pad=pw*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kj=(f"-----begin {member_name}-----")
  kc=(f"-----end {member_name}-----")
 else:
  kj=(f"-----BEGIN {member_name}-----")
  kc=(f"-----END {member_name}-----")
 ki=kj.encode()+eol;kb=kc.encode()+eol
 sS,lV,o4=fq(payload,alphabet_mode,
  iR,container_mode)
 if label_mode=="lower_encoded":
  sS=sS.lower()
 if line_size:
  lines=[sS[i:i+line_size]for i in range(0,len(sS),line_size)]
 else:
  lines=[sS]if sS else[]
 o2=len(lines)
 rv=container_mode in("no_header_footer","header_footer_excluded")
 mj=b""if rv else ki
 mk=b""if rv else kb;body=b"".join(line+eol for line in lines)
 text=mj+body+mk
 split={"header":0 if rv else 8*len(kj),"header_crlf":0 if
  rv else 8*len(eol),"encoded_data_chars":8*lV,
  "padding_chars":8*o4,"encoded_line_crlfs":8*len(eol)*o2,
  "footer":0 if rv else 8*len(kc),"footer_crlf":0 if
  rv else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iT=data_bits;kh=total-iT;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rv:
   if not raw.startswith(ki):
    ok=False
   raw=raw[len(ki):]
   if not raw.endswith(kb):
    ok=False
   raw=raw[:len(raw)-len(kb)]if kb else raw
  if not eol:
   it=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=o2:
    ok=False
   it=b"".join(rows)
  if it!=sS:
   ok=False
  iS=bN(it,alphabet_mode)
  if iS is None:
   ok=False;iS=b""
  if iS!=payload:
   ok=False
  if len(iS)!=data_bytes:
   ok=False
  fork=iS
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f8=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f8-wlit*(t+1)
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
 elements=[];element_bases=[];lU=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lU+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lU))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kh/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kh\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 o7=((0,n,"base32",data_mode,n,8*len(ki),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kj,member_name,line_size,alphabet_mode,line_size,
  data_bytes,o2,len(ki),len(sS),o4,byte_pad,
  len(text),lV,o2,len(sS),len(kb),len(
  kb),len(text),line_size,data_mode,len(ki),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kj.encode()),tuple(kc.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ki)),("data_bytes",data_bytes),("lines",
  o2),("encoded_chars",len(sS)),("padding_count",o4),(
  "text_bytes",len(text)))
 return{"total":total,"header":kh,"preamble":kh,
  "payload":iT,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  o7,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o4,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kh,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o4,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o4,"archive_pad_bytes":o4,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(o2,len(sS),o4,lV)
  ,"trailer_hex":(tuple(kb),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ki),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ki),"main_block":len
  (ki),"file_block":len(ki),"archive_block_bytes":len(
  ki)+len(kb),"dir_offset":len(ki),
  "dir_length":o2,"offsets":(len(ki),),"header_bytes":
  ki,"base32_text":text,"base32_data":payload,"base32_encoded":
  sS}
_B16="0123456789ABCDEF"
k0="0123456789abcdef"
def fp(payload,alphabet_mode,iR,container_mode):
 pairs=[_B16[b>>4]+_B16[b&15]for b in payload]
 if alphabet_mode=="lower":
  sS="".join(p.lower()for p in pairs)
 elif alphabet_mode=="space":
  sS=" ".join(pairs)
 elif alphabet_mode=="colon":
  sS=":".join(pairs)
 elif alphabet_mode=="0x":
  sS="".join("0x"+p for p in pairs)
 else:
  sS="".join(pairs)
 raw=sS.encode()
 return raw,len(raw),0
def bM(sS,alphabet_mode):
 try:
  text=sS.decode("ascii")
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
 alphabet=k0 if alphabet_mode=="lower"else _B16
 if len(text)%2:
  return None
 if any(c not in alphabet for c in text):
  return None
 return bytes(int(text[i:i+2],16)for i in range(0,len(text),2))
def jB(seq,line_size=64,alphabet_mode="primary",iR=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hH(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nT(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pw=(data_bits+7)//8;data_bytes=dict_bytes+pw
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pw*8-data_bits)).to_bytes(pw,"big")if pw else b""
  else:
   sym=bytes(pw)
  payload=dictionary+sym;byte_pad=pw*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kj=(f"-----begin {member_name}-----")
  kc=(f"-----end {member_name}-----")
 else:
  kj=(f"-----BEGIN {member_name}-----")
  kc=(f"-----END {member_name}-----")
 ki=kj.encode()+eol;kb=kc.encode()+eol
 sS,lV,o4=fp(payload,alphabet_mode,
  iR,container_mode)
 if line_size:
  lines=[sS[i:i+line_size]for i in range(0,len(sS),line_size)]
 else:
  lines=[sS]if sS else[]
 o2=len(lines)
 rv=container_mode in("no_header_footer","header_footer_excluded")
 mj=b""if rv else ki
 mk=b""if rv else kb;body=b"".join(line+eol for line in lines)
 text=mj+body+mk
 split={"header":0 if rv else 8*len(kj),"header_crlf":0 if
  rv else 8*len(eol),"encoded_data_chars":8*lV,
  "padding_chars":8*o4,"encoded_line_crlfs":8*len(eol)*o2,
  "footer":0 if rv else 8*len(kc),"footer_crlf":0 if
  rv else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iT=data_bits;kh=total-iT;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rv:
   if not raw.startswith(ki):
    ok=False
   raw=raw[len(ki):]
   if not raw.endswith(kb):
    ok=False
   raw=raw[:len(raw)-len(kb)]if kb else raw
  if not eol:
   it=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=o2:
    ok=False
   it=b"".join(rows)
  if it!=sS:
   ok=False
  iS=bM(it,alphabet_mode)
  if iS is None:
   ok=False;iS=b""
  if iS!=payload:
   ok=False
  if len(iS)!=data_bytes:
   ok=False
  fork=iS
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f8=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f8-wlit*(t+1)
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
 elements=[];element_bases=[];lU=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lU+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lU))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kh/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kh\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 o7=((0,n,"base16",data_mode,n,8*len(ki),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kj,member_name,line_size,alphabet_mode,line_size,
  data_bytes,o2,len(ki),len(sS),o4,byte_pad,
  len(text),lV,o2,len(sS),len(kb),len(
  kb),len(text),line_size,data_mode,len(ki),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kj.encode()),tuple(kc.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ki)),("data_bytes",data_bytes),("lines",
  o2),("encoded_chars",len(sS)),("padding_count",o4),(
  "text_bytes",len(text)))
 return{"total":total,"header":kh,"preamble":kh,
  "payload":iT,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  o7,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o4,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kh,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o4,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o4,"archive_pad_bytes":o4,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(o2,len(sS),o4,lV)
  ,"trailer_hex":(tuple(kb),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ki),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ki),"main_block":len
  (ki),"file_block":len(ki),"archive_block_bytes":len(
  ki)+len(kb),"dir_offset":len(ki),
  "dir_length":o2,"offsets":(len(ki),),"header_bytes":
  ki,"base16_text":text,"base16_data":payload,"base16_encoded":
  sS}
def fx(payload,alphabet_mode):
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
def fw(payload,alphabet_mode,iR,container_mode):
 groups=fx(payload,alphabet_mode)
 if alphabet_mode=="space":
  sS=b" ".join(groups)
 else:
  sS=b"".join(groups)
 return sS,len(sS),0
def bS(sS,alphabet_mode):
 try:
  text=sS.decode("ascii")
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
   if fx(raw,"primary")[0].decode()!=group:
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
def jH(seq,line_size=64,alphabet_mode="primary",iR=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hH(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nT(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pw=(data_bits+7)//8;data_bytes=dict_bytes+pw
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pw*8-data_bits)).to_bytes(pw,"big")if pw else b""
  else:
   sym=bytes(pw)
  payload=dictionary+sym;byte_pad=pw*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kj=(f"-----begin {member_name}-----")
  kc=(f"-----end {member_name}-----")
 else:
  kj=(f"-----BEGIN {member_name}-----")
  kc=(f"-----END {member_name}-----")
 if alphabet_mode=="adobe":
  kj="<~";kc="~>"
 ki=kj.encode()+eol;kb=kc.encode()+eol
 sS,lV,o4=fw(payload,alphabet_mode,
  iR,container_mode)
 if line_size:
  lines=[sS[i:i+line_size]for i in range(0,len(sS),line_size)]
 else:
  lines=[sS]if sS else[]
 o2=len(lines)
 rv=container_mode in("no_header_footer","header_footer_excluded")
 mj=b""if rv else ki
 mk=b""if rv else kb;body=b"".join(line+eol for line in lines)
 text=mj+body+mk
 split={"header":0 if rv else 8*len(kj),"header_crlf":0 if
  rv else 8*len(eol),"encoded_data_chars":8*lV,
  "padding_chars":8*o4,"encoded_line_crlfs":8*len(eol)*o2,
  "footer":0 if rv else 8*len(kc),"footer_crlf":0 if
  rv else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iT=data_bits;kh=total-iT;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rv:
   if not raw.startswith(ki):
    ok=False
   raw=raw[len(ki):]
   if not raw.endswith(kb):
    ok=False
   raw=raw[:len(raw)-len(kb)]if kb else raw
  if not eol:
   it=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=o2:
    ok=False
   it=b"".join(rows)
  if it!=sS:
   ok=False
  iS=bS(it,alphabet_mode)
  if iS is None:
   ok=False;iS=b""
  if iS!=payload:
   ok=False
  if len(iS)!=data_bytes:
   ok=False
  fork=iS
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f8=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f8-wlit*(t+1)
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
 elements=[];element_bases=[];lU=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lU+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lU))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kh/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kh\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 o7=((0,n,"base85",data_mode,n,8*len(ki),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kj,member_name,line_size,alphabet_mode,line_size,
  data_bytes,o2,len(ki),len(sS),o4,byte_pad,
  len(text),lV,o2,len(sS),len(kb),len(
  kb),len(text),line_size,data_mode,len(ki),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kj.encode()),tuple(kc.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ki)),("data_bytes",data_bytes),("lines",
  o2),("encoded_chars",len(sS)),("padding_count",o4),(
  "text_bytes",len(text)))
 return{"total":total,"header":kh,"preamble":kh,
  "payload":iT,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  o7,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o4,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kh,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o4,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o4,"archive_pad_bytes":o4,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(o2,len(sS),o4,lV)
  ,"trailer_hex":(tuple(kb),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ki),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ki),"main_block":len
  (ki),"file_block":len(ki),"archive_block_bytes":len(
  ki)+len(kb),"dir_offset":len(ki),
  "dir_length":o2,"offsets":(len(ki),),"header_bytes":
  ki,"base85_text":text,"base85_data":payload,"base85_encoded":
  sS}
pW=("123456789ABCDEFGHJKLMNPQRSTUVWXYZ""abcdefghijkmnopqrstuvwxyz")
jd=("123456789abcdefghijkmnopqrstuvwxyz"
 "ABCDEFGHJKLMNPQRSTUVWXYZ")
je=("rpshnaf39wBUDNEGHJKLM4PQRST7VWXYZ2bcde"
 "Cg65jkm8oFqi1tuvAxyz")
def dO(alphabet_mode):
 if alphabet_mode=="flickr":
  return jd
 if alphabet_mode=="ripple":
  return je
 return pW
def ft(payload,alphabet_mode,iR,container_mode):
 alpha=dO(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,58);digits.append(alpha[rem])
 kQ="".join(reversed(digits));sS=alpha[0]*zeros+kQ
 if alphabet_mode=="space":
  groups=[sS[i:i+8]for i in range(0,len(sS),8)];sS=" ".join(groups)
 raw=sS.encode()
 return raw,len(raw)-zeros,zeros
def bP(sS,alphabet_mode):
 try:
  text=sS.decode("ascii")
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
 alpha=dO(alphabet_mode)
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
def jE(seq,line_size=64,alphabet_mode="primary",iR=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hH(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nT(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pw=(data_bits+7)//8;data_bytes=dict_bytes+pw
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pw*8-data_bits)).to_bytes(pw,"big")if pw else b""
  else:
   sym=bytes(pw)
  payload=dictionary+sym;byte_pad=pw*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kj=(f"-----begin {member_name}-----")
  kc=(f"-----end {member_name}-----")
 else:
  kj=(f"-----BEGIN {member_name}-----")
  kc=(f"-----END {member_name}-----")
 ki=kj.encode()+eol;kb=kc.encode()+eol
 sS,lV,o4=ft(payload,alphabet_mode,
  iR,container_mode)
 if line_size:
  lines=[sS[i:i+line_size]for i in range(0,len(sS),line_size)]
 else:
  lines=[sS]if sS else[]
 o2=len(lines)
 rv=container_mode in("no_header_footer","header_footer_excluded")
 mj=b""if rv else ki
 mk=b""if rv else kb;body=b"".join(line+eol for line in lines)
 text=mj+body+mk
 split={"header":0 if rv else 8*len(kj),"header_crlf":0 if
  rv else 8*len(eol),"encoded_data_chars":8*lV,
  "padding_chars":8*o4,"encoded_line_crlfs":8*len(eol)*o2,
  "footer":0 if rv else 8*len(kc),"footer_crlf":0 if
  rv else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iT=data_bits;kh=total-iT;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rv:
   if not raw.startswith(ki):
    ok=False
   raw=raw[len(ki):]
   if not raw.endswith(kb):
    ok=False
   raw=raw[:len(raw)-len(kb)]if kb else raw
  if not eol:
   it=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=o2:
    ok=False
   it=b"".join(rows)
  if it!=sS:
   ok=False
  iS=bP(it,alphabet_mode)
  if iS is None:
   ok=False;iS=b""
  if iS!=payload:
   ok=False
  if len(iS)!=data_bytes:
   ok=False
  fork=iS
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f8=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f8-wlit*(t+1)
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
 elements=[];element_bases=[];lU=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lU+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lU))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kh/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kh\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 o7=((0,n,"base58",data_mode,n,8*len(ki),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kj,member_name,line_size,alphabet_mode,line_size,
  data_bytes,o2,len(ki),len(sS),o4,byte_pad,
  len(text),lV,o2,len(sS),len(kb),len(
  kb),len(text),line_size,data_mode,len(ki),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kj.encode()),tuple(kc.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ki)),("data_bytes",data_bytes),("lines",
  o2),("encoded_chars",len(sS)),("padding_count",o4),(
  "text_bytes",len(text)))
 return{"total":total,"header":kh,"preamble":kh,
  "payload":iT,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  o7,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o4,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kh,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o4,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o4,"archive_pad_bytes":o4,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(o2,len(sS),o4,lV)
  ,"trailer_hex":(tuple(kb),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ki),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ki),"main_block":len
  (ki),"file_block":len(ki),"archive_block_bytes":len(
  ki)+len(kb),"dir_offset":len(ki),
  "dir_length":o2,"offsets":(len(ki),),"header_bytes":
  ki,"base58_text":text,"base58_data":payload,"base58_encoded":
  sS}
hn=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz")
k3=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789")
k2=("abcdefghijklmnopqrstuvwxyz"
 "ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789")
def dP(alphabet_mode):
 if alphabet_mode=="upper":
  return k3
 if alphabet_mode=="lower":
  return k2
 return hn
def fu(payload,alphabet_mode,iR,container_mode):
 alpha=dP(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,62);digits.append(alpha[rem])
 kQ="".join(reversed(digits));sS=alpha[0]*zeros+kQ
 if alphabet_mode=="space":
  groups=[sS[i:i+8]for i in range(0,len(sS),8)];sS=" ".join(groups)
 raw=sS.encode()
 return raw,len(raw)-zeros,zeros
def bQ(sS,alphabet_mode):
 try:
  text=sS.decode("ascii")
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
 alpha=dP(alphabet_mode)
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
def jF(seq,line_size=64,alphabet_mode="primary",iR=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hH(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nT(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pw=(data_bits+7)//8;data_bytes=dict_bytes+pw
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pw*8-data_bits)).to_bytes(pw,"big")if pw else b""
  else:
   sym=bytes(pw)
  payload=dictionary+sym;byte_pad=pw*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kj=(f"-----begin {member_name}-----")
  kc=(f"-----end {member_name}-----")
 else:
  kj=(f"-----BEGIN {member_name}-----")
  kc=(f"-----END {member_name}-----")
 ki=kj.encode()+eol;kb=kc.encode()+eol
 sS,lV,o4=fu(payload,alphabet_mode,
  iR,container_mode)
 if line_size:
  lines=[sS[i:i+line_size]for i in range(0,len(sS),line_size)]
 else:
  lines=[sS]if sS else[]
 o2=len(lines)
 rv=container_mode in("no_header_footer","header_footer_excluded")
 mj=b""if rv else ki
 mk=b""if rv else kb;body=b"".join(line+eol for line in lines)
 text=mj+body+mk
 split={"header":0 if rv else 8*len(kj),"header_crlf":0 if
  rv else 8*len(eol),"encoded_data_chars":8*lV,
  "padding_chars":8*o4,"encoded_line_crlfs":8*len(eol)*o2,
  "footer":0 if rv else 8*len(kc),"footer_crlf":0 if
  rv else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iT=data_bits;kh=total-iT;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rv:
   if not raw.startswith(ki):
    ok=False
   raw=raw[len(ki):]
   if not raw.endswith(kb):
    ok=False
   raw=raw[:len(raw)-len(kb)]if kb else raw
  if not eol:
   it=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=o2:
    ok=False
   it=b"".join(rows)
  if it!=sS:
   ok=False
  iS=bQ(it,alphabet_mode)
  if iS is None:
   ok=False;iS=b""
  if iS!=payload:
   ok=False
  if len(iS)!=data_bytes:
   ok=False
  fork=iS
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f8=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f8-wlit*(t+1)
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
 elements=[];element_bases=[];lU=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lU+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lU))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kh/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kh\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 o7=((0,n,"base62",data_mode,n,8*len(ki),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kj,member_name,line_size,alphabet_mode,line_size,
  data_bytes,o2,len(ki),len(sS),o4,byte_pad,
  len(text),lV,o2,len(sS),len(kb),len(
  kb),len(text),line_size,data_mode,len(ki),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kj.encode()),tuple(kc.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ki)),("data_bytes",data_bytes),("lines",
  o2),("encoded_chars",len(sS)),("padding_count",o4),(
  "text_bytes",len(text)))
 return{"total":total,"header":kh,"preamble":kh,
  "payload":iT,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  o7,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o4,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kh,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o4,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o4,"archive_pad_bytes":o4,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(o2,len(sS),o4,lV)
  ,"trailer_hex":(tuple(kb),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ki),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ki),"main_block":len
  (ki),"file_block":len(ki),"archive_block_bytes":len(
  ki)+len(kb),"dir_offset":len(ki),
  "dir_length":o2,"offsets":(len(ki),),"header_bytes":
  ki,"base62_text":text,"base62_data":payload,"base62_encoded":
  sS}
k1=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"" $%*+-./:")
def fr(payload,alphabet_mode,iR,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 chars=[];i=0
 while i+1<len(data):
  value=data[i]*256+data[i+1];digits=[value%45,(value//45)%45,value//2025]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(k1[d]for d in digits);i+=2
 mm=len(chars);i1=0
 if i<len(data):
  digits=[data[i]%45,data[i]//45]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(k1[d]for d in digits);i1=2
 sS="".join(chars)
 if alphabet_mode=="space":
  groups=[sS[j:j+8]for j in range(0,len(sS),8)];sS=" ".join(groups)
  if groups:
   mm+=len(groups)-1
 raw=sS.encode()
 return raw,mm,i1
def bO(sS,alphabet_mode):
 try:
  text=sS.decode("ascii")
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
 if any(c not in k1 for c in text):
  return None
 if len(text)%3==1:
  return None
 idx=[k1.index(c)for c in text];raw=bytearray()
 qU=len(idx)-(2 if len(idx)%3==2 else 0)
 for j in range(0,qU,3):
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
def jD(seq,line_size=64,alphabet_mode="primary",iR=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hH(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nT(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pw=(data_bits+7)//8;data_bytes=dict_bytes+pw
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pw*8-data_bits)).to_bytes(pw,"big")if pw else b""
  else:
   sym=bytes(pw)
  payload=dictionary+sym;byte_pad=pw*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kj=(f"-----begin {member_name}-----")
  kc=(f"-----end {member_name}-----")
 else:
  kj=(f"-----BEGIN {member_name}-----")
  kc=(f"-----END {member_name}-----")
 ki=kj.encode()+eol;kb=kc.encode()+eol
 sS,lV,o4=fr(payload,alphabet_mode,
  iR,container_mode)
 if line_size:
  lines=[sS[i:i+line_size]for i in range(0,len(sS),line_size)]
 else:
  lines=[sS]if sS else[]
 o2=len(lines)
 rv=container_mode in("no_header_footer","header_footer_excluded")
 mj=b""if rv else ki
 mk=b""if rv else kb;body=b"".join(line+eol for line in lines)
 text=mj+body+mk
 split={"header":0 if rv else 8*len(kj),"header_crlf":0 if
  rv else 8*len(eol),"full_pair_chars":8*lV,
  "final_single_byte_chars":8*o4,"encoded_line_crlfs":8*len(eol)*
  o2,"footer":0 if rv else 8*len(kc),"footer_crlf":
  0 if rv else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iT=data_bits;kh=total-iT;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rv:
   if not raw.startswith(ki):
    ok=False
   raw=raw[len(ki):]
   if not raw.endswith(kb):
    ok=False
   raw=raw[:len(raw)-len(kb)]if kb else raw
  if not eol:
   it=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=o2:
    ok=False
   it=b"".join(rows)
  if it!=sS:
   ok=False
  iS=bO(it,alphabet_mode)
  if iS is None:
   ok=False;iS=b""
  if iS!=payload:
   ok=False
  if len(iS)!=data_bytes:
   ok=False
  fork=iS
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f8=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f8-wlit*(t+1)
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
 elements=[];element_bases=[];lU=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lU+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lU))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kh/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kh\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 o7=((0,n,"base45",data_mode,n,8*len(ki),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kj,member_name,line_size,alphabet_mode,line_size,
  data_bytes,o2,len(ki),len(sS),o4,byte_pad,
  len(text),lV,o2,sS.count(b" "),len(kb),len
  (kb),len(text),line_size,data_mode,len(ki),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kj.encode()),tuple(kc.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ki)),("data_bytes",data_bytes),("lines",
  o2),("encoded_chars",len(sS)),("final_single_byte_chars",
  o4),("space_chars",sS.count(b" ")),("text_bytes",len(text))
  )
 return{"total":total,"header":kh,"preamble":kh,
  "payload":iT,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  o7,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o4,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kh,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o4,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o4,"archive_pad_bytes":o4,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(o2,len(sS),o4,lV)
  ,"trailer_hex":(tuple(kb),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ki),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ki),"main_block":len
  (ki),"file_block":len(ki),"archive_block_bytes":len(
  ki)+len(kb),"dir_offset":len(ki),
  "dir_length":o2,"offsets":(len(ki),),"header_bytes":
  ki,"base45_text":text,"space_chars":sS.count(b" "),
  "base45_data":payload,"base45_encoded":sS}
k7=("0123456789abcdefghijklmnopqrstu"
 "vwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ"".-:+=^!/*?&<>()[]{}@%$#")
def jv(payload,alphabet_mode,iR,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 o4=(-len(data))%4;padded=data+bytes(o4);chars=[]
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
  chars.extend(k7[d]for d in digits)
 sS="".join(chars)
 if alphabet_mode=="space":
  groups=[sS[j:j+8]for j in range(0,len(sS),8)];sS=" ".join(groups)
 raw=sS.encode()
 return raw,len(raw),o4
def cC(sS,alphabet_mode):
 try:
  text=sS.decode("ascii")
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
 if any(c not in k7 for c in text):
  return None
 if len(text)%5!=0:
  return None
 idx=[k7.index(c)for c in text];raw=bytearray()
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
def sm(seq,line_size=64,alphabet_mode="primary",iR=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hH(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nT(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pw=(data_bits+7)//8;data_bytes=dict_bytes+pw
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pw*8-data_bits)).to_bytes(pw,"big")if pw else b""
  else:
   sym=bytes(pw)
  payload=dictionary+sym;byte_pad=pw*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kj=(f"-----begin {member_name}-----")
  kc=(f"-----end {member_name}-----")
 else:
  kj=(f"-----BEGIN {member_name}-----")
  kc=(f"-----END {member_name}-----")
 ki=kj.encode()+eol;kb=kc.encode()+eol
 sS,lV,o4=jv(payload,alphabet_mode,
  iR,container_mode)
 if line_size:
  lines=[sS[i:i+line_size]for i in range(0,len(sS),line_size)]
 else:
  lines=[sS]if sS else[]
 o2=len(lines)
 rv=container_mode in("no_header_footer","header_footer_excluded")
 mj=b""if rv else ki
 mk=b""if rv else kb;body=b"".join(line+eol for line in lines)
 text=mj+body+mk
 split={"header":0 if rv else 8*len(kj),"header_crlf":0 if
  rv else 8*len(eol),"encoded_chars":8*lV,
  "encoded_line_crlfs":8*len(eol)*o2,"footer":0 if rv else 8
  *len(kc),"footer_crlf":0 if rv else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iT=data_bits;kh=total-iT;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rv:
   if not raw.startswith(ki):
    ok=False
   raw=raw[len(ki):]
   if not raw.endswith(kb):
    ok=False
   raw=raw[:len(raw)-len(kb)]if kb else raw
  if not eol:
   it=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=o2:
    ok=False
   it=b"".join(rows)
  if it!=sS:
   ok=False
  iS=cC(it,alphabet_mode)
  if iS is None:
   ok=False;iS=b""
  l6=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iS)<l6:
   ok=False
  if any(iS[l6:]):
   ok=False
  iS=iS[:l6]
  if alphabet_mode=="check":
   if len(iS)<4:
    ok=False;iS=b""
   else:
    body,chk=(iS[:-4],iS[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iS=body
  if iS!=payload:
   ok=False
  if len(iS)!=data_bytes:
   ok=False
  fork=iS
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f8=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f8-wlit*(t+1)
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
 elements=[];element_bases=[];lU=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lU+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lU))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kh/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kh\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 o7=((0,n,"z85",data_mode,n,8*len(ki),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kj,member_name,line_size,alphabet_mode,line_size,
  data_bytes,o2,len(ki),len(sS),o4,byte_pad,
  len(text),lV,o2,sS.count(b" "),len(kb),len
  (kb),len(text),line_size,data_mode,len(ki),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kj.encode()),tuple(kc.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ki)),("data_bytes",data_bytes),("lines",
  o2),("encoded_chars",len(sS)),("zero_pad_bytes",o4),
  ("space_chars",sS.count(b" ")),("text_bytes",len(text)))
 return{"total":total,"header":kh,"preamble":kh,
  "payload":iT,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  o7,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o4,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kh,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o4,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o4,"archive_pad_bytes":o4,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(o2,len(sS),o4,lV)
  ,"trailer_hex":(tuple(kb),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ki),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ki),"main_block":len
  (ki),"file_block":len(ki),"archive_block_bytes":len(
  ki)+len(kb),"dir_offset":len(ki),
  "dir_length":o2,"offsets":(len(ki),),"header_bytes":
  ki,"z85_text":text,"space_chars":sS.count(b" "),
  "z85_data":payload,"z85_encoded":sS}
ge=("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789!#$%&()*+,./:;<=>?""@[]^_`{|}~\"")
def gh(mode):
 if mode=="rev_alpha":
  return ge[::-1]
 return ge
def cL(data,mode):
 alpha=gh(mode);b=0;n=0;c13=0;c14=0;pairs=0;chars=[]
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
def fy(payload,alphabet_mode,iR,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 sS,stats=cL(data,alphabet_mode)
 if alphabet_mode=="space":
  groups=[sS[j:j+8]for j in range(0,len(sS),8)];sS=" ".join(groups)
 raw=sS.encode()
 return raw,len(raw),stats
def bT(sS,alphabet_mode):
 try:
  text=sS.decode("ascii")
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
 alpha=gh(alphabet_mode)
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
 back=bytes(raw);again,_stats=cL(back,alphabet_mode)
 if again!=text:
  return None
 return back
def jI(seq,line_size=64,alphabet_mode="primary",iR=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hH(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nT(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pw=(data_bits+7)//8;data_bytes=dict_bytes+pw
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pw*8-data_bits)).to_bytes(pw,"big")if pw else b""
  else:
   sym=bytes(pw)
  payload=dictionary+sym;byte_pad=pw*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kj=(f"-----begin {member_name}-----")
  kc=(f"-----end {member_name}-----")
 else:
  kj=(f"-----BEGIN {member_name}-----")
  kc=(f"-----END {member_name}-----")
 ki=kj.encode()+eol;kb=kc.encode()+eol
 sS,lV,stats=fy(payload,alphabet_mode,
  iR,container_mode)
 (sB,sC,pair_count,final_n,final_b,o4)=stats
 if line_size:
  lines=[sS[i:i+line_size]for i in range(0,len(sS),line_size)]
 else:
  lines=[sS]if sS else[]
 o2=len(lines)
 rv=container_mode in("no_header_footer","header_footer_excluded")
 mj=b""if rv else ki
 mk=b""if rv else kb;body=b"".join(line+eol for line in lines)
 text=mj+body+mk
 split={"header":0 if rv else 8*len(kj),"header_crlf":0 if
  rv else 8*len(eol),"encoded_chars":8*lV,
  "encoded_line_crlfs":8*len(eol)*o2,"footer":0 if rv else 8
  *len(kc),"footer_crlf":0 if rv else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iT=data_bits;kh=total-iT;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rv:
   if not raw.startswith(ki):
    ok=False
   raw=raw[len(ki):]
   if not raw.endswith(kb):
    ok=False
   raw=raw[:len(raw)-len(kb)]if kb else raw
  if not eol:
   it=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=o2:
    ok=False
   it=b"".join(rows)
  if it!=sS:
   ok=False
  iS=bT(it,alphabet_mode)
  if iS is None:
   ok=False;iS=b""
  l6=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iS)!=l6:
   ok=False
  if alphabet_mode=="check":
   if len(iS)<4:
    ok=False;iS=b""
   else:
    body,chk=(iS[:-4],iS[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iS=body
  if iS!=payload:
   ok=False
  if len(iS)!=data_bytes:
   ok=False
  fork=iS
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f8=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f8-wlit*(t+1)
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
 elements=[];element_bases=[];lU=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lU+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lU))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kh/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kh\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 o7=((0,n,"base91",data_mode,n,8*len(ki),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kj,member_name,line_size,alphabet_mode,line_size,
  data_bytes,o2,len(ki),len(sS),o4,byte_pad,
  len(text),lV,o2,sS.count(b" "),len(kb),len
  (kb),len(text),line_size,data_mode,len(ki),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kj.encode()),tuple(kc.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ki)),("data_bytes",data_bytes),("lines",
  o2),("encoded_chars",len(sS)),("final_flush_chars",
  o4),("space_chars",sS.count(b" ")),("text_bytes",len(text))
  ,("chunk13_count",sB),("chunk14_count",sC),("pair_count",
  pair_count),("final_n",final_n),("final_b",final_b))
 return{"total":total,"header":kh,"preamble":kh,
  "payload":iT,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  o7,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o4,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kh,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o4,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o4,"archive_pad_bytes":o4,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(o2,len(sS),o4,lV)
  ,"trailer_hex":(tuple(kb),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ki),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ki),"main_block":len
  (ki),"file_block":len(ki),"archive_block_bytes":len(
  ki)+len(kb),"dir_offset":len(ki),
  "dir_length":o2,"offsets":(len(ki),),"header_bytes":
  ki,"base91_text":text,"space_chars":sS.count(b" "),
  "base91_data":payload,"base91_encoded":sS}
def jq(data,i,cur,limit,mode):
 b=data[i]
 if b in(32,9):
  if mode=="escape_ws"or i==len(data)-1:
   return 3
  nxt=jq(data,i+1,cur+1,limit,mode)
  return 3 if cur+1+nxt>limit else 1
 if(33<=b<=60 or 62<=b<=126)and not(mode=="escape_dot_dash"and b in(46,45
  )):
  return 1
 return 3
def nH(data,i,cur,limit,mode):
 b=data[i];ln=jq(data,i,cur,limit,mode)
 if ln==1:
  kind="litws"if b in(32,9)else"literal"
  return bytes([b]),kind
 fmt="=%02x"if mode=="lower_hex"else"=%02X";kind="escws"if b in(32,9)else"escaped"
 return(fmt%b).encode(),kind
def fH(data,mode,line_size,eol):
 limit=line_size-1 if line_size else 10**9;lines=[];cur=bytearray()
 counts={"literal":0,"escaped":0,"litws":0,"escws":0}
 for i in range(len(data)):
  while True:
   tok,kind=nH(data,i,len(cur),limit,mode)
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
def lu(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return fH(data,alphabet_mode,line_size,eol)
def eF(body,mode,line_size,eol,oF):
 if not body:
  return b""if not oF else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(oF):
   return None
  qy=[]
  for j,row in enumerate(rows):
   if line_size and len(row)>line_size:
    return None
   if j<len(rows)-1:
    if not row.endswith(b"="):
     return None
    sG=row[:-1]
   else:
    sG=row
   if sG[-1:]in(b" ",b"\t"):
    return None
   qy.append(sG)
 else:
  qy=[];pos=0
  for j,ln in enumerate(oF):
   sG=body[pos:pos+ln]
   if len(sG)!=ln:
    return None
   pos+=ln
   if j<len(oF)-1:
    if body[pos:pos+1]!=b"=":
     return None
    pos+=1
   if sG[-1:]in(b" ",b"\t"):
    return None
   qy.append(sG)
  if pos!=len(body):
   return None
 if[len(c)for c in qy]!=oF:
  return None
 text=b"".join(qy)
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
 back=bytes(out);again,_c,_s,_l=fH(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def tA(seq,line_size=76,alphabet_mode="primary",iR=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hH(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nT(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pw=(data_bits+7)//8;data_bytes=dict_bytes+pw
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pw*8-data_bits)).to_bytes(pw,"big")if pw else b""
  else:
   sym=bytes(pw)
  payload=dictionary+sym;byte_pad=pw*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kj=(f"-----begin {member_name}-----")
  kc=(f"-----end {member_name}-----")
 else:
  kj=(f"-----BEGIN {member_name}-----")
  kc=(f"-----END {member_name}-----")
 ki=kj.encode()+eol;kb=kc.encode()+eol
 sS,lV,stats,lines=lu(payload,alphabet_mode,
  line_size,eol)
 (oH,oj,kq,j2,o4,ld,
  max_line_len,mean_line_len)=stats
 o2=len(lines)
 rv=container_mode in("no_header_footer","header_footer_excluded")
 mj=b""if rv else ki
 mk=b""if rv else kb;body=sS+(eol if lines else b"")
 text=mj+body+mk
 split={"header":0 if rv else 8*len(kj),"header_crlf":0 if
  rv else 8*len(eol),"literal_chars":8*oH,"escaped_triplets"
  :24*oj,"literal_space_tab":8*kq,"escaped_space_tab":24*
  j2,"soft_breaks":8*o4,"soft_break_crlfs":8*len(eol)*
  o4,"final_crlf":8*len(eol)if lines else 0,"footer":0 if rv
  else 8*len(kc),"footer_crlf":0 if rv else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iT=data_bits;kh=total-iT;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rv:
   if not raw.startswith(ki):
    ok=False
   raw=raw[len(ki):]
   if not raw.endswith(kb):
    ok=False
   raw=raw[:len(raw)-len(kb)]if kb else raw
  it=raw
  if it!=body:
   ok=False
  iS=eF(it,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if iS is None:
   ok=False;iS=b""
  l6=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iS)!=l6:
   ok=False
  if alphabet_mode=="check":
   if len(iS)<4:
    ok=False;iS=b""
   else:
    body,chk=(iS[:-4],iS[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iS=body
  if iS!=payload:
   ok=False
  if len(iS)!=data_bytes:
   ok=False
  fork=iS
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f8=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f8-wlit*(t+1)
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
 elements=[];element_bases=[];lU=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lU+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lU))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kh/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kh\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 o7=((0,n,"qp",data_mode,n,8*len(ki),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kj,member_name,line_size,alphabet_mode,line_size,
  data_bytes,o2,len(ki),lV,o4,byte_pad,len
  (text),lV,o2,kq,len(kb),len(
  kb),len(text),line_size,data_mode,len(ki),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kj.encode()),tuple(kc.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ki)),("data_bytes",data_bytes),("lines",
  o2),("encoded_chars",lV),("soft_breaks",o4),(
  "literal_space_tab",kq),("text_bytes",len(text)),(
  "literal_count",oH),("escaped_count",oj),(
  "escaped_space_tab",j2),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":kh,"preamble":kh,
  "payload":iT,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  o7,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o4,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kh,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o4,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o4,"archive_pad_bytes":o4,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(o2,lV,o4,lV),
  "trailer_hex":(tuple(kb),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ki),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ki),"main_block":len
  (ki),"file_block":len(ki),"archive_block_bytes":len(
  ki)+len(kb),"dir_offset":len(ki),
  "dir_length":o2,"offsets":(len(ki),),"header_bytes":
  ki,"qp_text":text,"space_chars":kq,"qp_data":payload,
  "qp_encoded":sS}
k5=set(b"ABCDEFGHIJKLMNOPQRSTUVWXYZ"b"abcdefghijklmnopqrstuvwxyz"
 b"0123456789-._~")
pZ=set(b"!$&'()*+,;=")
def hC(byte,mode):
 if mode=="escape_tilde"and byte==126:
  return False
 if byte in k5:
  return True
 if mode=="subdelims"and byte in pZ:
  return True
 if mode=="path"and byte in(47,58):
  return True
 return False
def lt(byte,mode):
 if mode=="form_plus"and byte==32:
  return b"+","plus"
 if hC(byte,mode):
  return bytes([byte]),"literal"
 fmt="%%%02x"if mode=="lower_hex"else"%%%02X"
 return(fmt%byte).encode(),"escaped"
def eE(data,mode,line_size,eol):
 lines=[];cur=bytearray();counts={"literal":0,"escaped":0,"space":0,"plus":0}
 for byte in data:
  tok,kind=lt(byte,mode)
  if line_size and cur and len(cur)+len(tok)>line_size:
   lines.append(bytes(cur));cur=bytearray()
  cur+=tok;counts[kind]+=1
  if kind=="plus":
   counts["literal"]+=1
  if byte==32:
   counts["space"]+=1
 if cur:
  lines.append(bytes(cur))
 o4=len(lines)-1 if lines else 0;body=eol.join(lines)
 encoded_chars=sum(len(r)for r in lines);phys=[len(r)for r in lines]
 stats=(counts["literal"],counts["escaped"],counts["space"],counts["plus"
  ],o4,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def jp(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return eE(data,alphabet_mode,line_size,eol)
def dW(body,mode,line_size,eol,oF):
 if not body:
  return b""if not oF else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(oF):
   return None
  qy=rows
 else:
  qy=[];pos=0
  for ln in oF:
   sG=body[pos:pos+ln]
   if len(sG)!=ln:
    return None
   pos+=ln;qy.append(sG)
  if pos!=len(body):
   return None
 if[len(c)for c in qy]!=oF:
  return None
 for row in qy:
  if line_size and len(row)>line_size:
   return None
  if row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qy)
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
  elif hC(c,mode):
   out.append(c);i+=1
  else:
   return None
 back=bytes(out);again,_c,_s,_l=eE(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def rH(seq,line_size=64,alphabet_mode="primary",iR=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hH(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nT(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pw=(data_bits+7)//8;data_bytes=dict_bytes+pw
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pw*8-data_bits)).to_bytes(pw,"big")if pw else b""
  else:
   sym=bytes(pw)
  payload=dictionary+sym;byte_pad=pw*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kj=(f"-----begin {member_name}-----")
  kc=(f"-----end {member_name}-----")
 else:
  kj=(f"-----BEGIN {member_name}-----")
  kc=(f"-----END {member_name}-----")
 ki=kj.encode()+eol;kb=kc.encode()+eol
 sS,lV,stats,lines=jp(payload,alphabet_mode,
  line_size,eol)
 (oH,oj,kq,j2,o4,ld,
  max_line_len,mean_line_len)=stats
 o2=len(lines)
 rv=container_mode in("no_header_footer","header_footer_excluded")
 mj=b""if rv else ki
 mk=b""if rv else kb;body=sS+(eol if lines else b"")
 text=mj+body+mk
 split={"header":0 if rv else 8*len(kj),"header_crlf":0 if
  rv else 8*len(eol),"literal_chars":8*oH,"percent_triplets"
  :24*oj,"line_crlfs":8*len(eol)*o4,"final_crlf":8*len(eol)
  if lines else 0,"footer":0 if rv else 8*len(kc),
  "footer_crlf":0 if rv else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iT=data_bits;kh=total-iT;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rv:
   if not raw.startswith(ki):
    ok=False
   raw=raw[len(ki):]
   if not raw.endswith(kb):
    ok=False
   raw=raw[:len(raw)-len(kb)]if kb else raw
  it=raw
  if it!=body:
   ok=False
  iS=dW(it,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if iS is None:
   ok=False;iS=b""
  l6=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iS)!=l6:
   ok=False
  if alphabet_mode=="check":
   if len(iS)<4:
    ok=False;iS=b""
   else:
    body,chk=(iS[:-4],iS[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iS=body
  if iS!=payload:
   ok=False
  if len(iS)!=data_bytes:
   ok=False
  fork=iS
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f8=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f8-wlit*(t+1)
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
 elements=[];element_bases=[];lU=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lU+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lU))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kh/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kh\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 o7=((0,n,"pct",data_mode,n,8*len(ki),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kj,member_name,line_size,alphabet_mode,line_size,
  data_bytes,o2,len(ki),lV,o4,byte_pad,len
  (text),lV,o2,kq,len(kb),len(
  kb),len(text),line_size,data_mode,len(ki),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kj.encode()),tuple(kc.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ki)),("data_bytes",data_bytes),("lines",
  o2),("encoded_chars",lV),("line_breaks",o4),(
  "space_count",kq),("text_bytes",len(text)),("literal_count",
  oH),("escaped_count",oj),("plus_count",j2),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len))
 return{"total":total,"header":kh,"preamble":kh,
  "payload":iT,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  o7,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o4,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kh,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o4,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o4,"archive_pad_bytes":o4,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(o2,lV,o4,lV),
  "trailer_hex":(tuple(kb),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ki),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ki),"main_block":len
  (ki),"file_block":len(ki),"archive_block_bytes":len(
  ki)+len(kb),"dir_offset":len(ki),
  "dir_length":o2,"offsets":(len(ki),),"header_bytes":
  ki,"pct_text":text,"space_chars":kq,"pct_data":
  payload,"pct_encoded":sS}
def hF(mode):
 if mode=="offset0200":
  return 0x200
 if mode=="basic":
  return 0
 return 0x100
def hE(data,mode):
 offset=hF(mode)
 return"".join(chr(offset+byte)for byte in data)
def fG(data,mode):
 mapped=hE(data,mode)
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
def dX(data,mode,line_size,eol):
 raw=fG(data,mode);mapped=hE(data,mode)
 basic=sum(1 for ch in mapped if ord(ch)<128);rx=len(mapped)-basic
 s4=raw.count(b"-");iv=raw.find(b"-")
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 o4=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(basic,rx,s4,iv,o4,encoded_chars,max(
  phys)if phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def hD(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dX(data,alphabet_mode,line_size,eol)
def de(body,mode,line_size,eol,oF):
 if not body:
  return b""if not oF else None
 qy=[];pos=0
 for idx,ln in enumerate(oF):
  sG=body[pos:pos+ln]
  if len(sG)!=ln:
   return None
  pos+=ln;qy.append(sG)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qy:
  if line_size and len(row)>line_size:
   return None
  if mode!="basic"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qy)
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
 offset=hF(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=dX(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def pa(seq,line_size=64,alphabet_mode="primary",iR=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hH(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nT(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pw=(data_bits+7)//8;data_bytes=dict_bytes+pw
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pw*8-data_bits)).to_bytes(pw,"big")if pw else b""
  else:
   sym=bytes(pw)
  payload=dictionary+sym;byte_pad=pw*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kj=(f"-----begin {member_name}-----")
  kc=(f"-----end {member_name}-----")
 else:
  kj=(f"-----BEGIN {member_name}-----")
  kc=(f"-----END {member_name}-----")
 ki=kj.encode()+eol;kb=kc.encode()+eol
 sS,lV,stats,lines=hD(payload,alphabet_mode,
  line_size,eol)
 (oH,oj,kq,j2,o4,ld,
  max_line_len,mean_line_len)=stats
 o2=len(lines)
 rv=container_mode in("no_header_footer","header_footer_excluded")
 mj=b""if rv else ki
 mk=b""if rv else kb;body=sS+(eol if lines else b"")
 text=mj+body+mk
 split={"header":0 if rv else 8*len(kj),"header_crlf":0 if
  rv else 8*len(eol),"punycode_body_chars":8*(lV-
  kq),"delimiter_hyphens":8*kq,"line_crlfs":8*len(eol)*
  o4,"final_crlf":8*len(eol)if lines else 0,"footer":0 if rv
  else 8*len(kc),"footer_crlf":0 if rv else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iT=data_bits;kh=total-iT;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rv:
   if not raw.startswith(ki):
    ok=False
   raw=raw[len(ki):]
   if not raw.endswith(kb):
    ok=False
   raw=raw[:len(raw)-len(kb)]if kb else raw
  it=raw
  if it!=body:
   ok=False
  iS=de(it,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if iS is None:
   ok=False;iS=b""
  l6=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iS)!=l6:
   ok=False
  if alphabet_mode=="check":
   if len(iS)<4:
    ok=False;iS=b""
   else:
    body,chk=(iS[:-4],iS[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iS=body
  if iS!=payload:
   ok=False
  if len(iS)!=data_bytes:
   ok=False
  fork=iS
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f8=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f8-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lU=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lU+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lU))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kh/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kh\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 o7=((0,n,"puny",data_mode,n,8*len(ki),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kj,member_name,line_size,alphabet_mode,line_size,
  data_bytes,o2,len(ki),lV,o4,byte_pad,len
  (text),lV,o2,kq,len(kb),len(
  kb),len(text),line_size,data_mode,len(ki),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kj.encode()),tuple(kc.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ki)),("data_bytes",data_bytes),("lines",
  o2),("encoded_chars",lV),("line_breaks",o4),(
  "delimiter_hyphens",kq),("text_bytes",len(text)),(
  "basic_count",oH),("nonbasic_count",oj),(
  "first_hyphen_pos",j2),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":kh,"preamble":kh,
  "payload":iT,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  o7,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o4,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kh,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o4,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o4,"archive_pad_bytes":o4,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(o2,lV,o4,lV),
  "trailer_hex":(tuple(kb),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ki),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ki),"main_block":len
  (ki),"file_block":len(ki),"archive_block_bytes":len(
  ki)+len(kb),"dir_offset":len(ki),
  "dir_length":o2,"offsets":(len(ki),),"header_bytes":
  ki,"puny_text":text,"hyphen_chars":kq,"puny_data":
  payload,"puny_encoded":sS}
def hQ(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("basic","optional"):
  return 0
 return 0x100
def hP(data,mode):
 offset=hQ(mode)
 return"".join(chr(offset+byte)for byte in data)
sr=set("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789'(),-./:? \t\r\n")
def hM(ch,mode):
 if mode=="optional":
  return ch in sr
 return ch.encode("utf-7")==ch.encode("ascii","ignore")and ord(ch)<128
def hO(mapped):
 import base64 as _b64;out=bytearray();i=0
 while i<len(mapped):
  ch=mapped[i]
  if ch=="+":
   out+=b"+-";i+=1
  elif ch in sr:
   out+=ch.encode();i+=1
  else:
   j=i
   while j<len(mapped)and mapped[j]not in sr and mapped[j]!="+":
    j+=1
   raw=mapped[i:j].encode("utf-16-be")
   out+=b"+"+_b64.b64encode(raw).rstrip(b"=")+b"-";i=j
 return bytes(out)
def fM(data,mode):
 mapped=hP(data,mode)
 if mode=="optional":
  return hO(mapped)
 raw=mapped.encode("utf-7")
 if mode=="imap":
  raw=raw.replace(b"/",b",")
 return raw
def ly(raw,mode):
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
def d7(data,mode,line_size,eol):
 raw=fM(data,mode);mapped=hP(data,mode)
 direct=sum(1 for ch in mapped if hM(ch,mode));tP=len(mapped)-direct
 starts,terms=ly(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 o4=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(direct,tP,len(starts),starts[0]if starts else-1,o4,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,len(terms),tuple(starts),tuple(terms))
 return body,encoded_chars,stats,lines
def hN(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return d7(data,alphabet_mode,line_size,eol)
def dk(body,mode,line_size,eol,oF):
 if not body:
  return b""if not oF else None
 qy=[];pos=0
 for idx,ln in enumerate(oF):
  sG=body[pos:pos+ln]
  if len(sG)!=ln:
   return None
  pos+=ln;qy.append(sG)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qy:
  if line_size and len(row)>line_size:
   return None
  if mode not in("basic","optional")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qy)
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
 offset=hQ(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=d7(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def pF(seq,line_size=64,alphabet_mode="primary",iR=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hH(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nT(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pw=(data_bits+7)//8;data_bytes=dict_bytes+pw
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pw*8-data_bits)).to_bytes(pw,"big")if pw else b""
  else:
   sym=bytes(pw)
  payload=dictionary+sym;byte_pad=pw*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kj=(f"-----begin {member_name}-----")
  kc=(f"-----end {member_name}-----")
 else:
  kj=(f"-----BEGIN {member_name}-----")
  kc=(f"-----END {member_name}-----")
 ki=kj.encode()+eol;kb=kc.encode()+eol
 sS,lV,stats,lines=hN(payload,alphabet_mode,
  line_size,eol)
 (oH,oj,kq,j2,o4,ld,
  max_line_len,mean_line_len,nl,pt,sc)=stats
 o2=len(lines)
 rv=container_mode in("no_header_footer","header_footer_excluded")
 mj=b""if rv else ki
 mk=b""if rv else kb;body=sS+(eol if lines else b"")
 text=mj+body+mk
 split={"header":0 if rv else 8*len(kj),"header_crlf":0 if
  rv else 8*len(eol),"utf7_body_chars":8*(lV-kq-
  nl),"shift_starts":8*kq,"shift_terminators":8*
  nl,"line_crlfs":8*len(eol)*o4,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if rv else 8*len(kc),
  "footer_crlf":0 if rv else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iT=data_bits;kh=total-iT;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rv:
   if not raw.startswith(ki):
    ok=False
   raw=raw[len(ki):]
   if not raw.endswith(kb):
    ok=False
   raw=raw[:len(raw)-len(kb)]if kb else raw
  it=raw
  if it!=body:
   ok=False
  iS=dk(it,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if iS is None:
   ok=False;iS=b""
  l6=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iS)!=l6:
   ok=False
  if alphabet_mode=="check":
   if len(iS)<4:
    ok=False;iS=b""
   else:
    body,chk=(iS[:-4],iS[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iS=body
  if iS!=payload:
   ok=False
  if len(iS)!=data_bytes:
   ok=False
  fork=iS
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f8=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f8-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lU=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lU+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lU))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kh/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kh\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 o7=((0,n,"utf7",data_mode,n,8*len(ki),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kj,member_name,line_size,alphabet_mode,line_size,
  data_bytes,o2,len(ki),lV,o4,byte_pad,len
  (text),lV,o2,kq,len(kb),len(
  kb),len(text),line_size,data_mode,len(ki),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kj.encode()),tuple(kc.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ki)),("data_bytes",data_bytes),("lines",
  o2),("encoded_chars",lV),("line_breaks",o4),(
  "shift_starts",kq),("text_bytes",len(text)),("direct_count",
  oH),("shifted_count",oj),("first_shift_pos",j2),
  ("max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "shift_terminators",nl),("shift_start_positions",pt),(
  "shift_terminator_positions",sc))
 return{"total":total,"header":kh,"preamble":kh,
  "payload":iT,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  o7,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o4,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kh,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o4,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o4,"archive_pad_bytes":o4,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(o2,lV,o4,lV),
  "trailer_hex":(tuple(kb),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ki),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ki),"main_block":len
  (ki),"file_block":len(ki),"archive_block_bytes":len(
  ki)+len(kb),"dir_offset":len(ki),
  "dir_length":o2,"offsets":(len(ki),),"header_bytes":
  ki,"utf7_text":text,"shift_chars":kq,"utf7_data":
  payload,"utf7_encoded":sS}
def hL(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("xesc","chrprint"):
  return 0
 return 0x100
def hK(byte,mode):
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
def fL(data,mode):
 return"".join(hK(byte,mode)for byte in data).encode("ascii")
def lx(raw,mode):
 hexset=set(b"0123456789ABCDEFabcdef");dist=[0]*16;esc=0;first= -1;ov=0;i=0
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
    ov+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 nN=raw.count(92);u_count=raw.count(117)+raw.count(85)
 if mode=="chrprint":
  u_count=esc
 elif mode in("xesc","html"):
  u_count=0
 other=len(raw)-nN-u_count-ov
 return(nN,u_count,esc,first,ov,tuple(dist),other)
def d6(data,mode,line_size,eol):
 raw=fL(data,mode)
 (nN,u_count,esc,first,ov,dist,other)=lx(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 o4=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(nN,u_count,esc,first,o4,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,ov,
  dist,other)
 return body,encoded_chars,stats,lines
def hJ(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return d6(data,alphabet_mode,line_size,eol)
def dj(body,mode,line_size,eol,oF):
 if not body:
  return b""if not oF else None
 qy=[];pos=0
 for idx,ln in enumerate(oF):
  sG=body[pos:pos+ln]
  if len(sG)!=ln:
   return None
  pos+=ln;qy.append(sG)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qy:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qy)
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
 back=bytes(out);again,_c,_s,_l=d6(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def pD(seq,line_size=64,alphabet_mode="primary",iR=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hH(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nT(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pw=(data_bits+7)//8;data_bytes=dict_bytes+pw
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pw*8-data_bits)).to_bytes(pw,"big")if pw else b""
  else:
   sym=bytes(pw)
  payload=dictionary+sym;byte_pad=pw*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kj=(f"-----begin {member_name}-----")
  kc=(f"-----end {member_name}-----")
 else:
  kj=(f"-----BEGIN {member_name}-----")
  kc=(f"-----END {member_name}-----")
 ki=kj.encode()+eol;kb=kc.encode()+eol
 sS,lV,stats,lines=hJ(payload,alphabet_mode,
  line_size,eol)
 (oH,oj,kq,j2,o4,ld,
  max_line_len,mean_line_len,nl,pt,sc)=stats
 o2=len(lines)
 rv=container_mode in("no_header_footer","header_footer_excluded")
 mj=b""if rv else ki
 mk=b""if rv else kb;body=sS+(eol if lines else b"")
 text=mj+body+mk
 split={"header":0 if rv else 8*len(kj),"header_crlf":0 if
  rv else 8*len(eol),"backslash_chars":8*oH,"u_chars":8*
  oj,"hex_digit_chars":8*nl,"other_body_chars":8*sc,
  "line_crlfs":8*len(eol)*o4,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if rv else 8*len(kc),"footer_crlf":0 if
  rv else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iT=data_bits;kh=total-iT;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rv:
   if not raw.startswith(ki):
    ok=False
   raw=raw[len(ki):]
   if not raw.endswith(kb):
    ok=False
   raw=raw[:len(raw)-len(kb)]if kb else raw
  it=raw
  if it!=body:
   ok=False
  iS=dj(it,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if iS is None:
   ok=False;iS=b""
  l6=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iS)!=l6:
   ok=False
  if alphabet_mode=="check":
   if len(iS)<4:
    ok=False;iS=b""
   else:
    body,chk=(iS[:-4],iS[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iS=body
  if iS!=payload:
   ok=False
  if len(iS)!=data_bytes:
   ok=False
  fork=iS
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f8=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f8-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lU=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lU+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lU))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kh/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kh\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 o7=((0,n,"uesc",data_mode,n,8*len(ki),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kj,member_name,line_size,alphabet_mode,line_size,
  data_bytes,o2,len(ki),lV,o4,byte_pad,len
  (text),lV,o2,kq,len(kb),len(
  kb),len(text),line_size,data_mode,len(ki),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kj.encode()),tuple(kc.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ki)),("data_bytes",data_bytes),("lines",
  o2),("encoded_chars",lV),("line_breaks",o4),(
  "escape_count",kq),("text_bytes",len(text)),("backslash_count"
  ,oH),("u_count",oj),("first_escape_pos",j2),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",nl),("hex_digit_distribution",pt),(
  "other_body_chars",sc))
 return{"total":total,"header":kh,"preamble":kh,
  "payload":iT,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  o7,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o4,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kh,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o4,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o4,"archive_pad_bytes":o4,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(o2,lV,o4,lV),
  "trailer_hex":(tuple(kb),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ki),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ki),"main_block":len
  (ki),"file_block":len(ki),"archive_block_bytes":len(
  ki)+len(kb),"dir_offset":len(ki),
  "dir_length":o2,"offsets":(len(ki),),"header_bytes":
  ki,"uesc_text":text,"escape_chars":kq,"uesc_data":
  payload,"uesc_encoded":sS}
def hw(byte,mode):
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
def fD(data,mode):
 return"".join(hw(byte,mode)for byte in data).encode("ascii")
def gn(mode):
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
def lg(raw,mode):
 dist=[0]*16;ent=0;first= -1;ov=0;amp=0;hash_count=0;x_count=0;semi=0
 pat=gn(mode);i=0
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
     ov+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-amp-hash_count-x_count-ov-semi
 return(amp,hash_count,ent,first,ov,tuple(dist),other,x_count,semi
  )
def dU(data,mode,line_size,eol):
 raw=fD(data,mode)
 (amp,hash_count,ent,first,ov,dist,other,x_count,semi)=lg(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 o4=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(amp,hash_count,ent,first,o4,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,ov,dist,
  other,x_count,semi)
 return body,encoded_chars,stats,lines
def hv(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dU(data,alphabet_mode,line_size,eol)
def dc(body,mode,line_size,eol,oF):
 if not body:
  return b""if not oF else None
 qy=[];pos=0
 for idx,ln in enumerate(oF):
  sG=body[pos:pos+ln]
  if len(sG)!=ln:
   return None
  pos+=ln;qy.append(sG)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qy:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","css")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qy)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=gn(mode)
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
 back=bytes(out);again,_c,_s,_l=dU(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def ou(seq,line_size=64,alphabet_mode="primary",iR=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hH(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nT(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pw=(data_bits+7)//8;data_bytes=dict_bytes+pw
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pw*8-data_bits)).to_bytes(pw,"big")if pw else b""
  else:
   sym=bytes(pw)
  payload=dictionary+sym;byte_pad=pw*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kj=(f"-----begin {member_name}-----")
  kc=(f"-----end {member_name}-----")
 else:
  kj=(f"-----BEGIN {member_name}-----")
  kc=(f"-----END {member_name}-----")
 ki=kj.encode()+eol;kb=kc.encode()+eol
 sS,lV,stats,lines=hv(payload,alphabet_mode,
  line_size,eol)
 (oH,oj,kq,j2,o4,ld,
  max_line_len,mean_line_len,nl,pt,sc,x_count,
  ne)=stats
 o2=len(lines)
 rv=container_mode in("no_header_footer","header_footer_excluded")
 mj=b""if rv else ki
 mk=b""if rv else kb;body=sS+(eol if lines else b"")
 text=mj+body+mk
 split={"header":0 if rv else 8*len(kj),"header_crlf":0 if
  rv else 8*len(eol),"ampersand_chars":8*oH,"hash_chars":8*
  oj,"x_chars":8*x_count,"hex_digit_chars":8*nl,
  "semicolon_chars":8*ne,"other_body_chars":8*sc,
  "line_crlfs":8*len(eol)*o4,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if rv else 8*len(kc),"footer_crlf":0 if
  rv else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iT=data_bits;kh=total-iT;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rv:
   if not raw.startswith(ki):
    ok=False
   raw=raw[len(ki):]
   if not raw.endswith(kb):
    ok=False
   raw=raw[:len(raw)-len(kb)]if kb else raw
  it=raw
  if it!=body:
   ok=False
  iS=dc(it,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if iS is None:
   ok=False;iS=b""
  l6=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iS)!=l6:
   ok=False
  if alphabet_mode=="check":
   if len(iS)<4:
    ok=False;iS=b""
   else:
    body,chk=(iS[:-4],iS[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iS=body
  if iS!=payload:
   ok=False
  if len(iS)!=data_bytes:
   ok=False
  fork=iS
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f8=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f8-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lU=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lU+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lU))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kh/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kh\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 o7=((0,n,"hent",data_mode,n,8*len(ki),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kj,member_name,line_size,alphabet_mode,line_size,
  data_bytes,o2,len(ki),lV,o4,byte_pad,len
  (text),lV,o2,kq,len(kb),len(
  kb),len(text),line_size,data_mode,len(ki),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kj.encode()),tuple(kc.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ki)),("data_bytes",data_bytes),("lines",
  o2),("encoded_chars",lV),("line_breaks",o4),(
  "entity_count",kq),("text_bytes",len(text)),("ampersand_count"
  ,oH),("hash_count",oj),("first_entity_pos",j2),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",nl),("hex_digit_distribution",pt),(
  "other_body_chars",sc),("x_count",x_count),("semicolon_count",
  ne),("body_chars",lV))
 return{"total":total,"header":kh,"preamble":kh,
  "payload":iT,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  o7,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o4,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kh,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o4,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o4,"archive_pad_bytes":o4,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(o2,lV,o4,lV),
  "trailer_hex":(tuple(kb),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ki),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ki),"main_block":len
  (ki),"file_block":len(ki),"archive_block_bytes":len(
  ki)+len(kb),"dir_offset":len(ki),
  "dir_length":o2,"offsets":(len(ki),),"header_bytes":
  ki,"hent_text":text,"entity_chars":kq,"hent_data":
  payload,"hent_encoded":sS}
def jk(byte,mode):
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
def gi(data,mode):
 return"".join(jk(byte,mode)for byte in data).encode("ascii")
def hu(mode):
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
def nD(raw,mode):
 dist=[0]*16;ent=0;first= -1;ov=0;nN=0;s9=0;space=0
 pat=hu(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);nN+=token.count(92);space+=token.count(32)
   digits=m.group(1);lead=len(digits)-len(digits.lstrip(b"0"));s9+=lead
   for c in digits:
    ov+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-nN-ov-space
 return(nN,s9,ent,first,ov,tuple(dist),other,space,
  ov-s9)
def ew(data,mode,line_size,eol):
 raw=gi(data,mode)
 (nN,s9,ent,first,ov,dist,other,space,rS)=nD(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 o4=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(nN,s9,ent,first,o4,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,ov,
  dist,other,space,rS)
 return body,encoded_chars,stats,lines
def jj(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return ew(data,alphabet_mode,line_size,eol)
def dR(body,mode,line_size,eol,oF):
 if not body:
  return b""if not oF else None
 qy=[];pos=0
 for idx,ln in enumerate(oF):
  sG=body[pos:pos+ln]
  if len(sG)!=ln:
   return None
  pos+=ln;qy.append(sG)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qy:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","minimal","hex4","hex5","hex6space")and row[-
   1:]in(b" ",b"\t"):
   return None
 text=b"".join(qy)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=hu(mode)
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
 back=bytes(out);again,_c,_s,_l=ew(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def qC(seq,line_size=64,alphabet_mode="primary",iR=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hH(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nT(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pw=(data_bits+7)//8;data_bytes=dict_bytes+pw
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pw*8-data_bits)).to_bytes(pw,"big")if pw else b""
  else:
   sym=bytes(pw)
  payload=dictionary+sym;byte_pad=pw*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kj=(f"-----begin {member_name}-----")
  kc=(f"-----end {member_name}-----")
 else:
  kj=(f"-----BEGIN {member_name}-----")
  kc=(f"-----END {member_name}-----")
 ki=kj.encode()+eol;kb=kc.encode()+eol
 sS,lV,stats,lines=jj(payload,alphabet_mode,
  line_size,eol)
 (oH,oj,kq,j2,o4,ld,
  max_line_len,mean_line_len,nl,pt,sc,x_count,
  ne)=stats
 o2=len(lines)
 rv=container_mode in("no_header_footer","header_footer_excluded")
 mj=b""if rv else ki
 mk=b""if rv else kb;body=sS+(eol if lines else b"")
 text=mj+body+mk
 split={"header":0 if rv else 8*len(kj),"header_crlf":0 if
  rv else 8*len(eol),"backslash_chars":8*oH,
  "leading_zero_hex_digit_chars":8*oj,"other_hex_digit_chars":8*
  ne,"space_chars":8*x_count,"other_body_chars":8*sc,
  "line_crlfs":8*len(eol)*o4,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if rv else 8*len(kc),"footer_crlf":0 if
  rv else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iT=data_bits;kh=total-iT;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rv:
   if not raw.startswith(ki):
    ok=False
   raw=raw[len(ki):]
   if not raw.endswith(kb):
    ok=False
   raw=raw[:len(raw)-len(kb)]if kb else raw
  it=raw
  if it!=body:
   ok=False
  iS=dR(it,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if iS is None:
   ok=False;iS=b""
  l6=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iS)!=l6:
   ok=False
  if alphabet_mode=="check":
   if len(iS)<4:
    ok=False;iS=b""
   else:
    body,chk=(iS[:-4],iS[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iS=body
  if iS!=payload:
   ok=False
  if len(iS)!=data_bytes:
   ok=False
  fork=iS
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f8=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f8-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lU=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lU+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lU))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kh/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kh\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 o7=((0,n,"css",data_mode,n,8*len(ki),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kj,member_name,line_size,alphabet_mode,line_size,
  data_bytes,o2,len(ki),lV,o4,byte_pad,len
  (text),lV,o2,kq,len(kb),len(
  kb),len(text),line_size,data_mode,len(ki),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kj.encode()),tuple(kc.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ki)),("data_bytes",data_bytes),("lines",
  o2),("encoded_chars",lV),("line_breaks",o4),(
  "escape_count",kq),("text_bytes",len(text)),("backslash_count"
  ,oH),("leading_zero_hex_digit_count",oj),(
  "first_escape_pos",j2),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",nl),(
  "hex_digit_distribution",pt),("other_body_chars",sc),(
  "space_count",x_count),("other_hex_digit_count",ne),(
  "body_chars",lV))
 return{"total":total,"header":kh,"preamble":kh,
  "payload":iT,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  o7,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o4,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kh,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o4,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o4,"archive_pad_bytes":o4,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(o2,lV,o4,lV),
  "trailer_hex":(tuple(kb),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ki),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ki),"main_block":len
  (ki),"file_block":len(ki),"archive_block_bytes":len(
  ki)+len(kb),"dir_offset":len(ki),
  "dir_length":o2,"offsets":(len(ki),),"header_bytes":
  ki,"css_text":text,"escape_chars":kq,"css_data":
  payload,"css_encoded":sS}
def lm(byte,mode):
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
def hz(data,mode):
 return"".join(lm(byte,mode)for byte in data).encode("ascii")
def jn(mode):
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
def qd(raw,mode):
 dist=[0]*16;ent=0;first= -1;ov=0;nN=0;u_count=0;brace=0;om=0
 pat=jn(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);nN+=token.count(92);u_count+=token.count(117)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    om+=1
   for c in digits:
    ov+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-nN-u_count-brace-ov
 return(nN,u_count,ent,first,ov,tuple(dist),other,brace,
  om)
def fE(data,mode,line_size,eol):
 raw=hz(data,mode)
 (nN,u_count,ent,first,ov,dist,other,brace,om)=qd(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 o4=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(nN,u_count,ent,first,o4,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,ov,
  dist,other,brace,om)
 return body,encoded_chars,stats,lines
def lk(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return fE(data,alphabet_mode,line_size,eol)
def eC(body,mode,line_size,eol,oF):
 if not body:
  return b""if not oF else None
 qy=[];pos=0
 for idx,ln in enumerate(oF):
  sG=body[pos:pos+ln]
  if len(sG)!=ln:
   return None
  pos+=ln;qy.append(sG)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qy:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qy)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=jn(mode)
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
 back=bytes(out);again,_c,_s,_l=fE(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def s7(seq,line_size=64,alphabet_mode="primary",iR=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hH(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nT(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pw=(data_bits+7)//8;data_bytes=dict_bytes+pw
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pw*8-data_bits)).to_bytes(pw,"big")if pw else b""
  else:
   sym=bytes(pw)
  payload=dictionary+sym;byte_pad=pw*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kj=(f"-----begin {member_name}-----")
  kc=(f"-----end {member_name}-----")
 else:
  kj=(f"-----BEGIN {member_name}-----")
  kc=(f"-----END {member_name}-----")
 ki=kj.encode()+eol;kb=kc.encode()+eol
 sS,lV,stats,lines=lk(payload,alphabet_mode,
  line_size,eol)
 (oH,oj,kq,j2,o4,ld,
  max_line_len,mean_line_len,nl,pt,sc,x_count,
  ne)=stats
 o2=len(lines)
 rv=container_mode in("no_header_footer","header_footer_excluded")
 mj=b""if rv else ki
 mk=b""if rv else kb;body=sS+(eol if lines else b"")
 text=mj+body+mk
 split={"header":0 if rv else 8*len(kj),"header_crlf":0 if
  rv else 8*len(eol),"backslash_chars":8*oH,"u_chars":8*
  oj,"brace_chars":8*x_count,"hex_digit_chars":8*nl,
  "other_body_chars":8*sc,"line_crlfs":8*len(eol)*o4,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if rv else 8*
  len(kc),"footer_crlf":0 if rv else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iT=data_bits;kh=total-iT;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rv:
   if not raw.startswith(ki):
    ok=False
   raw=raw[len(ki):]
   if not raw.endswith(kb):
    ok=False
   raw=raw[:len(raw)-len(kb)]if kb else raw
  it=raw
  if it!=body:
   ok=False
  iS=eC(it,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if iS is None:
   ok=False;iS=b""
  l6=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iS)!=l6:
   ok=False
  if alphabet_mode=="check":
   if len(iS)<4:
    ok=False;iS=b""
   else:
    body,chk=(iS[:-4],iS[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iS=body
  if iS!=payload:
   ok=False
  if len(iS)!=data_bytes:
   ok=False
  fork=iS
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f8=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f8-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lU=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lU+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lU))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kh/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kh\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 o7=((0,n,"js",data_mode,n,8*len(ki),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kj,member_name,line_size,alphabet_mode,line_size,
  data_bytes,o2,len(ki),lV,o4,byte_pad,len
  (text),lV,o2,kq,len(kb),len(
  kb),len(text),line_size,data_mode,len(ki),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kj.encode()),tuple(kc.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ki)),("data_bytes",data_bytes),("lines",
  o2),("encoded_chars",lV),("line_breaks",o4),(
  "escape_count",kq),("text_bytes",len(text)),("backslash_count"
  ,oH),("u_count",oj),("first_escape_pos",j2),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",nl),("hex_digit_distribution",pt),(
  "other_body_chars",sc),("brace_count",x_count),(
  "first_hex_digit_one_count",ne),("body_chars",lV))
 return{"total":total,"header":kh,"preamble":kh,
  "payload":iT,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  o7,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o4,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kh,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o4,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o4,"archive_pad_bytes":o4,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(o2,lV,o4,lV),
  "trailer_hex":(tuple(kb),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ki),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ki),"main_block":len
  (ki),"file_block":len(ki),"archive_block_bytes":len(
  ki)+len(kb),"dir_offset":len(ki),
  "dir_length":o2,"offsets":(len(ki),),"header_bytes":
  ki,"js_text":text,"escape_chars":kq,"js_data":payload
  ,"js_encoded":sS}
def gv(byte,mode):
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
def eL(data,mode):
 return"".join(gv(byte,mode)for byte in data).encode("ascii")
def fJ(mode):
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
def jr(raw,mode):
 dist=[0]*16;ent=0;first= -1;ov=0;nN=0;x_count=0;brace=0;om=0
 pat=fJ(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);nN+=token.count(92);x_count+=token.count(120)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    om+=1
   for c in digits:
    ov+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-nN-x_count-brace-ov
 return(nN,x_count,ent,first,ov,tuple(dist),other,brace,
  om)
def dg(data,mode,line_size,eol):
 raw=eL(data,mode)
 (nN,x_count,ent,first,ov,dist,other,brace,om)=jr(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 o4=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(nN,x_count,ent,first,o4,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,ov,
  dist,other,brace,om)
 return body,encoded_chars,stats,lines
def gu(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dg(data,alphabet_mode,line_size,eol)
def cU(body,mode,line_size,eol,oF):
 if not body:
  return b""if not oF else None
 qy=[];pos=0
 for idx,ln in enumerate(oF):
  sG=body[pos:pos+ln]
  if len(sG)!=ln:
   return None
  pos+=ln;qy.append(sG)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qy:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qy)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=fJ(mode)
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
 back=bytes(out);again,_c,_s,_l=dg(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def na(seq,line_size=64,alphabet_mode="primary",iR=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hH(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nT(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pw=(data_bits+7)//8;data_bytes=dict_bytes+pw
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pw*8-data_bits)).to_bytes(pw,"big")if pw else b""
  else:
   sym=bytes(pw)
  payload=dictionary+sym;byte_pad=pw*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kj=(f"-----begin {member_name}-----")
  kc=(f"-----end {member_name}-----")
 else:
  kj=(f"-----BEGIN {member_name}-----")
  kc=(f"-----END {member_name}-----")
 ki=kj.encode()+eol;kb=kc.encode()+eol
 sS,lV,stats,lines=gu(payload,alphabet_mode,
  line_size,eol)
 (oH,oj,kq,j2,o4,ld,
  max_line_len,mean_line_len,nl,pt,sc,x_count,
  ne)=stats
 o2=len(lines)
 rv=container_mode in("no_header_footer","header_footer_excluded")
 mj=b""if rv else ki
 mk=b""if rv else kb;body=sS+(eol if lines else b"")
 text=mj+body+mk
 split={"header":0 if rv else 8*len(kj),"header_crlf":0 if
  rv else 8*len(eol),"backslash_chars":8*oH,"x_chars":8*
  oj,"brace_chars":8*x_count,"hex_digit_chars":8*nl,
  "other_body_chars":8*sc,"line_crlfs":8*len(eol)*o4,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if rv else 8*
  len(kc),"footer_crlf":0 if rv else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iT=data_bits;kh=total-iT;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rv:
   if not raw.startswith(ki):
    ok=False
   raw=raw[len(ki):]
   if not raw.endswith(kb):
    ok=False
   raw=raw[:len(raw)-len(kb)]if kb else raw
  it=raw
  if it!=body:
   ok=False
  iS=cU(it,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if iS is None:
   ok=False;iS=b""
  l6=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iS)!=l6:
   ok=False
  if alphabet_mode=="check":
   if len(iS)<4:
    ok=False;iS=b""
   else:
    body,chk=(iS[:-4],iS[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iS=body
  if iS!=payload:
   ok=False
  if len(iS)!=data_bytes:
   ok=False
  fork=iS
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f8=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f8-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lU=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lU+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lU))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kh/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kh\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 o7=((0,n,"regex",data_mode,n,8*len(ki),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kj,member_name,line_size,alphabet_mode,line_size,
  data_bytes,o2,len(ki),lV,o4,byte_pad,len
  (text),lV,o2,kq,len(kb),len(
  kb),len(text),line_size,data_mode,len(ki),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kj.encode()),tuple(kc.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ki)),("data_bytes",data_bytes),("lines",
  o2),("encoded_chars",lV),("line_breaks",o4),(
  "escape_count",kq),("text_bytes",len(text)),("backslash_count"
  ,oH),("x_count",oj),("first_escape_pos",j2),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",nl),("hex_digit_distribution",pt),(
  "other_body_chars",sc),("brace_count",x_count),(
  "first_hex_digit_one_count",ne),("body_chars",lV))
 return{"total":total,"header":kh,"preamble":kh,
  "payload":iT,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  o7,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o4,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kh,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o4,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o4,"archive_pad_bytes":o4,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(o2,lV,o4,lV),
  "trailer_hex":(tuple(kb),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ki),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ki),"main_block":len
  (ki),"file_block":len(ki),"archive_block_bytes":len(
  ki)+len(kb),"dir_offset":len(ki),
  "dir_length":o2,"offsets":(len(ki),),"header_bytes":
  ki,"regex_text":text,"escape_chars":kq,"regex_data":
  payload,"regex_encoded":sS}
fk={}
def sp(n):
 if n<0x80:
  return 1
 if n<0x4000:
  return 2
 if n<0x200000:
  return 3
 if n<0x10000000:
  return 4
 return min(9,5+(max(0,n.bit_length()-28)+7)//8)
def hm(packed_bytes,n,coder="lzma2",o0="identifiers",bcj
 =False,j4=False,files=1,folders=None,gP=None,
 iw=None):
 if folders is None:
  folders=1;gP=[packed_bytes];iw=[n]
 pack=(1+sp(0)+sp(folders)+1+sum(sp(x)for x in
  gP)+1+1+4*folders+1)
 if coder=="lzma1":
  ie=1+3+sp(5)+5
 elif coder=="copy":
  ie=1+1
 else:
  ie=1+1+sp(1)+1
 if bcj:
  ie+=1+4
 unpack=(1+1+sp(folders)+1+folders*(sp(2 if bcj else 1)+
  ie)+1+sum(sp(x)for x in iw)+(sp(n)if bcj
  else 0)+1+1+4*folders+1)
 if o0=="none":
  name_prop=0;name_bytes=0
 elif o0=="x":
  name_bytes=4;name_prop=1+sp(1+4*files)+1+4*files
 else:
  name_bytes=24;name_prop=1+sp(1+24*files)+1+24*files
 md=(1+sp(files)+name_prop+(32 if j4 else 0)+1)
 total=1+1+pack+unpack+1+md+1
 return{"bytes":total,"pack":pack,"unpack":unpack,"files":md,
  "name_bytes":name_bytes,"name_prop":name_prop}
def kN(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,kU=False,rP=4,coder="lzma2",
 container_mode="primary",o0="identifiers",solid=None,bcj=False,
 j4=False):
 seq=list(seq);n=len(seq);distinct=hH(set(seq));v=len(distinct)
 wlit=max(1,nT(v))if v else 0
 ob=chunk_size if coder=="lzma2"else max(1,n)
 lN=[seq[i:i+ob]for i in range(0,n,ob)]if n else[];elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;ep=0
 lit_bits=rep_bits=exp_bits=0;uncomp_bits=0;e2=0;iQ=0
 packed_bits=0;lU=0;decoded=[];ok=True;gP=[]
 for ci,chunk in enumerate(lN):
  base=ci*ob;m=len(chunk)
  if coder=="copy":
   payload=m*wlit;pad=(-payload)%8;kh=0;counts["uncompressed_chunk"]+=1
   lU+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    lU))
   element_bases.append(payload)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   uncomp_bits+=payload;iQ+=pad;packed_bits+=payload+pad
   gP.append((payload+pad)//8)
   per_chunk.append((ci,m,"copy","copy",0,kh,payload,pad,0))
   decoded.extend(chunk)
   continue
  raw=[];i=0
  while i<m:
   ell,d=lr(chunk,i,window,max_len,overlap,kU)
   iq=ell<min_match
   if lazy and not iq and i+1<m:
    qM,_dn=lr(chunk,i+1,window,max_len,overlap,kU)
    if qM>=ell+1:
     iq=True
   if iq:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[1,1,1,1]if rP>0 else[];tokens=[];nm=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=2+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    q6=nT(ell)
    if rP>0 and arg in ring:
     slot=ring.index(arg);charge=4+q6;tkind="rep_match"
    else:
     slot= -1;charge=20+q6;tkind="explicit_match"
    if rP>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[rP:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   nm+=charge
  if coder=="lzma1":
   choice="lzma";kh=0;payload=nm+32;pad=(-payload)%8;tM=0
   reset="lzma1"
  else:
   iI=nm+32;rk=(-iI)%8;gc=m*wlit
   np=(-gc)%8
   if 48+iI+rk<=24+gc+np:
    choice="lzma"
   else:
    choice="uncompressed"
   tM=(24+gc+np-(48+iI+rk))
   if choice=="lzma":
    kh=48;payload=iI;pad=rk;reset="dict+state+props"
   else:
    kh=24;payload=gc;pad=np;reset="uncompressed"
    tM= -tM
  chunk_headers+=kh;iQ+=pad;packed_bits+=kh+payload+pad
  gP.append((kh+payload+pad+8)//8 if solid==
   "nonsolid"else 0)
  counts[choice+"_chunk"]+=1
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   kh,payload,pad,tM))
  if choice=="lzma":
   ep+=nm;e2+=32
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1
    if tkind=="literal":
     lit_bits+=charge
    elif tkind=="rep_match":
     rep_bits+=charge
    else:
     exp_bits+=charge
    lU+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,lU))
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
   uncomp_bits+=payload;lU+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    lU))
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
 if solid=="nonsolid"and len(lN)>1:
  end_control=8*len(lN)
 packed_bits+=end_control;packed_bytes=packed_bits//8;files=1
 if solid in("solid","nonsolid"):
  files=max(1,-(-n//4096))if n else 1
 if solid=="nonsolid":
  meta=hm(packed_bytes,n,coder=coder,o0=o0,bcj=
   bcj,j4=j4,files=files,folders=len(lN)or 1,
   gP=gP or[0],iw=[len(c)for c in
   lN]or[0])
 else:
  meta=hm(packed_bytes,n,coder=coder,o0=o0,bcj=
   bcj,j4=j4,files=files)
 signature=256;gZ=8*meta["bytes"]
 if container_mode=="encoded_header":
  s0=meta["bytes"];gS=24+8*s0+8
  enc=hm(gS//8,s0);oe=1+enc["pack"]+enc["unpack"]+1
  gZ=8*oe+gS
  meta=dict(meta,bytes=oe,encoded_header_packed=gS)
 elif container_mode=="no_signature":
  signature=0
 elif container_mode=="no_metadata":
  gZ=0
 elif container_mode=="no_container":
  signature=0;gZ=0
 he=ep+uncomp_bits
 split={"signature":signature,"metadata":gZ,"chunk_headers":
  chunk_headers,"tokens":he,"end_marker":e2,
  "padding":iQ,"end_control":end_control}
 total=sum(split.values());payload=he+e2;header=total-payload
 fixed=total-he
 if n:
  per=fixed/n
  for t in range(n):
   allocated[t]+=per
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(lN),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"packed_bits":packed_bits,"packed_bytes":
  packed_bytes,"metadata":meta,"lit_bits":lit_bits,"rep_bits":rep_bits,
  "exp_bits":exp_bits,"uncomp_bits":uncomp_bits,"files":files,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
fk={}
def gx(byte,mode):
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
def eM(data,mode):
 return"".join(gx(byte,mode)for byte in data).encode("ascii")
def fK(mode):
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
def jt(raw,mode):
 dist=[0]*16;ent=0;first= -1;ov=0;dollar=0;quote=0;nN=0;u_count=0
 zero=0;one=0;pat=fK(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);nN+=token.count(92);u_count+=token.count(117)
   rest=token.replace(digits,b"",1);zero+=rest.count(48);one+=rest.count(49)
   for c in digits:
    ov+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-nN-u_count-zero-one-ov
 return(dollar,quote,nN,u_count,zero,one,ent,first,ov,tuple
  (dist),other)
def dh(data,mode,line_size,eol):
 raw=eM(data,mode)
 (dollar,quote,nN,u_count,zero,one,ent,first,ov,dist,other)\
  =jt(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 o4=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,nN,u_count,zero,one,ent,first,o4,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,ov,dist,other)
 return body,encoded_chars,stats,lines
def gw(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dh(data,alphabet_mode,line_size,eol)
def cV(body,mode,line_size,eol,oF):
 if not body:
  return b""if not oF else None
 qy=[];pos=0
 for idx,ln in enumerate(oF):
  sG=body[pos:pos+ln]
  if len(sG)!=ln:
   return None
  pos+=ln;qy.append(sG)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qy:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qy)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=fK(mode)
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
 back=bytes(out);again,_c,_s,_l=dh(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def ng(seq,line_size=64,alphabet_mode="primary",iR=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hH(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nT(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pw=(data_bits+7)//8;data_bytes=dict_bytes+pw
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pw*8-data_bits)).to_bytes(pw,"big")if pw else b""
  else:
   sym=bytes(pw)
  payload=dictionary+sym;byte_pad=pw*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kj=(f"-----begin {member_name}-----")
  kc=(f"-----end {member_name}-----")
 else:
  kj=(f"-----BEGIN {member_name}-----")
  kc=(f"-----END {member_name}-----")
 ki=kj.encode()+eol;kb=kc.encode()+eol
 sS,lV,stats,lines=gw(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,oH,u_count,zero_count,one_count,
  kq,j2,o4,ld,max_line_len,mean_line_len
  ,nl,pt,sc)=stats
 o2=len(lines)
 rv=container_mode in("no_header_footer","header_footer_excluded")
 mj=b""if rv else ki
 mk=b""if rv else kb;body=sS+(eol if lines else b"")
 text=mj+body+mk
 split={"header":0 if rv else 8*len(kj),"header_crlf":0 if
  rv else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*oH,"u_chars":8*u_count,
  "zero_chars":8*zero_count,"one_chars":8*one_count,"hex_digit_chars":8*
  nl,"other_body_chars":8*sc,"line_crlfs":8*len(eol)*
  o4,"final_crlf":8*len(eol)if lines else 0,"footer":0 if rv
  else 8*len(kc),"footer_crlf":0 if rv else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iT=data_bits;kh=total-iT;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rv:
   if not raw.startswith(ki):
    ok=False
   raw=raw[len(ki):]
   if not raw.endswith(kb):
    ok=False
   raw=raw[:len(raw)-len(kb)]if kb else raw
  it=raw
  if it!=body:
   ok=False
  iS=cV(it,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if iS is None:
   ok=False;iS=b""
  l6=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iS)!=l6:
   ok=False
  if alphabet_mode=="check":
   if len(iS)<4:
    ok=False;iS=b""
   else:
    body,chk=(iS[:-4],iS[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iS=body
  if iS!=payload:
   ok=False
  if len(iS)!=data_bytes:
   ok=False
  fork=iS
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f8=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f8-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lU=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lU+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lU))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kh/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kh\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 o7=((0,n,"shell",data_mode,n,8*len(ki),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kj,member_name,line_size,alphabet_mode,line_size,
  data_bytes,o2,len(ki),lV,o4,byte_pad,len
  (text),lV,o2,kq,len(kb),len(
  kb),len(text),line_size,data_mode,len(ki),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kj.encode()),tuple(kc.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ki)),("data_bytes",data_bytes),("lines",
  o2),("encoded_chars",lV),("line_breaks",o4),(
  "escape_count",kq),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",oH)
  ,("u_count",u_count),("zero_count",zero_count),("one_count",one_count),
  ("first_escape_pos",j2),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",nl),(
  "hex_digit_distribution",pt),("other_body_chars",sc),(
  "body_chars",lV))
 return{"total":total,"header":kh,"preamble":kh,
  "payload":iT,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  o7,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o4,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kh,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o4,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o4,"archive_pad_bytes":o4,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(o2,lV,o4,lV),
  "trailer_hex":(tuple(kb),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ki),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ki),"main_block":len
  (ki),"file_block":len(ki),"archive_block_bytes":len(
  ki)+len(kb),"dir_offset":len(ki),
  "dir_length":o2,"offsets":(len(ki),),"header_bytes":
  ki,"shell_text":text,"escape_chars":kq,"shell_data":
  payload,"shell_encoded":sS}
hp=("primary","boundary","check","minimal","twodigit",
 "chrprint")
def gr(byte,mode):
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
def eD(data,mode):
 return"".join(gr(byte,mode)for byte in data).encode("ascii")
def fF(mode):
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
def jo(raw,mode):
 m4=mode in hp;dist=[0]*(8 if m4 else 16);ent=0;first= -1
 dollar=0;quote=0;nN=0;u_count=0;x_count=0;ky=0;ov=0
 pat=fF(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);nN+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if m4:
    ky+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    ov+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-nN-u_count-x_count-ky-ov
 return(dollar,quote,nN,u_count,x_count,ky,ent,first,
  ov,tuple(dist),other)
def dd(data,mode,line_size,eol):
 raw=eD(data,mode)
 (dollar,quote,nN,u_count,x_count,ky,ent,first,ov,
  dist,other)=jo(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=gr(byte,mode).encode("ascii")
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
 o4=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,nN,u_count,x_count,ky,ent,first,
  o4,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,ov,dist,other)
 return body,encoded_chars,stats,lines
def gq(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dd(data,alphabet_mode,line_size,eol)
def cP(body,mode,line_size,eol,oF):
 if not body:
  return b""if not oF else None
 qy=[];pos=0
 for idx,ln in enumerate(oF):
  sG=body[pos:pos+ln]
  if len(sG)!=ln:
   return None
  pos+=ln;qy.append(sG)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qy:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qy)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=fF(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in hp:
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
 back=bytes(out);again,_c,_s,_l=dd(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def m3(seq,line_size=64,alphabet_mode="primary",iR=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hH(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nT(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pw=(data_bits+7)//8;data_bytes=dict_bytes+pw
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pw*8-data_bits)).to_bytes(pw,"big")if pw else b""
  else:
   sym=bytes(pw)
  payload=dictionary+sym;byte_pad=pw*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kj=(f"-----begin {member_name}-----")
  kc=(f"-----end {member_name}-----")
 else:
  kj=(f"-----BEGIN {member_name}-----")
  kc=(f"-----END {member_name}-----")
 ki=kj.encode()+eol;kb=kc.encode()+eol
 sS,lV,stats,lines=gq(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,oH,u_count,x_count,octal_digit_count,
  kq,j2,o4,ld,max_line_len,mean_line_len
  ,nl,pt,sc)=stats
 o2=len(lines)
 rv=container_mode in("no_header_footer","header_footer_excluded")
 mj=b""if rv else ki
 mk=b""if rv else kb;body=sS+(eol if lines else b"")
 text=mj+body+mk
 split={"header":0 if rv else 8*len(kj),"header_crlf":0 if
  rv else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*oH,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  nl,"other_body_chars":8*sc,"line_crlfs":8*len(eol)*
  o4,"final_crlf":8*len(eol)if lines else 0,"footer":0 if rv
  else 8*len(kc),"footer_crlf":0 if rv else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iT=data_bits;kh=total-iT;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rv:
   if not raw.startswith(ki):
    ok=False
   raw=raw[len(ki):]
   if not raw.endswith(kb):
    ok=False
   raw=raw[:len(raw)-len(kb)]if kb else raw
  it=raw
  if it!=body:
   ok=False
  iS=cP(it,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if iS is None:
   ok=False;iS=b""
  l6=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iS)!=l6:
   ok=False
  if alphabet_mode=="check":
   if len(iS)<4:
    ok=False;iS=b""
   else:
    body,chk=(iS[:-4],iS[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iS=body
  if iS!=payload:
   ok=False
  if len(iS)!=data_bytes:
   ok=False
  fork=iS
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f8=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f8-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lU=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lU+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lU))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kh/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kh\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 o7=((0,n,"octal",data_mode,n,8*len(ki),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kj,member_name,line_size,alphabet_mode,line_size,
  data_bytes,o2,len(ki),lV,o4,byte_pad,len
  (text),lV,o2,kq,len(kb),len(
  kb),len(text),line_size,data_mode,len(ki),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kj.encode()),tuple(kc.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ki)),("data_bytes",data_bytes),("lines",
  o2),("encoded_chars",lV),("line_breaks",o4),(
  "escape_count",kq),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",oH)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",j2),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  nl),("digit_distribution",pt),("other_body_chars",
  sc),("body_chars",lV))
 return{"total":total,"header":kh,"preamble":kh,
  "payload":iT,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  o7,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o4,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kh,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o4,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o4,"archive_pad_bytes":o4,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(o2,lV,o4,lV),
  "trailer_hex":(tuple(kb),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ki),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ki),"main_block":len
  (ki),"file_block":len(ki),"archive_block_bytes":len(
  ki)+len(kb),"dir_offset":len(ki),
  "dir_length":o2,"offsets":(len(ki),),"header_bytes":
  ki,"octal_text":text,"escape_chars":kq,"octal_data":
  payload,"octal_encoded":sS}
dN=("octalesc",)
def jm(byte,mode):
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
def go(data,mode):
 return"".join(jm(byte,mode)for byte in data).encode("ascii")
def hx(mode):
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
def nF(raw,mode):
 m4=mode in dN;dist=[0]*(8 if m4 else 16);ent=0
 first= -1;dollar=0;quote=0;nN=0;u_count=0;x_count=0;ky=0;ov=0
 pat=hx(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);nN+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if m4:
    ky+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    ov+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-nN-u_count-x_count-ky-ov
 return(dollar,quote,nN,u_count,x_count,ky,ent,first,
  ov,tuple(dist),other)
def eA(data,mode,line_size,eol):
 raw=go(data,mode)
 (dollar,quote,nN,u_count,x_count,ky,ent,first,ov,
  dist,other)=nF(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=jm(byte,mode).encode("ascii")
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
 o4=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,nN,u_count,x_count,ky,ent,first,
  o4,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,ov,dist,other)
 return body,encoded_chars,stats,lines
def jl(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return eA(data,alphabet_mode,line_size,eol)
def dV(body,mode,line_size,eol,oF):
 if not body:
  return b""if not oF else None
 qy=[];pos=0
 for idx,ln in enumerate(oF):
  sG=body[pos:pos+ln]
  if len(sG)!=ln:
   return None
  pos+=ln;qy.append(sG)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qy:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qy)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=hx(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in dN:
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
 back=bytes(out);again,_c,_s,_l=eA(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def qX(seq,line_size=64,alphabet_mode="primary",iR=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hH(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nT(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pw=(data_bits+7)//8;data_bytes=dict_bytes+pw
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pw*8-data_bits)).to_bytes(pw,"big")if pw else b""
  else:
   sym=bytes(pw)
  payload=dictionary+sym;byte_pad=pw*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kj=(f"-----begin {member_name}-----")
  kc=(f"-----end {member_name}-----")
 else:
  kj=(f"-----BEGIN {member_name}-----")
  kc=(f"-----END {member_name}-----")
 ki=kj.encode()+eol;kb=kc.encode()+eol
 sS,lV,stats,lines=jl(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,oH,u_count,x_count,octal_digit_count,
  kq,j2,o4,ld,max_line_len,mean_line_len
  ,nl,pt,sc)=stats
 o2=len(lines)
 rv=container_mode in("no_header_footer","header_footer_excluded")
 mj=b""if rv else ki
 mk=b""if rv else kb;body=sS+(eol if lines else b"")
 text=mj+body+mk
 split={"header":0 if rv else 8*len(kj),"header_crlf":0 if
  rv else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*oH,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  nl,"other_body_chars":8*sc,"line_crlfs":8*len(eol)*
  o4,"final_crlf":8*len(eol)if lines else 0,"footer":0 if rv
  else 8*len(kc),"footer_crlf":0 if rv else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iT=data_bits;kh=total-iT;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rv:
   if not raw.startswith(ki):
    ok=False
   raw=raw[len(ki):]
   if not raw.endswith(kb):
    ok=False
   raw=raw[:len(raw)-len(kb)]if kb else raw
  it=raw
  if it!=body:
   ok=False
  iS=dV(it,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if iS is None:
   ok=False;iS=b""
  l6=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iS)!=l6:
   ok=False
  if alphabet_mode=="check":
   if len(iS)<4:
    ok=False;iS=b""
   else:
    body,chk=(iS[:-4],iS[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iS=body
  if iS!=payload:
   ok=False
  if len(iS)!=data_bytes:
   ok=False
  fork=iS
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f8=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f8-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lU=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lU+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lU))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kh/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kh\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 o7=((0,n,"hex",data_mode,n,8*len(ki),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kj,member_name,line_size,alphabet_mode,line_size,
  data_bytes,o2,len(ki),lV,o4,byte_pad,len
  (text),lV,o2,kq,len(kb),len(
  kb),len(text),line_size,data_mode,len(ki),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kj.encode()),tuple(kc.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ki)),("data_bytes",data_bytes),("lines",
  o2),("encoded_chars",lV),("line_breaks",o4),(
  "escape_count",kq),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",oH)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",j2),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  nl),("digit_distribution",pt),("other_body_chars",
  sc),("body_chars",lV))
 return{"total":total,"header":kh,"preamble":kh,
  "payload":iT,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  o7,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o4,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kh,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o4,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o4,"archive_pad_bytes":o4,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(o2,lV,o4,lV),
  "trailer_hex":(tuple(kb),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ki),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ki),"main_block":len
  (ki),"file_block":len(ki),"archive_block_bytes":len(
  ki)+len(kb),"dir_offset":len(ki),
  "dir_length":o2,"offsets":(len(ki),),"header_bytes":
  ki,"hex_text":text,"escape_chars":kq,"hex_data":
  payload,"hex_encoded":sS}
gf=("primary","boundary","check","minimal","prefix0b",
 "grouped","chrprint")
cu=("octalesc",)
def fB(byte,mode):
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
def dQ(data,mode):
 return"".join(fB(byte,mode)for byte in data).encode("ascii")
def eu(mode):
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
def fz(m,mode):
 if mode=="grouped":
  return m.group(1)+m.group(2)
 return m.group(1)
def hs(raw,mode):
 jM=mode in gf;m4=mode in cu
 if jM:
  dist=[0]*2
 elif m4:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;b_count=0;one_count=0;nN=0;zero_count=0;x_count=0
 ky=0;ov=0;h6=0;pat=eu(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=fz(m,mode);b_count+=token.count(98)
   nN+=token.count(92);x_count+=token.count(120)
   if jM:
    h6+=len(digits);zero_count+=digits.count(48)
    one_count+=digits.count(49);dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif m4:
    ky+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    ov+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-b_count-one_count-nN-zero_count-x_count-ky\
  -ov
 return(b_count,one_count,nN,zero_count,x_count,ky,ent,
  first,ov,tuple(dist),other,h6)
def cM(data,mode,line_size,eol):
 raw=dQ(data,mode)
 (b_count,one_count,nN,zero_count,x_count,ky,ent,first,
  ov,dist,other,h6)=hs(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=fB(byte,mode).encode("ascii")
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
 o4=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(b_count,one_count,nN,zero_count,x_count,ky,ent,
  first,o4,encoded_chars,max(phys)if phys else 0,round(sum(phys)/
  len(phys),12)if phys else 0.0,ov,dist,other,h6)
 return body,encoded_chars,stats,lines
def fA(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cM(data,alphabet_mode,line_size,eol)
def cv(body,mode,line_size,eol,oF):
 if not body:
  return b""if not oF else None
 qy=[];pos=0
 for idx,ln in enumerate(oF):
  sG=body[pos:pos+ln]
  if len(sG)!=ln:
   return None
  pos+=ln;qy.append(sG)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qy:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qy)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=eu(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=fz(m,mode)
   if mode in gf:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in cu:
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
 back=bytes(out);again,_c,_s,_l=cM(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def jL(seq,line_size=64,alphabet_mode="primary",iR=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hH(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nT(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pw=(data_bits+7)//8;data_bytes=dict_bytes+pw
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pw*8-data_bits)).to_bytes(pw,"big")if pw else b""
  else:
   sym=bytes(pw)
  payload=dictionary+sym;byte_pad=pw*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kj=(f"-----begin {member_name}-----")
  kc=(f"-----end {member_name}-----")
 else:
  kj=(f"-----BEGIN {member_name}-----")
  kc=(f"-----END {member_name}-----")
 ki=kj.encode()+eol;kb=kc.encode()+eol
 sS,lV,stats,lines=fA(payload,alphabet_mode,
  line_size,eol)
 (b_count,one_count,oH,zero_count,x_count,octal_digit_count,
  kq,j2,o4,ld,max_line_len,mean_line_len
  ,nl,pt,sc,binary_digit_count)=stats
 o2=len(lines)
 rv=container_mode in("no_header_footer","header_footer_excluded")
 mj=b""if rv else ki
 mk=b""if rv else kb;body=sS+(eol if lines else b"")
 text=mj+body+mk
 split={"header":0 if rv else 8*len(kj),"header_crlf":0 if
  rv else 8*len(eol),"b_chars":8*b_count,"one_bit_chars":8*
  one_count,"backslash_chars":8*oH,"zero_bit_chars":8*zero_count,
  "x_chars":8*x_count,"octal_digit_chars":8*octal_digit_count,
  "hex_digit_chars":8*nl,"other_body_chars":8*sc,
  "line_crlfs":8*len(eol)*o4,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if rv else 8*len(kc),"footer_crlf":0 if
  rv else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iT=data_bits;kh=total-iT;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rv:
   if not raw.startswith(ki):
    ok=False
   raw=raw[len(ki):]
   if not raw.endswith(kb):
    ok=False
   raw=raw[:len(raw)-len(kb)]if kb else raw
  it=raw
  if it!=body:
   ok=False
  iS=cv(it,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if iS is None:
   ok=False;iS=b""
  l6=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iS)!=l6:
   ok=False
  if alphabet_mode=="check":
   if len(iS)<4:
    ok=False;iS=b""
   else:
    body,chk=(iS[:-4],iS[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iS=body
  if iS!=payload:
   ok=False
  if len(iS)!=data_bytes:
   ok=False
  fork=iS
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f8=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f8-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lU=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lU+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lU))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kh/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kh\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 o7=((0,n,"binary",data_mode,n,8*len(ki),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kj,member_name,line_size,alphabet_mode,line_size,
  data_bytes,o2,len(ki),lV,o4,byte_pad,len
  (text),lV,o2,kq,len(kb),len(
  kb),len(text),line_size,data_mode,len(ki),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kj.encode()),tuple(kc.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ki)),("data_bytes",data_bytes),("lines",
  o2),("encoded_chars",lV),("line_breaks",o4),(
  "escape_count",kq),("text_bytes",len(text)),("b_count",b_count
  ),("one_count",one_count),("backslash_count",oH),("zero_count",
  zero_count),("x_count",x_count),("octal_digit_count",octal_digit_count)
  ,("first_escape_pos",j2),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",nl),(
  "digit_distribution",pt),("other_body_chars",sc),(
  "body_chars",lV),("binary_digit_count",binary_digit_count))
 return{"total":total,"header":kh,"preamble":kh,
  "payload":iT,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  o7,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o4,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kh,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o4,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o4,"archive_pad_bytes":o4,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(o2,lV,o4,lV),
  "trailer_hex":(tuple(kb),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ki),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ki),"main_block":len
  (ki),"file_block":len(ki),"archive_block_bytes":len(
  ki)+len(kb),"dir_offset":len(ki),
  "dir_length":o2,"offsets":(len(ki),),"header_bytes":
  ki,"binary_text":text,"escape_chars":kq,"binary_data"
  :payload,"binary_encoded":sS}
fg=("primary","boundary","check","minimal","chrprint")
b8=("primary","boundary","check","minimal","chrprint",
 "dent")
bY=("binesc",)
b9=("octalesc",)
def ez(byte,mode):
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
def da(data,mode):
 return"".join(ez(byte,mode)for byte in data).encode("ascii"
  )
def dS(mode):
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
def ex(m,mode):
 return m.group(1)
def gj(raw,mode):
 il=mode in b8;jM=mode in bY
 m4=mode in b9
 if il:
  dist=[0]*10
 elif jM:
  dist=[0]*2
 elif m4:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;d_count=0;decimal_digit_count=0;nN=0;binary_digit_count=0
 x_count=0;ky=0;ov=0;pat=dS(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=ex(m,mode);d_count+=token.count(100)
   nN+=token.count(92);x_count+=token.count(120)
   if il:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif jM:
    binary_digit_count+=len(digits);dist[0]+=digits.count(48)
    dist[1]+=digits.count(49)
   elif m4:
    ky+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    ov+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-d_count-decimal_digit_count-nN-binary_digit_count-x_count\
  -ky-ov
 total_digit_count=decimal_digit_count+binary_digit_count+ky+ov
 return(d_count,decimal_digit_count,nN,binary_digit_count,x_count,
  ky,ent,first,ov,tuple(dist),other,total_digit_count)
def cw(data,mode,line_size,eol):
 raw=da(data,mode)
 (d_count,decimal_digit_count,nN,binary_digit_count,x_count,
  ky,ent,first,ov,dist,other,total_digit_count)=gj(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=ez(byte,mode).encode("ascii")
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
 o4=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(d_count,decimal_digit_count,nN,binary_digit_count,x_count,
  ky,ent,first,o4,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,ov,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def ey(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cw(data,alphabet_mode,line_size,eol)
def cf(body,mode,line_size,eol,oF):
 if not body:
  return b""if not oF else None
 qy=[];pos=0
 for idx,ln in enumerate(oF):
  sG=body[pos:pos+ln]
  if len(sG)!=ln:
   return None
  pos+=ln;qy.append(sG)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qy:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qy)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=dS(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=ex(m,mode)
   if mode in fg:
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in bY:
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
 back=bytes(out);again,_c,_s,_l=cw(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def ik(seq,line_size=64,alphabet_mode="primary",iR=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hH(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nT(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pw=(data_bits+7)//8;data_bytes=dict_bytes+pw
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pw*8-data_bits)).to_bytes(pw,"big")if pw else b""
  else:
   sym=bytes(pw)
  payload=dictionary+sym;byte_pad=pw*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kj=(f"-----begin {member_name}-----")
  kc=(f"-----end {member_name}-----")
 else:
  kj=(f"-----BEGIN {member_name}-----")
  kc=(f"-----END {member_name}-----")
 ki=kj.encode()+eol;kb=kc.encode()+eol
 sS,lV,stats,lines=ey(payload,alphabet_mode,
  line_size,eol)
 (d_count,decimal_digit_count,oH,binary_digit_count,x_count,
  octal_digit_count,kq,j2,o4,ld,
  max_line_len,mean_line_len,nl,pt,sc,
  total_digit_count)=stats
 o2=len(lines)
 rv=container_mode in("no_header_footer","header_footer_excluded")
 mj=b""if rv else ki
 mk=b""if rv else kb;body=sS+(eol if lines else b"")
 text=mj+body+mk
 split={"header":0 if rv else 8*len(kj),"header_crlf":0 if
  rv else 8*len(eol),"d_chars":8*d_count,"decimal_digit_chars":8*
  decimal_digit_count,"backslash_chars":8*oH,"binary_digit_chars":
  8*binary_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*nl,"other_body_chars":8*
  sc,"line_crlfs":8*len(eol)*o4,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if rv else 8*len(kc),
  "footer_crlf":0 if rv else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iT=data_bits;kh=total-iT;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rv:
   if not raw.startswith(ki):
    ok=False
   raw=raw[len(ki):]
   if not raw.endswith(kb):
    ok=False
   raw=raw[:len(raw)-len(kb)]if kb else raw
  it=raw
  if it!=body:
   ok=False
  iS=cf(it,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if iS is None:
   ok=False;iS=b""
  l6=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iS)!=l6:
   ok=False
  if alphabet_mode=="check":
   if len(iS)<4:
    ok=False;iS=b""
   else:
    body,chk=(iS[:-4],iS[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iS=body
  if iS!=payload:
   ok=False
  if len(iS)!=data_bytes:
   ok=False
  fork=iS
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f8=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f8-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lU=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lU+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lU))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kh/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kh\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 o7=((0,n,"decimal",data_mode,n,8*len(ki),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kj,member_name,line_size,alphabet_mode,line_size,
  data_bytes,o2,len(ki),lV,o4,byte_pad,len
  (text),lV,o2,kq,len(kb),len(
  kb),len(text),line_size,data_mode,len(ki),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kj.encode()),tuple(kc.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ki)),("data_bytes",data_bytes),("lines",
  o2),("encoded_chars",lV),("line_breaks",o4),(
  "escape_count",kq),("text_bytes",len(text)),("d_count",d_count
  ),("decimal_digit_count",decimal_digit_count),("backslash_count",
  oH),("binary_digit_count",binary_digit_count),("x_count",x_count
  ),("octal_digit_count",octal_digit_count),("first_escape_pos",
  j2),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",nl),("digit_distribution",
  pt),("other_body_chars",sc),("body_chars",lV),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":kh,"preamble":kh,
  "payload":iT,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  o7,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o4,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kh,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o4,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o4,"archive_pad_bytes":o4,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(o2,lV,o4,lV),
  "trailer_hex":(tuple(kb),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ki),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ki),"main_block":len
  (ki),"file_block":len(ki),"archive_block_bytes":len(
  ki)+len(kb),"dir_offset":len(ki),
  "dir_length":o2,"offsets":(len(ki),),"header_bytes":
  ki,"decimal_text":text,"escape_chars":kq,
  "decimal_data":payload,"decimal_encoded":sS}
fo=("primary","boundary","check","minimal","chrprint")
cd=("primary","boundary","check","minimal","chrprint")
bL=("descesc","dent")
b0=("binesc",)
ce=("octalesc",)
def eN(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def d4(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def eP(byte,mode):
 if mode=="minimal":
  return"\\t"+d4(byte)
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
  return"\\t"+eN(byte)
 return"\\t"+eN(byte)
def di(data,mode):
 return"".join(eP(byte,mode)for byte in data).encode("ascii"
  )
def d5(mode):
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
def cW(m,mode):
 return m.group(1)
def gz(raw,mode):
 i7=mode in cd
 il=mode in bL
 jM=mode in b0;m4=mode in ce
 if i7:
  dist=[0]*3
 elif il:
  dist=[0]*10
 elif jM:
  dist=[0]*2
 elif m4:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;t_count=0;ternary_digit_count=0;nN=0;decimal_digit_count=0
 x_count=0;ky=0;ov=0;pat=d5(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=cW(m,mode)
   t_count+=token.count(116);nN+=token.count(92);x_count+=token.count(120)
   if i7:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif il:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif jM:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif m4:
    ky+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    ov+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-t_count-ternary_digit_count-nN-decimal_digit_count\
  -x_count-ky-ov
 total_digit_count=ternary_digit_count+decimal_digit_count+ky+ov
 return(t_count,ternary_digit_count,nN,decimal_digit_count,x_count
  ,ky,ent,first,ov,tuple(dist),other,total_digit_count)
def cB(data,mode,line_size,eol):
 raw=di(data,mode)
 (t_count,ternary_digit_count,nN,decimal_digit_count,x_count,
  ky,ent,first,ov,dist,other,total_digit_count)=gz(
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
 o4=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(t_count,ternary_digit_count,nN,decimal_digit_count,x_count
  ,ky,ent,first,o4,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,ov,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def eO(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cB(data,alphabet_mode,line_size,eol)
def ck(body,mode,line_size,eol,oF):
 if not body:
  return b""if not oF else None
 qy=[];pos=0
 for idx,ln in enumerate(oF):
  sG=body[pos:pos+ln]
  if len(sG)!=ln:
   return None
  pos+=ln;qy.append(sG)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qy:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qy)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=d5(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=cW(m,mode)
   if mode in fo:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in b0:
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
 back=bytes(out);again,_c,_s,_l=cB(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def i6(seq,line_size=64,alphabet_mode="primary",iR=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hH(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nT(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pw=(data_bits+7)//8;data_bytes=dict_bytes+pw
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pw*8-data_bits)).to_bytes(pw,"big")if pw else b""
  else:
   sym=bytes(pw)
  payload=dictionary+sym;byte_pad=pw*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kj=(f"-----begin {member_name}-----")
  kc=(f"-----end {member_name}-----")
 else:
  kj=(f"-----BEGIN {member_name}-----")
  kc=(f"-----END {member_name}-----")
 ki=kj.encode()+eol;kb=kc.encode()+eol
 sS,lV,stats,lines=eO(payload,alphabet_mode,
  line_size,eol)
 (t_count,ternary_digit_count,oH,decimal_digit_count,x_count,
  octal_digit_count,kq,j2,o4,ld,
  max_line_len,mean_line_len,nl,pt,sc,
  total_digit_count)=stats
 o2=len(lines)
 rv=container_mode in("no_header_footer","header_footer_excluded")
 mj=b""if rv else ki
 mk=b""if rv else kb;body=sS+(eol if lines else b"")
 text=mj+body+mk
 split={"header":0 if rv else 8*len(kj),"header_crlf":0 if
  rv else 8*len(eol),"t_chars":8*t_count,"ternary_digit_chars":8*
  ternary_digit_count,"backslash_chars":8*oH,"decimal_digit_chars"
  :8*decimal_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*nl,"other_body_chars":8*
  sc,"line_crlfs":8*len(eol)*o4,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if rv else 8*len(kc),
  "footer_crlf":0 if rv else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iT=data_bits;kh=total-iT;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rv:
   if not raw.startswith(ki):
    ok=False
   raw=raw[len(ki):]
   if not raw.endswith(kb):
    ok=False
   raw=raw[:len(raw)-len(kb)]if kb else raw
  it=raw
  if it!=body:
   ok=False
  iS=ck(it,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if iS is None:
   ok=False;iS=b""
  l6=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iS)!=l6:
   ok=False
  if alphabet_mode=="check":
   if len(iS)<4:
    ok=False;iS=b""
   else:
    body,chk=(iS[:-4],iS[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iS=body
  if iS!=payload:
   ok=False
  if len(iS)!=data_bytes:
   ok=False
  fork=iS
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f8=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f8-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lU=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lU+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lU))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kh/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kh\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 o7=((0,n,"ternary",data_mode,n,8*len(ki),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kj,member_name,line_size,alphabet_mode,line_size,
  data_bytes,o2,len(ki),lV,o4,byte_pad,len
  (text),lV,o2,kq,len(kb),len(
  kb),len(text),line_size,data_mode,len(ki),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kj.encode()),tuple(kc.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ki)),("data_bytes",data_bytes),("lines",
  o2),("encoded_chars",lV),("line_breaks",o4),(
  "escape_count",kq),("text_bytes",len(text)),("t_count",t_count
  ),("ternary_digit_count",ternary_digit_count),("backslash_count",
  oH),("decimal_digit_count",decimal_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  j2),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",nl),("digit_distribution",
  pt),("other_body_chars",sc),("body_chars",lV),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":kh,"preamble":kh,
  "payload":iT,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  o7,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o4,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kh,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o4,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o4,"archive_pad_bytes":o4,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(o2,lV,o4,lV),
  "trailer_hex":(tuple(kb),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ki),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ki),"main_block":len
  (ki),"file_block":len(ki),"archive_block_bytes":len(
  ki)+len(kb),"dir_offset":len(ki),
  "dir_length":o2,"offsets":(len(ki),),"header_bytes":
  ki,"ternary_text":text,"escape_chars":kq,
  "ternary_data":payload,"ternary_encoded":sS}
c9=("primary","boundary","check","minimal","chrprint")
bA=("primary","boundary","check","minimal",
 "chrprint")
bu=("ternesc",)
bt=("descesc","dent")
bx=("binesc",)
bB=("octalesc",)
def cQ(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def cy(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def br(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def cS(byte,mode):
 if mode=="minimal":
  return"\\q"+cy(byte)
 if mode=="ternesc":
  return"\\t"+br(byte)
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
  return"\\q"+cQ(byte)
 return"\\q"+cQ(byte)
def cg(data,mode):
 return"".join(cS(byte,mode)for byte in data).encode(
  "ascii")
def cz(mode):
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
def b2(m,mode):
 return m.group(1)
def dY(raw,mode):
 fa=mode in bA
 i7=mode in bu
 il=mode in bt
 jM=mode in bx
 m4=mode in bB
 if fa:
  dist=[0]*4
 elif i7:
  dist=[0]*3
 elif il:
  dist=[0]*10
 elif jM:
  dist=[0]*2
 elif m4:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;q_count=0;quaternary_digit_count=0;nN=0;ternary_digit_count=0
 x_count=0;ky=0;ov=0;pat=cz(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=b2(m,mode)
   q_count+=token.count(113);nN+=token.count(92);x_count+=token.count(120)
   if fa:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif i7:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif il:
    for c in digits:
     dist[c-48]+=1
   elif jM:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif m4:
    ky+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    ov+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-q_count-quaternary_digit_count-nN-ternary_digit_count\
  -x_count-ky-ov
 total_digit_count=quaternary_digit_count+ternary_digit_count+ky\
  +ov
 return(q_count,quaternary_digit_count,nN,ternary_digit_count,
  x_count,ky,ent,first,ov,tuple(dist),other,
  total_digit_count)
def bU(data,mode,line_size,eol):
 raw=cg(data,mode)
 (q_count,quaternary_digit_count,nN,ternary_digit_count,x_count,
  ky,ent,first,ov,dist,other,total_digit_count)=dY(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=cS(byte,mode).encode("ascii")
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
 o4=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(q_count,quaternary_digit_count,nN,ternary_digit_count,
  x_count,ky,ent,first,o4,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,ov,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def cR(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bU(data,alphabet_mode,line_size,eol)
def bF(body,mode,line_size,eol,oF):
 if not body:
  return b""if not oF else None
 qy=[];pos=0
 for idx,ln in enumerate(oF):
  sG=body[pos:pos+ln]
  if len(sG)!=ln:
   return None
  pos+=ln;qy.append(sG)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qy:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qy)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=cz(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=b2(m,mode)
   if mode in c9:
    value=int(digits,4)
   elif mode in bu:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in bx:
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
 back=bytes(out);again,_c,_s,_l=bU(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def e9(seq,line_size=64,alphabet_mode="primary",iR
 ="primary",line_mode="crlf",label_mode="primary",container_mode=
 "primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hH(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nT(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pw=(data_bits+7)//8;data_bytes=dict_bytes+pw
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pw*8-data_bits)).to_bytes(pw,"big")if pw else b""
  else:
   sym=bytes(pw)
  payload=dictionary+sym;byte_pad=pw*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kj=(f"-----begin {member_name}-----")
  kc=(f"-----end {member_name}-----")
 else:
  kj=(f"-----BEGIN {member_name}-----")
  kc=(f"-----END {member_name}-----")
 ki=kj.encode()+eol;kb=kc.encode()+eol
 sS,lV,stats,lines=cR(payload,alphabet_mode,
  line_size,eol)
 (q_count,quaternary_digit_count,oH,ternary_digit_count,x_count,
  octal_digit_count,kq,j2,o4,ld,
  max_line_len,mean_line_len,nl,pt,sc,
  total_digit_count)=stats
 o2=len(lines)
 rv=container_mode in("no_header_footer","header_footer_excluded")
 mj=b""if rv else ki
 mk=b""if rv else kb;body=sS+(eol if lines else b"")
 text=mj+body+mk
 split={"header":0 if rv else 8*len(kj),"header_crlf":0 if
  rv else 8*len(eol),"q_chars":8*q_count,"quaternary_digit_chars":8
  *quaternary_digit_count,"backslash_chars":8*oH,
  "ternary_digit_chars":8*ternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*nl,
  "other_body_chars":8*sc,"line_crlfs":8*len(eol)*o4,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if rv else 8*
  len(kc),"footer_crlf":0 if rv else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iT=data_bits;kh=total-iT;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rv:
   if not raw.startswith(ki):
    ok=False
   raw=raw[len(ki):]
   if not raw.endswith(kb):
    ok=False
   raw=raw[:len(raw)-len(kb)]if kb else raw
  it=raw
  if it!=body:
   ok=False
  iS=bF(it,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if iS is None:
   ok=False;iS=b""
  l6=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iS)!=l6:
   ok=False
  if alphabet_mode=="check":
   if len(iS)<4:
    ok=False;iS=b""
   else:
    body,chk=(iS[:-4],iS[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iS=body
  if iS!=payload:
   ok=False
  if len(iS)!=data_bytes:
   ok=False
  fork=iS
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f8=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f8-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lU=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lU+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lU))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kh/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kh\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 o7=((0,n,"quaternary",data_mode,n,8*len(ki),8*data_bytes
  ,byte_pad,data_bytes),)
 header_vals=(kj,member_name,line_size,alphabet_mode,line_size,
  data_bytes,o2,len(ki),lV,o4,byte_pad,len
  (text),lV,o2,kq,len(kb),len(
  kb),len(text),line_size,data_mode,len(ki),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kj.encode()),tuple(kc.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ki)),("data_bytes",data_bytes),("lines",
  o2),("encoded_chars",lV),("line_breaks",o4),(
  "escape_count",kq),("text_bytes",len(text)),("q_count",q_count
  ),("quaternary_digit_count",quaternary_digit_count),("backslash_count",
  oH),("ternary_digit_count",ternary_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  j2),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",nl),("digit_distribution",
  pt),("other_body_chars",sc),("body_chars",lV),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":kh,"preamble":kh,
  "payload":iT,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  o7,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o4,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kh,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o4,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o4,"archive_pad_bytes":o4,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(o2,lV,o4,lV),
  "trailer_hex":(tuple(kb),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ki),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ki),"main_block":len
  (ki),"file_block":len(ki),"archive_block_bytes":len(
  ki)+len(kb),"dir_offset":len(ki),
  "dir_length":o2,"offsets":(len(ki),),"header_bytes":
  ki,"quaternary_text":text,"escape_chars":kq,
  "quaternary_data":payload,"quaternary_encoded":sS}
fm=("primary","boundary","check","minimal","chrprint")
ca=("primary","boundary","check","minimal","chrprint")
bv=("quatesc",)
bK=("ternesc",)
bJ=("descesc","dent")
bZ=("binesc",)
cb=("octalesc",)
def eG(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def dZ(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def bs(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def bG(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def eI(byte,mode):
 if mode=="minimal":
  return"\\5"+dZ(byte)
 if mode=="quatesc":
  return"\\q"+bs(byte)
 if mode=="ternesc":
  return"\\t"+bG(byte)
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
  return"\\5"+eG(byte)
 return"\\5"+eG(byte)
def df(data,mode):
 return"".join(eI(byte,mode)for byte in data).encode("ascii"
  )
def d0(mode):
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
def cT(m,mode):
 return m.group(1)
def gs(raw,mode):
 iW=mode in ca
 fa=mode in bv
 i7=mode in bK
 il=mode in bJ
 jM=mode in bZ;m4=mode in cb
 if iW:
  dist=[0]*5
 elif fa:
  dist=[0]*4
 elif i7:
  dist=[0]*3
 elif il:
  dist=[0]*10
 elif jM:
  dist=[0]*2
 elif m4:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;five_count=0;senary_digit_count=0;nN=0
 quaternary_digit_count=0;x_count=0;ky=0;ov=0
 pat=d0(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=cT(m,mode)
   if iW:
    five_count+=token.count(53)
   nN+=token.count(92);x_count+=token.count(120)
   if iW:
    senary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif fa:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif i7:
    for c in digits:
     dist[c-48]+=1
   elif il:
    for c in digits:
     dist[c-48]+=1
   elif jM:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif m4:
    ky+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    ov+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-five_count-senary_digit_count-nN-quaternary_digit_count\
  -x_count-ky-ov
 total_digit_count=senary_digit_count+quaternary_digit_count+ky+ov
 return(five_count,senary_digit_count,nN,quaternary_digit_count,
  x_count,ky,ent,first,ov,tuple(dist),other,
  total_digit_count)
def cA(data,mode,line_size,eol):
 raw=df(data,mode)
 (five_count,senary_digit_count,nN,quaternary_digit_count,x_count,
  ky,ent,first,ov,dist,other,total_digit_count)=gs(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=eI(byte,mode).encode("ascii")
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
 o4=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(five_count,senary_digit_count,nN,quaternary_digit_count,
  x_count,ky,ent,first,o4,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,ov,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def eH(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cA(data,alphabet_mode,line_size,eol)
def cj(body,mode,line_size,eol,oF):
 if not body:
  return b""if not oF else None
 qy=[];pos=0
 for idx,ln in enumerate(oF):
  sG=body[pos:pos+ln]
  if len(sG)!=ln:
   return None
  pos+=ln;qy.append(sG)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qy:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qy)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=d0(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=cT(m,mode)
   if mode in fm:
    value=int(digits,5)
   elif mode in bv:
    value=int(digits,4)
   elif mode in bK:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in bZ:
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
 back=bytes(out);again,_c,_s,_l=cA(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def iV(seq,line_size=64,alphabet_mode="primary",iR=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hH(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nT(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pw=(data_bits+7)//8;data_bytes=dict_bytes+pw
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pw*8-data_bits)).to_bytes(pw,"big")if pw else b""
  else:
   sym=bytes(pw)
  payload=dictionary+sym;byte_pad=pw*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kj=(f"-----begin {member_name}-----")
  kc=(f"-----end {member_name}-----")
 else:
  kj=(f"-----BEGIN {member_name}-----")
  kc=(f"-----END {member_name}-----")
 ki=kj.encode()+eol;kb=kc.encode()+eol
 sS,lV,stats,lines=eH(payload,alphabet_mode,
  line_size,eol)
 (five_count,senary_digit_count,oH,quaternary_digit_count,x_count,
  octal_digit_count,kq,j2,o4,ld,
  max_line_len,mean_line_len,nl,pt,sc,
  total_digit_count)=stats
 o2=len(lines)
 rv=container_mode in("no_header_footer","header_footer_excluded")
 mj=b""if rv else ki
 mk=b""if rv else kb;body=sS+(eol if lines else b"")
 text=mj+body+mk
 split={"header":0 if rv else 8*len(kj),"header_crlf":0 if
  rv else 8*len(eol),"five_chars":8*five_count,"senary_digit_chars"
  :8*senary_digit_count,"backslash_chars":8*oH,
  "quaternary_digit_chars":8*quaternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*nl,
  "other_body_chars":8*sc,"line_crlfs":8*len(eol)*o4,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if rv else 8*
  len(kc),"footer_crlf":0 if rv else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iT=data_bits;kh=total-iT;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rv:
   if not raw.startswith(ki):
    ok=False
   raw=raw[len(ki):]
   if not raw.endswith(kb):
    ok=False
   raw=raw[:len(raw)-len(kb)]if kb else raw
  it=raw
  if it!=body:
   ok=False
  iS=cj(it,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if iS is None:
   ok=False;iS=b""
  l6=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iS)!=l6:
   ok=False
  if alphabet_mode=="check":
   if len(iS)<4:
    ok=False;iS=b""
   else:
    body,chk=(iS[:-4],iS[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iS=body
  if iS!=payload:
   ok=False
  if len(iS)!=data_bytes:
   ok=False
  fork=iS
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f8=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f8-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lU=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lU+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lU))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kh/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kh\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 o7=((0,n,"quinary",data_mode,n,8*len(ki),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kj,member_name,line_size,alphabet_mode,line_size,
  data_bytes,o2,len(ki),lV,o4,byte_pad,len
  (text),lV,o2,kq,len(kb),len(
  kb),len(text),line_size,data_mode,len(ki),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kj.encode()),tuple(kc.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ki)),("data_bytes",data_bytes),("lines",
  o2),("encoded_chars",lV),("line_breaks",o4),(
  "escape_count",kq),("text_bytes",len(text)),("five_count",
  five_count),("senary_digit_count",senary_digit_count),(
  "backslash_count",oH),("quaternary_digit_count",
  quaternary_digit_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",j2),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  nl),("digit_distribution",pt),("other_body_chars",
  sc),("body_chars",lV),("total_digit_count",
  total_digit_count))
 return{"total":total,"header":kh,"preamble":kh,
  "payload":iT,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  o7,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o4,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kh,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o4,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o4,"archive_pad_bytes":o4,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(o2,lV,o4,lV),
  "trailer_hex":(tuple(kb),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ki),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ki),"main_block":len
  (ki),"file_block":len(ki),"archive_block_bytes":len(
  ki)+len(kb),"dir_offset":len(ki),
  "dir_length":o2,"offsets":(len(ki),),"header_bytes":
  ki,"quinary_text":text,"escape_chars":kq,
  "quinary_data":payload,"quinary_encoded":sS}
def cq(seq,line_size=64,alphabet_mode="primary",
 iR="primary",line_mode="crlf",label_mode="primary",
 container_mode="primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hH(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nT(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pw=(data_bits+7)//8;data_bytes=dict_bytes+pw
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pw*8-data_bits)).to_bytes(pw,"big")if pw else b""
  else:
   sym=bytes(pw)
  payload=dictionary+sym;byte_pad=pw*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kj=(f"-----begin {member_name}-----")
  kc=(f"-----end {member_name}-----")
 else:
  kj=(f"-----BEGIN {member_name}-----")
  kc=(f"-----END {member_name}-----")
 ki=kj.encode()+eol;kb=kc.encode()+eol
 sS,lV,stats,lines=bD(payload,
  alphabet_mode,line_size,eol)
 (x_marker_count,octatriacontary_digit_count,oH,
  heptatriacontary_digit_count,x_count,octal_digit_count,kq,
  j2,o4,ld,max_line_len,mean_line_len,nl,
  pt,sc,total_digit_count)=stats
 o2=len(lines)
 rv=container_mode in("no_header_footer","header_footer_excluded")
 mj=b""if rv else ki
 mk=b""if rv else kb;body=sS+(eol if lines else b"")
 text=mj+body+mk
 split={"header":0 if rv else 8*len(kj),"header_crlf":0 if
  rv else 8*len(eol),"x_marker_chars":8*x_marker_count,
  "octatriacontary_digit_chars":8*octatriacontary_digit_count,
  "backslash_chars":8*oH,"heptatriacontary_digit_chars":8*
  heptatriacontary_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*nl,"other_body_chars":8*
  sc,"line_crlfs":8*len(eol)*o4,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if rv else 8*len(kc),
  "footer_crlf":0 if rv else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iT=data_bits;kh=total-iT;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rv:
   if not raw.startswith(ki):
    ok=False
   raw=raw[len(ki):]
   if not raw.endswith(kb):
    ok=False
   raw=raw[:len(raw)-len(kb)]if kb else raw
  it=raw
  if it!=body:
   ok=False
  iS=bo(it,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if iS is None:
   ok=False;iS=b""
  l6=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iS)!=l6:
   ok=False
  if alphabet_mode=="check":
   if len(iS)<4:
    ok=False;iS=b""
   else:
    body,chk=(iS[:-4],iS[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iS=body
  if iS!=payload:
   ok=False
  if len(iS)!=data_bytes:
   ok=False
  fork=iS
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");f8=len(sym)*8;decoded=[]
    for t in range(n):
     shift=f8-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lU=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lU+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lU))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kh/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kh\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 o7=((0,n,"icosididary",data_mode,n,8*len(ki),8*
  data_bytes,byte_pad,data_bytes),)
 header_vals=(kj,member_name,line_size,alphabet_mode,line_size,
  data_bytes,o2,len(ki),lV,o4,byte_pad,len
  (text),lV,o2,kq,len(kb),len(
  kb),len(text),line_size,data_mode,len(ki),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kj.encode()),tuple(kc.
  encode()),tuple(b"-----END"))
 fields=(("header",len(ki)),("data_bytes",data_bytes),("lines",
  o2),("encoded_chars",lV),("line_breaks",o4),(
  "escape_count",kq),("text_bytes",len(text)),("x_marker_count",
  x_marker_count),("octatriacontary_digit_count",
  octatriacontary_digit_count),("backslase_count",oH),(
  "heptatriacontary_digit_count",heptatriacontary_digit_count),("x_count"
  ,x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  j2),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",nl),("digit_distribution",
  pt),("other_body_chars",sc),("body_chars",lV),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":kh,"preamble":kh,
  "payload":iT,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  o7,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o4,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kh,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o4,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o4,"archive_pad_bytes":o4,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(o2,lV,o4,lV),
  "trailer_hex":(tuple(kb),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(ki),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(ki),"main_block":len
  (ki),"file_block":len(ki),"archive_block_bytes":len(
  ki)+len(kb),"dir_offset":len(ki),
  "dir_length":o2,"offsets":(len(ki),),"header_bytes":
  ki,"octatriacontary_text":text,"escape_chars":kq,
  "octatriacontary_data":payload,"octatriacontary_encoded":sS}
def bH(ids):
 key=tuple(ids)
 if key in fk:
  return fk[key]
 result=aY(list(ids));fk[key]=result
 return result
def aY(ids):
 freq=kd(ids);n,v=len(ids),len(freq);vk=vk_of(freq)
 freqs=list(freq.values());v1,v2=vk.get(1,0),vk.get(2,0)
 h=em(freq)if n else 0.0;h_bits=h/math.log(2)
 ln_v=math.log(v)if v>1 else 0.0;even=ratio(h,ln_v)
 plugin=(r12(h),r12(h_bits),r12(h/math.log(10)),r12(math.exp(h))if n else
  0.0,r12(even),r12(1-even)if ln_v>0 else 0.0,r12(ln_v-h)if v else 0.0)
 core=cq(ids)
 bV=float(cq(ids,alphabet_mode=
  "heptatriacontesc")["total"])
 b4=float(cq(ids,alphabet_mode=
  "hexatriacontesc")["total"])
 bW=float(cq(ids,alphabet_mode=
  "pentatriacontesc")["total"])
 bX=float(cq(ids,alphabet_mode=
  "tetratriacontesc")["total"])
 ct=float(cq(ids,alphabet_mode=
  "tritriacontesc")["total"])
 cF=float(cq(ids,alphabet_mode=
  "dotriacontesc")["total"])
 cm=float(cq(ids,alphabet_mode=
  "hentriacontesc")["total"])
 dL=float(cq(ids,alphabet_mode=
  "triacontesc")["total"])
 c4=float(cq(ids,alphabet_mode=
  "enneaicosesc")["total"])
 dG=float(cq(ids,alphabet_mode=
  "octaicosesc")["total"])
 c6=float(cq(ids,alphabet_mode=
  "heptaicosesc")["total"])
 dB=float(cq(ids,alphabet_mode=
  "hexaicosesc")["total"])
 c8=float(cq(ids,alphabet_mode=
  "pentaicosesc")["total"])
 co=float(cq(ids,alphabet_mode=
  "icositetresc")["total"])
 c7=float(cq(ids,alphabet_mode=
  "icositriesc")["total"])
 dC=float(cq(ids,alphabet_mode=
  "icosididesc")["total"])
 dD=float(cq(ids,alphabet_mode=
  "icosihenesc")["total"])
 gT=float(cq(ids,alphabet_mode="icosaesc")[
  "total"])
 dq=float(cq(ids,alphabet_mode=
  "enneaesc")["total"])
 ek=float(cq(ids,alphabet_mode="octaesc")
  ["total"])
 dz=float(cq(ids,alphabet_mode=
  "heptaesc")["total"])
 ec=float(cq(ids,alphabet_mode="hexaesc")
  ["total"])
 dH=float(cq(ids,alphabet_mode=
  "pentaesc")["total"])
 dK=float(cq(ids,alphabet_mode=
  "tetraesc")["total"])
 fc=float(cq(ids,alphabet_mode="triesc")[
  "total"])
 eY=float(cq(ids,alphabet_mode="duoesc")[
  "total"])
 gd=float(cq(ids,alphabet_mode="unesc")[
  "total"])
 iN=float(cq(ids,alphabet_mode="nonesc")[
  "total"])
 f0=float(cq(ids,alphabet_mode="octesc")[
  "total"])
 fb=float(cq(ids,alphabet_mode="septesc")[
  "total"])
 iY=float(cq(ids,alphabet_mode="senesc")[
  "total"])
 g4=float(iV(ids)["total"])
 en=float(e9(ids)["total"])
 hd=float(i6(ids)["total"])
 gE=float(ik(ids)["total"])
 h7=float(jL(ids)["total"])
 ow=float(qX(ids)["total"]);kz=float(m3(ids)["total"])
 kP=float(ng(ids)["total"])
 kD=float(na(ids)["total"]);q2=float(s7(ids)["total"])
 n3=float(qC(ids)["total"]);mt=float(ou(ids)["total"])
 no=float(pD(ids)["total"]);ns=float(pF(ids)["total"])
 m8=float(pa(ids)["total"]);o6=float(rH(ids)["total"])
 rL=float(tA(ids)["total"]);h4=float(jI(ids)["total"])
 pL=float(sm(ids)["total"])
 hX=float(jD(ids)["total"])
 hZ=float(jF(ids)["total"])
 hY=float(jE(ids)["total"])
 h3=float(jH(ids)["total"])
 hV=float(jB(ids)["total"])
 hW=float(jC(ids)["total"])
 h0=float(jG(ids)["total"])
 nx=float(pK(ids)["total"]);pJ=float(sk(ids)["total"])
 pG=float(sh(ids)["total"]);oy=float(qZ(ids)["total"])
 ox=float(qY(ids)["total"]);os=float(qV(ids)["total"])
 pH=float(si(ids)["total"]);o5=float(rG(ids)["total"])
 pQ=float(so(ids)["total"]);nL=float(ql(ids)["total"])
 oE=float(q8(ids)["total"]);nM=float(qm(ids)["total"])
 nS=float(qu(ids)["total"]);pf=float(rM(ids)["total"])
 qk=float(sy(ids)["total"]);lT=float(n2(ids)["total"])
 pz=float(sb(ids)["total"])
 iZ=float(kN(ids)["total"])
 pO=float(sn(ids)["total"]);ny=float(pP(ids)["total"])
 mn=float(ot(ids)["total"]);sl=float(t6(ids)["total"])
 jR=float(lG(ids)["total"]);oT=float(rn(ids)["total"])
 fN=float(gA(ids,0.5)[0])if n else 0.0
 kt=float(mL(ids)["total"])
 mM=float(oR(ids)["total"]);mJ=float(oO(ids)["total"])
 oN=float(rj(ids)["total"]);mK=float(oP(ids)["total"])
 oQ=float(rl(ids)["total"])
 i2=float(kS(ids)["total"])
 oM=float(rg(ids)["total"]);nz=float(pR(ids)["total"])
 h9=float(jQ(ids)["total"])
 gF=float(im(ids)["total"]);b_lz=float(core["total"])
 per_token=ratio(b_lz,n);occ_lengths=core["allocated"];sQ=lY(ids)
 pm_c=tv(ids);gol=kf(ids);rans_c=pe(ids);tans_c=py(ids)
 oD,_,_=iz(freq)
 mv=float(sum(f*oD[x]for x,f in freq.items()))
 g9=float(sum(f*(0 if f==n else math.ceil(-math.log2(f/n)))for
  f in freq.values()))if n else 0.0
 s8=n*h_bits;_,ri=tc(ids);bwt=qt(ids);ppm=rJ(ids)
 ctw=qD(ids);rep=f4(ids);dmc=qJ(ids)
 mN=float(oS(ids)["total"])
 iP=[("octatriacontary",b_lz),("heptatriacontary",
  bV),("hexatriacontary",b4),(
  "pentatriacontary",bW),("tetratriacontary",
  bX),("tritriacontary",ct),(
  "dotriacontary",cF),("hentriacontary",
  cm),("triacontary",dL),("enneaicosary"
  ,c4),("octaicosary",dG),("heptaicosary",
  c6),("hexaicosary",dB),("pentaicosary",
  c8),("icositetradary",co),(
  "icositridary",c7),("icosididary",dC),(
  "icosihenary",dD),("icosary",gT),(
  "enneadecary",dq),("octodecary",ek),(
  "heptadecary",dz),("hexadecary",ec),(
  "pentadecary",dH),("tetradecary",dK),(
  "tridecary",fc),("duodecary",eY),("undecary",
  gd),("nonary",iN),("octonary",f0),(
  "septenary",fb),("senary",iY),("quinary",
  g4),("quaternary",en),("ternary",hd
  ),("decimal",gE),("binary",h7),("hex",ow),(
  "octal",kz),("shell",kP),("regex",kD),("js",
  q2),("css",n3),("hent",mt),("uesc",no),(
  "utf7",ns),("puny",m8),("pct",o6),("qp",rL
  ),("base91",h4),("z85",pL),("base45",hX),(
  "base62",hZ),("base58",hY),("base85",h3),
  ("base16",hV),("base32",hW),("base64",h0)
  ,("yenc",nx),("xxe",pJ),("uue",pG),("hqx",
  oy),("hog",ox),("grp",os),("wad",pH),("pak"
  ,o5),("zoo",pQ),("arc",nL),("lha",oE),(
  "arj",nM),("cab",nS),("rar",pf),("ar",qk),(
  "cpio",lT),("tar",pz),("7z",iZ),("zip",
  pO),("zlib",ny),("gzip",mn),("xz",sl),(
  "bzip2",jR),("lzx",oT),("lznt1",kt),("lzrw",
  mM),("lzjb",mJ),("lzf",oN),("lzma",mK),(
  "lzo",oQ),("snappy",i2),("lz4",oM),("zstd",
  nz),("brotli",h9),("deflate",gF),("lzss",
  mN),("lzw",float(rm(ids)["total"])),("lz77",mN),(
  "adaptive_huffman",float(gB(ids))),("elias_delta",float(
  sQ["totals"]["delta"])),("elias_gamma",float(sQ["totals"][
  "gamma"])),("elias_omega",float(sQ["totals"]["omega"])),(
  "package_merge",float(pm_c["total"])),("golomb",float(gol["total"])),(
  "huffman",mv),("shannon_length",g9),("fixed_length",
  float(n*nT(v))if v>1 else 0.0),("byte_8n",float(8*n)),(
  "arithmetic_ideal",s8),("arithmetic_terminated",s8+2 if n
  else 0.0),("adaptive_arithmetic",fN),("tans",tans_c[
  "total_bits"]),("rans",rans_c["total_bits"]),("dmc",dmc["total_bits"]),
  ("repair",rep["b_fixed"]),("ctw",ctw["total_bits"]),("ppm",ppm[
  "total_bits"]),("bwt_mtf",bwt["b_mtf"]),("lz78",ri)]
 jU=tuple((label,r12(other),r12(b_lz-other),r12(ratio(b_lz,other
  )),r12(other-b_lz),r12(ratio(other,b_lz)))for label,other in
  iP)
 elems=core["elements"];counts=core["counts"];oJ=counts.get("literal",0)
 rep_n=0;l7=0;tT=oJ;iH=core["archive_blocks"]
 gb=core["extra_n"];sD=core["chunks"]
 def pv(vals):
  return(r12(tk(vals)),r12(oY(vals)),min(vals)if vals else 0,
   max(vals)if vals else 0,r12(tw(vals)))
 def n7(vals):
  cnts=Counter(vals)
  return tuple((x,cnts[x],r12(ratio(cnts[x],len(vals))))for x in sorted(
   cnts))
 def lO(pairs):
  tot=sum(c for _lab,c in pairs)
  return tuple((lab,c,r12(ratio(c,tot)))for lab,c in pairs)
 lit_freq=core["lit_freq"];ra=[(x,lit_freq.get(x,0))for x in core["distinct"]]
 ta=sorted(ra,key=lambda r:(-r[1],repr(r[0])))[:10]
 mF=sorted(ra,key=lambda r:(r[1],repr(r[0])))[:10]
 width_v=nT(v)if v>1 else 0;header=core["header"];payload=core["payload"]
 split=core["split"]
 ni=tuple((label,bits,r12(ratio(bits,b_lz)))for label,bits in((
  "header",split["header"]),("header_crlf",split["header_crlf"]),(
  "x_marker_chars",split["x_marker_chars"]),(
  "octatriacontary_digit_chars",split["octatriacontary_digit_chars"]),(
  "backslash_chars",split["backslash_chars"]),(
  "heptatriacontary_digit_chars",split["heptatriacontary_digit_chars"]),(
  "x_chars",split["x_chars"]),("octal_digit_chars",split[
  "octal_digit_chars"]),("hex_digit_chars",split["hex_digit_chars"]),(
  "other_body_chars",split["other_body_chars"]),("line_crlfs",split[
  "line_crlfs"]),("final_crlf",split["final_crlf"]),("footer",split[
  "footer"]),("footer_crlf",split["footer_crlf"]),))
 tM=tuple((label,r12(other),r12(other-b_lz),r12(ratio(other,b_lz)))
  for label,other in(("fixed_length",float(n*width_v)),("stored",float(8+
  8*n)),("byte_8n",float(8*n))))
 ml_vals=core["ml_vals"];of_vals=core["of_vals"];jS=[e[6]for e in elems]
 g3=(core["total"],r12(per_token),r12(ratio(payload,n)),r12(
  per_token-h_bits),r12(ratio(per_token,h_bits)),r12(ratio(h_bits,
  per_token)),r12(b_lz-s8),header,payload,r12(ratio(header,b_lz)),
  r12(ratio(payload,b_lz)),tT,oJ,rep_n,l7,sD,
  iH,gb,n,r12(ratio(tT,n)),r12(ratio(n,n)),r12
  (ratio(rep_n+l7,tT)),pv(ml_vals),pv(of_vals)
  ,pv(jS),n7(ml_vals),n7(of_vals),n7
  (core["rep_slots"]),n7([e[2]for e in elems]),ni,(core[
  "wlit"],core["chunk_size"],core["window"]),(sD,iH,
  gb),(tT,sD,n),tuple(ta),tuple(mF),(
  core["decode_ok"],core["covered"],core["consumed"],core["trailing"]),
  tM,lO((("ml_2",sum(1 for x in ml_vals if x==2)),("ml_3",
  sum(1 for x in ml_vals if x==3)),("ml_4_6",sum(1 for x in ml_vals if 4
  <=x<=6)),("ml_7_12",sum(1 for x in ml_vals if 7<=x<=12)),("ml_13_32",
  sum(1 for x in ml_vals if 13<=x<=32)),("ml_33_plus",sum(1 for x in
  ml_vals if x>=33)))),lO((("of_1",sum(1 for x in of_vals if x==1
  )),("of_2",sum(1 for x in of_vals if x==2)),("of_3_4",sum(1 for x in
  of_vals if 3<=x<=4)),("of_5_8",sum(1 for x in of_vals if 5<=x<=8)),(
  "of_9_32",sum(1 for x in of_vals if 9<=x<=32)),("of_33_plus",sum(1 for
  x in of_vals if x>=33)))),tuple((lab,c,r12(ratio(c,tot)))for lab,c,tot
  in(("entry",sD,sD),("header_block",iH,sD),(
  "extra_block",gb,sD),("token",tT,tT),(
  "literal",oJ,tT),("rep_match",rep_n,tT),(
  "explicit_match",l7,tT),("match",rep_n+l7,tT)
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
 kV=(list(elems[:10]),list(elems[max(0,len(elems)-10):]))
 ks=sorted({k for k in(1,2,4,8,16,32,64,128,256)if k<=n}|({n}if n else
  set()))
 kB,prev=[],None
 for k in ks:
  pc=cq(ids[:k]);pay_k=pc["total"];elem_k=len(pc["elements"])
  vals=(float(pay_k),ratio(pay_k,k),ratio(pay_k,k))
  if prev is None:
   sM=(0.0,)*6
  else:
   sM=(r12(vals[0]-prev[0]),r12(ratio(vals[0],prev[0])),r12(vals[1]-
    prev[1]),r12(ratio(vals[1],prev[1])),r12(vals[2]-prev[2]),r12(ratio(
    vals[2],prev[2])))
  kB.append((k,elem_k,pay_k,r12(vals[1]),r12(vals[2]))+sM);prev=vals
 b5=(g3,jU,kV,tuple(
  kB))
 primary=per_token
 def kW(label,seq=None,**kw):
  if seq is None:
   seq=ids
  seq=list(seq);c=cq(seq,**kw);bpt=ratio(c["total"],len(seq))
  return(label,c["total"],r12(bpt),c["header"],c["payload"],len(c[
   "elements"]),c["counts"].get("rep_match",0)+c["counts"].get(
   "explicit_match",0),c["counts"].get("uncompressed_chunk",0),r12(bpt-
   per_token),r12(ratio(bpt,per_token)),c["decode_ok"])
 hapax={x for x,f in freq.items()if f==1};dis={x for x,f in freq.items()if f<2}
 def lH(cap_k):
  seen=Counter();out=[]
  for x in ids:
   seen[x]+=1;out.append(x if seen[x]<=cap_k else"__overflow__")
  return out
 i8=[kW("line_76",line_size=76),kW("line_72",
  line_size=72),kW("no_wrapping",line_size=0),kW(
  "escape_boundary_60",alphabet_mode="boundary",line_size=60),kW
  ("minimal_octatriacontary",alphabet_mode="minimal"),kW(
  "heptatriacontary_escape",alphabet_mode="heptatriacontesc"),kW
  ("hexatriacontary_escape",alphabet_mode="hexatriacontesc"),kW(
  "pentatriacontary_escape",alphabet_mode="pentatriacontesc"),kW
  ("tetratriacontary_escape",alphabet_mode="tetratriacontesc"),
  kW("tritriacontary_escape",alphabet_mode="tritriacontesc"),
  kW("dotriacontary_escape",alphabet_mode="dotriacontesc"),
  kW("hentriacontary_escape",alphabet_mode="hentriacontesc"),
  kW("triacontary_escape",alphabet_mode="triacontesc"),
  kW("enneaicosary_escape",alphabet_mode="enneaicosesc"),
  kW("octaicosary_escape",alphabet_mode="octaicosesc"),
  kW("heptaicosary_escape",alphabet_mode="heptaicosesc"),
  kW("hexaicosary_escape",alphabet_mode="hexaicosesc"),
  kW("pentaicosary_escape",alphabet_mode="pentaicosesc"),
  kW("icositetradary_escape",alphabet_mode="icositetresc"),
  kW("icositridary_escape",alphabet_mode="icositriesc"),
  kW("icosididary_escape",alphabet_mode="icosididesc"),
  kW("icosihenary_escape",alphabet_mode="icosihenesc"),
  kW("icosary_escape",alphabet_mode="icosaesc"),kW(
  "enneadecary_escape",alphabet_mode="enneaesc"),kW(
  "octodecary_escape",alphabet_mode="octaesc"),kW(
  "heptadecary_escape",alphabet_mode="heptaesc"),kW(
  "hexadecary_escape",alphabet_mode="hexaesc"),kW(
  "pentadecary_escape",alphabet_mode="pentaesc"),kW(
  "tetradecary_escape",alphabet_mode="tetraesc"),kW(
  "tridecary_escape",alphabet_mode="triesc"),kW(
  "duodecary_escape",alphabet_mode="duoesc"),kW(
  "undecary_escape",alphabet_mode="unesc"),kW("nonary_escape",
  alphabet_mode="nonesc"),kW("octonary_escape",alphabet_mode=
  "octesc"),kW("septenary_escape",alphabet_mode="septesc"),
  kW("senary_escape",alphabet_mode="senesc"),kW(
  "quinary_escape",alphabet_mode="quinesc"),kW(
  "quaternary_escape",alphabet_mode="quatesc"),kW(
  "ternary_escape",alphabet_mode="ternesc"),kW("decimal_escape",
  alphabet_mode="descesc"),kW("decimal_entity",alphabet_mode=
  "dent"),kW("binary_escape",alphabet_mode="binesc"),kW
  ("hex_escape",alphabet_mode="hexesc"),kW("octal_escape",
  alphabet_mode="octalesc"),kW("shell_escape",alphabet_mode=
  "shellesc"),kW("regex_escape",alphabet_mode="regexesc"),
  kW("js_escape",alphabet_mode="jsesc"),kW("css_escape"
  ,alphabet_mode="cssesc"),kW("html_entity",alphabet_mode="hent"
  ),kW("chr_printable",alphabet_mode="chrprint"),kW(
  "checksum_double_sha256",alphabet_mode="check"),kW("lf",
  line_mode="lf"),kW("longer_label",label_mode="longer"),
  kW("no_header_footer",container_mode="no_header_footer"),
  kW("header_footer_excluded",container_mode=
  "header_footer_excluded"),kW("crlfs_excluded",container_mode=
  "crlfs_excluded"),kW("container_excluded",container_mode=
  "data_only"),kW("data_8bit",data_mode="byte8"),kW(
  "data_utf8_newline",data_mode="utf8"),kW("data_dictionary",
  data_mode="dictionary"),kW("reversed",list(reversed(ids))),
  kW("hapax_merged",["__hapax__"if x in hapax else x for x in
  ids]),kW("hapax_removed",[x for x in ids if x not in hapax]),
  kW("dis_merged",["__dis__"if x in dis else x for x in ids])]
 for cap_k in(2,3,5):
  i8.append(kW(f"cap_{cap_k}_overflow",lH(
   cap_k)))
 half=n//2
 tr=[kW("first_half",ids[:half]),kW("second_half",
  ids[half:]),kW("even_positions",ids[1::2]),kW(
  "odd_positions",ids[0::2])]
 if hapax:
  oa=hH(hapax)[0];qK=[x for x in ids if x!=oa]
 else:
  qK=list(ids)
 sO=[]
 for x in ids:
  sO.append(x)
  if x in hapax:
   sO.append(x)
 kL=[kW("drop_one_hapax_type",qK),kW(
  "duplicate_hapax",sO)]
 variants=(tuple(i8),tuple(tr),tuple(kL))
 sgt=tO(freq)if n else{"h":0.0,"p0":0.0}
 r3=(sgt["h"]-sgt["p0"]*math.log(sgt["p0"]/v1)if sgt["p0"]>0 and v1
  >0 else sgt["h"])
 sb_h=nd(freq)[0];katz_h=iB(freq)[0];jm_h=l3(jm_qs(freqs))
 kn_h,mkn_h,_=mC(freq);wb_h,pI,_=nu(freq)
 sU,rU,sd_b=eT(ids);huff_l=ratio(mv,n)
 pp=ratio(g9,n);sX=float(nT(v))if v>1 else 0.0
 jw=(gA(ids,0.5)[0]/n if n else 0.0);lz_pt=ratio(ri,n)
 lz_c=len(mI(ids)["phrases"]);te=lz_c*math.log2(n)/n if n>1 else 0.0
 ln2=math.log(2);ppm_pt=ratio(ppm["total_bits"],n)
 tx=ratio(sum(ppm["escape_counts"].values()),n)
 sU=[("octatriacontary",ratio(b_lz,n)*ln2),("heptatriacontary",ratio
  (bV,n)*ln2),("hexatriacontary",ratio(
  b4,n)*ln2),("pentatriacontary",ratio(
  bW,n)*ln2),("tetratriacontary",ratio(
  bX,n)*ln2),("tritriacontary",ratio(
  ct,n)*ln2),("dotriacontary",ratio(cF
  ,n)*ln2),("hentriacontary",ratio(cm,n)*ln2),(
  "triacontary",ratio(dL,n)*ln2),("enneaicosary",ratio(
  c4,n)*ln2),("octaicosary",ratio(dG,n)*
  ln2),("heptaicosary",ratio(c6,n)*ln2),("hexaicosary",
  ratio(dB,n)*ln2),("pentaicosary",ratio(
  c8,n)*ln2),("icositetradary",ratio(co
  ,n)*ln2),("icositridary",ratio(c7,n)*ln2),(
  "icosididary",ratio(dC,n)*ln2),("icosihenary",ratio(
  dD,n)*ln2),("icosary",ratio(gT,n)*ln2),(
  "enneadecary",ratio(dq,n)*ln2),("octodecary",ratio(
  ek,n)*ln2),("heptadecary",ratio(dz,n)*ln2)
  ,("hexadecary",ratio(ec,n)*ln2),("pentadecary",ratio(
  dH,n)*ln2),("tetradecary",ratio(dK,n)*ln2
  ),("tridecary",ratio(fc,n)*ln2),("duodecary",ratio(
  eY,n)*ln2),("undecary",ratio(gd,n)*ln2),(
  "nonary",ratio(iN,n)*ln2),("octonary",ratio(f0,n)
  *ln2),("septenary",ratio(fb,n)*ln2),("senary",ratio(
  iY,n)*ln2),("quinary",ratio(g4,n)*ln2),(
  "quaternary",ratio(en,n)*ln2),("ternary",ratio(
  hd,n)*ln2),("decimal",ratio(gE,n)*ln2),("binary",
  ratio(h7,n)*ln2),("hex",ratio(ow,n)*ln2),("octal",
  ratio(kz,n)*ln2),("shell",ratio(kP,n)*ln2),("regex",
  ratio(kD,n)*ln2),("js",ratio(q2,n)*ln2),("css",ratio(
  n3,n)*ln2),("hent",ratio(mt,n)*ln2),("uesc",ratio(
  no,n)*ln2),("utf7",ratio(ns,n)*ln2),("puny",ratio(
  m8,n)*ln2),("pct",ratio(o6,n)*ln2),("qp",ratio(rL,
  n)*ln2),("base91",ratio(h4,n)*ln2),("z85",ratio(pL,n)*
  ln2),("base45",ratio(hX,n)*ln2),("base62",ratio(hZ,
  n)*ln2),("base58",ratio(hY,n)*ln2),("base85",ratio(
  h3,n)*ln2),("base16",ratio(hV,n)*ln2),("base32",
  ratio(hW,n)*ln2),("base64",ratio(h0,n)*ln2),("yenc"
  ,ratio(nx,n)*ln2),("xxe",ratio(pJ,n)*ln2),("uue",ratio(
  pG,n)*ln2),("hqx",ratio(oy,n)*ln2),("hog",ratio(ox
  ,n)*ln2),("grp",ratio(os,n)*ln2),("wad",ratio(pH,n)*ln2),
  ("pak",ratio(o5,n)*ln2),("zoo",ratio(pQ,n)*ln2),("arc",
  ratio(nL,n)*ln2),("lha",ratio(oE,n)*ln2),("arj",ratio(
  nM,n)*ln2),("cab",ratio(nS,n)*ln2),("rar",ratio(pf
  ,n)*ln2),("ar",ratio(qk,n)*ln2),("cpio",ratio(lT,n)*ln2),
  ("tar",ratio(pz,n)*ln2),("7z",ratio(iZ,n)*ln2),("zip",
  ratio(pO,n)*ln2),("zlib",ratio(ny,n)*ln2),("gzip",ratio(
  mn,n)*ln2),("xz",ratio(sl,n)*ln2),("bzip2",ratio(
  jR,n)*ln2),("lzx",ratio(oT,n)*ln2),("lznt1",ratio(
  kt,n)*ln2),("lzrw",ratio(mM,n)*ln2),("lzjb",ratio(
  mJ,n)*ln2),("lzf",ratio(oN,n)*ln2),("lzma",ratio(
  mK,n)*ln2),("lzo",ratio(oQ,n)*ln2),("snappy",ratio(
  i2,n)*ln2),("lz4",ratio(oM,n)*ln2),("zstd",ratio(
  nz,n)*ln2),("brotli",ratio(h9,n)*ln2),("deflate",
  ratio(gF,n)*ln2),("lzss",ratio(mN,n)*ln2),("lzw",
  ratio(rm(ids)["total"],n)*ln2),("lz77",ratio(mN,n)*ln2),(
  "adaptive_huffman",ratio(gB(ids),n)*ln2),("elias_delta",
  ratio(sQ["totals"]["delta"],n)*ln2),("elias_gamma",ratio(sQ[
  "totals"]["gamma"],n)*ln2),("elias_omega",ratio(sQ["totals"][
  "omega"],n)*ln2),("package_merge",ratio(pm_c["total"],n)*ln2),(
  "package_merge_l",10.0 if n else 0.0),("golomb",ratio(gol["total"],n)*
  ln2),("golomb_m",float(gol["m"])if n else 0.0),("tans",ratio(tans_c[
  "total_bits"],n)*ln2),("tans_e",float(tans_c["e"])if n else 0.0),(
  "rans",ratio(rans_c["total_bits"],n)*ln2),("rans_e",float(rans_c["e"])
  if n else 0.0),("dmc",ratio(dmc["total_bits"],n)*ln2),("dmc_states",
  float(len(dmc["states"]))if n else 0.0),("repair",rep["per_token"]*ln2)
  ,("repair_g_over_n",rep["g_over_n"]),("ctw",ratio(ctw["total_bits"],n)*
  ln2),("ppm",ppm_pt*ln2),("ppm_escapes_per_token",tx),("bwt_mtf",
  bwt["per_token"]*ln2),("bwt_run_count_share",ratio(bwt["run_count"],bwt
  ["m"])),("lz78",lz_pt*ln2),("lz78_normalized_complexity",te),(
  "huffman",huff_l*ln2),("shannon_length",pp*ln2),("fixed_length",
  sX*ln2),("arithmetic_ideal",h_bits*ln2),("arithmetic_terminated",
  ratio(s8+2,n)*ln2 if n else 0.0),("adaptive_arithmetic_alpha_0p5",
  jw*ln2),("simple_good_turing",sgt["h"]),(
  "simple_good_turing_full",r3),("stupid_backoff",sb_h),(
  "katz_backoff",katz_h),("jelinek_mercer",jm_h),("kneser_ney",kn_h),(
  "modified_kneser_ney",mkn_h),("witten_bell",wb_h),("witten_bell_full",
  pI),("perks",io(freqs,ratio(1,v))[0]),("laplace",
  io(freqs,1.0)[0]),("jeffreys",io(freqs,0.5)[0]),(
  "wolpert_wolf",io(freqs,1/math.sqrt(n)if n else 0.0)[0]),(
  "nsb",tp(freqs)["primary"])]+sU
 m9={"package_merge_l","golomb_m","tans_e","rans_e","simpson",
  "gini_simpson","berger_parker","lz78_normalized_complexity",
  "bwt_run_count_share","ppm_escapes_per_token","repair_g_over_n",
  "dmc_states"}
 tN=sd_b/ln2;entropy_comp=[]
 for label,val in sU:
  val_b=val if label in m9 else val/ln2
  entropy_comp.append((label,r12(val_b),r12(val_b-h_bits),r12(ratio(val_b
   ,h_bits)),r12(val_b-per_token),r12(ratio(val_b,per_token)),r12(ratio(
   val_b-h_bits,tN)),r12(ratio(val_b-per_token,tN))))
 exp_h=math.exp(h)if n else 0.0;two_lz=2.0**min(per_token,1000.0)if n else 0.0
 richness_comp=[(label,r12(val),r12(val-exp_h),r12(ratio(val,exp_h)),r12(
  val-two_lz),r12(ratio(val,two_lz)))for label,val in rU]
 shares=(r12(ratio(v1,v)),r12(ratio(v2,v)),r12(ratio(v-v1,v)),r12(ratio(
  v1,n)),r12(ratio(2*v2,n)))
 first_pos={}
 for _i,_x in enumerate(ids,1):
  first_pos.setdefault(_x,_i)
 spectrum=[];qE=n4=sJ=cum_lz=0.0
 for k in range(1,11):
  group=[x for x in freq if freq[x]==k];count=len(group);qE+=ratio(count,v)
  n4+=ratio(k*count,n)
  op=(count*(k/n)*(-math.log(k/n))/h if n and h>0 else 0.0);sJ+=op
  idx=[i for i,x in enumerate(ids)if freq[x]==k]
  rh=ratio(sum(occ_lengths[i]for i in idx),b_lz);cum_lz+=rh
  spectrum.append((k,count,r12(ratio(count,v)),r12(ratio(k*count,n)),r12(
   qE),r12(n4),r12(op),r12(sJ),r12(rh),r12
   (cum_lz),r12(tk([occ_lengths[i]for i in idx])),r12(tk([
   first_pos[x]for x in group]))))
 gt=[x for x in freq if freq[x]>10]
 gt_ent=sum((freq[x]/n)*(-math.log(freq[x]/n))/h for x in gt)if n and h>0 else 0.0
 gt_idx=[i for i,x in enumerate(ids)if freq[x]>10]
 gt_lz=ratio(sum(occ_lengths[i]for i in gt_idx),b_lz)
 spectrum.append(("gt10",len(gt),r12(ratio(len(gt),v)),r12(ratio(sum(freq
  [x]for x in gt),n)),r12(ratio(v,v)),r12(ratio(n,n)),r12(gt_ent),r12(
  sJ+gt_ent),r12(gt_lz),r12(cum_lz+gt_lz),r12(tk([occ_lengths[i
  ]for i in gt_idx])),r12(tk([first_pos[x]for x in gt]))))
 n1=(h_bits,per_token)
 ip=hH(x for x,f in freq.items()if f>=3);per_id=[]
 tC,tB={},{}
 for ident in ip:
  f=freq[ident];p=ratio(f,n);pn= -math.log2(p)if p>0 else 0.0
  term= -p*math.log(p)if p>0 else 0.0;ts=list(ids);ts.remove(ident)
  sf=[x for x in ids if x!=ident]
  def leave(seq):
   r0=kd(seq)
   hb=(em(r0)/math.log(2)if seq else 0.0)
   vals=(hb,ratio(cq(seq)["total"],len(seq)))
   out=[r12(x)for x in vals]
   for val,base in zip(vals,n1):
    out.append(r12(val-base));out.append(r12(ratio(val,base)))
   return tuple(out),vals
  occ,rA=leave(ts);typ,se=leave(sf)
  tC[ident]=se[1]-n1[1];tB[ident]=rA[1]-n1[1]
  lB=sum(occ_lengths[i]for i,x in enumerate(ids)if x==ident)
  per_id.append((ident,f,r12(p),r12(pn),r12(term),r12(ratio(term,h
   )),core["covering_counts"].get(ident,0),core["covered_counts"].get(
   ident,0),r12(lB),r12(ratio(lB,b_lz)))+occ+typ)
 if ip:
  nO=[lambda d:d< -0.1,lambda d:-0.1<=d< -0.01,lambda d:-0.01<=d<0
   ,lambda d:0<=d<0.01,lambda d:0.01<=d<0.1,lambda d:d>=0.1]
  sz=[hH(x for x in ip if test(tC[x]))for
   test in nO]
  od=sorted(ip,key=lambda x:(-freq[x],repr(x)))
  qL=sorted(ip,key=lambda x:(freq[x],repr(x)))
  def entry(x):
   p=ratio(freq[x],n)
   return(x,freq[x],r12(-math.log2(p))if p>0 else 0.0,r12(sum(occ_lengths
    [i]for i,y in enumerate(ids)if y==x)),r12(tC[x]),r12(tB[x])
    )
  eligible=(len(ip),stats4([tC[x]for x in ip]),
   stats4([tB[x]for x in ip]),[(len(bd),bd)for bd in
   sz],[entry(x)for x in od[:10]],[entry(x)for x in qL[
   :10]],per_id)
 else:
  eligible=(0,(0.0,)*4,(0.0,)*4,[(0,[])]*6,[],[],[])
 if n and v:
  vals=list(freq.values())
  summary=[r12(v/n),r12(n/v),r12(oY(vals)),r12(tw(vals))]
  bands={"above_mean":hH(x for x,f in freq.items()if f*v>n),
   "at_mean":hH(x for x,f in freq.items()if f*v==n),
   "below_mean":hH(x for x,f in freq.items()if f*v<n)}
 else:
  summary=[0.0,0.0,0.0,0.0];bands={"above_mean":[],"at_mean":[],"below_mean":[]}
 return{"plugin":plugin,"octatriacontary":b5,"primary"
  :r12(primary),"variants":variants,"entropy_comp":entropy_comp,
  "richness_comp":richness_comp,"shares":shares,"spectrum":spectrum,
  "eligible":eligible,"summary":summary,"bands":bands}
def nn(ids):
 freq=kd(ids);n=len(ids)
 if not n:
  return[0.0,0.0,0.0]
 desc=sorted(freq.values(),reverse=True)
 return[r12(sum(desc[:min(k,len(desc))])/n)for k in(1,5,10)]
def n8():
 return[p.read_text(errors="replace")for p in sorted(REPO.rglob("*.md"))]
def jY():
 out=[]
 for text in n8():
  out+=re.findall(r"analyze_results identifier-octatriacontary-escape",
   text,flags=re.IGNORECASE)
 return out
def eX():
 return sum(len(re.findall(r"identifier-octatriacontary-escape",t,flags=
  re.IGNORECASE))for t in n8())
def test_analyze_results_identifier_octatriacontary_escape_total():
 ids=dF();assert len(ids)==EXPECTED_TOTAL
 assert len(set(ids))==EXPECTED_DISTINCT
def test_analyze_results_identifier_octatriacontary_escape_maximum():
 ids=dF()
 assert max(kd(ids).values())==EXPECTED_MAX_FREQUENCY
 assert hU(ids,EXPECTED_MAX_FREQUENCY)==EXPECTED_MAX_SORTED
def test_analyze_results_identifier_octatriacontary_escape_minimum():
 ids=dF()
 assert min(kd(ids).values())==EXPECTED_MIN_FREQUENCY
 assert hU(ids,EXPECTED_MIN_FREQUENCY)==EXPECTED_MIN_SORTED
def test_analyze_results_identifier_octatriacontary_escape_plugin():
 tz=bH(dF())
 assert tz["plugin"]==EXPECTED_PLUGIN;h=EXPECTED_PLUGIN[0]
 assert abs(EXPECTED_PLUGIN[1]-h/math.log(2))<1e-9
 assert abs(EXPECTED_PLUGIN[3]-math.exp(h))<1e-9
def test_analyze_results_identifier_octatriacontary_escape_primary():
 tz=bH(dF())
 assert tz["octatriacontary"]==EXPECTED_OCTATRIACONTARY
 assert tz["primary"]==EXPECTED_PRIMARY;prim=EXPECTED_OCTATRIACONTARY[0]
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
  "octatriacontary_digit_chars","backslash_chars",
  "heptatriacontary_digit_chars","x_chars","octal_digit_chars",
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
 assert sum(prim[42][22][17][1])==2*prim[42][23];assert len(prim[42][22][17][1])==38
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
 assert prim[42][39]==(0,11,0);assert len(EXPECTED_OCTATRIACONTARY[1])==117
 assert EXPECTED_OCTATRIACONTARY[1][0][0]=="octatriacontary"
 assert EXPECTED_OCTATRIACONTARY[1][1][0]=="heptatriacontary"
 assert EXPECTED_OCTATRIACONTARY[1][2][0]=="hexatriacontary"
 assert EXPECTED_OCTATRIACONTARY[1][3][0]=="pentatriacontary"
 assert EXPECTED_OCTATRIACONTARY[1][4][0]=="tetratriacontary"
 assert EXPECTED_OCTATRIACONTARY[1][5][0]=="tritriacontary"
 assert EXPECTED_OCTATRIACONTARY[1][6][0]=="dotriacontary"
 assert EXPECTED_OCTATRIACONTARY[1][7][0]=="hentriacontary"
 assert EXPECTED_OCTATRIACONTARY[1][8][0]=="triacontary"
 assert EXPECTED_OCTATRIACONTARY[1][9][0]=="enneaicosary"
 assert EXPECTED_OCTATRIACONTARY[1][10][0]=="octaicosary"
 assert EXPECTED_OCTATRIACONTARY[1][11][0]=="heptaicosary"
 assert EXPECTED_OCTATRIACONTARY[1][12][0]=="hexaicosary"
 assert EXPECTED_OCTATRIACONTARY[1][13][0]=="pentaicosary"
 assert EXPECTED_OCTATRIACONTARY[1][14][0]=="icositetradary"
 assert EXPECTED_OCTATRIACONTARY[1][15][0]=="icositridary"
 assert EXPECTED_OCTATRIACONTARY[1][16][0]=="icosididary"
 assert EXPECTED_OCTATRIACONTARY[1][17][0]=="icosihenary"
 assert EXPECTED_OCTATRIACONTARY[1][18][0]=="icosary"
 assert EXPECTED_OCTATRIACONTARY[1][19][0]=="enneadecary"
 assert EXPECTED_OCTATRIACONTARY[1][20][0]=="octodecary"
 assert EXPECTED_OCTATRIACONTARY[1][21][0]=="heptadecary"
 assert EXPECTED_OCTATRIACONTARY[1][22][0]=="hexadecary"
 assert EXPECTED_OCTATRIACONTARY[1][23][0]=="pentadecary"
 assert EXPECTED_OCTATRIACONTARY[1][24][0]=="tetradecary"
 assert EXPECTED_OCTATRIACONTARY[1][25][0]=="tridecary"
 assert EXPECTED_OCTATRIACONTARY[1][26][0]=="duodecary"
 assert EXPECTED_OCTATRIACONTARY[1][27][0]=="undecary"
 assert EXPECTED_OCTATRIACONTARY[1][28][0]=="nonary"
 assert EXPECTED_OCTATRIACONTARY[1][29][0]=="octonary"
 assert EXPECTED_OCTATRIACONTARY[1][30][0]=="septenary"
 assert EXPECTED_OCTATRIACONTARY[1][31][0]=="senary"
 assert EXPECTED_OCTATRIACONTARY[1][32][0]=="quinary"
 assert EXPECTED_OCTATRIACONTARY[1][33][0]=="quaternary"
 assert EXPECTED_OCTATRIACONTARY[1][34][0]=="ternary"
 assert EXPECTED_OCTATRIACONTARY[1][35][0]=="decimal"
 assert EXPECTED_OCTATRIACONTARY[1][36][0]=="binary"
 assert EXPECTED_OCTATRIACONTARY[1][37][0]=="hex"
 assert EXPECTED_OCTATRIACONTARY[1][38][0]=="octal"
 assert EXPECTED_OCTATRIACONTARY[1][39][0]=="shell"
 assert EXPECTED_OCTATRIACONTARY[1][40][0]=="regex"
 assert EXPECTED_OCTATRIACONTARY[1][41][0]=="js"
 assert EXPECTED_OCTATRIACONTARY[1][42][0]=="css"
 assert EXPECTED_OCTATRIACONTARY[1][43][0]=="hent"
 assert EXPECTED_OCTATRIACONTARY[1][44][0]=="uesc"
 assert EXPECTED_OCTATRIACONTARY[1][45][0]=="utf7"
 assert EXPECTED_OCTATRIACONTARY[1][46][0]=="puny"
 assert EXPECTED_OCTATRIACONTARY[1][47][0]=="pct"
 assert EXPECTED_OCTATRIACONTARY[1][48][0]=="qp"
 assert EXPECTED_OCTATRIACONTARY[1][49][0]=="base91"
 assert EXPECTED_OCTATRIACONTARY[1][50][0]=="z85"
 assert EXPECTED_OCTATRIACONTARY[1][51][0]=="base45"
 assert EXPECTED_OCTATRIACONTARY[1][52][0]=="base62"
 assert EXPECTED_OCTATRIACONTARY[1][53][0]=="base58"
 assert EXPECTED_OCTATRIACONTARY[1][54][0]=="base85"
 assert EXPECTED_OCTATRIACONTARY[1][55][0]=="base16"
 assert EXPECTED_OCTATRIACONTARY[1][56][0]=="base32"
 assert EXPECTED_OCTATRIACONTARY[1][57][0]=="base64"
 assert EXPECTED_OCTATRIACONTARY[1][58][0]=="yenc"
 assert EXPECTED_OCTATRIACONTARY[1][59][0]=="xxe"
 assert EXPECTED_OCTATRIACONTARY[1][60][0]=="uue"
 assert EXPECTED_OCTATRIACONTARY[1][61][0]=="hqx"
 assert EXPECTED_OCTATRIACONTARY[1][62][0]=="hog"
 assert EXPECTED_OCTATRIACONTARY[1][63][0]=="grp"
 assert EXPECTED_OCTATRIACONTARY[1][64][0]=="wad"
 assert EXPECTED_OCTATRIACONTARY[1][65][0]=="pak"
 assert EXPECTED_OCTATRIACONTARY[1][66][0]=="zoo"
 assert EXPECTED_OCTATRIACONTARY[1][67][0]=="arc"
 assert EXPECTED_OCTATRIACONTARY[1][68][0]=="lha"
 assert EXPECTED_OCTATRIACONTARY[1][69][0]=="arj"
 assert EXPECTED_OCTATRIACONTARY[1][70][0]=="cab"
 assert EXPECTED_OCTATRIACONTARY[1][71][0]=="rar"
 assert EXPECTED_OCTATRIACONTARY[1][72][0]=="ar"
 assert EXPECTED_OCTATRIACONTARY[1][73][0]=="cpio"
 assert EXPECTED_OCTATRIACONTARY[1][74][0]=="tar"
 assert EXPECTED_OCTATRIACONTARY[1][75][0]=="7z"
 assert EXPECTED_OCTATRIACONTARY[1][76][0]=="zip"
 assert EXPECTED_OCTATRIACONTARY[1][77][0]=="zlib"
 assert EXPECTED_OCTATRIACONTARY[1][78][0]=="gzip"
 assert prim[42][22][7][0]=="x_marker_count"
 assert prim[42][22][8][0]=="octatriacontary_digit_count"
 assert prim[42][22][9][0]=="backslase_count"
 assert prim[42][22][10][0]=="heptatriacontary_digit_count"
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
 assert EXPECTED_OCTATRIACONTARY[1][79][0]=="xz"
 for row in EXPECTED_OCTATRIACONTARY[1]:
  assert abs(row[2]-(prim[0]-row[1]))<1e-9;assert abs(row[4]-(row[1]-prim[0]))<1e-9
 token=EXPECTED_OCTATRIACONTARY[2];assert len(token[0])==min(10,prim[11]+prim[17])
 assert len(token[1])==min(10,prim[11]+prim[17])
 for elem in token[0]+token[1]:
  assert elem[2]in("literal","rep_match","explicit_match","uncompressed")
  assert elem[6]>0
  if elem[2]=="literal":
   assert elem[4]==1
  elif elem[2]in("rep_match","explicit_match"):
   assert elem[4]>=2;assert elem[5]>=1
def test_analyze_results_identifier_octatriacontary_escape_prefix():
 rows=EXPECTED_OCTATRIACONTARY[3];prim=EXPECTED_OCTATRIACONTARY[0]
 assert rows[-1][0]==EXPECTED_TOTAL;assert rows[-1][2]==prim[0]
 for row in rows:
  assert abs(row[3]-row[2]/row[0])<1e-9;assert abs(row[4]-row[2]/row[0])<1e-9
def test_analyze_results_identifier_octatriacontary_escape_variants():
 tz=bH(dF())
 assert tz["variants"]==EXPECTED_VARIANTS;rows=EXPECTED_VARIANTS[0]
 assert len(rows)==67
 for row in rows:
  assert row[3]+row[4]==row[1];assert row[5]>=row[7]
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
  assert row[10]is True or(row[0]=="data_8bit"and EXPECTED_DISTINCT>256),row[
   0]
def test_analyze_results_identifier_octatriacontary_escape_nv_sens():
 nv=EXPECTED_VARIANTS[1]
 assert[r[0]for r in nv]==["first_half","second_half","even_positions",
  "odd_positions"]
 for row in nv:
  assert row[3]+row[4]==row[1];assert row[10]is True
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
 sens=EXPECTED_VARIANTS[2];assert len(sens)==2
 for row in sens:
  assert row[10]is True;assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_octatriacontary_escape_comp():
 tz=bH(dF())
 assert tz["entropy_comp"]==EXPECTED_ENTROPY_COMP
 assert len(EXPECTED_ENTROPY_COMP)==150
 assert[r[0]for r in EXPECTED_ENTROPY_COMP[:6]]==["octatriacontary",
  "heptatriacontary","hexatriacontary","pentatriacontary",
  "tetratriacontary","tritriacontary"]
 for row in EXPECTED_ENTROPY_COMP:
  assert abs(row[2]-(row[1]-EXPECTED_PLUGIN[1]))<1e-9
  assert abs(row[4]-(row[1]-EXPECTED_PRIMARY))<1e-9
 assert tz["richness_comp"]==EXPECTED_RICHNESS_COMP
 assert len(EXPECTED_RICHNESS_COMP)==14;assert tz["shares"]==EXPECTED_SHARES
 assert abs(EXPECTED_RICHNESS_COMP[-1][1]-EXPECTED_DISTINCT/
  EXPECTED_TOTAL)<1e-9
def test_analyze_results_identifier_octatriacontary_escape_spectrum():
 tz=bH(dF())
 assert tz["spectrum"]==EXPECTED_SPECTRUM
 assert[r[0]for r in EXPECTED_SPECTRUM]==list(range(1,11))+["gt10"]
 assert sum(r[1]for r in EXPECTED_SPECTRUM)==EXPECTED_DISTINCT
 assert EXPECTED_SPECTRUM[-1][4]==1.0;assert EXPECTED_SPECTRUM[-1][5]==1.0
 assert EXPECTED_SPECTRUM[-1][9]==1.0
def test_analyze_results_identifier_octatriacontary_escape_eligible():
 tz=bH(dF())
 assert tz["eligible"]==EXPECTED_ELIGIBLE
def test_analyze_results_identifier_octatriacontary_escape_elig_ids():
 qo=[]
 for count,band in EXPECTED_ELIGIBLE[3]:
  assert count==len(band);assert band==sorted(band);qo+=band
 assert len(EXPECTED_ELIGIBLE[3])==6;assert len(qo)==EXPECTED_ELIGIBLE[0]
 assert len(set(qo))==len(qo);per_id=EXPECTED_ELIGIBLE[6]
 assert[e[0]for e in per_id]==sorted(qo);assert all(e[1]>=3 for e in per_id)
 for entry in per_id:
  assert len(entry)==22;assert abs(entry[2]-entry[1]/EXPECTED_TOTAL)<1e-9
  assert abs(entry[3]+math.log2(entry[2]))<1e-9;assert entry[6]>=1
  assert entry[7]<=entry[1];assert entry[8]>=0.0;assert 0.0<=entry[9]<=1.0
  assert abs(entry[14]-(entry[11]-EXPECTED_PRIMARY))<1e-9
  assert abs(entry[20]-(entry[17]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_octatriacontary_escape_elig_order():
 top_f=[e[1]for e in EXPECTED_ELIGIBLE[4]]
 qr=[e[1]for e in EXPECTED_ELIGIBLE[5]]
 assert top_f==sorted(top_f,reverse=True);assert qr==sorted(qr)
 for stats in EXPECTED_ELIGIBLE[1:3]:
  assert stats[2]<=stats[1]<=stats[3];assert stats[2]<=stats[0]<=stats[3]
def test_analyze_results_identifier_octatriacontary_escape_summary():
 tz=bH(dF())
 assert tz["summary"]==EXPECTED_SUMMARY
 assert abs(EXPECTED_SUMMARY[0]-EXPECTED_DISTINCT/EXPECTED_TOTAL)<1e-9
 assert abs(EXPECTED_SUMMARY[1]-EXPECTED_TOTAL/EXPECTED_DISTINCT)<1e-9
def test_analyze_results_identifier_octatriacontary_escape_bands():
 tz=bH(dF())
 assert tz["bands"]==EXPECTED_BANDS
 counts={k:len(v)for k,v in EXPECTED_BANDS.items()}
 assert counts==EXPECTED_BAND_COUNTS;assert sum(counts.values())==EXPECTED_DISTINCT
def test_analyze_results_identifier_octatriacontary_escape_top_shares():
 ids=dF();assert nn(ids)==EXPECTED_TOP_SHARES
 assert EXPECTED_TOP_SHARES[0]<=EXPECTED_TOP_SHARES[1]
 assert EXPECTED_TOP_SHARES[1]<=EXPECTED_TOP_SHARES[2]
def test_analyze_results_identifier_octatriacontary_escape_top10():
 freq=kd(dF())
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_TOP10
def test_analyze_results_identifier_octatriacontary_escape_bottom10():
 freq=kd(dF())
 ranked=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_BOTTOM10
def test_analyze_results_identifier_octatriacontary_escape_dist():
 freq=kd(dF())
 dist=dict(sorted(Counter(freq.values()).items()));assert dist==EXPECTED_FOF
 assert sum(dist.values())==EXPECTED_DISTINCT
 assert sum(f*c for f,c in dist.items())==EXPECTED_TOTAL
def test_analyze_results_identifier_octatriacontary_escape_probes():
 gamma=0.5772156649015328606;assert abs(sN(1)+gamma)<1e-9
 assert abs(sd(1)-math.pi**2/6)<1e-9;assert fX(5)=="00101"
 assert fT(5)=="01101";assert f1(4)=="101000"
 assert cO(1)==[0];assert cO(2)==[1]
 assert cO(3)==[0,0];assert cO(4)==[1,0]
 assert eQ(0)==8
 assert bD(b"","primary",64,b"\r\n")==(b"",0,(0,0,0,
  0,0,0,0,-1,0,0,0,0.0,0,(0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0
  ,0,0,0,0,0,0,0,0,0,0,0,0,0,0),0,0),[])
 assert bD(b"\x00","primary",64,b"\r\n")[0]==b"\\x00"
 assert bD(b"Hello","primary",64,b"\r\n")[0]==b"\\x1Y\\x2P\\x2W"b"\\x2W\\x2Z"
 assert bD(b"\x00\xff","primary",64,b"\r\n")[0]==b"\\x00\\x6R"
 assert bD(b"\x00\x01\x0a\xff","minimal",64,b"\r\n")[
  0]==b"\\x0\\x1\\xA\\x6R"
 assert bD(b"\x00\xff","heptaicosesc",64,b"\r\n")[0]\
  ==b"\\a00\\a9C"
 assert bo(b"\\a00\\a9C\r\n","heptaicosesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bo(b"\\a9D\r\n","heptaicosesc",64,
  b"\r\n",[4])is None
 assert bD(b"\x00\xff","heptatriacontesc",64,b"\r\n"
  )[0]==b"\\x00\\x6X"
 assert bo(b"\\x00\\x6X\r\n","heptatriacontesc"
  ,64,b"\r\n",[8])==b"\x00\xff"
 assert bo(b"\\x6Y\r\n","heptatriacontesc",64,
  b"\r\n",[4])is None
 assert bD(b"\x00\xff","hexatriacontesc",64,b"\r\n")[
  0]==b"\\x00\\x73"
 assert bo(b"\\x00\\x73\r\n","hexatriacontesc",
  64,b"\r\n",[8])==b"\x00\xff"
 assert bo(b"\\x74\r\n","hexatriacontesc",64,
  b"\r\n",[4])is None
 assert bD(b"\x00\xff","pentatriacontesc",64,b"\r\n"
  )[0]==b"\\x00\\x7A"
 assert bo(b"\\x00\\x7A\r\n","pentatriacontesc"
  ,64,b"\r\n",[8])==b"\x00\xff"
 assert bo(b"\\x7B\r\n","pentatriacontesc",64,
  b"\r\n",[4])is None
 assert bD(b"\x00\xff","tetratriacontesc",64,b"\r\n"
  )[0]==b"\\v00\\v7H"
 assert bo(b"\\v00\\v7H\r\n","tetratriacontesc"
  ,64,b"\r\n",[8])==b"\x00\xff"
 assert bo(b"\\v7I\r\n","tetratriacontesc",64,
  b"\r\n",[4])is None
 assert bD(b"\x00\xff","tritriacontesc",64,b"\r\n")[
  0]==b"\\b00\\b7O"
 assert bo(b"\\b00\\b7O\r\n","tritriacontesc",
  64,b"\r\n",[8])==b"\x00\xff"
 assert bo(b"\\b7P\r\n","tritriacontesc",64,
  b"\r\n",[4])is None
 assert bD(b"\x00\xff","dotriacontesc",64,b"\r\n")[0
  ]==b"\\r00\\r7V"
 assert bo(b"\\r00\\r7V\r\n","dotriacontesc",64
  ,b"\r\n",[8])==b"\x00\xff"
 assert bo(b"\\r80\r\n","dotriacontesc",64,
  b"\r\n",[4])is None
 assert bD(b"\x00\xff","hentriacontesc",64,b"\r\n")[
  0]==b"\\f00\\f87"
 assert bo(b"\\f00\\f87\r\n","hentriacontesc",
  64,b"\r\n",[8])==b"\x00\xff"
 assert bo(b"\\f88\r\n","hentriacontesc",64,
  b"\r\n",[4])is None
 assert bD(b"\x00\xff","triacontesc",64,b"\r\n")[0]\
  ==b"\\m00\\m8F"
 assert bo(b"\\m00\\m8F\r\n","triacontesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bo(b"\\m8G\r\n","triacontesc",64,
  b"\r\n",[4])is None
 assert bD(b"\x00\xff","enneaicosesc",64,b"\r\n")[0]\
  ==b"\\l00\\l8N"
 assert bo(b"\\l00\\l8N\r\n","enneaicosesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bo(b"\\l8O\r\n","enneaicosesc",64,
  b"\r\n",[4])is None
 assert bD(b"\x00\xff","octaicosesc",64,b"\r\n")[0]\
  ==b"\\j00\\j93"
 assert bo(b"\\j00\\j93\r\n","octaicosesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bo(b"\\j94\r\n","octaicosesc",64,
  b"\r\n",[4])is None
 assert bD(b"\x00\xff","hexaicosesc",64,b"\r\n")[0]\
  ==b"\\z00\\z9L"
 assert bo(b"\\z00\\z9L\r\n","hexaicosesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bo(b"\\z9M\r\n","hexaicosesc",64,
  b"\r\n",[4])is None
 assert bD(b"\x00\xff","pentaicosesc",64,b"\r\n")[0]\
  ==b"\\y00\\yA5"
 assert bo(b"\\y00\\yA5\r\n","pentaicosesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bo(b"\\yA6\r\n","pentaicosesc",64,
  b"\r\n",[4])is None
 assert bD(b"\x00\xff","icositetresc",64,b"\r\n")[0]\
  ==b"\\k00\\kAF"
 assert bo(b"\\k00\\kAF\r\n","icositetresc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bo(b"\\kB0\r\n","icositetresc",64,
  b"\r\n",[4])is None
 assert bD(b"\x00\xff","icositriesc",64,b"\r\n")[0]\
  ==b"\\g00\\gB2"
 assert bo(b"\\g00\\gB2\r\n","icositriesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bo(b"\\gB3\r\n","icositriesc",64,
  b"\r\n",[4])is None
 assert bD(b"\x00\xff","icosididesc",64,b"\r\n")[0]\
  ==b"\\v00\\vBD"
 assert bo(b"\\v00\\vBD\r\n","icosididesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bo(b"\\vBE\r\n","icosididesc",64,
  b"\r\n",[4])is None
 assert bD(b"\x00\xff","icosihenesc",64,b"\r\n")[0]\
  ==b"\\w00\\wC3"
 assert bo(b"\\w00\\wC3\r\n","icosihenesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bo(b"\\wC4\r\n","icosihenesc",64,
  b"\r\n",[4])is None
 assert bD(b"\x00\xff","icosaesc",64,b"\r\n")[0]==b"\\i00\\iCF"
 assert bo(b"\\i00\\iCF\r\n","icosaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bo(b"\\iCG\r\n","icosaesc",64,b"\r\n",[
  4])is None
 assert bD(b"\x00\xff","enneaesc",64,b"\r\n")[0]==b"\\n00\\nD8"
 assert bo(b"\\n00\\nD8\r\n","enneaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bo(b"\\nD9\r\n","enneaesc",64,b"\r\n",[
  4])is None
 assert bD(b"\x00\xff","octaesc",64,b"\r\n")[0]==b"\\o00\\oE3"
 assert bo(b"\\o00\\oE3\r\n","octaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bo(b"\\oE4\r\n","octaesc",64,b"\r\n",[4
  ])is None
 assert bD(b"\x00\xff","heptaesc",64,b"\r\n")[0]==b"\\e00\\eF0"
 assert bo(b"\\e00\\eF0\r\n","heptaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bo(b"\\eF1\r\n","heptaesc",64,b"\r\n",[
  4])is None
 assert bD(b"\x00\xff","hexaesc",64,b"\r\n")[0]==b"\\h00\\hFF"
 assert bo(b"\\h00\\hFF\r\n","hexaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bo(b"\\hff\r\n","hexaesc",64,b"\r\n",[4
  ])is None
 assert bD(b"\x00\xff","pentaesc",64,b"\r\n")[0]==b"\\p000\\p120"
 assert bo(b"\\p000\\p120\r\n","pentaesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bo(b"\\p121\r\n","pentaesc",64,b"\r\n",
  [5])is None
 assert bD(b"\x00\xff","tetraesc",64,b"\r\n")[0]==b"\\q000\\q143"
 assert bo(b"\\q000\\q143\r\n","tetraesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bo(b"\\q144\r\n","tetraesc",64,b"\r\n",
  [5])is None
 assert bD(b"\x00\xff","triesc",64,b"\r\n")[0]==b"\\t000\\t168"
 assert bo(b"\\t000\\t168\r\n","triesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bo(b"\\t169\r\n","triesc",64,b"\r\n",[5
  ])is None
 assert bD(b"\x00\xff","duoesc",64,b"\r\n")[0]==b"\\d000\\d193"
 assert bD(b"\x00\xff","unesc",64,b"\r\n")[0]==b"\\u000\\u212"
 assert bD(b"\x00\xff","nonesc",64,b"\r\n")[0]==b"\\9000\\9313"
 assert bD(b"\x00\xff","octesc",64,b"\r\n")[0]==b"\\8000\\8377"
 assert bD(b"\x00\xff","septesc",64,b"\r\n")[0]==b"\\7000\\7513"
 assert bD(b"\x00\xff","ternesc",64,b"\r\n")[0]==b"\\t000000\\t100110"
 assert bD(b"Hi&<>$'\\\x00","chrprint",64,b"\r\n")[0
  ]==b"Hi&<>$'\\x2G\\x00"
 assert bo(b"\\x00\r\n","primary",64,b"\r\n",[4
  ])==b"\x00"
 assert bo(b"\\x1Y\\x2P\r\n","primary",64,
  b"\r\n",[8])==b"He"
 assert bo(b"\\x6R\r\n","primary",64,b"\r\n",[4
  ])==b"\xff"
 assert bo(b"\\x0a\r\n","primary",64,b"\r\n",[4
  ])==b"$"
 assert bo(b"\\x0b\r\n","primary",64,b"\r\n",[4
  ])==b"%"
 assert bo(b"\\x0c\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bo(b"\\x0d\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bo(b"\\x0e\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bo(b"\\x0f\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bo(b"\\x0g\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bo(b"\\x0h\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bo(b"\\x0i\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bo(b"\\x0j\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bo(b"\\x0k\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bo(b"\\x0l\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bo(b"\\x0m\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bo(b"\\x0n\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bo(b"\\x0o\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bo(b"\\x0p\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bo(b"\\x0q\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bo(b"\\x0r\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bo(b"\\x0s\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bo(b"\\x0t\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bo(b"\\x0u\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bo(b"\\x0v\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bo(b"\\x0w\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bo(b"\\x0x\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bo(b"\\x0y\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bo(b"\\x0z\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bo(b"\\x6S\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bo(b"\\xbb\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bo(b"\\x0Z\r\n","primary",64,b"\r\n",[4
  ])==b"#"
 assert bo(b"\\v00\r\n","primary",64,b"\r\n",[4
  ])is None
 assert bo(b"x00\r\n","primary",64,b"\r\n",[3])is None
 assert bo(b"\\x0\r\n","primary",64,b"\r\n",[3]
  )is None
 assert bo(b"\\x0\\x1\\xA\\x6R\r\n","minimal",
  64,b"\r\n",[13])==b"\x00\x01\x0a\xff"
 assert bo(b"\\x00\r\n","minimal",64,b"\r\n",[4
  ])is None
 assert bo(b"\\d000\\d193\r\n","duoesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bo(b"\\d194\r\n","duoesc",64,b"\r\n",[5
  ])is None
 assert bo(b"\\u000\\u212\r\n","unesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bo(b"\\u213\r\n","unesc",64,b"\r\n",[5]
  )is None
 assert bo(b"\\9000\\9313\r\n","nonesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bo(b"\\9314\r\n","nonesc",64,b"\r\n",[5
  ])is None
 assert bo(b"\\8000\\8377\r\n","octesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bo(b"\\8400\r\n","octesc",64,b"\r\n",[5
  ])is None
 assert bo(b"\\7000\\7513\r\n","septesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bo(b"\\7514\r\n","septesc",64,b"\r\n",[
  5])is None
 assert bo(b"\\t000000\\t100110\r\n","ternesc",
  64,b"\r\n",[16])==b"\x00\xff"
 assert bo(b"\\t100111\r\n","ternesc",64,
  b"\r\n",[8])is None
 assert bD(b"\x00\xff","quinesc",64,b"\r\n")[0]==b"\\50000\\52010"
 assert bo(b"\\50000\\52010\r\n","quinesc",64,
  b"\r\n",[12])==b"\x00\xff"
 assert bD(b"\x00\xff","quatesc",64,b"\r\n")[0]==b"\\q0000\\q3333"
 assert bo(b"\\q0000\\q3333\r\n","quatesc",64,
  b"\r\n",[12])==b"\x00\xff"
 assert bo(b"Hi&<>$'\\x2G\\x00\r\n","chrprint",
  64,b"\r\n",[15])==b"Hi&<>$'\\\x00"
 assert bo(b"\\x00 \r\n","primary",64,b"\r\n",[
  5])is None
 assert bo(b"\\x00\t\r\n","primary",64,b"\r\n",
  [5])is None
 assert bo(b"\xff\\n00\r\n","primary",64,
  b"\r\n",[5])is None
 nU=bD(b"foob","check",64,b"\r\n")
 rN=bo(nU[0]+b"\r\n","check",64,
  b"\r\n",[len(r)for r in nU[3]])
 assert rN[:4]==b"foob";assert len(rN)==8
 single=cq(["a","a","a","a","a"]);assert single["decode_ok"]is True
 assert single["chunks"]==1;assert single["total"]==sum(single["split"].values())
 assert single["header"]+single["payload"]==single["total"]
 assert single["header_vals"][1]=="IDENTIFIERS";assert single["header_vals"][2]==64
 assert single["header_bytes"]==(b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["octatriacontary_text"].startswith(
  b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["octatriacontary_text"].endswith(
  b"-----END IDENTIFIERS-----\r\n")
 assert single["fields"][7]==("x_marker_count",single["data_bytes"])
 assert single["fields"][8]==("octatriacontary_digit_count",2*single[
  "data_bytes"])
 assert single["fields"][9]==("backslase_count",single["data_bytes"])
 assert single["fields"][10]==("heptatriacontary_digit_count",0)
 assert single["fields"][11]==("x_count",0)
 assert single["fields"][12]==("octal_digit_count",0)
 assert single["fields"][16]==("hex_digit_count",0)
 assert single["fields"][20]==("total_digit_count",2*single["data_bytes"]
  )
 assert single["fields"][5][1]==single["data_bytes"]
 assert single["fields"][13][1]==0;assert single["fields"][14][1]<=64
 pair=cq(["a","b","a","b","a","b"]);assert pair["decode_ok"]is True
 assert pair["wlit"]==1;seq=["_a"]*20+["B"]*5+["c","d","e"]
 core=cq(seq);assert core["decode_ok"]is True
 assert core["covered"]==len(seq);assert core["trailing"]==0
 assert core["header"]+core["payload"]==core["total"]
 rc=cq([f"x{i}"for i in range(70)])
 assert rc["chunks"]==1;assert rc["decode_ok"]is True
 for kw in({"line_size":76},{"line_size":72},{"line_size":0},{
  "alphabet_mode":"boundary","line_size":60},{"alphabet_mode":"minimal"},
  {"alphabet_mode":"heptatriacontesc"},{"alphabet_mode":"hexatriacontesc"
  },{"alphabet_mode":"pentatriacontesc"},{"alphabet_mode":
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
  assert cq(seq,**kw)["decode_ok"]is True,kw
 assert iV(seq)["decode_ok"]is True
 assert e9(seq)["decode_ok"]is True
 assert i6(seq)["decode_ok"]is True
 assert ng(seq)["decode_ok"]is True
 assert na(seq)["decode_ok"]is True;assert s7(seq)["decode_ok"]is True
 assert qC(seq)["decode_ok"]is True;assert ou(seq)["decode_ok"]is True
 assert pa(seq)["decode_ok"]is True;assert rH(seq)["decode_ok"]is True
 assert jI(seq)["decode_ok"]is True;assert sm(seq)["decode_ok"]is True
 assert jD(seq)["decode_ok"]is True
 assert jD(seq)["decode_ok"]is True
 assert jF(seq)["decode_ok"]is True;assert si(seq)["decode_ok"]is True
 assert rG(seq)["decode_ok"]is True;assert ql(seq)["decode_ok"]is True
 assert qm(seq)["decode_ok"]is True;assert qu(seq)["decode_ok"]is True
 assert rM(seq)["decode_ok"]is True;assert sy(seq)["decode_ok"]is True
 assert n2(seq)["decode_ok"]is True
 assert kN(seq)["decode_ok"]is True;assert sn(seq)["decode_ok"]is True
 assert pP(seq)["decode_ok"]is True;assert ot(seq)["decode_ok"]is True
 assert t6(seq)["decode_ok"]is True;assert lG(seq)["decode_ok"]is True
 assert rn(seq)["decode_ok"]is True;assert mL(seq)["decode_ok"]is True
 assert oO(seq)["decode_ok"]is True;assert rj(seq)["decode_ok"]is True
 assert oP(seq)["decode_ok"]is True;assert rl(seq)["decode_ok"]is True
 assert kS(seq)["decode_ok"]is True;assert rg(seq)["decode_ok"]is True
 assert pR(seq)["decode_ok"]is True
 assert jQ(seq)["decode_ok"]is True
 assert im(seq)["decode_ok"]is True
 assert oS(seq)["decode_ok"]is True;assert sx(seq)["decode_ok"]is True
 assert gB(seq)==sx(seq)["total"];empty=bH([])
 assert empty["primary"]==0.0;assert empty["eligible"][0]==0
 assert empty["summary"]==[0.0,0.0,0.0,0.0];assert empty["octatriacontary"][3]==()
 rQ=bH(["a"]*20);assert rQ["eligible"][0]==1
 assert rQ["plugin"][0]==0.0;assert rQ["primary"]>0.0
 oZ=["a","b","a","c","a","b"];mixed=bH(oZ)
 assert mixed["primary"]>0.0
 h_bits= -(0.5*math.log2(0.5)+(1/3)*math.log2(1/3)+(1/6)*math.log2(1/6))
 assert abs(mixed["plugin"][1]-h_bits)<1e-9;assert tv(seq)["decode_ok"]is True
 assert kf(seq)["decode_ok"]is True
 assert py(seq)["decode_ok"]is True;assert pe(seq)["decode_ok"]is True
 assert lY(seq)["decode_ok"]is True;assert rm(seq)["decode_ok"]is True
def test_analyze_results_identifier_octatriacontary_escape_first_last():
 ids=dF();assert ids[:10]==EXPECTED_FIRST10
 assert ids[-10:]==EXPECTED_LAST10
 digest=hashlib.sha256(repr(ids).encode()).hexdigest();assert digest==EXPECTED_SHA256
 assert jY()==EXPECTED_DOC_ANCHORS
 assert eX()==EXPECTED_DOC_OCCURRENCES
