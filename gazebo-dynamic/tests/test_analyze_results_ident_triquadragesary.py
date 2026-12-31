"""Static parity contract (#9824): scripts/analyze_results.py identifier-triquadragesary-escape
item-sequence codelength profile vs documented
anchors (none invented); assumptions in PR body.
EXPECTED tables and comparator core segment live in
analyze_results_ident_triquadragesary_expected.py (split to stay under the 1048576-byte
inventory threshold)."""
import ast
import hashlib
import heapq
import math
import re
from collections import Counter
from pathlib import Path
from analyze_results_ident_triquadragesary_expected import (
    EXPECTED_TOTAL,
    EXPECTED_DISTINCT,
    EXPECTED_MAX_FREQUENCY,
    EXPECTED_MAX_SORTED,
    EXPECTED_MIN_FREQUENCY,
    EXPECTED_MIN_SORTED,
    EXPECTED_PLUGIN,
    EXPECTED_TRIQUADRAGESARY,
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
    bV,
    bw,
    aF,
    aX,
    aE,
    a0,
    au,
    ay,
    aw,
    an,
    ag,
    aI,
    af,
    ap,
    ah,
    ao,
    ai,
    aj,
    aU,
    aH,
    av,
    aG,
    aV,
    aW,
    bo,
    aS,
    a5,
    aT,
    a4,
    aY,
    aZ,
    be,
    bb,
    bj,
    bu,
    bh,
    bc,
    bv,
    bp,
    a6,
    bq,
    bn,
    bt,
    bx,
    bO,
    bI,
    ak,
    ab,
    aD,
    aa,
    am,
    ac,
    al,
    ad,
    aA,
    aO,
    az,
    aR,
    aq,
    ax,
    at,
    ae,
    aL,
    aC,
    ar,
    aB,
    aM,
    aN,
    bk,
    aJ,
    a2,
    aK,
    a1,
    aP,
    aQ,
    ba,
    a7,
    bg,
    br,
    bf,
    a9,
    bs,
    bl,
    a3,
    bm,
    bQ,
    bG,
    bJ,
    bC,
    cf,
    bz,
    bP,
    by,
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
def dY():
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
def kB(ids):
 return Counter(ids)
def ii(ids,target):
 return sorted(x for x,f in kB(ids).items()if f==target)
def pl(vals):
 if not vals:
  return 0.0
 vals=sorted(vals);h=(len(vals)-1)*0.5;lo,hi=math.floor(h),math.ceil(h)
 return vals[lo]+(h-lo)*(vals[hi]-vals[lo])
def tE(vals):
 return sum(vals)/len(vals)if vals else 0.0
def tQ(vals):
 if not vals:
  return 0.0
 mu=tE(vals)
 return math.sqrt(sum((v-mu)**2 for v in vals)/len(vals))
def stats4(vals):
 if not vals:
  return(0.0,0.0,0.0,0.0)
 return(r12(tE(vals)),r12(pl(vals)),r12(min(vals)),r12(max(
  vals)))
def vk_of(freq):
 return Counter(f for f in freq.values()if f>0)
def eG(freq):
 freq={x:f for x,f in freq.items()if f>0};n=sum(freq.values())
 if not n:
  return 0.0
 return-sum((f/n)*math.log(f/n)for f in freq.values())
def s8(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result-=1.0/x;x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(math.log(x)-0.5*inv-inv2/12.0+inv2**2/120.0-inv2**3/252.0)
 return result
def sz(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result+=1.0/(x*x);x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(inv+0.5*inv2+inv*inv2/6.0-inv2**2*inv/30.0+inv2**3*inv/42.0)
 return result
ALPHAS=[10**(-3+0.25*j)for j in range(17)]
def tJ(freqs,n=None,v=None,js=None,o4=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 if js is None:
  js=list(range(17))
 if o4 is None:
  o4=[0.0]*len(js)
 rows=[]
 for j,lp in zip(js,o4):
  a=ALPHAS[j];big_a=n+v*a
  if big_a>0 and v>0:
   e_val=s8(big_a+1)-sum(((f+a)/big_a)*s8(f+a+1)for f in freqs)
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
 primary=sum(r["w"]*r["e"]for r in rows);tA=rows[0]if rows else None
 for r in rows:
  if tA is None or r["w"]>tA["w"]:
   tA=r
 return{"rows":rows,"primary":primary,"map":tA,"n":n,"v":v}
jv=0.5772156649015328606
def ev(k):
 ri=sum(1/j for j in range(1,k));psi_k= -jv+ri
 alt=sum(((-1)**(j-1))/j for j in range(1,k))
 rn=(math.log(2)-((-1)**(k-1))*(math.log(2)-alt))
 return-psi_k+((-1)**k)*rn
def ez(freq):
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
def fd(ids):
 freq=kB(ids);n,v=len(ids),len(freq)
 mo=("miller_madow","panzeri_treves","grassberger",
  "hausser_strimmer","chao_shen","basharin_sd","jackknife_entropy",
  "simpson","gini_simpson","renyi_2","berger_parker")
 k0=("chao1","chao1_bc","zelterman","chao_bunge10","chao_lee",
  "efron_thisted10","good_toulmin10","jackknife1","jackknife2",
  "bootstrap","good_turing_v_over_c","margalef","menhinick","ttr")
 if not n or not v:
  return([(label,0.0)for label in mo],[(label,0.0)for label in
   k0],0.0)
 vk=vk_of(freq);v1,v2=vk.get(1,0),vk.get(2,0);h=eG(freq)
 corr=(v-1)/(2*n);s_val=sum(n/f for f in freq.values())
 tN=h+corr+(s_val-1)/(12*n*n)
 grassberger=sum((f/n)*(math.log(n)+ev(f))for f in freq.
  values())
 qU=1-v1/n;h_cs=0.0
 for f in freq.values():
  ph=qU*f/n;denom=1-(1-ph)**n
  if ph>0 and denom>0:
   h_cs-=ph*math.log(ph)/denom
 m2=sum((f/n)*math.log(f/n)**2 for f in freq.values());q_var=max(m2-h*h,0.0)
 sd_b=math.sqrt(q_var/n+(v-1)/(2*n*n))
 if n>=2:
  rA=0.0
  for ident,f in freq.items():
   tY=dict(freq);tY[ident]-=1;rA+=(f/n)*eG(tY)
  oV=n*h-(n-1)*rA
 else:
  oV=h
 ps=[f/n for f in freq.values()];simpson=sum(p*p for p in ps)
 tg=[("miller_madow",h+corr),("panzeri_treves",tN),(
  "grassberger",grassberger),("hausser_strimmer",ez(freq)),
  ("chao_shen",h_cs),("basharin_sd",sd_b),("jackknife_entropy",oV)
  ,("simpson",simpson),("gini_simpson",1-simpson),("renyi_2",-math.log(
  simpson)if simpson>0 else 0.0),("berger_parker",max(ps)),]
 chao1=(v+v1**2/(2*v2)if v2>0 else v+v1*(v1-1)/2);chao1_bc=v+v1*(v1-1)/(2*(v2+1))
 lam_z=2*v2/v1 if v1 else 0.0;q_z=1-math.exp(-lam_z)
 zelterman=v/q_z if q_z>0 else float(v);n_rare=sum(k*vk.get(k,0)for k in range(1,11))
 q_rare=sum(k*k*vk.get(k,0)for k in range(1,11))
 theta=(1-v1*q_rare/n_rare**2 if n_rare else 0.0)
 t5=sum(1 for f in freq.values()if f>10)
 s5=sum(1 for f in freq.values()if 2<=f<=10)
 l4=(t5+s5/theta if theta>0 else float(v))
 if qU>0 and n>1:
  kk=sum(f*(f-1)for f in freq.values());gamma2=max(v/qU*kk/(n*(n-1))-1.0,0.0)
  chao_lee=v/qU+v1/qU*gamma2
 else:
  chao_lee=float(v)
 s10=v+sum(((-1)**(k+1))*vk.get(k,0)for k in range(1,11));jack1=v+v1*(n-1)/n
 jack2=(v+v1*(2*n-3)/n-v2*(n-2)**2/(n*(n-1))if n>=2 else 0.0)
 bootstrap=v+sum((1-f/n)**n for f in freq.values())
 kE=(v/qU if qU>0 else float(v))
 sh=[("chao1",chao1),("chao1_bc",chao1_bc),("zelterman",zelterman),
  ("chao_bunge10",l4),("chao_lee",chao_lee),("efron_thisted10",
  float(s10)),("good_toulmin10",float(s10)),("jackknife1",jack1),(
  "jackknife2",jack2),("bootstrap",bootstrap),("good_turing_v_over_c",
  kE),("margalef",(v-1)/math.log(n)if n>1 else 0.0),("menhinick"
  ,v/math.sqrt(n)),("ttr",v/n),]
 return tg,sh,sd_b
def iJ(freqs,beta,n=None,v=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 big_a=n+v*beta
 if big_a<=0 or not freqs:
  return 0.0,0.0,big_a
 h_val=s8(big_a+1)-sum(((f+beta)/big_a)*s8(f+beta+1)for f in
  freqs)
 hq= -sum(((f+beta)/big_a)*math.log((f+beta)/big_a)for f in freqs if f+
  beta>0)
 return h_val,hq,big_a
def hF(freqs,tZ):
 freqs=[f for f in freqs if f>0];n=sum(freqs)
 if not n or tZ>=1:
  return 0.0
 return-sum((1-tZ)*(f/n)*math.log((1-tZ)*(f/n))for f in freqs)
def uo(freqs,tZ,split):
 base=hF(freqs,tZ)
 if tZ>0 and split>0:
  return base+tZ*math.log(split/tZ)
 return base
def nP(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values());n=sum(freqs)
 if not n:
  return 0.0,0.0,0.0
 v1=sum(1 for f in freqs if f==1);tZ=v1/(n+v1)if n+v1>0 else 0.0
 return(hF(freqs,tZ),uo(freqs,tZ,v1),tZ)
def mp(qs):
 return-sum(q*math.log(q)for q in qs if q>0)
def kh(ps,qs):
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
def kn_qs(freqs,q1=0.75,lam=None,lower=None):
 freqs=[f for f in freqs if f>0];n,v=sum(freqs),len(freqs)
 if not n or not v:
  return[],0.0
 if lam is None:
  lam=q1*v/n
 if lower is None:
  lower=[1/v]*v
 qs=[max(f-q1,0.0)/n+lam*u for f,u in zip(freqs,lower)]
 return qs,lam
def hm(freq):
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
 _,_,_,_,c1,c2,c3=hm(freq)
 def disc(f):
  return c1 if f==1 else c2 if f==2 else c3
 lam=sum(disc(f)for f in freqs)/n;qs=[max(f-disc(f),0.0)/n+lam/v for f in freqs]
 return qs,lam
def mW(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0,0.0
 qs,lam=kn_qs(freqs);qms,_=mkn_qs(freq)
 return mp(qs),mp(qms),lam
def iW(freq):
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
def mV(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0
 return(mp(jm_qs(freqs)),iW(freq))
def rp(freq,pU=5,q1=0.75,lower=None,n_q=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"alpha":0.0,"r":0.0,"qs":[],"seen":[],"sum_seen":0.0}
 seen=[f>pU for f in freqs];s6=n if n_q is None else n_q
 qs=[(f-q1)/s6 if s else 0.0 for f,s in zip(freqs,seen)]
 sum_seen=sum(q for q,s in zip(qs,seen)if s);tZ=1.0-sum_seen
 if not any(not s for s in seen):
  alpha=0.0
  if sum_seen>0:
   qs=[q/sum_seen if s else 0.0 for q,s in zip(qs,seen)];sum_seen=sum(qs)
 else:
  if lower is None:
   u_val=1.0/(v if v_u is None else v_u)if(v if v_u is None else v_u)else 0.0
   lower=[u_val]*v
  ua=sum(u for u,s in zip(lower,seen)if not s)
  alpha=tZ/ua if ua else 0.0
  qs=[q if s else alpha*u for q,s,u in zip(qs,seen,lower)]
 return{"h":mp(qs),"alpha":alpha,"r":tZ,"qs":qs,"seen":seen,
  "sum_seen":sum_seen}
def iV(freq):
 raw=rp(freq)
 return raw["h"],raw["alpha"],raw["r"]
def sb_raw(freq,pU=5,alpha=0.4,lower=None,n_s=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"z":0.0,"qs":[],"rs":[],"seen":[]}
 seen=[f>pU for f in freqs];s6=n if n_s is None else n_s
 if lower is None:
  vv=v if v_u is None else v_u;u_val=1.0/vv if vv else 0.0;lower=[u_val]*v
 rs=[f/s6 if s and s6 else alpha*u if not s else 0.0 for f,s,u
  in zip(freqs,seen,lower)]
 z=sum(rs);qs=[r/z if z else 0.0 for r in rs]
 return{"h":mp(qs),"z":z,"qs":qs,"rs":rs,"seen":seen}
def ny(freq):
 raw=sb_raw(freq)
 return raw["h"],raw["z"]
def gr(freq,kmax=10,sF=False,use_z=True,lc=
 None):
 freq={x:f for x,f in freq.items()if f>0};vk=vk_of(freq)
 rT=sorted(k for k,c in vk.items()if c>0);z_of_k={}
 for idx,k in enumerate(rT):
  q=rT[idx-1]if idx else 0;t=(rT[idx+1]if idx+1<len(rT)else 2*k-q)
  z_of_k[k]=ratio(2*vk[k],t-q)
 ks=[k for k in rT if kmax is None or k<=kmax]
 if not ks:
  return ks,z_of_k,0.0,0.0,0.0,[]
 ys=[math.log(z_of_k[k])if use_z and z_of_k[k]>0 else math.log(vk[k])if
  not use_z else 0.0 for k in ks]
 xs=[math.log(k)for k in ks]
 if lc is not None:
  b=lc;a=tE([y-b*x for x,y in zip(xs,ys)])
 elif len(ks)<2:
  b,a=0.0,ys[0]
 else:
  ws=[vk[k]if sF else 1.0 for k in ks];sw=sum(ws)
  mx=sum(w*x for w,x in zip(ws,xs))/sw;my=sum(w*y for w,y in zip(ws,ys))/sw
  denom=sum(w*(x-mx)**2 for w,x in zip(ws,xs))
  b=(sum(w*(x-mx)*(y-my)for w,x,y in zip(ws,xs,ys))/denom if denom else
   0.0)
  a=my-b*mx
 residuals=[y-(a+b*x)for x,y in zip(xs,ys)];my=tE(ys)
 ss_tot=sum((y-my)**2 for y in ys);ss_res=sum(r*r for r in residuals)
 r2=1-ss_res/ss_tot if ss_tot>0 else 0.0
 return ks,z_of_k,a,b,r2,residuals
def pJ(k,b):
 if k<1:
  return 0.0
 return(k+1)*(1+1/k)**b
def t8(freq,kmax=10,sF=False,use_z=True,lc=None,
 tZ=None,q1="smoothed"):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 ks,z_of_k,a,b,r2,residuals=gr(freq,kmax=kmax,sF=
  sF,use_z=use_z,lc=lc)
 if not n or not v:
  return{"h":0.0,"p0":0.0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":z_of_k,
   "residuals":residuals,"qs":[],"fstars":[],"sum_fstar":0.0}
 vk=vk_of(freq);v1=vk.get(1,0);p0=ratio(v1,n)if tZ is None else tZ
 def rf(k):
  if q1=="none":
   return float(k)
  if q1=="raw_turing"and vk.get(k+1,0)>0 and vk.get(k,0):
   return(k+1)*vk[k+1]/vk[k]
  return pJ(k,b)
 fstars=[rf(f)for f in freqs];sum_fstar=sum(fstars)
 qs=[(1-p0)*fs/sum_fstar if sum_fstar else 0.0 for fs in fstars]
 return{"h":mp(qs),"p0":p0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":
  z_of_k,"residuals":residuals,"qs":qs,"fstars":fstars,"sum_fstar":
  sum_fstar}
def k8(freq):
 raw=t8(freq)
 return raw["h"],raw["p0"],raw["a"],raw["b"]
def eC(ids):
 left={x:set()for x in set(ids)};right={x:set()for x in set(ids)}
 for prev,cur in zip(ids,ids[1:]):
  left[cur].add(prev);right[prev].add(cur)
 return({x:len(s)for x,s in left.items()},{x:len(s)for x,s in right.items
  ()})
def iT(up):
 items=sorted(up.items())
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
def cW(lengths):
 out={};code,prev=0,0
 for ident,length in sorted(lengths.items(),key=lambda kv:(kv[1],kv[0])):
  code<<=(length-prev);out[ident]=format(code,"b").zfill(length);code+=1;prev=length
 return out
def jk(freq):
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
def fq(freq):
 freq={x:f for x,f in freq.items()if f>0};n,v=sum(freq.values()),len(freq)
 if not n or not v:
  return(0.0,0.0,0.0,0)
 lengths,_,_=iT(freq);h_bits=eG(freq)/math.log(2)
 length=sum(f*lengths[x]for x,f in freq.items())/n
 return(length,h_bits,length-h_bits,max(lengths.values()))
def gU(ids,alpha,ks=()):
 v=len(set(ids));counts={};total=0.0;prefix={};wanted=set(ks)
 for t,ident in enumerate(ids,start=1):
  before=counts.get(ident,0.0)+alpha;denom=(t-1)+alpha*v
  if denom>0 and before>0:
   total-=math.log2(before/denom)
  counts[ident]=counts.get(ident,0.0)+1
  if t in wanted:
   prefix[t]=total
 return total,prefix
def od(x):
 return math.ceil(math.log2(x))if x>1 else 0
def m4(seq):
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
def tw(seq,nO=None):
 parse=m4(seq);v=(len(set(seq))if nO is None else nO)
 literal=od(max(v,1))
 bits=sum(od(max(b,1))+literal for b in parse["bounds"])
 if parse["incomplete"]is not None:
  bits+=od(max(parse["dict_size"],1))
 return parse,float(bits)
def tx(seq):
 n=len(seq);freq=kB(seq)
 h_bits=(eG(freq)/math.log(2)if n else 0.0);parse,bits=tw(seq)
 c=len(parse["phrases"]);norm=(c*math.log2(n)/n if n>1 else 0.0)
 return(h_bits,c,bits,ratio(bits,n),norm)
def nE(x):
 return(1,x)if isinstance(x,str)else(0,x)
def k6(seq):
 sent="__sentinel__";tS=set(seq)
 while sent in tS:
  sent+="_"
 return sent
def jp(ranks):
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
def dj(ranks):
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
def nl(seq,alphabet):
 lst=list(alphabet);out=[]
 for x in seq:
  idx=lst.index(x);out.append(idx)
  if idx:
   lst.pop(idx);lst.insert(0,x)
 return out
def t4(seq):
 runs=[]
 for x in seq:
  if runs and runs[-1][0]==x:
   runs[-1]=(x,runs[-1][1]+1)
  else:
   runs.append((x,1))
 return runs
def cY(counts,total):
 if not total:
  return 0.0
 return-sum((c/total)*math.log2(c/total)for c in counts if c)
def qN(seq,hv="first",rN=None):
 seq=list(seq);n=len(seq);alphabet=sorted(set(seq),key=nE)
 if hv=="none":
  sent=None;ext=seq;rank={x:i for i,x in enumerate(alphabet)}
  order=dj([rank[x]for x in ext])
  last=[ext[i-1]for i in order]if n else[];primary_index=order.index(0)if n else 0
 else:
  sent=k6(seq);ext=seq+[sent]
  if hv=="last":
   rank={x:i for i,x in enumerate(alphabet)};rank[sent]=len(alphabet)
  else:
   rank={sent:0};rank.update({x:i+1 for i,x in enumerate(alphabet)})
  order=jp([rank[x]for x in ext]);last=[ext[i-1]for i in order]
  primary_index=order.index(0)
 m=len(ext);runs=t4(last)
 if rN is not None:
  i6=list(rN)
 elif sent is not None:
  i6=[sent]+alphabet
 else:
  i6=alphabet
 mtf=nl(last,i6)
 h_mtf_bits=cY(Counter(mtf).values(),m);b_mtf=m*h_mtf_bits
 h_l_bits=cY(Counter(last).values(),m);starts={}
 for pos,x in enumerate(sorted(last,key=lambda y:rank[y])):
  starts.setdefault(x,pos)
 seen=Counter();lf=[]
 for x in last:
  lf.append(starts[x]+seen[x]);seen[x]+=1
 ol=[];idx=primary_index
 for _ in range(m):
  ol.append(last[idx]);idx=lf[idx]
 tX=ol[::-1]
 return{"n":n,"m":m,"sentinel":sent,"primary_index":primary_index,"last":
  last,"runs":runs,"run_count":len(runs),"mtf":mtf,"zero_share":ratio(mtf
  .count(0),m),"h_mtf_bits":h_mtf_bits,"b_mtf":b_mtf,"per_token":ratio(
  b_mtf,n),"h_l_bits":h_l_bits,"b_bwt0":m*h_l_bits,"lf":lf,"inverse_ok":
  tX==ext,}
def r4(seq,pk=2,method="C",nL=True,rL=None):
 seq=list(seq);n=len(seq);uk=len(set(seq))
 ul=(uk if rL is None else rL)
 contexts={o:{}for o in range(pk+1)};bits=[];probs=[];coded=[]
 escape_counts=Counter()
 for t,x in enumerate(seq):
  prob=1.0;kU=None
  for order in range(pk,-1,-1):
   if order>t:
    escape_counts[order]+=1
    continue
   ctx=tuple(seq[t-order:t])if order else();s1=contexts[order].get(ctx)
   if not s1:
    escape_counts[order]+=1
    continue
   total=sum(s1.values());distinct=len(s1);c=s1.get(x,0)
   if c>0:
    if method=="A":
     factor=c/(total+1)
    elif method=="B":
     factor=(c-0.5)/total
    elif method=="D":
     factor=(2*c-1)/(2*total)
    else:
     factor=c/(total+distinct)
    prob*=factor;kU=order
    break
   if method=="A":
    factor=1/(total+1)
   elif method in("B","D"):
    factor=distinct/(2*total)
   else:
    factor=distinct/(total+distinct)
   prob*=factor;escape_counts[order]+=1
  if kU is None:
   kU= -1;prob*=(1/ul if ul>0 else 1.0)
  probs.append(prob);bits.append(-math.log2(prob)if prob>0 else 0.0)
  coded.append(kU)
  if nL or kU<0:
   top=pk
  else:
   top=kU
  for order in range(min(top,t)+1):
   ctx=tuple(seq[t-order:t])if order else()
   s1=contexts[order].setdefault(ctx,Counter());s1[x]+=1
 return{"bits":bits,"probs":probs,"coded":coded,"escape_counts":
  escape_counts,"contexts":contexts,"total_bits":sum(bits)}
def o5(a,b):
 m=max(a,b)
 return m+math.log(math.exp(a-m)+math.exp(b-m))
def qX(seq,pj=2,alpha=0.5,prior=0.5,lW=None):
 seq=list(seq);n=len(seq);uk=len(set(seq))
 uj=(uk if lW is None else lW);nodes={};bits=[];probs=[]
 kt_bits=[[],[],[]]
 def tI(ctx):
  node=nodes.get(ctx)
  if node is None:
   node={"counts":Counter(),"total":0,"log_pe":0.0,"log_pw":0.0,
    "sum_child":0.0}
   nodes[ctx]=node
  return node
 for t,x in enumerate(seq):
  path=[tuple(seq[t-d:t])if d else()for d in range(min(pj,t)+1)]
  for ctx in path:
   tI(ctx)
  for d in range(3):
   ctx=(tuple(seq[t-d:t])if d and t>=d else());node=nodes.get(ctx)
   c=node["counts"].get(x,0)if node else 0;total=node["total"]if node else 0
   q=((c+alpha)/(total+alpha*uj)if uj>0 else 1.0)
   kt_bits[d].append(-math.log2(q)if q>0 else 0.0)
  k1=nodes[()]["log_pw"]
  for ctx in path:
   node=nodes[ctx]
   if uj>0:
    node["log_pe"]+=math.log((node["counts"].get(x,0)+alpha)/(node[
     "total"]+alpha*uj))
  oh=None;og=None
  for depth in range(len(path)-1,-1,-1):
   node=nodes[path[depth]];old_pw=node["log_pw"]
   if depth==pj:
    new_pw=node["log_pe"]
   else:
    if oh is not None:
     node["sum_child"]+=(og-oh)
    new_pw=o5(math.log(prior)+node["log_pe"],math.log(1-prior)+
     node["sum_child"])
   node["log_pw"]=new_pw;oh,og=old_pw,new_pw
  delta=nodes[()]["log_pw"]-k1;probs.append(math.exp(delta))
  bits.append(-delta/math.log(2))
  for ctx in path:
   node=nodes[ctx];node["counts"][x]+=1;node["total"]+=1
 return{"bits":bits,"probs":probs,"total_bits":sum(bits),"nodes":nodes,
  "kt_bits":kt_bits}
def rQ(node,depth,pj=2,prior=0.5):
 if depth==pj:
  return 1.0
 return math.exp(math.log(prior)+node["log_pe"]-node["log_pw"])
def kY(seq,tie="min_repr",me="overlap",pU=2,cap=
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
  if me=="nonoverlap":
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
  if best<pU:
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
def g2(sym,rules):
 if sym[0]=="T":
  return[sym[1]]
 a,b=rules[sym[1]]
 return g2(a,rules)+g2(b,rules)
def go(seq,**kw):
 seq=list(seq);n=len(seq);v=len(set(seq));core=kY(seq,**kw)
 r_count=len(core["rules"]);m=len(core["final"]);g=m+2*r_count;alphabet=v+r_count
 b_fixed=float(g*od(alphabet))if alphabet>1 else 0.0
 return{"core":core,"n":n,"v":v,"r_count":r_count,"m":m,"g":g,"alphabet":
  alphabet,"b_fixed":b_fixed,"per_token":ratio(b_fixed,n),"g_over_n":
  ratio(g,n)}
def q3(seq,alpha0=0.5,pU=4,beta=0.5,guard=True,reset=True):
 seq=list(seq);v=len(set(seq))
 def po(b,total):
  return{"b":b,"e":{},"C":total,"next":{},"default":0,"tc":{},"visits":0}
 states=[po(alpha0,v*alpha0)];current=0;clones=0;bits=[];probs=[];coded_at=[]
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
  dk=states[dest]["visits"]-(1 if dest==current else 0);cloned=False
  if st["tc"][x]>=pU and(not guard or dk>st["tc"][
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
def pz(vals,q):
 if not vals:
  return 0.0
 s=sorted(vals)
 if len(s)==1:
  return float(s[0])
 pos=q*(len(s)-1);lo=math.floor(pos);hi=math.ceil(pos)
 if lo==hi:
  return float(s[int(pos)])
 return s[lo]+(s[hi]-s[lo])*(pos-lo)
def h3(syms):
 try:
  return sorted(syms)
 except TypeError:
  return sorted(syms,key=repr)
def qn(freq,m,alloc="primary"):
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
def pB(seq,m=None,alloc="primary",f8="asc",tk=
 False,lower=1<<23,flush=4):
 seq=list(seq);freq=kB(seq);n,v=len(seq),len(freq)
 if m is None:
  m=4096 if v<=4096 else 1
  while m<2*v:
   m<<=1
 elif m<v:
  m=1
  while m<2*v:
   m<<=1
 mbits=int(math.log2(m))if m>0 else 0
 if f8=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=h3(freq)
 q=qn(freq,m,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/m)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/m)*math.log2(q[x]/m)for x in alphabet)if v else 0.0)
 pq=(list(range(n))if tk else list(range(n-1,-1,-1)));state=lower
 emitted=[];rows=[]
 for pos in pq:
  x=seq[pos];before=state;qq,cc=q[x],cum[x];x_max=((lower>>mbits)<<8)*qq;cnt=0
  while state>=x_max:
   emitted.append(state&255);state>>=8;cnt+=1
  state=((state//qq)<<mbits)+(state%qq)+cc
  rows.append((pos+1,x,qq,cc,before,cnt,state))
 x_final=state;ta=len(emitted)
 if not n:
  total_bits=0.0
 elif flush is None:
  total_bits=8*ta+math.log2(x_final)
 else:
  total_bits=float(8*(ta+flush))
 stack=list(emitted);dstate=x_final;decoded=[];sq=[None]*m if v else[]
 for x in alphabet:
  for slot in range(cum[x],cum[x]+q[x]):
   sq[slot]=x
 ok=True
 for _ in range(n):
  slot=dstate&(m-1);x=sq[slot]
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
 q9=list(reversed(seq))if tk else list(seq)
 decode_ok=bool(ok and decoded==q9)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"m":m,"mbits":
  mbits,"lower":lower,"ideal":ideal,"cross":cross,"h_q":h_q,"x_final":
  x_final,"emitted":emitted,"e":ta,"total_bits":total_bits,"rows":
  rows,"decode_ok":decode_ok,"decode_final":dstate,"consumed":ta-len
  (stack),"decoded":decoded}
def h4(slot,table_l,r_bits,spread):
 if spread=="bitrev":
  rank=0;x=slot
  for _ in range(r_bits):
   rank=(rank<<1)|(x&1);x>>=1
  return rank
 return(slot*spread)%table_l
def pS(seq,table_l=None,alloc="primary",f8="asc",
 tk=False,end_state=None,jn=None,spread=2654435761):
 seq=list(seq);freq=kB(seq);n,v=len(seq),len(freq)
 if table_l is None:
  table_l=4096 if v<=4096 else 1
  while table_l<2*v:
   table_l<<=1
 elif table_l<v:
  table_l=1
  while table_l<2*v:
   table_l<<=1
 r_bits=int(math.log2(table_l))if table_l>0 else 0
 if f8=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=h3(freq)
 q=qn(freq,table_l,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/table_l)*math.log2(q[x]/table_l)for x in alphabet)if v
  else 0.0)
 ends=[cum[x]+q[x]for x in alphabet];slot_symbol=[];slot_rank=[]
 for slot in range(table_l):
  rank=h4(slot,table_l,r_bits,spread);slot_rank.append(rank)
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
 pq=(list(range(n))if tk else list(range(n-1,-1,-1)));cur=end_state
 emitted=[];rows=[];nb_by_pos=[0]*n
 for pos in pq:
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
 initial=cur;ta=sum(nb_by_pos)
 if jn is None:
  jn=r_bits
 total_bits=float(jn+ta)if n else 0.0;stack=list(emitted)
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
 q9=list(reversed(seq))if tk else list(seq)
 decode_ok=bool(ok and decoded==q9 and dstate==end_state and not
  stack)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"l":table_l,"r":
  r_bits,"ideal":ideal,"cross":cross,"h_q":h_q,"slot_symbol":slot_symbol,
  "slot_rank":slot_rank,"slots_of":slots_of,"slot_j":slot_j,"slot_t":
  slot_t,"slot_nb":slot_nb,"initial":initial,"end_state":end_state,
  "emitted":emitted,"e":ta,"total_bits":total_bits,"rows":rows,
  "nb_by_pos":nb_by_pos,"decode_ok":decode_ok,"decode_final":dstate,
  "consumed":ta if decode_ok else 0,"decoded":decoded,"visits":
  visits,"spread":spread}
def hc(m):
 b=0 if m==1 else(m-1).bit_length()
 return b,(1<<b)-m
def ha(n,m):
 q,rem=divmod(n,m)
 if m==1:
  return q+1
 b,cutoff=hc(m)
 return q+1+(b-1 if rem<cutoff else b)
def fo(n,m,unary="zeros_one"):
 q,rem=divmod(n,m)
 if unary=="ones_zero":
  prefix="1"*q+"0"
 else:
  prefix="0"*q+"1"
 if m==1:
  return prefix
 b,cutoff=hc(m)
 if rem<cutoff:
  return prefix+(format(rem,f"0{b-1}b")if b>1 else"")
 return prefix+format(rem+cutoff,f"0{b}b")
def hs(ids,freq,mode="freq_desc"):
 if mode=="id_asc":
  return h3(freq)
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
def kD(ids,pA="freq_desc",tj=None,unary="zeros_one"):
 ids=list(ids);freq=kB(ids);order=hs(ids,freq,pA)
 ranks={x:i for i,x in enumerate(order)};occ_ranks=[ranks[x]for x in ids]
 if tj is not None:
  m_star=tj
 elif ids:
  m_star=min(range(1,65),key=lambda m:(sum(ha(r,m)for r in
   occ_ranks),m))
 else:
  m_star=1
 lengths=[ha(r,m_star)for r in occ_ranks]
 codewords={x:fo(ranks[x],m_star,unary)for x in order}
 bits="".join(codewords[x]for x in ids);decoded=[];pos=0
 b,cutoff=hc(m_star);ok=True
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
def fk(v):
 return 2*(v.bit_length()-1)+1
def fj(v):
 fl=v.bit_length()-1
 return fk(fl+1)+fl
def fm(v):
 total=1;k=v
 while k>1:
  bits=k.bit_length();total+=bits;k=bits-1
 return total
def g6(v):
 a,b=1,2;k=2
 while b<=v:
  a,b=b,a+b;k+=1
 return k
def gh(v):
 fl=v.bit_length()-1
 return"0"*fl+format(v,"b")
def gd(v):
 fl=v.bit_length()-1;suffix=(format(v-(1<<fl),f"0{fl}b")if fl else"")
 return gh(fl+1)+suffix
def gl(v):
 groups=[];k=v
 while k>1:
  groups.append(format(k,"b"));k=len(groups[-1])-1
 return"".join(reversed(groups))+"0"
def dn(v):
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
def gv(v):
 return"0"*(v-1)+"1"
ju=(("delta",gd,fj),("gamma",
 gh,fk),("omega",gl,fm)
 ,("fibonacci",dn,g6),("unary",gv,
 lambda v:v))
def gG(bits,pos):
 z=0
 while pos<len(bits)and bits[pos]=="0":
  z+=1;pos+=1
 if pos+z+1>len(bits):
  return None,pos
 return int(bits[pos:pos+z+1],2),pos+z+1
def gF(bits,pos):
 head,pos=gG(bits,pos)
 if head is None:
  return None,pos
 fl=head-1
 if pos+fl>len(bits):
  return None,pos
 suffix=int(bits[pos:pos+fl],2)if fl else 0
 return(1<<fl)+suffix,pos+fl
def gH(bits,pos):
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
fz={"delta":gF,"gamma":gG,"omega":
 gH}
def mm(ids,pA="freq_desc",offset=0):
 ids=list(ids);freq=kB(ids);order=hs(ids,freq,pA)
 ranks={x:i+1 for i,x in enumerate(order)};coded={x:ranks[x]+offset for x in order}
 totals,codewords,lengths={},{},{}
 for label,cw_fn,len_fn in ju:
  codewords[label]={x:cw_fn(coded[x])for x in order}
  lengths[label]={x:len_fn(coded[x])for x in order}
  totals[label]=sum(lengths[label][x]for x in ids)
 occ_lengths=[lengths["delta"][x]for x in ids];decode={}
 for label in("delta","gamma","omega"):
  bits="".join(codewords[label][x]for x in ids);inv={coded[x]:x for x in order}
  decoded,pos,ok=[],0,True
  for _ in ids:
   value,pos=fz[label](bits,pos)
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
def ns(freq,limit=10,oW=False,su=False,
 gi=False):
 freq={x:f for x,f in freq.items()if f>0};v=len(freq)
 if not v:
  return{},True,limit
 feasible=v<=(1<<limit);used=limit if feasible else od(v)
 if v==1:
  return{next(iter(freq)):1},feasible,used
 asc=h3(freq);rank={x:i for i,x in enumerate(asc)}
 def ub(x):
  return-rank[x]if su else rank[x]
 uc=[(freq[x],0,ub(x),x)for x in asc]
 uc.sort(key=lambda t:(t[0],t[1],t[2]))
 if gi:
  queue=sorted(uc,key=lambda t:(-t[0],repr(t[3])))
 else:
  queue=list(uc)
 for _level in range(used,1,-1):
  rY=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];rY.append((a[0]+b[0],1,len(rY),(a,b)))
  merged=uc+rY
  merged.sort(key=lambda t:(t[0],-t[1]if oW else t[1],t[2]));queue=merged
 lengths={x:0 for x in freq}
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*v-2]:
  count(item)
 return lengths,feasible,used
def tP(ids,limit=10,**kw):
 ids=list(ids);freq=kB(ids)
 lengths,feasible,used=ns(freq,limit,**kw);codewords={}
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
qd="\uffffNYT"
def qm(counts,distinct,nn,kI,hg):
 rank={x:i for i,x in enumerate(distinct)};heap=[]
 for x in distinct:
  if x in counts or hg is not None:
   weight=counts.get(x,0)+(hg or 0.0)
   heap.append((weight,0,x,rank[x],("leaf",x)))
 if kI:
  heap.append((nn,0,qd,len(distinct),("leaf",qd)))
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
def lA(seq,bitstring,distinct,width,mT,nn,
 nx,hg):
 counts={};pos=0;decoded=[];v=len(distinct)
 for _ in range(len(seq)):
  tp=(nx or hg is not None or len(counts)<v)
  root,_paths,sP=qm(counts,distinct,nn,tp,
   hg)
  if root is None:
   return False,pos,len(bitstring)-pos
  node=root
  while node[0]!="leaf":
   if pos>=len(bitstring):
    return False,pos,0
   bit=bitstring[pos];pos+=1;node=node[1]if bit=="0"else node[2]
  if node[1]==qd:
   if width:
    chunk=bitstring[pos:pos+width]
    if len(chunk)<width:
     return False,pos,0
    pos+=width;idx=int(chunk,2)
   else:
    idx=0
   if idx>=len(mT):
    return False,pos,len(bitstring)-pos
   symbol=mT[idx]
  else:
   symbol=node[1]
  decoded.append(symbol);counts[symbol]=counts.get(symbol,0)+1
 ok=decoded==list(seq)and pos==len(bitstring)
 return ok,pos,len(bitstring)-pos
def sR(seq,nn=1.0,nx=False,kJ="id_asc",
 lk=False,hE=False,hg=None):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct)
 if lk:
  width=od(v+1)
 else:
  width=od(v)
 if kJ=="first":
  mT=[]
  for x in seq:
   if x not in mT:
    mT.append(x)
 else:
  mT=list(distinct)
 rm={x:i for i,x in enumerate(mT)};counts={};rows=[];n9=[]
 attributed={};first_pos={};first_bits={};split=[0,0,0];new_count=0;repeat_count=0
 cum=0
 for pos,x in enumerate(seq,1):
  k2=x in counts;iE=counts.get(x,0)
  if hE:
   counts[x]=iE+1
  tp=(nx or hg is not None or len(counts)<v)
  _root,paths,sP=qm(counts,distinct,nn,tp,
   hg)
  if k2:
   repeat_count+=1
  else:
   new_count+=1;first_pos[x]=pos
  if hg is not None or k2 or hE:
   code=paths[x]
   if k2:
    split[2]+=len(code)
   else:
    split[0]+=len(code)
  else:
   rS=paths[qd];fixed=format(rm[x],"b").zfill(width)if width else""
   code=rS+fixed;split[0]+=len(rS);split[1]+=width
  if not k2:
   first_bits[x]=len(code)
  cum+=len(code);n9.append(code);attributed[x]=attributed.get(x,0)+len(code)
  rows.append((pos,x,k2,iE,code,len(code),cum))
  if not hE:
   counts[x]=iE+1
 bitstring="".join(n9)
 hf=(nx or hg is not None or len(counts)<v)
 _root,final_paths,final_depths=qm(counts,distinct,nn,
  hf,hg)
 if hE:
  decode_ok=False;consumed=0;trailing=len(bitstring)
 elif seq:
  decode_ok,consumed,trailing=lA(seq,bitstring,distinct,width,
   mT,nn,nx,hg)
 else:
  decode_ok,consumed,trailing=True,0,0
 return{"total":cum,"rows":rows,"bitstring":bitstring,"occ_lengths":[r[5]
  for r in rows],"attributed":attributed,"first_pos":first_pos,
  "first_bits":first_bits,"split":tuple(split),"new_count":new_count,
  "repeat_count":repeat_count,"final_paths":final_paths,"final_depths":
  final_depths,"decode_ok":decode_ok,"consumed":consumed,"trailing":
  trailing,"width":width,"distinct":distinct}
def gV(seq):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct);width=od(v)
 rank={x:i for i,x in enumerate(distinct)};counts={};total=0;pop=heapq.heappop
 push=heapq.heappush;tn=heapq.heapify
 for x in seq:
  nyt=x not in counts;leaves=[(c,0,s,rank[s],s==x)for s,c in counts.items()]
  if len(counts)<v:
   leaves.append((1.0,0,qd,v,nyt))
  tn(leaves);seqn=v+1;depth=0
  while len(leaves)>1:
   w1,h1,m1,_a,c1=pop(leaves);w2,h2,m2,_b,c2=pop(leaves);qR=c1 or c2
   if qR:
    depth+=1
   push(leaves,(w1+w2,1+(h1 if h1>h2 else h2),m1 if m1<m2 else m2,seqn,
    qR))
   seqn+=1
  total+=depth+(width if nyt else 0);counts[x]=counts.get(x,0)+1
 return total
def lM(seq,i,window,max_len,overlap,lg):
 n=len(seq);qL,best_d=0,0;tC=min(max_len,n-i)
 for d in range(1,min(window,i)+1):
  ell=0;limit=tC if overlap else min(tC,d)
  while ell<limit and seq[i+ell]==seq[i-d+ell]:
   ell+=1
  if ell>qL or(lg and ell==qL and ell>0):
   qL,best_d=ell,d
   if qL==tC and not lg:
    break
 return qL,best_d
def pd(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,lg=False,iX=True,ni=True,hk=
 "sorted",width_v=None):
 seq=list(seq);n=len(seq);v=len(set(seq))if width_v is None else width_v
 width=od(v)if v>1 else 0;m0=(1 if iX else 0)+width
 os=od(window)if window>1 else 0
 rr=od(max_len-min_match+1)if max_len>=min_match else 0;tokens=[]
 allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter();cum=0;i=0
 while i<n:
  ell,d=lM(seq,i,window,max_len,overlap,lg)
  iL=ell<min_match
  if lazy and not iL and i+1<n:
   q6,sO=lM(seq,i+1,window,max_len,overlap,lg
    )
   if q6>=ell+1:
    iL=True
  if iL:
   charge=m0;cum+=charge
   tokens.append((i+1,"literal",seq[i],1,charge,cum,(seq[i],)));allocated[i]+=charge
   lit_counts[seq[i]]+=1;i+=1
  else:
   charge=((1 if ni else 0)+os+rr);cum+=charge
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
def hV(seq,order):
 freq=kB(seq)
 if order=="freq_desc":
  return[x for x,_f in sorted(freq.items(),key=lambda kv:(-kv[1],repr(kv[
   0])))]
 if order=="first":
  seen=[]
  for x in seq:
   if x not in seen:
    seen.append(x)
  return seen
 return h3(freq)
def na(codes,initial,offset=0,cap=None,qP=None,nj=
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
  out.extend(cur);skip=(nj is not None and len(prev)>=nj)
  if not skip:
   if cap is not None and qP=="freeze"and next_code>=cap:
    pass
   else:
    dictionary[next_code]=prev+(cur[0],);next_code+=1
    if cap is not None and qP=="reset"and next_code>=cap and cap>len(
     initial):
     dictionary={offset+i:(x,)for i,x in enumerate(initial)}
     next_code=offset+len(initial)
  prev=cur
 return{"ok":ok,"out":out,"kwkwk":kwkwk,"final_size":len(dictionary),
  "next_code":next_code}
def rH(seq,order="sorted",offset=0,cap=None,qP=None,
 nj=None,nQ="primary",width_v=None):
 seq=list(seq);n=len(seq);initial=hV(seq,order);v=len(initial)
 dictionary={(x,):offset+i for i,x in enumerate(initial)};next_code=offset+v;raw=[]
 additions=[]
 if n:
  w=(seq[0],);start=1
  for i in range(1,n):
   c=seq[i]
   if nj is not None and len(w)>=nj:
    raw.append((start,dictionary[w],w,next_code));w=(c,);start=i+1
   elif w+(c,)in dictionary:
    w=w+(c,)
   else:
    raw.append((start,dictionary[w],w,next_code))
    if cap is not None and qP=="freeze"and next_code>=cap:
     pass
    else:
     phrase=w+(c,);dictionary[phrase]=next_code
     additions.append((next_code,phrase,len(phrase),len(raw)));next_code+=1
     if cap is not None and qP=="reset"and next_code>=cap and cap>v:
      dictionary={(x,):offset+j for j,x in enumerate(initial)};next_code=offset+v
    w=(c,);start=i+1
  raw.append((start,dictionary[w],w,next_code))
 final_size=len(dictionary);widths=[]
 for _start,code,sQ,tH in raw:
  if nQ=="fixed_final":
   width=od(max(2,final_size))
  elif nQ=="fixed_initial":
   vv=v if width_v is None else width_v;width=max(1,od(vv))
  elif nQ=="code_value":
   width=max(1,code.bit_length())
  elif v<=1:
   width=1
  elif offset:
   width=max(1,od(tH+1))
  else:
   width=max(1,od(tH))
  widths.append(width)
 emissions=[];allocated=[0.0]*n;contain_counts=Counter();multi_counts=Counter();cum=0
 for idx,((start,code,phrase,tH),width)in enumerate(zip(raw,widths),
  1):
  cum+=width;emissions.append((idx,start,code,phrase,len(phrase),width,cum,tH))
  for j,x in enumerate(phrase):
   allocated[start-1+j]+=width/len(phrase)
   if len(phrase)>1:
    multi_counts[x]+=1
  for x in set(phrase):
   contain_counts[x]+=1
 dec=na([e[2]for e in emissions],initial,offset=offset,cap=cap,
  qP=qP,nj=nj)
 return{"total":cum,"emissions":emissions,"additions":additions,
  "allocated":allocated,"contain_counts":contain_counts,"multi_counts":
  multi_counts,"final_size":final_size,"final_next_code":next_code,
  "decode_ok":dec["ok"]and dec["out"]==seq,"covered":len(dec["out"]),
  "trailing":0,"kwkwk":dec["kwkwk"],"decoder_final_size":dec["final_size"
  ]}
def cP(freq,alphabet,limit=15):
 used=[x for x in alphabet if freq.get(x,0)>0];lengths={x:0 for x in alphabet}
 m=len(used)
 if not m:
  return lengths
 if m==1:
  lengths[used[0]]=1
  return lengths
 feasible=m<=(1<<limit);nM=limit if feasible else od(m)
 order={x:i for i,x in enumerate(alphabet)}
 uc=sorted([(freq[x],0,order[x],x)for x in used],key=lambda t:(t[0],
  t[1],t[2]))
 queue=list(uc)
 for _level in range(nM,1,-1):
  rY=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];rY.append((a[0]+b[0],1,len(rY),(a,b)))
  queue=sorted(uc+rY,key=lambda t:(t[0],t[1],t[2]))
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*m-2]:
  count(item)
 return lengths
def lD(lengths,alphabet):
 codes={};code,prev=0,0
 for x in sorted((x for x in alphabet if lengths.get(x,0)>0),key=lambda x
  :(lengths[x],alphabet.index(x))):
  ln=lengths[x];code<<=(ln-prev);codes[x]=format(code,"b").zfill(ln);code+=1;prev=ln
 return codes
def iI(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,lg=False,header_mode="primary",kl=4,rJ=15,
 rc=False,mG=False,qQ=False,iZ=False,
 dQ=None):
 seq=list(seq);n=len(seq);distinct=h3(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if iZ:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lM(seq,i,window,max_len,overlap,lg)
  iL=ell<min_match
  if lazy and not iL and i+1<n:
   q6,_dn=lM(seq,i+1,window,max_len,overlap,lg)
   if q6>=ell+1:
    iL=True
  if iL:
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
 if qQ:
  alphabet=(distinct+len_syms+[("dist",d)for d in dist_alphabet]+[("eob",
   )])
  freq=Counter(ll_freq)
  for d,c in dist_freq.items():
   freq[("dist",d)]+=c
  lengths=cP(freq,alphabet,rJ)
  ll_lengths={x:lengths[x]for x in ll_alphabet}
  dist_lengths={d:lengths[("dist",d)]for d in dist_alphabet}
  codes=lD(lengths,alphabet)
  ry={x:codes[x]for x in ll_alphabet if x in codes}
  mk={d:codes[("dist",d)]for d in dist_alphabet if("dist",d)in
   codes}
 else:
  if rc:
   w_ll=od(v+16)if v+16>1 else 1;ll_lengths={x:w_ll for x in ll_alphabet}
  else:
   ll_lengths=cP(ll_freq,ll_alphabet,rJ)
  if mG:
   dist_lengths={d:6 for d in dist_alphabet}
  else:
   dist_lengths=cP(dist_freq,dist_alphabet,rJ)
  ry=lD(ll_lengths,ll_alphabet)
  mk=lD(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 elif header_mode=="three_only":
  header=3
 elif qQ:
  header=3+kl*len(alphabet)
 else:
  m3=(len(ll_alphabet)if dQ is None else
   dQ)
  header=(3+kl*m3+kl*window)
 tokens=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;lX=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   ll_len=ll_lengths[arg];d_len=0;charge=ll_len;shown=arg
   lX.append(ry[arg]);lit_counts[arg]+=1;covering_counts[arg]+=1
  else:
   ll_len=ll_lengths[("len",ell)];d_len=dist_lengths[arg];charge=ll_len+d_len
   shown=(ell,arg);lX.append(ry[("len",ell)])
   lX.append(mk[arg])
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
 lX.append(ry[("eob",)]);bits="".join(lX)
 rev_ll={c:x for x,c in ry.items()}
 sf={c:x for x,c in mk.items()}
 max_ll=max((len(c)for c in rev_ll),default=0)
 max_d=max((len(c)for c in sf),default=0);decoded=[];pos=0;ok=True;trailing=0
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
    if bits[pos:end]in sf:
     hit_d=bits[pos:end]
     break
   if hit_d is None:
    ok=False
    break
   pos+=len(hit_d);d=sf[hit_d]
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
def eP(seq,pos,g7,mode):
 if mode=="single":
  return 0
 if g7:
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
  if g7:
   return 0
  return 1 if base in(1,2)else 2
 if mode=="eight":
  return 2*base+(pos%2)
 raise ValueError(mode)
def c9(mode):
 return{"primary":4,"single":1,"two":3,"eight":8}[mode]
def ka(seq,window=128,max_len=24,min_match=2,overlap=True,lazy=
 False,lg=False,iD="primary",pF=4,kl=4
 ,header_mode="primary",rJ=15,iZ=False):
 seq=list(seq);n=len(seq);distinct=h3(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if iZ:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lM(seq,i,window,max_len,overlap,lg)
  iL=ell<min_match
  if lazy and not iL and i+1<n:
   q6,_dn=lM(seq,i+1,window,max_len,overlap,lg)
   if q6>=ell+1:
    iL=True
  if iL:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 iC=[];tO=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   tO.append((start,arg))
  else:
   pM=tO[0][0]if tO else start
   iC.append((pM,list(tO),ell,arg));tO=[]
 if tO:
  iC.append((tO[0][0],list(tO),0,0))
 n_ctx=c9(iD);lit_freq=[Counter()for _ in range(n_ctx)]
 lit_contexts={};g7=True
 for _start,lits,_ell,_d in iC:
  for pos1,sym in lits:
   ctx=eP(seq,pos1-1,g7,iD);g7=False
   lit_contexts[pos1]=ctx;lit_freq[ctx][sym]+=1
 lit_lengths=[cP(lit_freq[c],distinct,64 if rJ is
  None else rJ)for c in range(n_ctx)]
 o0=[lD(lit_lengths[c],distinct)for c in range(n_ctx)]
 oj=sorted({(len(lits),ell)for _s,lits,ell,_d in iC})
 cmd_alphabet=oj+[("eob",)];cmd_freq=Counter()
 for _s,lits,ell,_d in iC:
  cmd_freq[(len(lits),ell)]+=1
 cmd_freq[("eob",)]+=1
 cmd_lengths=cP(cmd_freq,cmd_alphabet,64 if rJ is
  None else rJ)
 oi=lD(cmd_lengths,cmd_alphabet)
 dist_alphabet=([("short",k)for k in range(pF)]+[("dist",d)for d
  in range(1,window+1)])
 dist_freq=Counter();ring=[];ring_hits=[0]*pF;explicit=0;iA=[]
 for _s,_lits,ell,d in iC:
  if not ell:
   iA.append(None)
   continue
  if pF and d in ring:
   slot=ring.index(d);sym=("short",slot);ring_hits[slot]+=1
  else:
   sym=("dist",d);explicit+=1
  dist_freq[sym]+=1;iA.append(sym)
  if pF:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:pF]
 dist_lengths=cP(dist_freq,dist_alphabet,64 if rJ
  is None else rJ)
 mk=lD(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 else:
  header=(6+2+kl*(n_ctx*v+len(cmd_alphabet)+len(dist_alphabet))+
   10*(len(cmd_alphabet)-1))
 commands=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;lX=[]
 for idx,(start,lits,ell,d)in enumerate(iC,1):
  pair=(len(lits),ell);sZ=cmd_lengths[pair];lX.append(oi[pair])
  rw=[];contexts=[]
  for pos1,sym in lits:
   ctx=lit_contexts[pos1];contexts.append(ctx);ln=lit_lengths[ctx][sym]
   rw.append(ln);lX.append(o0[ctx][sym]);allocated[pos1-1]+=ln
   lit_counts[sym]+=1
  q2=0
  if ell:
   sym_d=iA[idx-1];q2=dist_lengths[sym_d]
   lX.append(mk[sym_d]);md=start+len(lits)
   for j in range(ell):
    allocated[md-1+j]+=(sZ+q2)/ell
    covered_counts[seq[md-1+j]]+=1
  charge=sZ+sum(rw)+q2;payload+=charge
  commands.append((idx,start,len(lits),ell,d,tuple(contexts),sZ,
   q2,tuple(rw),sum(rw),charge,payload))
  iF=[sym for _p,sym in lits]
  if ell:
   cs=start+len(lits);iF+=seq[cs-1:cs-1+ell]
  for x in set(iF):
   covering_counts[x]+=1
 eob_len=cmd_lengths[("eob",)];payload+=eob_len
 lX.append(oi[("eob",)]);bits="".join(lX)
 t0={c:x for x,c in oi.items()}
 t1=[{c:x for x,c in codes.items()}for codes in o0]
 sf={c:x for x,c in mk.items()}
 tB=max((len(c)for c in t0),default=0)
 tD=[max((len(c)for c in rev),default=0)for rev in t1]
 rK=max((len(c)for c in sf),default=0)
 def r9(rev,pos,maxlen):
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];pos=0;ok=True;trailing=0;q0=[];dJ=True
 while True:
  sym,pos2=r9(t0,pos,tB)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   trailing=len(bits)-pos
   break
  ins,ell=sym
  for _ in range(ins):
   if iD=="single":
    ctx=0
   elif dJ:
    base=0;ctx=(2*base+(len(decoded)%2)if iD=="eight"else base)
   else:
    prev=decoded[-1]
    if isinstance(prev,str)and prev.startswith("_"):
     base=1
    elif isinstance(prev,str)and prev[:1].isupper():
     base=2
    else:
     base=3
    if iD=="primary":
     ctx=base
    elif iD=="two":
     ctx=1 if base in(1,2)else 2
    else:
     ctx=2*base+(len(decoded)%2)
   dJ=False;lit,pos2=r9(t1[ctx],pos,tD[ctx])
   if lit is None:
    ok=False
    break
   pos=pos2;decoded.append(lit)
  if not ok:
   break
  if ell:
   dsym,pos2=r9(sf,pos,rK)
   if dsym is None:
    ok=False
    break
   pos=pos2
   if dsym[0]=="short":
    if dsym[1]>=len(q0):
     ok=False
     break
    d=q0[dsym[1]]
   else:
    d=dsym[1]
   if d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
   if pF:
    q0=[d]+[x for x in q0 if x!=d];q0=q0[:pF]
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
def lF(up,alphabet,table_l):
 v=len(alphabet)
 if not v:
  return{}
 q={x:1 for x in alphabet};rest=table_l-v
 uf=sum(up.get(x,0)for x in alphabet)
 if rest<=0 or uf<=0:
  return q
 raw={x:rest*up.get(x,0)/uf for x in alphabet}
 base={x:math.floor(raw[x])for x in alphabet}
 for x in alphabet:
  q[x]+=base[x]
 rem=rest-sum(base.values())
 order=sorted(alphabet,key=lambda x:(-(raw[x]-base[x]),-up.get(x,0),
  repr(x)))
 for x in order[:rem]:
  q[x]+=1
 return q
def qc(seq,window=128,max_len=24,min_match=3,overlap=True,lazy=
 False,lg=False,pF=3,fse_l=4096,iY="fse",
 kl=4,header_mode="primary",rJ=15,iZ=False):
 seq=list(seq);n=len(seq);distinct=h3(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if iZ:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lM(seq,i,window,max_len,overlap,lg)
  iL=ell<min_match
  if lazy and not iL and i+1<n:
   q6,_dn=lM(seq,i+1,window,max_len,overlap,lg)
   if q6>=ell+1:
    iL=True
  if iL:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 sn=[];tO=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   tO.append((start,arg))
  else:
   pO=tO[0][0]if tO else start
   sn.append((pO,list(tO),ell,arg));tO=[]
 if tO:
  sn.append((tO[0][0],list(tO),0,0))
 hh=[];kM=[]
 for _s,lits,_ell,_d in sn:
  for pos1,sym in lits:
   hh.append(pos1);kM.append(sym)
 lit_n=len(kM);lit_freq=Counter(kM);table_l=fse_l
 while table_l<max(2,v):
  table_l<<=1
 r_bits=int(math.log2(table_l));q=lF(lit_freq,distinct,table_l);cum={};run=0
 for x in distinct:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in distinct};nb_by_pos={}
 if iY=="huffman":
  lit_lengths=cP(lit_freq,distinct,64 if rJ is
   None else rJ)
  for pos1,sym in zip(hh,kM):
   nb_by_pos[pos1]=lit_lengths[sym]
  renorm_bits=sum(nb_by_pos.values());final_bits=0;lit_bits=renorm_bits
  kC=list(kM);fse_ok=True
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
   x=kM[idx];found=None
   for nb in range(r_bits+1):
    t=cur>>nb
    if q[x]<=t<2*q[x]and nb==r_bits-(t.bit_length()-1):
     found=(t-q[x],nb,t)
     break
   if found is None:
    raise ValueError("FSE encode state")
   j,nb,t=found;emitted.append(cur-(t<<nb));nb_by_pos[hh[idx]]=nb
   cur=table_l+slots_of[x][j]
  initial=cur;renorm_bits=sum(nb_by_pos.values());final_bits=r_bits if lit_n else 0
  lit_bits=renorm_bits+final_bits;stack=list(emitted);dstate=initial;kC=[]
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
   kC.append(x);t=slot_t[slot];nb=slot_nb[slot]
   value=stack.pop()if stack else 0;dstate=(t<<nb)+value
  fse_ok=bool(fse_ok and kC==kM and dstate==table_l and
   not stack)
 ll_values=sorted({len(lits)for _s,lits,_e,_d in sn})
 ll_alphabet=ll_values+[("eob",)]
 ll_freq=Counter(len(lits)for _s,lits,_e,_d in sn);ll_freq[("eob",)]+=1
 ml_alphabet=sorted({ell for _s,_l,ell,_d in sn if ell})
 ml_freq=Counter(ell for _s,_l,ell,_d in sn if ell);ring=[]
 ring_hits=[0]*pF;explicit=0;repeat_n=0;nA=[]
 for _s,_lits,ell,d in sn:
  if not ell:
   nA.append(None)
   continue
  if pF and d in ring:
   slot=ring.index(d);sym=("R",slot+1);ring_hits[slot]+=1;repeat_n+=1
  else:
   sym=("OF",d);explicit+=1
  nA.append(sym)
  if pF:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:pF]
 nq={s for s in nA if s}
 of_alphabet=([("R",k+1)for k in range(pF)if("R",k+1)in nq
  ]+sorted((s for s in nq if s[0]=="OF"),key=lambda s:s[1]))
 of_freq=Counter(s for s in nA if s)
 limit=64 if rJ is None else rJ
 ll_lengths=cP(ll_freq,ll_alphabet,limit)
 ml_lengths=cP(ml_freq,ml_alphabet,limit)
 of_lengths=cP(of_freq,of_alphabet,limit)
 ry=lD(ll_lengths,ll_alphabet)
 rM=lD(ml_lengths,ml_alphabet)
 rV=lD(of_lengths,of_alphabet)
 dN=sum(1 for s in of_alphabet if s[0]=="OF")
 if header_mode=="excluded":
  header=0
 else:
  header=(8+kl*(v+len(ll_alphabet)+len(ml_alphabet)+len(
   of_alphabet))+6*(len(ll_values)+len(ml_alphabet))+8*dN)
 sequences=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 sl=0;mg=0;lX=[];kr=ratio(final_bits,lit_n)
 for idx,(start,lits,ell,d)in enumerate(sn,1):
  ll=len(lits);ll_len=ll_lengths[ll];ml_len=ml_lengths[ell]if ell else 0
  of_sym=nA[idx-1];of_len=of_lengths[of_sym]if ell else 0
  lit_nb=sum(nb_by_pos[pos1]for pos1,_sym in lits)
  for pos1,_sym in lits:
   allocated[pos1-1]+=nb_by_pos[pos1]+kr
  if ell:
   md=start+ll
   for j in range(ell):
    allocated[md-1+j]+=(ll_len+ml_len+of_len)/ell
    covered_counts[seq[md-1+j]]+=1
  charge=lit_nb+ll_len+ml_len+of_len;mg+=charge
  sl+=ll_len+ml_len+of_len;lX.append(ry[ll])
  if ell:
   lX.append(rM[ell]);lX.append(rV[of_sym])
  mb=(of_sym[0]+str(of_sym[1])if of_sym and of_sym[0]=="R"else d)
  sequences.append((idx,start,ll,ell,d,mb,lit_nb,ll_len,ml_len,
   of_len,charge,mg))
  iF=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;iF+=seq[cs-1:cs-1+ell]
  for x in set(iF):
   covering_counts[x]+=1
 eob_len=ll_lengths[("eob",)];sl+=eob_len;lX.append(ry[("eob",)])
 bits="".join(lX);payload=lit_bits+sl
 rev_ll={c:x for x,c in ry.items()};rev_ml={c:x for x,c in rM.items()}
 rev_of={c:x for x,c in rV.items()}
 def r9(rev,pos):
  maxlen=max((len(c)for c in rev),default=0)
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];o2=list(kC);pos=0;ok=fse_ok;q0=[]
 while ok:
  sym,pos2=r9(rev_ll,pos)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   break
  ll=sym
  if ll>len(o2):
   ok=False
   break
  decoded.extend(o2[:ll]);o2=o2[ll:]
  if len(decoded)==n:
   continue
  if len(decoded)>n:
   ok=False
   break
  ml,pos2=r9(rev_ml,pos)
  if ml is None:
   ok=False
   break
  pos=pos2;of_sym,pos2=r9(rev_of,pos)
  if of_sym is None:
   ok=False
   break
  pos=pos2
  if of_sym[0]=="R":
   if of_sym[1]-1>=len(q0):
    ok=False
    break
   d=q0[of_sym[1]-1]
  else:
   d=of_sym[1]
  if d>len(decoded)or not d:
   ok=False
   break
  for _ in range(ml):
   decoded.append(decoded[-d])
  if pF:
   q0=[d]+[x for x in q0 if x!=d];q0=q0[:pF]
 trailing=len(bits)-pos;consumed=lit_bits+pos
 ok=bool(ok and decoded==seq and not o2 and pos==sl==len(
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
def rB(seq,window=256,max_len=64,min_match=4,overlap=True,lazy=
 False,lg=False,i8=16,iY="fixed",nH=
 8,header_mode="primary",iZ=False):
 seq=list(seq);n=len(seq);distinct=h3(set(seq));v=len(distinct)
 width_v=max(1,od(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if iZ:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lM(seq,i,window,max_len,overlap,lg)
  iL=ell<min_match
  if lazy and not iL and i+1<n:
   q6,_dn=lM(seq,i+1,window,max_len,overlap,lg)
   if q6>=ell+1:
    iL=True
  if iL:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 sn=[];tO=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   tO.append((start,arg))
  else:
   pO=tO[0][0]if tO else start
   sn.append((pO,list(tO),ell,arg));tO=[]
 if tO:
  sn.append((tO[0][0],list(tO),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in sn for _p,sym in lits)
 if iY=="huffman":
  lit_lengths=cP(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def oG(x):
  return 0 if x<15 else(x-15)//255+1
 header=0 if header_mode=="excluded"else 64;sequences=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();mg=0
 split={"token":0,"ll_ext":0,"ml_ext":0,"offset":0,"literal":0}
 for idx,(start,lits,ell,d)in enumerate(sn,1):
  ll=len(lits);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
  ll_ext=8*oG(ll);ml_ext=8*oG(ell-4)if ell else 0
  rW=i8 if ell else 0
  charge=(nH+ll_ext+ml_ext+rW+lit_bits);mg+=charge
  split["token"]+=nH;split["ll_ext"]+=ll_ext;split["ml_ext"]+=ml_ext
  split["offset"]+=rW;split["literal"]+=lit_bits
  for pos1,sym in lits:
   allocated[pos1-1]+=lit_lengths[sym]
  if ell:
   md=start+ll;per=(nH+ll_ext+ml_ext+rW)/ell
   for j in range(ell):
    allocated[md-1+j]+=per;covered_counts[seq[md-1+j]]+=1
  sequences.append((idx,start,ll,ell,d,nH,lit_bits,ll_ext,ml_ext,
   rW,charge,mg))
  iF=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;iF+=seq[cs-1:cs-1+ell]
  for x in set(iF):
   covering_counts[x]+=1
 payload=mg;decoded=[]
 o2=[sym for _s,lits,_e,_d in sn for _p,sym in lits];ok=True
 for _start,lits,ell,d in sn:
  ll=len(lits)
  if ll>len(o2):
   ok=False
   break
  decoded.extend(o2[:ll]);o2=o2[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=header+payload;ok=bool(ok and decoded==seq and not o2)
 return{"total":total,"header":header,"payload":payload,"sequences":
  sequences,"raw":raw,"allocated":allocated,"lit_freq":lit_freq,
  "lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def ld(seq,window=65536,max_len=64,min_match=4,overlap=True,lazy
 =False,lg=False,om="cheapest",iY="fixed",
 ho="primary",sv="primary",iZ=False):
 seq=list(seq);n=len(seq);distinct=h3(set(seq));v=len(distinct)
 width_v=max(1,od(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if iZ:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lM(seq,i,window,max_len,overlap,lg)
  iL=ell<min_match
  if lazy and not iL and i+1<n:
   q6,_dn=lM(seq,i+1,window,max_len,overlap,lg)
   if q6>=ell+1:
    iL=True
  if iL:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 oz=[];tO=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   tO.append((start,arg))
  else:
   if tO:
    oz.append((tO[0][0],list(tO),0,0));tO=[]
   oz.append((start,[],ell,arg))
 if tO:
  oz.append((tO[0][0],list(tO),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in oz for _p,sym in lits)
 if iY=="huffman":
  lit_lengths=cP(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def pR(ll):
  if sv=="extended":
   return 2
  if ll-1<60:
   return 1
  return min(5,1+max(1,(ll-1).bit_length()//8+(1 if(ll-1).bit_length()%8
   else 0)))
 def kf(ell,d):
  if om=="copy2":
   return 24,"copy_2"
  if om=="copy4":
   return 40,"copy_4"
  if 4<=ell<=11 and d<2048:
   return 16,"copy_1"
  if d<65536:
   return 24,"copy_2"
  return 40,"copy_4"
 preamble=0
 if ho!="excluded":
  varint=max(1,(n.bit_length()+6)//7 if n else 1);preamble=8*varint
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 mg=0
 split={"preamble":preamble,"literal_tag":0,"literal_payload":0,"copy_1":
  0,"copy_2":0,"copy_4":0}
 for idx,(start,lits,ell,d)in enumerate(oz,1):
  if lits:
   ll=len(lits);tag=8*pR(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;mg+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    mg))
   iF=[sym for _p,sym in lits]
  else:
   charge,label=kf(ell,d);mg+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,mg))
   iF=seq[start-1:start-1+ell]
  for x in set(iF):
   covering_counts[x]+=1
 payload=mg;decoded=[]
 o2=[sym for _s,lits,_e,_d in oz for _p,sym in lits];ok=True
 for _start,lits,ell,d in oz:
  ll=len(lits)
  if ll>len(o2):
   ok=False
   break
  decoded.extend(o2[:ll]);o2=o2[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=preamble+payload;ok=bool(ok and decoded==seq and not o2)
 return{"total":total,"header":preamble,"preamble":preamble,"payload":
  payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq":
  lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def rG(seq,window=65536,max_len=64,min_match=3,overlap=True,lazy=
 False,lg=False,om="cheapest",iY="fixed",
 header_mode="primary",sv="primary",iZ=False):
 seq=list(seq);n=len(seq);distinct=h3(set(seq));v=len(distinct)
 width_v=max(1,od(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if iZ:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lM(seq,i,window,max_len,overlap,lg)
  iL=ell<min_match
  if lazy and not iL and i+1<n:
   q6,_dn=lM(seq,i+1,window,max_len,overlap,lg)
   if q6>=ell+1:
    iL=True
  if iL:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 oz=[];tO=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   tO.append((start,arg))
  else:
   if tO:
    oz.append((tO[0][0],list(tO),0,0));tO=[]
   oz.append((start,[],ell,arg))
 if tO:
  oz.append((tO[0][0],list(tO),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in oz for _p,sym in lits)
 if iY=="huffman":
  lit_lengths=cP(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def pR(ll):
  if sv=="extended":
   return 2
  if ll<=18:
   return 1
  return 1+(ll-18+254)//255
 def kf(ell,d):
  if om=="medium":
   return 24,"medium_copy"
  if om=="long":
   extra=(max(0,ell-33)+254)//255
   return 24+8*extra,"long_copy"
  if ell<=8 and d<=16384:
   return 16,"short_copy"
  if ell<=33 and d<=49151:
   return 24,"medium_copy"
  extra=(max(0,ell-33)+254)//255
  return 24+8*extra,"long_copy"
 mN=0
 if header_mode!="excluded":
  mN=48
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 mg=0
 split={"header":mN//2,"literal_tag":0,"literal_payload":0,
  "short_copy":0,"medium_copy":0,"long_copy":0,"eos":mN//2}
 for idx,(start,lits,ell,d)in enumerate(oz,1):
  if lits:
   ll=len(lits);tag=8*pR(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;mg+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    mg))
   iF=[sym for _p,sym in lits]
  else:
   charge,label=kf(ell,d);mg+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,mg))
   iF=seq[start-1:start-1+ell]
  for x in set(iF):
   covering_counts[x]+=1
 payload=mg;decoded=[]
 o2=[sym for _s,lits,_e,_d in oz for _p,sym in lits];ok=True
 for _start,lits,ell,d in oz:
  ll=len(lits)
  if ll>len(o2):
   ok=False
   break
  decoded.extend(o2[:ll]);o2=o2[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=mN+payload;ok=bool(ok and decoded==seq and not o2)
 return{"total":total,"header":mN,"preamble":mN,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def o9(seq,window=4096,max_len=273,min_match=2,overlap=True,lazy=
 False,lg=False,sb=4,iY="fixed",header_mode=
 "primary",iZ=False):
 seq=list(seq);n=len(seq);distinct=h3(set(seq));v=len(distinct)
 width_v=max(1,od(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if iZ:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lM(seq,i,window,max_len,overlap,lg)
  iL=ell<min_match
  if lazy and not iL and i+1<n:
   q6,_dn=lM(seq,i+1,window,max_len,overlap,lg)
   if q6>=ell+1:
    iL=True
  if iL:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 lit_freq=Counter(arg for _s,kind,arg,_e in raw if kind=="literal")
 if iY=="huffman":
  lit_lengths=cP(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 104
 end_marker=0 if header_mode=="excluded"else 32;mM=header+end_marker
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 mg=0
 split={"header":header,"literal":0,"rep_match":0,"explicit_match":0,
  "end_marker":end_marker}
 ring=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   charge=2+lit_lengths[arg];pE= -1;d=0;split["literal"]+=charge
   allocated[start-1]+=charge;iF=[arg]
  else:
   d=arg;rt=od(ell)
   if sb>0 and d in ring:
    pE=ring.index(d);charge=4+rt;split["rep_match"]+=charge
   else:
    pE= -1;charge=20+rt;split["explicit_match"]+=charge
   if sb>0:
    if d in ring:
     ring.remove(d)
    ring.insert(0,d);del ring[sb:]
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   iF=seq[start-1:start-1+ell]
  mg+=charge
  elements.append((idx,kind,start,ell,d,pE,charge,mg))
  for x in set(iF):
   covering_counts[x]+=1
 payload=mg;decoded=[];ok=True
 for _s,kind,arg,ell in raw:
  if kind=="literal":
   decoded.append(arg)
  else:
   if not arg or arg>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-arg])
 total=mM+payload;ok=bool(ok and decoded==seq)
 return{"total":total,"header":mM,"preamble":mM,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "ring":list(ring),"covered_counts":covered_counts,"covering_counts":
  covering_counts,"distinct":distinct,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0}
def rE(seq,window=8192,max_len=262,min_match=3,overlap=True,lazy=
 False,lg=False,t2=32,iY="fixed",header_mode=
 "primary",pU=8,iZ=False):
 seq=list(seq);n=len(seq);distinct=h3(set(seq));v=len(distinct)
 width_v=max(1,od(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if iZ:
   raw.append(("literal",i));i+=1
   continue
  ell,d=lM(seq,i,window,max_len,overlap,lg)
  iL=ell<min_match
  if lazy and not iL and i+1<n:
   q6,_dn=lM(seq,i+1,window,max_len,overlap,lg)
   if q6>=ell+1:
    iL=True
  if iL:
   raw.append(("literal",i));i+=1
  else:
   raw.append(("match",i,d,ell));i+=ell
 grouped=[];j=0
 while j<len(raw):
  if raw[j][0]=="match":
   grouped.append(raw[j]);j+=1
   continue
  start=raw[j][1];run=0
  while(j<len(raw)and raw[j][0]=="literal"and run<t2):
   run+=1;j+=1
  grouped.append(("literal",start,run))
 lit_freq=Counter()
 for item in grouped:
  if item[0]=="literal":
   for x in seq[item[1]:item[1]+item[2]]:
    lit_freq[x]+=1
 if iY=="huffman":
  lit_lengths=cP(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;elements=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();mg=0
 split={"control":0,"literal_payload":0,"short_match":0,"long_match":0}
 for idx,item in enumerate(grouped,1):
  if item[0]=="literal":
   _k,start,ll=item;jd=sum(lit_lengths[x]for x in seq[start:start+ll])
   charge=8+jd;split["control"]+=8;split["literal_payload"]+=jd
   per=charge/ll
   for t in range(ll):
    allocated[start+t]+=per
   iF=seq[start:start+ll]
   elements.append((idx,"literal",start+1,ll,0,charge,mg+charge))
  else:
   _k,start,d,ell=item
   if ell<=pU:
    charge=16;split["short_match"]+=charge
   else:
    charge=24;split["long_match"]+=charge
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   iF=seq[start:start+ell]
   elements.append((idx,"match",start+1,ell,d,charge,mg+charge))
  mg+=charge
  for x in set(iF):
   covering_counts[x]+=1
 payload=mg;decoded=[];ok=True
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
def o8(seq,window=1024,max_len=10,min_match=3,overlap=True,lazy=
 False,lg=False,block=8,iY="fixed",header_mode=
 "primary",match_charge=16,iZ=False):
 seq=list(seq);n=len(seq);distinct=h3(set(seq));v=len(distinct)
 width_v=max(1,od(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if iZ:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=lM(seq,i,window,max_len,overlap,lg)
  iL=ell<min_match
  if lazy and not iL and i+1<n:
   q6,_dn=lM(seq,i+1,window,max_len,overlap,lg)
   if q6>=ell+1:
    iL=True
  if iL:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if iY=="huffman":
  lit_lengths=cP(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;tq=len(raw)
 blocks=(tq+block-1)//block if tq else 0;full_blocks=tq//block
 partial_items=tq%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();mg=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  j8=block if idx<=full_blocks*block else partial_items
  nh=8.0/j8 if j8 else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+nh
   allocated[start]+=charge;iF=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+nh;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   iF=seq[start:start+ell]
  mg+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),mg if mg!=int(mg)else int(
   mg)))
  for x in set(iF):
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
def pb(seq,window=4096,max_len=18,min_match=3,overlap=True,lazy=
 False,lg=False,block=8,iY="fixed",header_mode=
 "primary",match_charge=16,iZ=False):
 seq=list(seq);n=len(seq);distinct=h3(set(seq));v=len(distinct)
 width_v=max(1,od(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if iZ:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=lM(seq,i,window,max_len,overlap,lg)
  iL=ell<min_match
  if lazy and not iL and i+1<n:
   q6,_dn=lM(seq,i+1,window,max_len,overlap,lg)
   if q6>=ell+1:
    iL=True
  if iL:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if iY=="huffman":
  lit_lengths=cP(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;tq=len(raw)
 blocks=(tq+block-1)//block if tq else 0;full_blocks=tq//block
 partial_items=tq%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();mg=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  j8=block if idx<=full_blocks*block else partial_items
  nh=8.0/j8 if j8 else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+nh
   allocated[start]+=charge;iF=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+nh;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   iF=seq[start:start+ell]
  mg+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),mg if mg!=int(mg)else int(
   mg)))
  for x in set(iF):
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
def hU(pos):
 for limit,bits in((16,12),(32,11),(64,10),(128,9),(256,8),(512,7),(1024,
  6),(2048,5)):
  if pos<limit:
   return bits
 return 4
def m7(seq,window=4096,chunk_size=4096,min_match=3,overlap=True,
 lazy=False,lg=False,block=8,iY="fixed",header_mode=
 "primary",match_charge=16,iZ=False,dO=None):
 seq=list(seq);n=len(seq);distinct=h3(set(seq));v=len(distinct)
 width_v=max(1,od(v))if v>1 else 1
 chunks=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[];raw=[]
 for ci,chunk in enumerate(chunks):
  base=ci*chunk_size;i=0
  while i<len(chunk):
   if iZ:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
    continue
   lb=dO if dO else hU(i);cap=(1<<lb)+2
   eff_w=min(window,i,1<<(16-lb))
   ell,d=lM(chunk,i,eff_w,cap,overlap,lg);iL=ell<min_match
   if lazy and not iL and i+1<len(chunk):
    lb2=dO if dO else hU(i+1)
    q6,_dn=lM(chunk,i+1,min(window,i+1,1<<(16-lb2)),(1<<lb2
     )+2,overlap,lg)
    if q6>=ell+1:
     iL=True
   if iL:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
   else:
    raw.append((ci,"match",base+i,i,ell,d,lb));i+=ell
 lit_freq=Counter()
 for _ci,kind,start,_pos,_ell,_d,_lb in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if iY=="huffman":
  lit_lengths=cP(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 16*len(chunks)
 fu=[0]*len(chunks)
 for item in raw:
  fu[item[0]]+=1
 blocks=sum((c+block-1)//block for c in fu)
 full_blocks=sum(c//block for c in fu)
 partial_blocks=sum(1 for c in fu if c%block)
 partial_items=fu[-1]%block if fu else 0;qT=Counter()
 j9=[];mU=[]
 for item in raw:
  ci=item[0];je=qT[ci];qT[ci]+=1;bi=je//block
  mU.append((ci,bi))
 j7=Counter(mU);block_starts=[];k3=set()
 for item,key in zip(raw,mU):
  if key not in k3:
   k3.add(key);block_starts.append(item[2]+1)
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 mg=0.0
 split={"chunk_header":header,"flag_mask":8*blocks,"literal":0,"match":0}
 gn=[0]*len(chunks)
 for idx,(ci,kind,start,pos,ell,d,lb)in enumerate(raw,1):
  nh=8.0/j7[mU[idx-1]]
  iS=(16.0/fu[ci]if header else 0.0)
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base
   charge=base+nh+iS;allocated[start]+=charge
   iF=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+nh+iS
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   iF=seq[start:start+ell]
  gn[ci]+=base;mg+=charge
  elements.append((idx,ci,kind,start+1,pos,ell,d,lb,charge if charge!=int
   (charge)else int(charge),mg if mg!=int(mg)else
   int(mg)))
  for x in set(iF):
   covering_counts[x]+=1
 for ci in range(len(chunks)):
  sU=(fu[ci]+block-1)//block
  gn[ci]+=8*sU+(16 if header else 0)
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
 per_chunk=tuple((ci,min(chunk_size,n-ci*chunk_size),fu[ci],
  sum(1 for r in raw if r[0]==ci and r[1]=="literal"),sum(1 for r in raw
  if r[0]==ci and r[1]=="match"),gn[ci])for ci in range(len(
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
def n0(of,ring,kZ):
 if kZ and of in ring:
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
 if kZ:
  ring[:]=[of,ring[0],ring[1]]
 return slot,extra,value
def rI(seq,window=32768,block_size=32768,min_match=2,max_len=257,
 overlap=True,lazy=False,lg=False,kZ=True,iY=
 "huffman",header_mode="primary",mw=0,iZ=False):
 seq=list(seq);n=len(seq);distinct=h3(set(seq));v=len(distinct)
 rm={x:i for i,x in enumerate(distinct)}
 width_v=max(1,od(v))if v>1 else 1
 lZ=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 raw=[]
 for bi,block in enumerate(lZ):
  base=bi*block_size;ring=[1,1,1];i=0
  while i<len(block):
   if iZ:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,rm[block[i]],None
     ))
    i+=1
    continue
   ell,d=lM(block,i,window,max_len,overlap,lg)
   iL=ell<min_match
   if lazy and not iL and i+1<len(block):
    q6,_dn=lM(block,i+1,window,max_len,overlap,lg)
    if q6>=ell+1:
     iL=True
   if iL:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,rm[block[i]],None
     ))
    i+=1
   else:
    slot,extra,value=n0(d,ring,kZ);lh=min(ell-2,7)
    ls=ell-10 if ell>=10 else None
    raw.append((bi,"match",base+i,ell,d,slot,lh,extra,value,v+slot*8+lh,
     ls))
    i+=ell
 lit_freq=Counter()
 for item in raw:
  if item[1]=="literal":
   lit_freq[seq[item[2]]]+=1
 ft=[0]*len(lZ)
 for item in raw:
  ft[item[0]]+=1
 i3=[];gj=[];block_headers=[]
 for bi in range(len(lZ)):
  items=[r for r in raw if r[0]==bi];pg=Counter(r[9]for r in items)
  ru=Counter(r[10]for r in items if r[10]is not None)
  ml,_,_=iT(pg);ll,_,_=iT(ru)
  i3.append(ml);gj.append(ll)
  block_headers.append(0 if header_mode=="excluded"else 24+4*len(
   pg)+4*len(ru))
 header=sum(block_headers);elements=[];element_bases=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();mg=0.0
 split={"block_header":header,"main_tree":0,"length_tree":0,
  "extra_offset":0}
 gm=list(block_headers)
 for idx,(bi,kind,start,ell,d,slot,lh,extra,_value,sym,ls)in enumerate(
  raw,1):
  if kind=="literal"and iY=="fixed":
   pf=width_v
  else:
   pf=i3[bi][sym]
  kK=gj[bi][ls]if ls is not None else 0
  mv=extra+(mw if kind=="match"and slot>=3 else 0)
  split["main_tree"]+=pf;split["length_tree"]+=kK
  split["extra_offset"]+=mv;j3=pf+kK+mv
  element_bases.append(j3)
  iS=(block_headers[bi]/ft[bi]if ft[
   bi]else 0.0)
  charge=j3+iS
  if kind=="literal":
   allocated[start]+=charge;iF=seq[start:start+1]
  else:
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   iF=seq[start:start+ell]
  gm[bi]+=j3;mg+=charge
  elements.append((idx,bi,kind,start+1,ell,d,slot,lh,extra,charge if
   charge!=int(charge)else int(charge),mg if mg!=int(
   mg)else int(mg)))
  for x in set(iF):
   covering_counts[x]+=1
 payload=split["main_tree"]+split["length_tree"]+split["extra_offset"];decoded=[]
 ok=True
 for bi,block in enumerate(lZ):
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
     if kZ:
      ring[:]=[of,ring[0],ring[1]]
    else:
     e=slot-3;of=(1<<e)+value
     if kZ:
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
 per_block=tuple((bi,min(block_size,n-bi*block_size),ft[bi],
  sum(1 for r in raw if r[0]==bi and r[1]=="literal"),sum(1 for r in raw
  if r[0]==bi and r[1]=="match"),gm[bi])for bi in range(len(
  lZ)))
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"raw":raw,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"width_v":width_v,"split":
  split,"blocks":len(lZ),"block_size":block_size,"window":window,
  "min_match":min_match,"max_len":max_len,"block_headers":block_headers,
  "main_distinct":sum(len(x)for x in i3),"length_distinct":sum(
  len(x)for x in gj),"covered_counts":covered_counts,
  "covering_counts":covering_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "per_block":per_block}
def da(t3):
 bits=bin(t3+1)[3:]
 return[int(ch)for ch in reversed(bits)]
def l0(seq,block_size=4096,ug=True,uh=True,ui=True
 ,gp=False,group_size=50,header_mode="primary",kx=
 False):
 seq=list(seq);n=len(seq);distinct=h3(set(seq))
 lZ=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 elements=[];element_bases=[];element_ends=[];allocated=[0.0]*n
 covering_counts=Counter();covered_counts=Counter()
 split={"block_header":0,"selector":0,"table_header":0,"coded":0};block_headers=[]
 block_overheads=[];per_block=[];tF=[];zero_runs=[];huff_lengths=[]
 counts=Counter();a_sizes=[];iR=0;mg=0.0;decoded=[];ok=True
 for bi,block in enumerate(lZ):
  base=bi*block_size;ga=h3(set(block));sent=k6(block)
  if gp:
   alphabet=[sent]+ga
  else:
   alphabet=ga+[sent]
  a_size=len(alphabet);a_sizes.append(a_size)
  rank={x:i for i,x in enumerate(alphabet)}
  if ug:
   ext=block+[sent];order=dj([rank[x]for x in ext])
   last=[ext[i-1]for i in order];primary_index=order.index(0)
   kg=[base+i-1 if i else None for i in order]
  else:
   ext=list(block);last=list(block);primary_index=0
   kg=[base+j for j in range(len(block))]
  if uh:
   mtf=nl(last,alphabet)
  else:
   mtf=[]
  tF.extend(mtf)
  fc=([ln for val,ln in t4(mtf)if val==0]if uh
   else[])
  zero_runs.extend(fc);coded=[]
  if uh:
   j=0
   while j<len(mtf):
    if mtf[j]==0 and ui:
     t3=1
     while j+t3<len(mtf)and mtf[j+t3]==0:
      t3+=1
     cover=tuple(range(j,j+t3))
     for sym in da(t3):
      coded.append((sym,"runa"if sym==0 else"runb",cover))
     j+=t3
    elif mtf[j]==0:
     coded.append((0,"zero",(j,)));j+=1
    else:
     coded.append((mtf[j]+1,"nonzero",(j,)));j+=1
   eob=a_size+1;kd=a_size+2
  else:
   for j,x in enumerate(last):
    coded.append((rank[x],"bwt",(j,)))
   eob=a_size;kd=a_size+1
  coded.append((eob,"eob",()));freq=Counter(sym for sym,_k,_c in coded)
  if kx:
   width=max(1,od(kd))if kd>1 else 1
   lengths={sym:(width if freq.get(sym)else 0)for sym in range(
    kd)}
   nF=0
  else:
   lengths=cP(freq,list(range(kd)),20);nF=5
   r5=lengths[0]
   for sym in range(kd):
    nF+=1+2*abs(lengths[sym]-r5);r5=lengths[sym]
  huff_lengths.extend(lengths[sym]for sym in range(kd))
  groups= -(-len(coded)//group_size);iR+=groups;hu=3+15+groups
  kF=0 if header_mode=="excluded"else 48+16+16*(-(-a_size//16))
  mc=sum(lengths[sym]for sym,_k,_c in coded)
  rX=(kF+hu+nF);block_headers.append(kF)
  block_overheads.append(rX);split["block_header"]+=kF
  split["selector"]+=hu;split["table_header"]+=nF
  split["coded"]+=mc
  per_block.append((bi,len(block),a_size,primary_index,len(
   fc),len(coded),groups,rX+mc))
  spread=(rX+lengths[eob])/len(block)
  for t in range(len(block)):
   allocated[base+t]+=spread
  for sym,kind,cover in coded:
   counts[kind]+=1;element_bases.append(lengths[sym])
   if kind=="eob":
    element_ends.append(len(block))
   else:
    element_ends.append(max(cover)+1)
   charge=lengths[sym]+rX/len(coded);mg+=charge
   elements.append((len(elements)+1,bi,sym,kind,charge if charge!=int(
    charge)else int(charge),mg if mg!=int(mg)else
    int(mg)))
   if kind=="eob":
    continue
   share=lengths[sym]/len(cover);pH=set()
   for j in cover:
    pos=kg[j]
    if pos is None:
     for t in range(len(block)):
      allocated[base+t]+=share/len(block)
    else:
     allocated[pos]+=share;pH.add(seq[pos])
   for x in pH:
    covering_counts[x]+=1
  if uh:
   for j,v in enumerate(mtf):
    if v==0 and kg[j]is not None:
     covered_counts[seq[kg[j]]]+=1
  uc=[sym for sym,_k,_c in coded]
  if kx:
   bitstr="".join(format(sym,"b").zfill(width)for sym in uc)
   got=[int(bitstr[i:i+width],2)for i in range(0,len(bitstr),width)]
   consumed=len(bitstr)
  else:
   codes=lD(lengths,list(range(kd)))
   bitstr="".join(codes[sym]for sym in uc)
   rev={c:sym for sym,c in codes.items()};got=[];cur=""
   for ch in bitstr:
    cur+=ch
    if cur in rev:
     got.append(rev[cur]);cur=""
   consumed=len(bitstr)-len(cur)
   if cur:
    ok=False
  if got!=uc or consumed!=mc:
   ok=False
  if uh:
   tG=[];tO=[]
   for sym in got:
    if sym==eob:
     break
    if ui and sym in(0,1):
     tO.append(sym)
     continue
    if tO:
     t3=sum((d+1)*(1<<k)for k,d in enumerate(tO))
     tG.extend([0]*t3);tO=[]
    tG.append(0 if sym==0 else sym-1)
   if tO:
    t3=sum((d+1)*(1<<k)for k,d in enumerate(tO))
    tG.extend([0]*t3)
   lst=list(alphabet);rq=[]
   for idx in tG:
    x=lst[idx];rq.append(x)
    if idx:
     lst.pop(idx);lst.insert(0,x)
  else:
   rq=[alphabet[sym]for sym in got if sym!=eob]
  if ug:
   starts={}
   for pos,x in enumerate(sorted(rq,key=lambda y:rank[y])):
    starts.setdefault(x,pos)
   seen=Counter();lf=[]
   for x in rq:
    lf.append(starts[x]+seen[x]);seen[x]+=1
   ol=[];idx=primary_index
   for _ in range(len(rq)):
    ol.append(rq[idx]);idx=lf[idx]
   tX=ol[::-1];oa=tX[:-1]
   if tX!=ext:
    ok=False
  else:
   oa=rq
  if oa!=block:
   ok=False
  decoded.extend(oa)
 header=split["block_header"];total=sum(split.values());payload=total-header
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"element_ends":
  element_ends,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"blocks":len(lZ),"block_size":block_size,"group_size":
  group_size,"block_headers":block_headers,"block_overheads":
  block_overheads,"per_block":tuple(per_block),"mtf":tF,"zero_runs":
  zero_runs,"huff_lengths":huff_lengths,"counts":counts,"a_sizes":a_sizes
  ,"groups":iR,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def fa(value):
 return 8*(-(-max(1,value.bit_length())//7))
def uq(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,lg=False,sb=4,et=
 False,d6=True,l7="choice",container_mode=
 "primary",hj=2):
 seq=list(seq);n=len(seq);distinct=h3(set(seq));v=len(distinct)
 wlit=max(1,od(v))if v else 0
 l9=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[
  ]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;chunk_payloads=0;mg=0;decoded=[]
 ok=True
 for ci,chunk in enumerate(l9):
  base=ci*chunk_size;m=len(chunk);raw=[];i=0
  while i<m:
   ell,d=lM(chunk,i,window,max_len,overlap,lg)
   iL=ell<min_match
   if lazy and not iL and i+1<m:
    q6,_dn=lM(chunk,i+1,window,max_len,overlap,lg)
    if q6>=ell+1:
     iL=True
   if iL:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[];tokens=[];nH=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=hj+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    rt=od(ell)
    if sb>0 and arg in ring:
     slot=ring.index(arg);charge=4+rt;tkind="rep_match"
    else:
     slot= -1;charge=20+rt;tkind="explicit_match"
    if sb>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[sb:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   nH+=charge
  props=8 if(d6 or ci==0)else 0;kO=40+props
  i2=nH+32;hC=24;gx=m*wlit
  if l7=="uncompressed":
   choice="uncompressed"
  elif l7=="lzma":
   choice="lzma"
  else:
   choice=("lzma"if kO+i2<=hC+
    gx else"uncompressed")
  if et or ci==0:
   reset="dict+state+props"
  elif d6:
   reset="state+props"
  else:
   reset="none"
  if choice=="lzma":
   kF=kO;jd=i2
  else:
   kF=hC;jd=gx;reset="uncompressed"
  chunk_headers+=kF;chunk_payloads+=jd
  t6=(hC+gx-kF-jd)
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   kF,jd,t6))
  counts[choice+"_chunk"]+=1;spread=kF/m
  for t in range(m):
   allocated[base+t]+=spread
  if choice=="lzma":
   mn=32/m
   for t in range(m):
    allocated[base+t]+=mn
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1;mg+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,mg))
    element_bases.append(charge);iF=chunk[start:start+ell];per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    for x in set(iF):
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
   mg+=jd
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,
    jd,mg))
   element_bases.append(jd)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   out=list(chunk)
  if out!=chunk:
   ok=False
  decoded.extend(out)
 end_control=8;block_padding=(-(64+chunk_headers+chunk_payloads+end_control))%32
 l5=64
 unpadded= -(-(64+chunk_headers+chunk_payloads+end_control+l5)//8
  )
 varints=(fa(1),fa(unpadded),fa(n)
  )
 oU=8+sum(varints);mS=oU+(-oU)%32+32
 split={"stream_header":96,"block_header":64,"chunk_headers":
  chunk_headers,"chunk_payloads":chunk_payloads,"end_control":end_control
  ,"block_padding":block_padding,"check":l5,"index":mS,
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
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(l9),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"unpadded":unpadded,"varints":varints,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
fE=(3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,
 83,99,115,131,163,195,227,258)
eM=(0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,
 0)
eL=(1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,
 769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577)
d9=(0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11
 ,12,12,13,13)
def eg(ml):
 if ml<=3:
  return 257,3,0
 if ml>=258:
  return 285,258,0
 for idx in range(len(fE)-1):
  if fE[idx]<=ml<fE[idx+1]:
   return(257+idx,fE[idx],eM[idx])
 return 285,258,0
def dv(of):
 of=min(max(of,1),32768)
 for idx in range(len(eL)-1):
  if eL[idx]<=of<eL[idx+1]:
   return(idx,eL[idx],d9[idx])
 return(29,eL[29],d9[29])
def nY(lengths):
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
def oN(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,lg=False,lY="dynamic",container_mode="primary",
 kQ=None,dP=0):
 seq=list(seq);n=len(seq);distinct=h3(set(seq));v=len(distinct)
 wlit=max(1,od(v))if v else 0
 if kQ:
  chunks=[seq[i:i+kQ]for i in range(0,n,kQ)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"gzip_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 mg=0;decoded=[];ok=True;rb=tuple(0 for _ in range(286))
 mD=tuple(0 for _ in range(30));ra=tuple(0 for _ in range(19))
 oI=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*kQ if kQ else 0);m=len(chunk)
  gc=h3(set(chunk))
  sym_of={x:i for i,x in enumerate(gc)};raw=[]
  if lY=="stored":
   raw=[]
  elif lY=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=lM(chunk,i,window,max_len,overlap,lg);emit=ell<min_match
    if lazy and not emit and i+1<m:
     q6,_dn=lM(chunk,i+1,window,max_len,overlap,lg
      )
     if q6>=ell+1:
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
    ll_freq[eg(ell)[0]]+=1;dist_freq[dv(arg)[0]]+=1
  if lY!="stored":
   ll_freq[256]+=1
  if lY in("dynamic","static"):
   i0=cP(ll_freq,list(range(286)),15)
   ge=cP(dist_freq,list(range(30)),15)
  elif lY=="fixed":
   i0={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   ge={x:5 for x in range(30)}
  else:
   i0={x:0 for x in range(286)};ge={x:0 for x in range(30)}
  tv=[i0[x]for x in range(286)]
  ot=[ge[x]for x in range(30)]
  if lY in("dynamic","static"):
   rle=nY(tv+ot);sY=Counter(sym for sym,_t,_e in rle)
   iz=cP(sY,list(range(19)),7)
   table=sum(iz[sym]+extra for sym,_t,extra in rle);block_header=74
  elif lY=="fixed":
   rle=[];iz={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];iz={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   rb=tuple(tv);mD=tuple(ot)
   ra=tuple(iz[x]for x in range(19));oI=list(rle)
  nH=0;nk=0;i4=0
  if lY=="stored":
   nH=m*wlit;mg+=nH
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,nH,
    mg))
   element_bases.append(nH)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=i0[sym_of[arg]];nk+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=eg(ell);dsym,_db,dextra=dv(arg)
     charge=(i0[lsym]+lextra+ge[dsym]+dextra);i4+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     iF=chunk[start:start+ell]
     for x in set(iF):
      covering_counts[x]+=1
     for x in iF:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    nH+=charge;mg+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     mg))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  q8=(0 if lY=="stored"else i0[256])
  if lY!="stored":
   mg+=q8
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,q8,
    mg))
   element_bases.append(q8);counts["eob"]+=1
  if lY=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+nH+q8))%8
  gzip_header=80+dP;trailer=64;hy=table
  if container_mode=="no_container":
   gzip_header=0;trailer=0
  elif container_mode=="no_header":
   gzip_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   hy=0
  i5=(gzip_header+block_header+hy+nH+
   q8+padding+trailer)
  split["gzip_header"]+=gzip_header;split["block_header"]+=block_header
  split["table"]+=hy;split["tokens"]+=nH;split["eob"]+=q8
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,nk+i4,nk,i4
   ,gzip_header,block_header,hy,nH,q8,padding,
   trailer,i5))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":rb
  ,"dist_lengths":mD,"cl_lengths":ra,"rle":oI,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def qa(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,lg=False,lY="dynamic",container_mode="primary",
 kQ=None,dP=0,cinfo=7,flevel=2,fdict=False):
 seq=list(seq);n=len(seq);distinct=h3(set(seq));v=len(distinct)
 wlit=max(1,od(v))if v else 0
 if kQ:
  chunks=[seq[i:i+kQ]for i in range(0,n,kQ)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"zlib_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 mg=0;decoded=[];ok=True;rb=tuple(0 for _ in range(286))
 mD=tuple(0 for _ in range(30));ra=tuple(0 for _ in range(19))
 oI=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*kQ if kQ else 0);m=len(chunk)
  gc=h3(set(chunk))
  sym_of={x:i for i,x in enumerate(gc)};raw=[]
  if lY=="stored":
   raw=[]
  elif lY=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=lM(chunk,i,window,max_len,overlap,lg);emit=ell<min_match
    if lazy and not emit and i+1<m:
     q6,_dn=lM(chunk,i+1,window,max_len,overlap,lg
      )
     if q6>=ell+1:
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
    ll_freq[eg(ell)[0]]+=1;dist_freq[dv(arg)[0]]+=1
  if lY!="stored":
   ll_freq[256]+=1
  if lY in("dynamic","static"):
   i0=cP(ll_freq,list(range(286)),15)
   ge=cP(dist_freq,list(range(30)),15)
  elif lY=="fixed":
   i0={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   ge={x:5 for x in range(30)}
  else:
   i0={x:0 for x in range(286)};ge={x:0 for x in range(30)}
  tv=[i0[x]for x in range(286)]
  ot=[ge[x]for x in range(30)]
  if lY in("dynamic","static"):
   rle=nY(tv+ot);sY=Counter(sym for sym,_t,_e in rle)
   iz=cP(sY,list(range(19)),7)
   table=sum(iz[sym]+extra for sym,_t,extra in rle);block_header=74
  elif lY=="fixed":
   rle=[];iz={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];iz={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   rb=tuple(tv);mD=tuple(ot)
   ra=tuple(iz[x]for x in range(19));oI=list(rle)
  nH=0;nk=0;i4=0
  if lY=="stored":
   nH=m*wlit;mg+=nH
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,nH,
    mg))
   element_bases.append(nH)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=i0[sym_of[arg]];nk+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=eg(ell);dsym,_db,dextra=dv(arg)
     charge=(i0[lsym]+lextra+ge[dsym]+dextra);i4+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     iF=chunk[start:start+ell]
     for x in set(iF):
      covering_counts[x]+=1
     for x in iF:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    nH+=charge;mg+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     mg))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  q8=(0 if lY=="stored"else i0[256])
  if lY!="stored":
   mg+=q8
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,q8,
    mg))
   element_bases.append(q8);counts["eob"]+=1
  if lY=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+nH+q8))%8
  zlib_header=16+dP;trailer=32;hy=table
  if container_mode=="no_container":
   zlib_header=0;trailer=0
  elif container_mode=="no_header":
   zlib_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   hy=0
  i5=(zlib_header+block_header+hy+nH+
   q8+padding+trailer)
  split["zlib_header"]+=zlib_header;split["block_header"]+=block_header
  split["table"]+=hy;split["tokens"]+=nH;split["eob"]+=q8
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,nk+i4,nk,i4
   ,zlib_header,block_header,hy,nH,q8,padding,
   trailer,i5))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":rb
  ,"dist_lengths":mD,"cl_lengths":ra,"rle":oI,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,"cmf"
  :(cinfo<<4)|8,"flg":((flevel<<6)|(32 if fdict else 0)|((-(((cinfo<<4)|8
  )*256+(flevel<<6)+(32 if fdict else 0)))%31))}
def sJ(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,lg=False,lY="dynamic",container_mode="primary",
 kQ=None,dP=0):
 seq=list(seq);n=len(seq);distinct=h3(set(seq));v=len(distinct)
 wlit=max(1,od(v))if v else 0
 if kQ:
  chunks=[seq[i:i+kQ]for i in range(0,n,kQ)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"local_header":0,"central_directory":0,"eocd":0,"extra":0,
  "block_header":0,"table":0,"tokens":0,"eob":0,"padding":0}
 mg=0;decoded=[];ok=True;rb=tuple(0 for _ in range(286))
 mD=tuple(0 for _ in range(30));ra=tuple(0 for _ in range(19))
 oI=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*kQ if kQ else 0);m=len(chunk)
  gc=h3(set(chunk))
  sym_of={x:i for i,x in enumerate(gc)};raw=[]
  if lY=="stored":
   raw=[]
  elif lY=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=lM(chunk,i,window,max_len,overlap,lg);emit=ell<min_match
    if lazy and not emit and i+1<m:
     q6,_dn=lM(chunk,i+1,window,max_len,overlap,lg
      )
     if q6>=ell+1:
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
    ll_freq[eg(ell)[0]]+=1;dist_freq[dv(arg)[0]]+=1
  if lY!="stored":
   ll_freq[256]+=1
  if lY in("dynamic","static"):
   i0=cP(ll_freq,list(range(286)),15)
   ge=cP(dist_freq,list(range(30)),15)
  elif lY=="fixed":
   i0={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   ge={x:5 for x in range(30)}
  else:
   i0={x:0 for x in range(286)};ge={x:0 for x in range(30)}
  tv=[i0[x]for x in range(286)]
  ot=[ge[x]for x in range(30)]
  if lY in("dynamic","static"):
   rle=nY(tv+ot);sY=Counter(sym for sym,_t,_e in rle)
   iz=cP(sY,list(range(19)),7)
   table=sum(iz[sym]+extra for sym,_t,extra in rle);block_header=74
  elif lY=="fixed":
   rle=[];iz={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];iz={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   rb=tuple(tv);mD=tuple(ot)
   ra=tuple(iz[x]for x in range(19));oI=list(rle)
  nH=0;nk=0;i4=0
  if lY=="stored":
   nH=m*wlit;mg+=nH
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,nH,
    mg))
   element_bases.append(nH)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=i0[sym_of[arg]];nk+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=eg(ell);dsym,_db,dextra=dv(arg)
     charge=(i0[lsym]+lextra+ge[dsym]+dextra);i4+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     iF=chunk[start:start+ell]
     for x in set(iF):
      covering_counts[x]+=1
     for x in iF:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    nH+=charge;mg+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     mg))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  q8=(0 if lY=="stored"else i0[256])
  if lY!="stored":
   mg+=q8
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,q8,
    mg))
   element_bases.append(q8);counts["eob"]+=1
  if lY=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+nH+q8))%8
  local_header=328;central_directory=456;eocd=176 if mi==0 else 0
  extra=dP if mi==0 else 0;hy=table
  if container_mode=="no_container":
   local_header=0;central_directory=0;eocd=0;extra=0
  elif container_mode=="no_local":
   local_header=0
  elif container_mode=="no_cd":
   central_directory=0
  elif container_mode=="no_eocd":
   eocd=0
  elif container_mode=="no_table":
   hy=0
  i5=(local_header+central_directory+eocd+extra+block_header+
   hy+nH+q8+padding)
  split["local_header"]+=local_header;split["central_directory"]+=central_directory
  split["eocd"]+=eocd;split["extra"]+=extra;split["block_header"]+=block_header
  split["table"]+=hy;split["tokens"]+=nH;split["eob"]+=q8
  split["padding"]+=padding;counts["member"]+=1;counts["rle"]+=len(rle)
  per_member.append((mi,m,nk+i4,nk,i4
   ,local_header,block_header,hy,nH,q8,padding,
   central_directory,eocd,extra,i5))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":rb
  ,"dist_lengths":mD,"cl_lengths":ra,"rle":oI,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "container":(split["local_header"]+split["central_directory"]+split[
  "eocd"]+split["extra"]),"filename_len":11,"entries":len(chunks),
  "method":(0 if lY=="stored"else 8)}
jC=(("name",100),("mode",8),("uid",8),("gid",8),("size",12),(
 "mtime",12),("chksum",8),("typeflag",1),("linkname",100),("magic",6),(
 "version",2),("uname",32),("gname",32),("devmajor",8),("devminor",8),(
 "prefix",155),("padding",12))
def jO(name,size,fmt="ustar",typeflag=b"0",prefix=b""):
 magic=b"ustar "if fmt=="gnu"else b"ustar\x00"
 version=b" \x00"if fmt=="gnu"else b"00"
 parts=[name,b"0000644\x00",b"0000000\x00",b"0000000\x00",("%011o\x00"%
  size).encode(),b"00000000000\x00",b"        ",typeflag,b"",magic,
  version,b"",b"",b"0000000\x00",b"0000000\x00",prefix,b""]
 out=b""
 for(_label,width),val in zip(jC,parts):
  out+=val[:width].ljust(width,b"\x00")
 assert len(out)==512
 return out
def gS(header):
 return sum(header)
def sx(seq,blocking=20,end_blocks=2,record_padding=True,fmt="ustar"
 ,container_mode="primary",data_mode="wlit",mr=None):
 seq=list(seq);n=len(seq);distinct=h3(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,od(v))if v else 0
 if mr:
  chunks=[seq[i:i+mr]for i in range(0,n,mr)]or[[]]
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
 g4=0;ko=0
 if fmt in("pax","longname"):
  g4=1;ko=1024
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pv=[]
 ff=0;gX=0;gb=0;kF=0;fg=0
 mg=0;decoded=[];ok=True;iO=None;mE=0;r3=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m
  elif data_mode=="utf8":
   data_bytes=sum(len(str(x).encode())+1 for x in chunk);data_bits=8*data_bytes
  elif data_mode=="dictionary":
   ss=m*wlit;data_bytes=dict_bytes+(ss+7)//8;data_bits=ss
  else:
   data_bits=m*wlit;data_bytes=(data_bits+7)//8
  byte_pad=data_bytes*8-data_bits if data_mode in("wlit","dictionary")else 0
  if data_mode=="dictionary":
   byte_pad=(data_bytes-dict_bytes)*8-data_bits
  iw=((data_bytes+511)//512)*512 if data_bytes else 0
  ob=iw-data_bytes
  hdr=jO(name if fmt!="longname"else b"identifiers",data_bytes,
   fmt="gnu"if fmt=="gnu"else"ustar",prefix=prefix)
  if ei==0:
   iO=hdr;mE=data_bytes
  kF+=4096;fg+=8*iw;ff+=data_bits
  gX+=byte_pad;gb+=ob;counts["entry"]+=1
  counts["literal"]+=m;counts["data_block"]+=iw//512
  pv.append((ei,m,fmt,data_mode,m,4096,8*iw,8*ob+
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   mg+=wlit if data_mode in("wlit","dictionary")else 8
   charge=wlit if data_mode in("wlit","dictionary")else 8
   elements.append((len(elements)+1,ei,"literal",r3+t+1,1,(x,index[
    x]),charge,mg))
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
  r3+=m
 q7=8*512*end_blocks
 subtotal_bytes=512*g4+(512 if g4 else 0)+sum(512+(
  (r[8]+511)//512)*512 if r[8]else 512 for r in pv)+512*end_blocks
 if record_padding and blocking:
  record_bytes=(-subtotal_bytes)%(512*blocking)
 else:
  record_bytes=0
 kW=8*record_bytes;mv=8*ko;oE=len(chunks)
 split={"header_name":800*oE,"header_rest":3296*oE,
  "extra_entry":mv,"data_bits":ff,"dictionary":8*
  dict_bytes*oE if data_mode=="dictionary"else 0,"byte_padding":
  gX,"block_padding":8*(sum((((r[8]+511)//512)*512-r[8])if r[8
  ]else 0 for r in pv)),"end_blocks":q7,"record_padding":
  kW}
 if data_mode in("byte8","utf8"):
  pass
 total=sum(split.values());payload=ff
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
 checksum=gS(iO)if iO else 0;total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":oE,
  "chunk_size":mr or 0,"window":blocking,"per_chunk":tuple(
  pv),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":fg,"packed_bytes":
  fg//8,"metadata":{"bytes":total_bytes,"pack":oE,
  "unpack":end_blocks,"files":oE+g4,"name_bytes":len(
  name)},"lit_bits":ff,"rep_bits":gX,"exp_bits":
  split["block_padding"],"uncomp_bits":kW,"files":oE+
  g4,"fixed":fixed,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"checksum":checksum
  ,"checksum_octal":"%06o"%checksum,"data_bytes":mE,
  "data_blocks_bytes":((mE+511)//512)*512 if mE else 0,
  "total_bytes":total_bytes,"blocking":blocking,"end_blocks":end_blocks,
  "record_bytes":record_bytes,"subtotal_bytes":subtotal_bytes,
  "dict_bytes":dict_bytes,"decode_ok":ok,"covered":len(decoded),
  "consumed":total if ok else 0,"trailing":0}
hJ=(("magic",6),("ino",8),("mode",8),("uid",8),("gid",8),(
 "nlink",8),("mtime",8),("filesize",8),("devMajor",8),("devMinor",8),(
 "rdevMajor",8),("rdevMinor",8),("namesize",8),("check",8))
def hN(name,size,fmt="newc",ino=1,mode=0o100644,nlink=1,check=0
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
def nW(fmt,mO,rO):
 total=mO+rO+1
 if fmt in("newc","newc_crc"):
  return(-total)%4
 if fmt=="binary":
  return total%2
 return 0
def fW(fmt,data_bytes):
 if fmt in("newc","newc_crc"):
  return(-data_bytes)%4
 if fmt=="binary":
  return data_bytes%2
 return 0
def oo(seq,fmt="newc",trailer=True,archive_block=512,pn=
 "primary",extra_entry=None,container_mode="primary",data_mode="wlit",
 mr=None):
 seq=list(seq);n=len(seq);distinct=h3(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,od(v))if v else 0
 if mr:
  chunks=[seq[i:i+mr]for i in range(0,n,mr)]or[[]]
 else:
  chunks=[seq]
 if pn=="short":
  name=b"x"
 elif pn=="long":
  name=b"a"*101
 else:
  name=b"identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pv=[]
 ff=0;gX=0;mg=0;decoded=[];ok=True;r3=0
 split={"header_magic":0,"header_fields":0,"name":0,"name_padding":0,
  "extra_entry":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0,"trailer_header":0,"trailer_name":0,"trailer_padding":
  0,"archive_padding":0}
 mF=();mE=0;kt=0;gg=0;subtotal_bytes=0
 def ko(kind):
  if kind=="directory":
   return(b"d",0o040755,b"",2)
  if kind=="symlink":
   return(b"link",0o120777,b"identifiers",2)
  return(name,0o100644,b"",1)
 def n3(kind):
  nonlocal subtotal_bytes;ename,emode,edata,eino=ko(kind)
  hdr,_vals=hN(ename,len(edata),fmt=fmt,ino=eino,mode=emode)
  npad=nW(fmt,len(hdr),len(ename));dpad=fW(fmt,len(edata))
  ue=len(hdr)+len(ename)+1+npad+len(edata)+dpad;split["extra_entry"]+=8*ue
  subtotal_bytes+=ue;counts["extra_entry"]+=1
 if extra_entry in("directory","symlink"):
  n3(extra_entry)
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pQ=(data_bits+7)//8;data_bytes=dict_bytes+pQ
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
  hdr,vals=hN(name,data_bytes,fmt=fmt,check=check)
  npad=nW(fmt,len(hdr),len(name));dpad=fW(fmt,data_bytes)
  if ei==0:
   mF=vals;mE=data_bytes;kt=check;gg=dpad
  tz=6 if fmt!="binary"else 2;split["header_magic"]+=8*tz
  split["header_fields"]+=8*(len(hdr)-tz);split["name"]+=8*(len(name)+1)
  split["name_padding"]+=8*npad;split["data_bits"]+=data_bits
  split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
  split["byte_padding"]+=byte_pad;split["data_padding"]+=8*dpad
  kj=len(hdr)+len(name)+1+npad+data_bytes+dpad;subtotal_bytes+=kj
  ff+=data_bits;gX+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  pv.append((ei,m,fmt,data_mode,m,8*(len(hdr)+len(name)+1+npad),8*
   (data_bytes+dpad),byte_pad+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mg+=charge
   elements.append((len(elements)+1,ei,"literal",r3+t+1,1,(x,index[
    x]),charge,mg))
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
  r3+=m
 if extra_entry=="hardlink":
  n3("hardlink")
 trailer_vals=()
 if trailer:
  thdr,trailer_vals=hN(b"TRAILER!!!",0,fmt=fmt,ino=0,mode=0)
  tpad=nW(fmt,len(thdr),10);split["trailer_header"]=8*len(thdr)
  split["trailer_name"]=8*11;split["trailer_padding"]=8*tpad
  subtotal_bytes+=len(thdr)+11+tpad
 if archive_block:
  jR=(-subtotal_bytes)%archive_block
 else:
  jR=0
 split["archive_padding"]=8*jR;total=sum(split.values())
 jd=ff
 if container_mode=="data_only":
  total=jd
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
 header=total-jd
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);oE=len(chunks)
 extra_n=counts.get("extra_entry",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  jd,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  oE,"chunk_size":mr or 0,"window":archive_block,
  "per_chunk":tuple(pv),"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*(mE+gg),
  "packed_bytes":mE+gg,"metadata":{"bytes":
  total_bytes,"pack":oE,"unpack":1 if trailer else 0,"files":
  oE+extra_n+(1 if trailer else 0),"name_bytes":len(name)},
  "lit_bits":ff,"rep_bits":gX,"exp_bits":split[
  "data_padding"],"uncomp_bits":split["archive_padding"],"files":
  oE+extra_n,"extra_n":extra_n,"archive_blocks":total_bytes//512
  if archive_block==512 else(total_bytes+511)//512,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":kt,"check_hex":"%08x"%kt,
  "data_bytes":mE,"data_padded_bytes":mE+gg,
  "total_bytes":total_bytes,"archive_block":archive_block,"trailer":1 if
  trailer else 0,"archive_pad_bytes":jR,"subtotal_bytes":
  subtotal_bytes,"dict_bytes":dict_bytes,"header_vals":mF,
  "header_hex":tuple("%08x"%x for x in mF),"trailer_vals":
  trailer_vals,"trailer_hex":tuple("%08x"%x for x in trailer_vals),
  "magic":"070702"if fmt=="newc_crc"else"070707"if fmt in("odc","binary")
  else"070701","namesize":len(name)+1,"mode":0o100644,
  "header_name_padded":pv[0][5]//8 if pv else 0,
  "trailer_padded":(split["trailer_header"]+split["trailer_name"]+split[
  "trailer_padding"])//8,"decode_ok":ok,"covered":len(decoded),"consumed"
  :total if ok else 0,"trailing":0}
lq=(("name",16),("mtime",12),("uid",6),("gid",6),("mode",8),(
 "size",10),("end_magic",2))
nU=b"!<arch>\n"
fA=b"!<thin>\n"
def lB(name_field,size,mtime=0,uid=0,gid=0,mode="100644"):
 vals=(name_field,mtime,uid,gid,mode,size,"`\n")
 renders=(name_field.ljust(16),str(mtime).ljust(12),str(uid).ljust(6),str
  (gid).ljust(6),mode.ljust(8),str(size).ljust(10),"`\n")
 hdr="".join(renders).encode();assert len(hdr)==60,renders
 return hdr,vals,renders
def hL(data_bytes):
 return data_bytes%2
def sS(seq,fmt="primary",pn="primary",extra_member=None,
 container_mode="primary",data_mode="wlit",mr=None,nonzero=False):
 seq=list(seq);n=len(seq);distinct=h3(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,od(v))if v else 0
 if mr:
  chunks=[seq[i:i+mr]for i in range(0,n,mr)]or[[]]
 else:
  chunks=[seq]
 if pn=="short":
  member_name="x/"
 elif pn=="no_slash":
  member_name="identifiers"
 elif pn=="long":
  member_name="a"*101
 else:
  member_name="identifiers/"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pv=[]
 ff=0;gX=0;mg=0;decoded=[];ok=True;r3=0
 split={"global_magic":64,"header_name":0,"header_mtime":0,"header_uid":0
  ,"header_gid":0,"header_mode":0,"header_size":0,"header_end_magic":0,
  "extra_member":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0}
 mF=();g8=();mE=0;gg=0;mz=()
 g5=();mtime,uid,gid=(1,1000,1000)if nonzero else(0,0,0)
 def n4(le):
  nonlocal mz,g5
  hdr,vals,renders=lB("//",len(le),mtime=mtime,uid=uid,
   gid=gid)
  dpad=hL(len(le));ue=60+len(le)+dpad
  split["extra_member"]+=8*ue;counts["extra_member"]+=1;mz=vals
  g5=renders
 if fmt=="gnu"or pn=="long":
  n4((member_name+"\n").encode())
 if extra_member=="symbol_table":
  hdr,vals,renders=lB("/",4,mtime=mtime,uid=uid,gid=gid)
  split["extra_member"]+=8*(60+4);counts["extra_member"]+=1;mz=vals
  g5=renders
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pQ=(data_bits+7)//8;data_bytes=dict_bytes+pQ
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
   name_field="#1/11";nC=data_bytes+11;split["extra_member"]+=88
   dpad=hL(nC)
  elif fmt=="gnu"or pn=="long":
   name_field="/0";nC=data_bytes;dpad=hL(data_bytes)
  else:
   name_field=member_name;nC=data_bytes;dpad=hL(data_bytes)
  if fmt=="thin":
   dpad=0
  hdr,vals,renders=lB(name_field,nC,mtime=mtime,uid=uid,
   gid=gid)
  if ei==0:
   mF=vals;g8=renders;mE=data_bytes;gg=dpad
  split["header_name"]+=128;split["header_mtime"]+=96;split["header_uid"]+=48
  split["header_gid"]+=48;split["header_mode"]+=64;split["header_size"]+=80
  split["header_end_magic"]+=16
  if fmt=="thin":
   split["data_bits"]+=0;split["byte_padding"]+=0
  else:
   split["data_bits"]+=data_bits
   split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
   split["byte_padding"]+=byte_pad
  split["data_padding"]+=8*dpad;ff+=data_bits
  gX+=byte_pad if fmt!="thin"else 0;counts["entry"]+=1
  counts["literal"]+=m;stored=0 if fmt=="thin"else data_bytes
  pv.append((ei,m,fmt,data_mode,m,480,8*(stored+dpad),(byte_pad if
   fmt!="thin"else 0)+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mg+=charge
   elements.append((len(elements)+1,ei,"literal",r3+t+1,1,(x,index[
    x]),charge,mg))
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
  r3+=m
 total=sum(split.values());jd=0 if fmt=="thin"else ff
 if container_mode=="data_only":
  total=jd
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
 header=total-jd
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);oE=len(chunks)
 extra_n=counts.get("extra_member",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  jd,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  oE,"chunk_size":mr or 0,"window":68,"per_chunk":tuple(
  pv),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*((0 if fmt=="thin"else mE)+
  gg),"packed_bytes":(0 if fmt=="thin"else mE)+
  gg,"metadata":{"bytes":total_bytes,"pack":oE,
  "unpack":extra_n,"files":oE+extra_n,"name_bytes":len(member_name
  )},"lit_bits":ff,"rep_bits":gX,"exp_bits":split
  ["data_padding"],"uncomp_bits":split["extra_member"],"files":oE+
  extra_n,"extra_n":extra_n,"archive_blocks":oE+extra_n,"fixed":
  header,"covering_counts":covering_counts,"covered_counts":
  covered_counts,"distinct":distinct,"check":mE,"check_hex":str(
  mE).ljust(10),"data_bytes":mE,"data_padded_bytes":
  mE+gg,"total_bytes":total_bytes,"archive_block":2,
  "trailer":0,"archive_pad_bytes":gg,"subtotal_bytes":
  total_bytes,"dict_bytes":dict_bytes,"header_vals":mF,
  "header_hex":g8,"trailer_vals":mz,"trailer_hex":
  g5,"magic":"!<thin>"if fmt=="thin"else"!<arch>","namesize":
  len(member_name),"mode":"100644","header_name_padded":60,
  "trailer_padded":8,"member_name":member_name,"end_magic":(0x60,0x0A),
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
fI=(0x52,0x61,0x72,0x21,0x1A,0x07,0x01,0x00)
eN=(0x52,0x61,0x72,0x21,0x1A,0x07,0x00)
def n2(value):
 out=[];value=int(value)
 while True:
  byte=value&0x7F;value>>=7
  if value:
   out.append(byte|0x80)
  else:
   out.append(byte)
   return bytes(out)
def h0(value):
 return len(n2(value))
def lQ(data):
 crc=0xFFFFFFFF
 for byte in data:
  crc^=byte
  for _ in range(8):
   crc=(crc>>1)^(0xEDB88320 if crc&1 else 0)
 return crc^0xFFFFFFFF
def lP(fields):
 size=len(fields);body=n2(size)+fields;crc=lQ(body)
 return crc.to_bytes(4,"little")+body,crc,size
def e4(solid=False):
 fields=(n2(1)+n2(0)+n2(1 if solid else 0))
 return lP(fields)
def f2():
 fields=(n2(5)+n2(0)+n2(0))
 return lP(fields)
def e3(name,data_bytes,sC=None):
 if sC is None:
  sC=data_bytes
 name_b=name.encode();vals=(2,2,data_bytes,0,sC,32,0,2,len(name_b))
 fields=b"".join(n2(x)for x in vals)+name_b;block,crc,size=lP(fields)
 renders=tuple(tuple(n2(x))for x in vals)+(tuple(name_b),)
 widths=(("crc32",4),("header_size",h0(size)),("type",1),(
  "header_flags",1),("data_size",h0(data_bytes)),("file_flags",
  1),("unpacked_size",h0(sC)),("attributes",1),(
  "compression_info",1),("host_os",1),("name_length",h0(len(
  name_b))),("name",len(name_b)))
 return block,crc,size,vals,renders,widths
def r7(seq,rar4=False,solid=False,extra_block=None,pn=
 "primary",container_mode="primary",data_mode="wlit",mr=None,
 hx=False):
 seq=list(seq);n=len(seq);distinct=h3(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,od(v))if v else 0
 if mr or hx:
  size=mr or 4096;chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pn=="short":
  member_name="x"
 elif pn=="long":
  member_name="a"*101
 elif pn=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pv=[]
 ff=0;gX=0;mg=0;decoded=[];ok=True;r3=0
 split={"signature":0,"main_header":0,"file_crc":0,"file_header_size":0,
  "file_type":0,"file_header_flags":0,"file_data_size":0,"file_flags":0,
  "file_unpacked":0,"file_attributes":0,"file_compression":0,"file_host":
  0,"file_name_length":0,"file_name":0,"extra_block":0,"data_bits":0,
  "dictionary":0,"byte_padding":0,"end_header":0}
 kq={"recovery":24,"encryption":32,"comment":16}
 extra_n=1 if extra_block else 0
 if extra_block:
  split["extra_block"]+=8*kq[extra_block];counts["extra_member"]+=1
 first={};un=len(chunks)if hx else 1;pL=7 if rar4 else 8
 ne=13 if rar4 else 8;split["signature"]+=8*pL*un
 split["main_header"]+=8*ne*un;split["end_header"]+=64*un
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pQ=(data_bits+7)//8;data_bytes=dict_bytes+pQ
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
  directory=pn=="directory";stored=0 if directory else data_bytes
  sC=0 if directory else data_bytes
  block,crc,hsize,vals,renders,widths=e3(member_name,stored,
   sC)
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
  ff+=data_bits;gX+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  pv.append((ei,m,"rar4"if rar4 else"rar5",data_mode,m,8*len(block
   ),8*stored,byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mg+=charge
   elements.append((len(elements)+1,ei,"literal",r3+t+1,1,(x,index[
    x]),charge,mg))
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
  r3+=m
 total=sum(split.values())
 jd=0 if pn=="directory"else ff
 if container_mode=="data_only":
  total=jd
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_signature":
  total-=split["signature"];split["signature"]=0
 elif container_mode=="no_headers":
  ow=("main_header","file_crc","file_header_size","file_type",
   "file_header_flags","file_data_size","file_flags","file_unpacked",
   "file_attributes","file_compression","file_host","file_name_length",
   "file_name","extra_block","end_header")
  total-=sum(split[k]for k in ow)
  for k in ow:
   split[k]=0
 elif container_mode=="no_end":
  total-=split["end_header"];split["end_header"]=0
 header=total-jd
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);oE=len(chunks);total_bytes=total//8
 main_block,main_crc,ng=e4(solid)
 oC,te,oD=f2()
 return{"total":total,"header":header,"preamble":header,"payload":
  jd,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  oE,"chunk_size":(mr or 4096)if(mr or
  hx)else 0,"window":51,"per_chunk":tuple(pv),"counts":
  counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*first["stored"],"packed_bytes":first["stored"],
  "metadata":{"bytes":total_bytes,"pack":oE,"unpack":extra_n,
  "files":oE+extra_n,"name_bytes":len(member_name)},"lit_bits":
  ff,"rep_bits":gX,"exp_bits":split["extra_block"
  ],"uncomp_bits":split["dictionary"],"files":oE+extra_n,"extra_n"
  :extra_n,"archive_blocks":oE+extra_n,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":first["data_bytes"],"check_hex":tuple(
  n2(first["data_bytes"])),"data_bytes":first["data_bytes"],
  "data_padded_bytes":first["stored"],"total_bytes":total_bytes,
  "archive_block":2+oE+extra_n+(2*(un-1)if hx else
  0),"trailer":8,"archive_pad_bytes":0,"subtotal_bytes":total_bytes,
  "dict_bytes":dict_bytes,"header_vals":first["vals"]+(first["hsize"],
  first["crc"],1 if solid else 0,main_crc,ng,te,oD),
  "header_hex":first["renders"],"trailer_vals":(5,0,0,oD,te),
  "trailer_hex":tuple(tuple(n2(x))for x in(5,0,0)),"magic":
  eN if rar4 else fI,"namesize":len(member_name)
  ,"mode":32,"header_name_padded":first["block_bytes"],"trailer_padded":8
  ,"member_name":member_name,"end_magic":(5,0,0),"fields":first["widths"]
  ,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
fB=tuple(b"MSCF")
def qv(value):
 return int(value).to_bytes(2,"little")
def qw(value):
 return int(value).to_bytes(4,"little")
def qO(seq,hB=0,reserved_area=False,px=False,
 set_id=0,oT=0,pn="primary",container_mode="primary",
 data_mode="wlit",mr=None,ky=None,block_size=32768):
 seq=list(seq);n=len(seq);distinct=h3(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,od(v))if v else 0
 size=mr or ky
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pn=="short":
  member_name="x"
 elif pn=="long":
  member_name="a"*101
 elif pn=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 directory=pn=="directory";files=len(chunks)
 folders=files if ky else 1
 ko=12 if reserved_area else 24 if px else 0
 extra_n=1 if reserved_area else 2 if px else 0
 flags=0x0004 if reserved_area else 0x0003 if px else 0
 coff_files=36+ko+8*folders;iy=16+len(member_name)+1
 data_start=coff_files+iy*files;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();pv=[];l8=[];ff=0
 gX=0;mg=0;decoded=[];ok=True;r3=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pQ=(data_bits+7)//8;data_bytes=dict_bytes+pQ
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
  l8.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"blocks":blocks,"byte_pad":byte_pad,"payload":payload}
   )
  ff+=data_bits;gX+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  pv.append((ei,m,"cab",data_mode,m,8*iy,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mg+=charge
   elements.append((len(elements)+1,ei,"literal",r3+t+1,1,(x,index[
    x]),charge,mg))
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
  r3+=m
 total_blocks=sum(r["blocks"]for r in l8)
 jo=sum(r["stored"]for r in l8)
 total_bytes=data_start+jo+8*total_blocks;folder_starts=[]
 cursor=data_start
 if ky:
  for row in l8:
   folder_starts.append(cursor);cursor+=8*row["blocks"]+row["stored"]
 else:
  folder_starts=[data_start]
 cZ=[r["blocks"]for r in l8]if ky else[
  total_blocks]
 split={"cfheader_signature":32,"cfheader_reserved1":32,
  "cfheader_cb_cabinet":32,"cfheader_reserved2":32,"cfheader_coff_files":
  32,"cfheader_reserved3":32,"cfheader_version_minor":8,
  "cfheader_version_major":8,"cfheader_c_folders":16,"cfheader_c_files":
  16,"cfheader_flags":16,"cfheader_set_id":16,"cfheader_i_cabinet":16,
  "reserved_area":8*12 if reserved_area else 0,"prev_next_strings":8*24
  if px else 0,"cffolder_coff_cab_start":32*folders,
  "cffolder_c_cf_data":16*folders,"cffolder_type_compress":16*folders,
  "cffile_cb_file":32*files,"cffile_uoff_folder_start":32*files,
  "cffile_i_folder":16*files,"cffile_date":16*files,"cffile_time":16*
  files,"cffile_attribs":16*files,"cffile_name":8*len(member_name)*files,
  "cffile_nul":8*files,"extra_entry":0,"cfdata_headers":64*total_blocks,
  "data_bits":0 if directory else ff,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":gX}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());jd=0 if directory else ff
 if container_mode=="data_only":
  total=jd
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
 header=total-jd
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=l8[0]
 ku=min(block_size,first["stored"])
 archive_blocks=1+folders+files+total_blocks
 header_vals=(0,total_bytes,0,coff_files,0,3,1,folders,files,flags,set_id
  ,oT,folder_starts[0],total_blocks,hB,first["stored"],
  0,0,0x0021,0,0x20)
 header_hex=(tuple(b"MSCF"),tuple(qw(total_bytes)),tuple(qw(
  coff_files)),tuple(qw(folder_starts[0])),tuple(qv(
  total_blocks)),tuple(qv(hB)),tuple(qw(first[
  "stored"])),tuple(member_name.encode()),(0,))
 fields=(("cfheader",36),("cffolder",8),("cffile_fixed",16),("name",len(
  member_name)),("nul",1),("cfdata_header",8))
 return{"total":total,"header":header,"preamble":header,"payload":
  jd,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":block_size,"per_chunk":tuple(pv)
  ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jo,"packed_bytes":jo,"metadata":{
  "bytes":total_bytes,"pack":folders,"unpack":total_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":ff,"rep_bits":
  gX,"exp_bits":split["reserved_area"]+split[
  "prev_next_strings"],"uncomp_bits":split["dictionary"],"files":files,
  "extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(qw(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  jo,"total_bytes":total//8,"trailer":8,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0,ku,ku,first["blocks"]),
  "trailer_hex":(tuple(qw(0)),tuple(qv(ku)),tuple(
  qv(ku))),"magic":fB,"namesize":len(
  member_name),"mode":0x20,"header_name_padded":iy,
  "trailer_padded":8,"member_name":member_name,"end_magic":(hB
  ,flags,coff_files),"fields":fields,"decode_ok":ok,"covered":len(decoded
  ),"consumed":total if ok else 0,"trailing":0,"folders":folders,
  "folder_starts":tuple(folder_starts),"folder_blocks":tuple(
  cZ),"data_start":data_start,"coff_files":coff_files,
  "total_blocks":total_blocks}
sM=(0x60,0xEA)
def qt(value):
 return int(value).to_bytes(2,"little")
def qu(value):
 return int(value).to_bytes(4,"little")
def qr(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def qI(seq,method=0,oJ=None,extended=False,fb=0
 ,file_comment=0,pn="primary",container_mode="primary",data_mode=
 "wlit",mr=None):
 seq=list(seq);n=len(seq);distinct=h3(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,od(v))if v else 0
 size=mr
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pn=="short":
  member_name="x"
 elif pn=="long":
  member_name="a"*101
 elif pn=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 ih="identifiers.arj";directory=pn=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);nf={"volume":0x04,"chapter":0x08}.get(oJ,0)
 file_flags=0x01 if oJ=="garble"else 0
 extra_n=((1 if extended else 0)+(1 if fb else 0)+(1 if
  file_comment else 0))
 main_block=(34+len(ih)+1+fb+1+4+2+(16 if extended
  else 0))
 file_block=(34+len(member_name)+1+file_comment+1+4+2);elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();pv=[];l8=[];ff=0
 gX=0;mg=0;decoded=[];ok=True;r3=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pQ=(data_bits+7)//8;data_bytes=dict_bytes+pQ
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
  l8.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  ff+=data_bits;gX+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  pv.append((ei,m,"arj",data_mode,m,8*file_block,8*stored,byte_pad
   if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mg+=charge
   elements.append((len(elements)+1,ei,"literal",r3+t+1,1,(x,index[
    x]),charge,mg))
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
  r3+=m
 jo=sum(r["stored"]for r in l8)
 total_bytes=main_block+files*file_block+jo+4
 split={"main_header_id":16,"main_basic_size":16,"main_first_size":8,
  "main_archiver_version":8,"main_min_version":8,"main_host_os":8,
  "main_arj_flags":8,"main_security_version":8,"main_file_type":8,
  "main_reserved":8,"main_time_created":32,"main_time_modified":32,
  "main_archive_size":32,"main_security_offset":32,"main_filespec_pos":16
  ,"main_security_length":16,"main_encryption_version":8,
  "main_last_chapter":8,"main_name":8*len(ih),"main_name_nul":8
  ,"main_comment":8*fb,"main_comment_nul":8,"main_crc":32,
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
  directory else ff,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":gX,
  "end_marker_id":16,"end_marker_size":16}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());jd=0 if directory else ff
 if container_mode=="data_only":
  total=jd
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
 header=total-jd
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=l8[0];archive_blocks=files+2
 nd=(qt(0xEA60)+qt(30)+bytes([30,11,1,2,nf,0,
  2,0])+qu(0)+qu(0)+qu(total_bytes)+qu(0)+
  qt(0)+qt(0)+bytes([0,0]))
 assert len(nd)==34
 main_crc=qr(nd+ih.encode()+b"\x00"+b"c"*
  fb+b"\x00")
 mB=(qt(0xEA60)+qt(30)+bytes([30,11,1,2,file_flags,
  method,1 if directory else 0,0])+qu(0)+qu(first["stored"])+
  qu(first["stored"])+qu(qr(first["payload"]))+qt
  (0)+qt(0x20)+qt(0))
 assert len(mB)==34
 file_crc=qr(mB+member_name.encode()+b"\x00"+b"c"*
  file_comment+b"\x00")
 header_vals=(0xEA60,30,30,11,1,2,nf,0,2,0,0,0,total_bytes,0,0,0,
  0,0,main_crc,16 if extended else 0,0xEA60,30,30,11,1,2,file_flags,
  method,1 if directory else 0,0,0,first["stored"],first["stored"],
  qr(first["payload"]),0,0x20,0,file_crc,0)
 header_hex=(tuple(nd),tuple(ih.encode()),(0,),tuple(
  qu(main_crc)),tuple(mB),tuple(member_name.encode()),(0,),
  tuple(qu(file_crc)),tuple(qt(0xEA60)+qt(0)))
 fields=(("main_header",main_block),("file_header",file_block),(
  "end_marker",4))
 return{"total":total,"header":header,"preamble":header,"payload":
  jd,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":114,"per_chunk":tuple(pv),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jo,"packed_bytes":jo,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":ff,"rep_bits":
  gX,"exp_bits":split["main_comment"]+split["file_comment"]+
  split["main_extended_data"],"uncomp_bits":split["dictionary"],"files":
  files,"extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(qu(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  jo,"total_bytes":total//8,"trailer":4,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0xEA60,0,method,nf,file_flags),"trailer_hex":(
  tuple(qt(0xEA60)),tuple(qt(0)),tuple(qu(main_crc))),
  "magic":sM,"namesize":len(member_name),"mode":0x20,
  "header_name_padded":file_block,"trailer_padded":4,"member_name":
  member_name,"end_magic":(method,nf,file_flags),"fields":fields,
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0,"main_block":main_block,"file_block":file_block,"main_crc"
  :main_crc,"file_crc":file_crc}
jB="-lh0-"
def qA(value):
 return int(value).to_bytes(2,"little")
def qB(value):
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
def gK(mode):
 if mode=="extended16":
  return bytes(16)
 if mode=="directory":
  return b"\x02identifiers/\x00"
 if mode=="comment16":
  return b"\x3f"+b"c"*16+b"\x00"
 return b""
def rv(seq,method="-lh0-",level=1,g3=None,pn=
 "primary",container_mode="primary",data_mode="wlit",mr=None):
 seq=list(seq);n=len(seq);distinct=h3(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,od(v))if v else 0
 size=mr
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pn=="short":
  member_name="x"
 elif pn=="long":
  member_name="a"*101
 elif pn=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 directory=pn=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extended_data=gK(g3)
 extra_n=1 if g3 else 0
 if level==0:
  header_block=22+len(member_name)
 elif level==2:
  header_block=28+len(member_name)
 else:
  header_block=27+len(member_name)
 header_block+=len(extended_data)
 dR=(20+len(member_name)if level==0 else 25+len(
  member_name))
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pv=[]
 l8=[];ff=0;gX=0;mg=0;decoded=[];ok=True
 r3=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pQ=(data_bits+7)//8;data_bytes=dict_bytes+pQ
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
  l8.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  ff+=data_bits;gX+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  pv.append((ei,m,"lha",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mg+=charge
   elements.append((len(elements)+1,ei,"literal",r3+t+1,1,(x,index[
    x]),charge,mg))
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
  r3+=m
 jo=sum(r["stored"]for r in l8)
 total_bytes=files*header_block+jo+1;tm=0 if level==0 else 1
 split={"header_size":(16 if level==2 else 8)*files,"header_checksum":8*
  files,"method_id":40*files,"compressed_size":32*files,"original_size":
  32*files,"timestamp":32*files,"file_attribute":8*files,"level":8*files,
  "filename_length":8*files,"filename":8*len(member_name)*files,"crc16":
  16*tm*files,"os_id":8*tm*files,"extended_size":16*tm*
  files,"extended_data":8*len(extended_data)*files,"extra_entry":0,
  "data_bits":0 if directory else ff,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":gX,"end_marker":8}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());jd=0 if directory else ff
 if container_mode=="data_only":
  total=jd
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
 header=total-jd
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=l8[0];archive_blocks=files+1
 crc16=lL(first["payload"])
 body=(method.encode()+qB(first["stored"])+qB(first["stored"]
  )+qB(0)+bytes([0x20,level,len(member_name)])+member_name.encode()
  )
 if level:
  body+=(qA(crc16)+b"U"+qA(len(extended_data)))
 assert len(body)==dR;checksum=sum(body)%256
 nC=(qA(dR)if level==2 else bytes([
  dR]))
 header_bytes=(nC+bytes([checksum])+body+extended_data)
 assert len(header_bytes)==header_block
 header_vals=(dR,checksum,method,first["stored"],first[
  "stored"],0,0x20,level,len(member_name),crc16 if level else 0,0x55 if
  level else 0,len(extended_data)if level else 0,total_bytes,files,
  header_block,1)
 header_hex=(tuple(nC),(checksum,),tuple(method.encode()),tuple(
  qB(first["stored"])),tuple(member_name.encode()),tuple(qA(
  crc16)),(0x55,)if level else(),tuple(qA(len(extended_data))),(0,)
  )
 fields=(("header",header_block),("end_marker",1))
 return{"total":total,"header":header,"preamble":header,"payload":
  jd,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":39,"per_chunk":tuple(pv),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jo,"packed_bytes":jo,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":ff,"rep_bits":
  gX,"exp_bits":split["extended_data"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(method.encode()),"data_bytes":first["data_bytes"],
  "data_padded_bytes":jo,"total_bytes":total//8,"trailer":1,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,level,len(
  extended_data),files),"trailer_hex":((0,),tuple(method.encode()),tuple(
  qA(crc16))),"magic":tuple(method.encode()),"namesize":len(
  member_name),"mode":0x20,"header_name_padded":header_block,
  "trailer_padded":1,"member_name":member_name,"end_magic":(method,level,
  len(extended_data)),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "header_checksum":checksum,"crc16":crc16,"header_bytes":header_bytes}
jx=2
jw=0x1A
def qo(value):
 return int(value).to_bytes(2,"little")
def qp(value):
 return int(value).to_bytes(4,"little")
def lC(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def qH(seq,method=2,pn="primary",container_mode="primary",
 data_mode="wlit",mr=None):
 seq=list(seq);n=len(seq);distinct=h3(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,od(v))if v else 0
 size=mr
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pn=="short":
  member_name="x"
 elif pn=="long13":
  member_name="a"*13
 elif pn=="truncated":
  member_name=("a"*101)[:13]
 elif pn=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 mA=member_name[:13];tK=13-len(mA)
 directory=pn=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=29;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();pv=[];l8=[];ff=0
 gX=0;mg=0;decoded=[];ok=True;r3=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pQ=(data_bits+7)//8;data_bytes=dict_bytes+pQ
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
  l8.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  ff+=data_bits;gX+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  pv.append((ei,m,"arc",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mg+=charge
   elements.append((len(elements)+1,ei,"literal",r3+t+1,1,(x,index[
    x]),charge,mg))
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
  r3+=m
 jo=sum(r["stored"]for r in l8)
 total_bytes=files*header_block+jo+2
 split={"marker":8*files,"method":8*files,"filename":8*len(mA)*
  files,"nul_padding":8*tK*files,"compressed_size":32*files,
  "dos_date":16*files,"dos_time":16*files,"crc16":16*files,
  "original_size":32*files,"extra_entry":0,"data_bits":0 if directory
  else ff,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":gX,
  "end_marker":16}
 total=sum(split.values());jd=0 if directory else ff
 if container_mode=="data_only":
  total=jd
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
 header=total-jd
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=l8[0];archive_blocks=files+1
 crc16=lC(first["payload"]);field=mA.encode()+bytes(tK)
 assert len(field)==13
 header_bytes=(bytes([0x1A,method])+field+qp(first["stored"])+
  qo(0x0021)+qo(0)+qo(crc16)+qp(first["stored"]))
 assert len(header_bytes)==header_block;checksum=crc16
 header_vals=(0x1A,method,mA,first["stored"],0x0021,0,crc16,first
  ["stored"],total_bytes,files,header_block,2,len(mA),tK,13,
  method)
 header_hex=((0x1A,),(method,),tuple(field),tuple(qp(first["stored"
  ])),tuple(qo(0x0021)),tuple(qo(crc16)),tuple(qp(first
  ["stored"])),(0x1A,0),(13,))
 fields=(("header",header_block),("end_marker",2))
 return{"total":total,"header":header,"preamble":header,"payload":
  jd,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":31,"per_chunk":tuple(pv),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jo,"packed_bytes":jo,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":ff,"rep_bits":
  gX,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":jo,"total_bytes":total//8,"trailer":2,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0x1A,0,method,tK,files),
  "trailer_hex":((0x1A,0),tuple(field),tuple(qo(crc16))),"magic":(
  0x1A,method),"namesize":len(mA),"mode":method,
  "header_name_padded":header_block,"trailer_padded":2,"member_name":
  member_name,"end_magic":(method,len(mA),tK),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc16":
  crc16,"header_bytes":header_bytes}
jD=0
ql=0xFDC4A7DC
def qE(value):
 return int(value).to_bytes(2,"little")
def qF(value):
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
def lU(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def sK(seq,method=0,pn="primary",container_mode="primary",
 data_mode="wlit",mr=None,fb=0,g1=0,
 um=0,deleted=0):
 seq=list(seq);n=len(seq);distinct=h3(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,od(v))if v else 0
 size=mr
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pn=="short":
  member_name="x"
 elif pn=="long13":
  member_name="a"*13
 elif pn=="truncated":
  member_name=("a"*101)[:13]
 else:
  member_name="identifiers"
 mA=member_name[:13];tK=13-len(mA);directory=False;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks)
 extra_n=((1 if fb else 0)+(1 if g1 else 0)+(1 if
  um else 0))
 header_block=56;archive_block_bytes=34;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();pv=[];l8=[];ff=0
 gX=0;mg=0;decoded=[];ok=True;r3=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pQ=(data_bits+7)//8;data_bytes=dict_bytes+pQ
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
  l8.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  ff+=data_bits;gX+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  pv.append((ei,m,"zoo",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mg+=charge
   elements.append((len(elements)+1,ei,"literal",r3+t+1,1,(x,index[
    x]),charge,mg))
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
  r3+=m
 jo=sum(r["stored"]for r in l8)
 ko=fb+files*(g1+um)
 total_bytes=archive_block_bytes+fb+files*header_block+ko\
  -fb+jo
 split={"archive_tag":32,"first_offset":32,"zero":32,"major_version":8,
  "minor_version":8,"archive_comment_offset":32,"archive_comment_length":
  16,"reserved":96,"archive_padding":16,"entry_tag":32*files,
  "next_offset":32*files,"entry_offset":32*files,"dos_date":16*files,
  "dos_time":16*files,"crc16":16*files,"original_size":32*files,
  "compressed_size":32*files,"entry_major":8*files,"entry_minor":8*files,
  "deleted":8*files,"structure":8*files,"entry_comment_offset":32*files,
  "entry_comment_length":16*files,"filename":8*len(mA)*files,
  "nul_padding":8*tK*files,"variable_dir_length":8*files,"timezone":
  8*files,"crc32":32*files,"entry_padding":8*files,"extra_entry":8*
  ko,"data_bits":0 if directory else ff,
  "dictionary":8*dict_bytes if data_mode=="dictionary"and not directory
  else 0,"byte_padding":gX}
 total=sum(split.values());jd=0 if directory else ff
 ig=tuple(k for k in split if k in("archive_tag","first_offset"
  ,"zero","major_version","minor_version","archive_comment_offset",
  "archive_comment_length","reserved","archive_padding"))
 mq=tuple(k for k in split if k not in ig and k not in(
  "extra_entry","data_bits","dictionary","byte_padding"))
 if container_mode=="data_only":
  total=jd
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in ig)
  for k in ig:
   split[k]=0
 elif container_mode=="no_entry_header":
  total-=sum(split[k]for k in mq)
  for k in mq:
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
 header=total-jd
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=l8[0];archive_blocks=files+1
 crc16=lT(first["payload"]);field=mA.encode()+bytes(tK)
 assert len(field)==13;first_offset=archive_block_bytes+fb;offsets=[]
 pos=first_offset
 for r in l8:
  offsets.append(pos);pos+=header_block+um+g1+r["stored"]
 assert pos==total_bytes,(pos,total_bytes);crc16=lT(first["payload"])
 crc32=lU(first["payload"])
 cV=archive_block_bytes if fb else 0
 dM=(offsets[0]+header_block+um if g1 else
  0)
 next_offset=offsets[1]if files>1 else 0
 gW=(qF(ql)+qF(first_offset)+qF(0)+
  bytes([2,10])+qF(cV)+qE(fb)+
  bytes(12)+bytes(2))
 assert len(gW)==34
 kj=(qF(ql)+qF(next_offset)+qF(offsets[0
  ])+qE(0x0021)+qE(0)+qE(crc16)+qF(first["stored"
  ])+qF(first["stored"])+bytes([2,10,deleted,0])+qF(
  dM)+qE(g1)+field+bytes([um,0])+
  qF(crc32)+bytes(1))
 assert len(kj)==header_block;header_bytes=gW+kj
 checksum=crc16
 header_vals=(ql,first_offset,0,2,10,cV,
  fb,12,ql,next_offset,offsets[0],0x0021,0,crc16,first
  ["stored"],first["stored"],2,10,deleted,0,dM,
  g1,mA,um,0,crc32,total_bytes,files,
  archive_block_bytes,header_block,len(mA),tK,13,method)
 header_hex=(tuple(qF(ql)),tuple(qF(first_offset)),
  tuple(qF(0)),(2,),(10,),tuple(qF(cV)),
  tuple(qE(fb)),tuple(bytes(12)),tuple(bytes(2)),tuple
  (qF(ql)),tuple(qF(next_offset)),tuple(qF(
  offsets[0])),tuple(qE(0x0021)),tuple(qE(0)),tuple(qE(
  crc16)),tuple(qF(first["stored"])),tuple(qF(first["stored"]
  )),(2,),(10,),(deleted,),(0,),tuple(qF(dM)),tuple(
  qE(g1)),tuple(field),(um,),(0,),tuple(qF(
  crc32)),tuple(bytes(1)))
 fields=(("archive_header",archive_block_bytes),("entry_header",
  header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  jd,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":90,"per_chunk":tuple(pv),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jo,"packed_bytes":jo,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":ff,"rep_bits":
  gX,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":jo,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,deleted,tK,files)
  ,"trailer_hex":((0,),tuple(field),tuple(qE(crc16))),"magic":(
  ql,),"namesize":len(mA),"mode":method,
  "header_name_padded":header_block,"trailer_padded":0,"member_name":
  member_name,"end_magic":(method,len(mA),tK),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc32":
  crc32,"archive_block_bytes":archive_block_bytes,"first_offset":
  first_offset,"offsets":tuple(offsets),"crc16":crc16,"header_bytes":
  header_bytes}
lw=b"PACK"
def qC(value):
 return int(value).to_bytes(4,"little")
def r0(seq,pn="primary",container_mode="primary",data_mode=
 "wlit",mr=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=h3(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,od(v))if v else 0
 size=mr
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pn=="short":
  member_name="x"
 elif pn=="long56":
  member_name="a"*56
 elif pn=="truncated":
  member_name=("a"*101)[:56]
 else:
  member_name="identifiers"
 mA=member_name[:56];tK=56-len(mA);dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=64;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pv=[]
 l8=[];ff=0;gX=0;mg=0;decoded=[];ok=True
 r3=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pQ=(data_bits+7)//8;data_bytes=dict_bytes+pQ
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
  l8.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  ff+=data_bits;gX+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  pv.append((ei,m,"pak",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mg+=charge
   elements.append((len(elements)+1,ei,"literal",r3+t+1,1,(x,index[
    x]),charge,mg))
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
  r3+=m
 jo=sum(r["stored"]for r in l8);ko=0
 total_bytes=archive_block_bytes+jo+files*header_block
 split={"magic":32,"directory_offset":32,"directory_length":32,"filename"
  :8*len(mA)*files,"nul_padding":8*tK*files,"file_offset":32
  *files,"file_length":32*files,"extra_entry":0,"data_bits":
  ff,"dictionary":8*dict_bytes if data_mode=="dictionary"
  else 0,"byte_padding":gX}
 total=sum(split.values());jd=ff
 ig=("magic","directory_offset","directory_length")
 mq=("filename","nul_padding","file_offset","file_length")
 if container_mode=="data_only":
  total=jd
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in ig)
  for k in ig:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in mq)
  for k in mq:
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
 header=total-jd
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=l8[0];archive_blocks=files+1
 field=mA.encode()+bytes(tK);assert len(field)==56
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in l8:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in l8:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 gW=(lw+qC(dir_offset)+qC(dir_length))
 assert len(gW)==12
 kj=(field+qC(offsets[0])+qC(first["stored"]))
 assert len(kj)==header_block;header_bytes=gW+kj
 header_vals=("PACK",dir_offset,dir_length,mA,offsets[0],first[
  "stored"],total_bytes,files,archive_block_bytes,header_block,len(
  mA),tK,56,0,layout,data_mode)
 header_hex=(tuple(lw),tuple(qC(dir_offset)),tuple(qC
  (dir_length)),tuple(field),tuple(qC(offsets[0])),tuple(qC(
  first["stored"])))
 fields=(("archive_header",archive_block_bytes),("directory",header_block
  ))
 return{"total":total,"header":header,"preamble":header,"payload":
  jd,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":76,"per_chunk":tuple(pv),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jo,"packed_bytes":jo,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":ff,"rep_bits":
  gX,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":jo,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,tK,files),
  "trailer_hex":((0,),tuple(field)),"magic":("PACK",),"namesize":len(
  mA),"mode":0,"header_name_padded":header_block,"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(mA),tK),
  "fields":fields,"decode_ok":ok,"covered":len(decoded),"consumed":total
  if ok else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"crc32":0,"archive_block_bytes":
  archive_block_bytes,"dir_offset":dir_offset,"dir_length":dir_length,
  "offsets":tuple(offsets),"header_bytes":header_bytes}
ly=b"PWAD"
def qD(value):
 return int(value).to_bytes(4,"little")
def sE(seq,pn="primary",nc="primary",container_mode=
 "primary",data_mode="wlit",mr=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=h3(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,od(v))if v else 0
 size=mr
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pn=="short":
  member_name="X"
 elif pn=="lower":
  member_name="identifi"
 elif pn=="truncated":
  member_name="identifiers".upper()[:8]
 else:
  member_name="IDENTIFI"
 mA=member_name[:8];tK=8-len(mA)
 magic=b"IWAD"if nc=="iwad"else ly;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pv=[]
 l8=[];ff=0;gX=0;mg=0;decoded=[];ok=True
 r3=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pQ=(data_bits+7)//8;data_bytes=dict_bytes+pQ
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
  l8.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  ff+=data_bits;gX+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  pv.append((ei,m,"wad",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mg+=charge
   elements.append((len(elements)+1,ei,"literal",r3+t+1,1,(x,index[
    x]),charge,mg))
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
  r3+=m
 jo=sum(r["stored"]for r in l8);ko=0
 total_bytes=archive_block_bytes+jo+files*header_block
 split={"magic":32,"numlumps":32,"infotableofs":32,"filepos":32*files,
  "size":32*files,"name_field":8*len(mA)*files,"nul_padding":8*
  tK*files,"extra_entry":0,"data_bits":ff,"dictionary":
  8*dict_bytes if data_mode=="dictionary"else 0,"byte_padding":
  gX}
 total=sum(split.values());jd=ff
 ig=("magic","numlumps","infotableofs")
 mq=("filepos","size","name_field","nul_padding")
 if container_mode=="data_only":
  total=jd
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in ig)
  for k in ig:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in mq)
  for k in mq:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_filepos_size":
  drop=("filepos","size");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-jd
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=l8[0];archive_blocks=files+1
 field=mA.encode()+bytes(tK);assert len(field)==8
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in l8:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in l8:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 gW=(magic+qD(files)+qD(dir_offset))
 assert len(gW)==12
 kj=(qD(offsets[0])+qD(first["stored"])+field)
 assert len(kj)==header_block;header_bytes=gW+kj
 header_vals=(magic.decode(),files,dir_offset,mA,offsets[0],first
  ["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  mA),tK,8,0,layout,data_mode)
 header_hex=(tuple(magic),tuple(qD(files)),tuple(qD(
  dir_offset)),tuple(qD(offsets[0])),tuple(qD(first["stored"]
  )),tuple(field))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  jd,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":28,"per_chunk":tuple(pv),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jo,"packed_bytes":jo,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":ff,"rep_bits":
  gX,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":jo,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,tK,files),
  "trailer_hex":((0,),tuple(field)),"magic":(magic.decode(),),"namesize":
  len(mA),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  mA),tK),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
fD=b"KenSilverman"
def qx(value):
 return int(value).to_bytes(4,"little")
def rh(seq,pn="primary",sp="primary",container_mode=
 "primary",data_mode="wlit",mr=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=h3(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,od(v))if v else 0
 size=mr
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pn=="short":
  member_name="X.DAT"
 elif pn=="lower":
  member_name="identifi.dat"
 elif pn=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFI.DAT"
 mA=member_name[:12];tK=12-len(mA)
 signature=b"kensilverman"if sp=="lower_sig"else fD;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=16;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pv=[]
 l8=[];ff=0;gX=0;mg=0;decoded=[];ok=True
 r3=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pQ=(data_bits+7)//8;data_bytes=dict_bytes+pQ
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
  l8.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  ff+=data_bits;gX+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  pv.append((ei,m,"grp",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mg+=charge
   elements.append((len(elements)+1,ei,"literal",r3+t+1,1,(x,index[
    x]),charge,mg))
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
  r3+=m
 jo=sum(r["stored"]for r in l8);ko=0
 total_bytes=archive_block_bytes+jo+files*header_block
 split={"signature":96,"numfiles":32,"name_field":8*len(mA)*files
  ,"nul_padding":8*tK*files,"size":32*files,"extra_entry":0,
  "data_bits":ff,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":gX}
 total=sum(split.values());jd=ff
 ig=("signature","numfiles");mq=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=jd
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in ig)
  for k in ig:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in mq)
  for k in mq:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-jd
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=l8[0];archive_blocks=files+1
 field=mA.encode()+bytes(tK);assert len(field)==12
 if layout=="dir_after":
  offsets=[];pos=16
  for r in l8:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=16;offsets=[];pos=16+files*header_block
  for r in l8:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 gW=(signature+qx(files));assert len(gW)==16
 kj=(field+qx(first["stored"]));assert len(kj)==header_block
 header_bytes=gW+kj
 header_vals=(signature.decode(),files,dir_offset,mA,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  mA),tK,12,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(qx(files)),tuple(qx(
  dir_offset)),tuple(field),tuple(qx(first["stored"])),tuple(
  qx(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  jd,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":32,"per_chunk":tuple(pv),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jo,"packed_bytes":jo,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":ff,"rep_bits":
  gX,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":jo,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,tK,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(mA),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  mA),tK),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
fF=b"DHF"
def qy(value):
 return int(value).to_bytes(4,"little")
def rk(seq,pn="primary",sp="primary",container_mode=
 "primary",data_mode="wlit",mr=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=h3(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,od(v))if v else 0
 size=mr
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pn=="short":
  member_name="X.DAT"
 elif pn=="lower":
  member_name="identifiers.d"
 elif pn=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFIERS.D"
 mA=member_name[:13];tK=13-len(mA)
 signature=b"dhf"if sp=="lower_sig"else fF;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=17;archive_block_bytes=7;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pv=[]
 l8=[];ff=0;gX=0;mg=0;decoded=[];ok=True
 r3=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pQ=(data_bits+7)//8;data_bytes=dict_bytes+pQ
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
  l8.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  ff+=data_bits;gX+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  pv.append((ei,m,"hog",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mg+=charge
   elements.append((len(elements)+1,ei,"literal",r3+t+1,1,(x,index[
    x]),charge,mg))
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
  r3+=m
 jo=sum(r["stored"]for r in l8);ko=0
 total_bytes=archive_block_bytes+jo+files*header_block
 split={"signature":24,"numfiles":32,"name_field":8*len(mA)*files
  ,"nul_padding":8*tK*files,"size":32*files,"extra_entry":0,
  "data_bits":ff,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":gX}
 total=sum(split.values());jd=ff
 ig=("signature","numfiles");mq=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=jd
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in ig)
  for k in ig:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in mq)
  for k in mq:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-jd
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=l8[0];archive_blocks=files+1
 field=mA.encode()+bytes(tK);assert len(field)==13
 if layout=="dir_after":
  offsets=[];pos=7
  for r in l8:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=7;offsets=[];pos=7+files*header_block
  for r in l8:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 gW=(signature+qy(files));assert len(gW)==7
 kj=(field+qy(first["stored"]));assert len(kj)==header_block
 header_bytes=gW+kj
 header_vals=(signature.decode(),files,dir_offset,mA,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  mA),tK,13,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(qy(files)),tuple(qy(
  dir_offset)),tuple(field),tuple(qy(first["stored"])),tuple(
  qy(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  jd,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":24,"per_chunk":tuple(pv),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jo,"packed_bytes":jo,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":ff,"rep_bits":
  gX,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":jo,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,tK,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(mA),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  mA),tK),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
jA=b"(This file must be converted with BinHex 4.0)"
gB=("!\"#$%&'()*+,-012345689@ABCDEFGHIJKLMN"
 "PQRSTUVXYZ[`abcdefhijklmpqr")
assert len(gB)==64
assert len(jA)==45
def lH(data):
 crc=0
 for byte in data:
  crc^=byte<<8
  for _ in range(8):
   crc=((crc<<1)^0x1021)&0xFFFF if crc&0x8000 else(crc<<1)&0xFFFF
 return crc
def eV(data):
 out=bytearray();escaped=0
 for byte in data:
  out.append(byte)
  if byte==0x90:
   out.append(0);escaped+=1
 return bytes(out),escaped
def hS(data):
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
def lI(data,sk):
 out=bytearray();i=0
 while i<len(data):
  byte=data[i]
  if byte==0x90:
   if i+1>=len(data):
    return None
   nxt=data[i+1]
   if nxt==0:
    out.append(0x90);i+=2
   elif sk and out:
    out.extend([out[-1]]*nxt);i+=2
   else:
    return None
  else:
   out.append(byte);i+=1
 return bytes(out)
def rl(seq,jT="primary",line_mode="lf",wrap=64,pn=
 "primary",pW="primary",ht="empty",sj="escape",
 container_mode="primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=h3(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,od(v))if v else 0
 if pn=="short":
  member_name="X.DAT"
 elif pn=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 pV="BINA"if pW=="bina_muse"else"TEXT"
 s3="MUSE"if pW=="bina_muse"else"????";dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pQ=(data_bits+7)//8;data_bytes=dict_bytes+pQ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pQ*8-data_bits)).to_bytes(pQ,"big")if pQ else b""
  else:
   sym=bytes(pQ)
  payload=dictionary+sym;byte_pad=pQ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 sd=payload if ht=="copy"else b"";name_bytes=member_name.encode()
 mP=(bytes([len(name_bytes)])+name_bytes+bytes([0])+pV.
  encode()+s3.encode()+(0).to_bytes(2,"big")+data_bytes.to_bytes(4,
  "big")+len(sd).to_bytes(4,"big"))
 mL=lH(mP);qZ=lH(payload)
 jh=lH(sd);header=mP+mL.to_bytes(2,"big")
 assert len(header)==22+len(name_bytes)
 if container_mode=="no_header":
  binary=(payload+qZ.to_bytes(2,"big")+sd+jh.
   to_bytes(2,"big"))
 elif container_mode=="no_crcs":
  binary=mP+payload+sd
 else:
  binary=(header+payload+qZ.to_bytes(2,"big")+sd+jh
   .to_bytes(2,"big"))
 it=len(binary)
 if sj=="run":
  rle,escaped=hS(binary)
 else:
  rle,escaped=eV(binary)
 pG=len(rle);encoded_chars=(8*pG+5)//6
 rZ=encoded_chars*6-8*pG
 acc=int.from_bytes(rle,"big")<<rZ if pG else 0;chars=[]
 for pos in range(encoded_chars):
  shift=6*(encoded_chars-1-pos);chars.append(gB[(acc>>shift)&63])
 td="".join(chars).encode();assert len(td)==encoded_chars
 width=wrap if wrap else max(1,encoded_chars)
 lines=[td[i:i+width]for i in range(0,encoded_chars,width)]or[b""]
 mX=len(lines)if encoded_chars else 0
 if not encoded_chars:
  lines=[]
 eol=b"\r\n"if line_mode=="crlf"else b"\n";banner=jA
 if jT in("no_banner","banner_excluded"):
  jU=b"";jS=0;f9=0
 elif jT=="banner_no_lf":
  jU=banner;jS=8*len(banner);f9=0
 else:
  jU=banner+eol;jS=8*len(banner);f9=8*len(eol)
 if jT=="colons_lfs_excluded":
  text=banner+td
  split={"banner":jS,"banner_lf":0,"opening_colon":0,
   "encoded_chars":8*encoded_chars,"line_lfs":0,"closing_colon":0,
   "final_lf":0}
 else:
  body=eol.join(lines)
  if lines:
   body+=eol
  text=(jU+b":"+body+b":"+eol)
  split={"banner":jS,"banner_lf":f9,"opening_colon":
   8,"encoded_chars":8*encoded_chars,"line_lfs":8*len(eol)*mX,
   "closing_colon":8,"final_lf":8*len(eol)}
 total=sum(split.values());assert total==8*len(text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split};split["encoded_chars"]=0
 jd=data_bits;kF=total-jd;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if jT not in("no_banner","banner_excluded",
   "colons_lfs_excluded"):
   if jT=="banner_no_lf":
    assert raw.startswith(banner);raw=raw[len(banner):]
   else:
    assert raw.startswith(banner+eol);raw=raw[len(banner)+len(eol):]
  elif jT=="colons_lfs_excluded":
   assert raw.startswith(banner);raw=raw[len(banner):]
  if jT!="colons_lfs_excluded":
   assert raw.startswith(b":");assert raw.endswith(b":"+eol);raw=raw[1:-1-len(eol)]
   raw=raw.replace(eol,b"")
  if raw!=td:
   ok=False
  rev={c:i for i,c in enumerate(gB)};value=0
  for byte in raw:
   value=(value<<6)|rev[chr(byte)]
  if rZ and value&((1<<rZ)-1):
   ok=False
  si=(value>>rZ).to_bytes(pG,"big")if pG else b""
  if si!=rle:
   ok=False
  j4=lI(si,sj=="run")
  if j4!=binary:
   ok=False
  if container_mode=="no_header":
   fork=j4[:data_bytes]if j4 else b""
   rest=j4[data_bytes:]if j4 else b""
   if len(rest)!=4+len(sd):
    ok=False
   elif int.from_bytes(rest[:2],"big")!=qZ:
    ok=False
   elif rest[2:2+len(sd)]!=sd:
    ok=False
   elif int.from_bytes(rest[2+len(sd):],"big")!=jh:
    ok=False
  elif container_mode=="no_crcs":
   fork=j4[len(mP):len(mP)+data_bytes]if j4 else b""
   if j4[:len(mP)]!=mP:
    ok=False
  else:
   if j4[:len(header)]!=header:
    ok=False
   fork=j4[len(header):len(header)+data_bytes]if j4 else b""
   tail=j4[len(header)+data_bytes:]if j4 else b""
   if len(tail)!=4+len(sd):
    ok=False
   elif int.from_bytes(tail[:2],"big")!=qZ:
    ok=False
   elif tail[2:2+len(sd)]!=sd:
    ok=False
   elif int.from_bytes(tail[2+len(sd):],"big")!=jh:
    ok=False
   if lH(mP)!=mL:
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
    packed=int.from_bytes(sym,"big");gs=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gs-wlit*(t+1)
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
 elements=[];element_bases=[];mg=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mg+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mg))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kF/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kF\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pv=((0,n,"hqx",data_mode,n,8*len(header),8*data_bytes,byte_pad,
  data_bytes),)
 header_vals=(jA.decode(),member_name,0,pV,s3,0,
  data_bytes,len(sd),mL,qZ,jh,it,
  pG,escaped,encoded_chars,mX,rZ,len(text),wrap,
  data_mode,len(header),byte_pad)
 header_hex=(tuple(name_bytes),tuple(pV.encode()),tuple(s3.
  encode()),tuple(mL.to_bytes(2,"big")),tuple(qZ.to_bytes(2
  ,"big")),tuple(jh.to_bytes(2,"big")))
 fields=(("banner",45),("header",len(header)),("data_fork",data_bytes),(
  "resource_fork",len(sd)),("encoded_chars",encoded_chars),("lines"
  ,mX))
 return{"total":total,"header":kF,"preamble":kF,
  "payload":jd,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":0,"window":wrap,"per_chunk":pv,
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*pG,"packed_bytes":pG,"metadata":{"bytes":
  len(text),"pack":1,"unpack":2,"files":1,"name_bytes":len(member_name)},
  "lit_bits":data_bits,"rep_bits":byte_pad,"exp_bits":8*escaped,
  "uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,"archive_blocks":2,
  "fixed":kF,"covering_counts":Counter(seq),"covered_counts":
  Counter(),"distinct":distinct,"check":it,"check_hex":tuple(
  name_bytes),"data_bytes":data_bytes,"data_padded_bytes":data_bytes,
  "total_bytes":total//8 if container_mode!="data_only"else data_bytes,
  "trailer":0,"subtotal_bytes":it,"archive_pad_bytes":rZ,
  "archive_block":2,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(mL,qZ,
  jh,escaped),"trailer_hex":(tuple(mL.to_bytes(2,"big")
  ),tuple(name_bytes)),"magic":(jA.decode(),),"namesize":len(
  member_name),"mode":0,"header_name_padded":len(header),"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(member_name),0),
  "fields":fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,
  "consumed":total if ok else 0,"trailing":0,"header_block":len(header),
  "main_block":len(header),"file_block":len(header),"crc32":0,
  "archive_block_bytes":41,"dir_offset":len(header),"dir_length":
  mX,"offsets":(len(header),),"header_bytes":header,"hqx_text":
  text,"hqx_binary":binary,"hqx_rle":rle,"hqx_encoded":td}
def dG(data,p8):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];spaces=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    spaces+=1;out.append(96 if p8=="backtick"else 32)
   else:
    out.append(32+group)
 return bytes(out),pad,spaces
def dF(chars,p8):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if byte==32 or byte==96:
    group=0;want=96 if p8=="backtick"else 32
    if byte!=want:
     return None
   else:
    group=byte-32
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def sD(seq,pw="644",pn="primary",line_mode="lf",
 p8="space",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=h3(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,od(v))if v else 0
 if pn=="short":
  member_name="X.DAT"
 elif pn=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=pw;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pQ=(data_bits+7)//8;data_bytes=dict_bytes+pQ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pQ*8-data_bits)).to_bytes(pQ,"big")if pQ else b""
  else:
   sym=bytes(pQ)
  payload=dictionary+sym;byte_pad=pQ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
 kH=f"begin {perm} {member_name}";kG=kH.encode()+eol
 p7=b"`"if p8=="backtick"else b" ";zero_line=p7+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 nm=len(chunks);g0=[];oL=0;space_count=0;mj=[]
 for chunk in chunks:
  enc,pad,spaces=dG(chunk,p8);oL+=pad
  space_count+=spaces;g0.append(enc)
  if container_mode=="length_excluded":
   mj.append(enc)
  else:
   mj.append(bytes([32+len(chunk)])+enc)
 td=b"".join(g0);encoded_chars=len(td)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 rP=container_mode in("no_header_end","header_end_excluded")
 mH=b""if rP else kG;mI=b""if rP else end_line
 body=b"".join(line+eol for line in mj)
 text=mH+body+zero_line+mI
 split={"header":0 if rP else 8*len(kH),"header_lf":0 if
  rP else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*nm,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*nm,"zero_line":8*len(zero_line),
  "end_line":0 if rP else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jd=data_bits;kF=total-jd;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rP:
   if not raw.startswith(kG):
    ok=False
   raw=raw[len(kG):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  jc=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=p7:
    length=raw[0]-32;tc=4*((length+2)//3)
    l6=dF(raw[1:1+tc],p8)
    if l6 is None or length<1:
     ok=False
     break
    parts.append(l6[:length]);raw=raw[1+tc:]
   if raw!=p7:
    ok=False
   jc=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=p7:
    ok=False;fe=lines
   else:
    fe=lines[:-1]
   if len(fe)!=nm:
    ok=False
   parts=[]
   for line in fe:
    if container_mode=="length_excluded":
     l6=dF(line,p8)
     if l6 is None:
      ok=False;l6=b""
     parts.append(l6)
    else:
     if not line:
      ok=False
      continue
     length=line[0]-32
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     l6=dF(line[1:],p8)
     if l6 is None:
      ok=False;l6=b""
     parts.append(l6[:length])
   jc=b"".join(parts)
   if container_mode=="length_excluded":
    jc=jc[:data_bytes]
  if jc!=payload:
   ok=False
  fork=jc
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gs=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gs-wlit*(t+1)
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
 elements=[];element_bases=[];mg=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mg+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mg))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kF/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kF\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pv=((0,n,"uue",data_mode,n,8*len(kG),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kH,member_name,int(perm),p8,chunk_size,
  data_bytes,nm,len(kG),encoded_chars,oL,byte_pad
  ,len(text),nm,nm,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(kG),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(kH.encode()),tuple(p7),tuple(b"end"))
 fields=(("header",len(kG)),("data_bytes",data_bytes),("chunks",
  nm),("encoded_chars",encoded_chars),("length_chars",nm)
  ,("text_bytes",len(text)))
 return{"total":total,"header":kF,"preamble":kF,
  "payload":jd,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":pv,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oL,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kF,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oL,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oL,"archive_pad_bytes":oL,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nm,encoded_chars,oL,
  space_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode()
  )),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(kG),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kG),"main_block":len
  (kG),"file_block":len(kG),"crc32":0,
  "archive_block_bytes":len(kG)+len(zero_line)+len(end_line),
  "dir_offset":len(kG),"dir_length":nm,"offsets":(len(
  kG),),"header_bytes":kG,"uue_text":text,"uue_data":
  payload,"uue_encoded":td}
hG=(b"+-0123456789ABCDEFGHIJKLMNOPQR"
 b"STUVWXYZabcdefghijklmnopqrstuv"b"wxyz")
def dI(data,alphabet_mode):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];lm=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    lm+=1
   if alphabet_mode=="uue":
    out.append(32+group)
   else:
    out.append(hG[group])
 return bytes(out),pad,lm
def dH(chars,alphabet_mode):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if alphabet_mode=="uue":
    group=byte-32
   elif byte in hG:
    group=hG.index(byte)
   else:
    return None
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def sG(seq,pw="644",pn="primary",line_mode="lf",
 alphabet_mode="xxe",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=h3(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,od(v))if v else 0
 if pn=="short":
  member_name="X.DAT"
 elif pn=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=pw;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pQ=(data_bits+7)//8;data_bytes=dict_bytes+pQ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pQ*8-data_bits)).to_bytes(pQ,"big")if pQ else b""
  else:
   sym=bytes(pQ)
  payload=dictionary+sym;byte_pad=pQ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
 kH=f"begin {perm} {member_name}";kG=kH.encode()+eol
 p7=b" "if alphabet_mode=="uue"else b"+";zero_line=p7+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 nm=len(chunks);g0=[];oL=0;zero_count=0;mj=[]
 for chunk in chunks:
  enc,pad,zeros=dI(chunk,alphabet_mode);oL+=pad
  zero_count+=zeros;g0.append(enc)
  if container_mode=="length_excluded":
   mj.append(enc)
  else:
   if alphabet_mode=="uue":
    kL=bytes([32+len(chunk)])
   else:
    kL=hG[len(chunk):len(chunk)+1]
   mj.append(kL+enc)
 td=b"".join(g0);encoded_chars=len(td)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 rP=container_mode in("no_header_end","header_end_excluded")
 mH=b""if rP else kG;mI=b""if rP else end_line
 body=b"".join(line+eol for line in mj)
 text=mH+body+zero_line+mI
 split={"header":0 if rP else 8*len(kH),"header_lf":0 if
  rP else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*nm,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*nm,"zero_line":8*len(zero_line),
  "end_line":0 if rP else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jd=data_bits;kF=total-jd;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rP:
   if not raw.startswith(kG):
    ok=False
   raw=raw[len(kG):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  jc=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=p7:
    if alphabet_mode=="uue":
     length=raw[0]-32
    elif raw[0]in hG:
     length=hG.index(raw[0])
    else:
     length= -1
    tc=4*((length+2)//3)
    l6=dH(raw[1:1+tc],alphabet_mode)
    if l6 is None or length<1:
     ok=False
     break
    parts.append(l6[:length]);raw=raw[1+tc:]
   if raw!=p7:
    ok=False
   jc=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=p7:
    ok=False;fe=lines
   else:
    fe=lines[:-1]
   if len(fe)!=nm:
    ok=False
   parts=[]
   for line in fe:
    if container_mode=="length_excluded":
     l6=dH(line,alphabet_mode)
     if l6 is None:
      ok=False;l6=b""
     parts.append(l6)
    else:
     if not line:
      ok=False
      continue
     if alphabet_mode=="uue":
      length=line[0]-32
     elif line[0]in hG:
      length=hG.index(line[0])
     else:
      length= -1
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     l6=dH(line[1:],alphabet_mode)
     if l6 is None:
      ok=False;l6=b""
     parts.append(l6[:length])
   jc=b"".join(parts)
   if container_mode=="length_excluded":
    jc=jc[:data_bytes]
  if jc!=payload:
   ok=False
  fork=jc
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gs=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gs-wlit*(t+1)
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
 elements=[];element_bases=[];mg=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mg+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mg))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kF/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kF\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pv=((0,n,"xxe",data_mode,n,8*len(kG),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kH,member_name,int(perm),alphabet_mode,chunk_size,
  data_bytes,nm,len(kG),encoded_chars,oL,byte_pad
  ,len(text),nm,nm,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(kG),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(kH.encode()),tuple(p7),tuple(b"end"))
 fields=(("header",len(kG)),("data_bytes",data_bytes),("chunks",
  nm),("encoded_chars",encoded_chars),("length_chars",nm)
  ,("text_bytes",len(text)))
 return{"total":total,"header":kF,"preamble":kF,
  "payload":jd,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":pv,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oL,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kF,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oL,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oL,"archive_pad_bytes":oL,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nm,encoded_chars,oL,
  zero_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode())
  ),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(kG),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kG),"main_block":len
  (kG),"file_block":len(kG),"crc32":0,
  "archive_block_bytes":len(kG)+len(zero_line)+len(end_line),
  "dir_offset":len(kG),"dir_length":nm,"offsets":(len(
  kG),),"header_bytes":kG,"xxe_text":text,"xxe_data":
  payload,"xxe_encoded":td,"xxe_alphabet":hG}
def ie(payload,line_size,km,container_mode):
 qV={0,10,13,61}
 if km=="tab":
  qV=qV|{9}
 emitted=bytearray();pY=0;th=0;line_start_escapes=0
 for byte in payload:
  c=(byte+42)%256;qJ=len(emitted)%line_size==0
  mY=(qJ and c in(32,46)and km!="no_line_start")
  if container_mode=="escapes_excluded":
   emitted.append(c);pY+=1
  elif c in qV or mY:
   emitted.append(61);emitted.append((c+64)%256);th+=1
   if mY and c not in qV:
    line_start_escapes+=1
  else:
   emitted.append(c);pY+=1
 return(bytes(emitted),pY,th,line_start_escapes)
def cD(emitted,container_mode):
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
def p5(seq,line_size=128,pn="primary",line_mode="crlf",
 km="primary",header_mode="primary",container_mode="primary",
 data_mode="wlit"):
 import binascii;seq=list(seq);n=len(seq);distinct=h3(set(seq))
 v=len(distinct);index={x:i for i,x in enumerate(distinct)}
 wlit=max(1,od(v))if v else 0
 if pn=="short":
  member_name="X.DAT"
 elif pn=="lower":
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
  pQ=(data_bits+7)//8;data_bytes=dict_bytes+pQ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pQ*8-data_bits)).to_bytes(pQ,"big")if pQ else b""
  else:
   sym=bytes(pQ)
  payload=dictionary+sym;byte_pad=pQ*8-data_bits
 else:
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
  kH=(f"=ybegin part=1 total=1 "f"line={line_size} size={
   data_bytes} "f"name={member_name}")
 else:
  kH=(f"=ybegin line={line_size} "f"size={data_bytes} "f"name={
   member_name}")
 kA=(f"=yend size={data_bytes} "f"crc32={crc32:08x}")
 if header_mode=="pcrc32":
  kA+=f" pcrc32={crc32:08x}"
 kG=kH.encode()+eol;kz=kA.encode()+eol
 emitted,pY,th,line_start_escapes=ie(payload,
  line_size,km,container_mode)
 lines=[emitted[i:i+line_size]for i in range(0,len(emitted),line_size)]
 pp=len(lines)
 rP=container_mode in("no_header_footer","header_footer_excluded")
 mH=b""if rP else kG
 mI=b""if rP else kz;body=b"".join(line+eol for line in lines)
 text=mH+body+mI
 split={"header":0 if rP else 8*len(kH),"header_crlf":0 if
  rP else 8*len(eol),"unescaped_bytes":8*pY,
  "escape_introducers":8*(th-line_start_escapes),"escaped_bytes":8*(
  th-line_start_escapes),"line_start_escapes":16*line_start_escapes,
  "encoded_line_crlfs":8*len(eol)*pp,"footer":0 if rP else 8
  *len(kA),"footer_crlf":0 if rP else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jd=data_bits;kF=total-jd;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rP:
   if not raw.startswith(kG):
    ok=False
   if f"size={data_bytes}"not in kH:
    ok=False
   raw=raw[len(kG):]
   if not raw.endswith(kz):
    ok=False
   if f"crc32={crc32:08x}"not in kA:
    ok=False
   raw=raw[:len(raw)-len(kz)]if kz else raw
  if container_mode=="escapes_excluded":
   parts=[];pos=0;pD=len(emitted)
   while pD>0:
    take=min(line_size,pD);parts.append(raw[pos:pos+take]);pos+=take
    if raw[pos:pos+len(eol)]!=eol:
     ok=False
    pos+=len(eol);pD-=take
   if pos!=len(raw):
    ok=False
   iM=b"".join(parts)
  elif not eol:
   iM=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pp:
    ok=False
   iM=b"".join(rows)
  if iM!=emitted:
   ok=False
  jc=cD(iM,container_mode)
  if jc is None:
   ok=False;jc=b""
  if jc!=payload:
   ok=False
  if binascii.crc32(jc)&0xFFFFFFFF!=crc32:
   ok=False
  fork=jc
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gs=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gs-wlit*(t+1)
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
 elements=[];element_bases=[];mg=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mg+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mg))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kF/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kF\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pv=((0,n,"yenc",data_mode,n,8*len(kG),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kH,member_name,line_size,km,line_size,
  data_bytes,pp,len(kG),len(emitted),th,byte_pad,len
  (text),pY,pp,len(emitted),len(kz),len(
  kz),len(text),line_size,data_mode,len(kG),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"=ybegin"),tuple(str(
  line_size).encode()),tuple(kH.encode()),tuple(kA.
  encode()),tuple(b"=yend"))
 fields=(("header",len(kG)),("data_bytes",data_bytes),("lines",
  pp),("emitted_bytes",len(emitted)),("escape_count",th),(
  "text_bytes",len(text)))
 return{"total":total,"header":kF,"preamble":kF,
  "payload":jd,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pv,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*th,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,
  "archive_blocks":2,"fixed":kF,"covering_counts":Counter(seq),
  "covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+th,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+th,"archive_pad_bytes":th,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pp,len(emitted),th,
  line_start_escapes),"trailer_hex":(tuple(kz),tuple(member_name
  .encode())),"magic":("=ybegin",),"namesize":len(member_name),"mode":
  line_size,"header_name_padded":len(kG),"trailer_padded":0,
  "member_name":member_name,"end_magic":(0,len(member_name),0),"fields":
  fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":
  total if ok else 0,"trailing":0,"header_block":len(kG),
  "main_block":len(kG),"file_block":len(kG),"crc32":
  crc32,"archive_block_bytes":len(kG)+len(kz),
  "dir_offset":len(kG),"dir_length":pp,"offsets":(len(
  kG),),"header_bytes":kG,"yenc_text":text,"yenc_data":
  payload,"yenc_emitted":emitted,"yenc_crc32":crc32}
qi=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789+/")
qj=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789-_")
def fP(payload,alphabet_mode,jb,container_mode):
 alphabet=qj if alphabet_mode=="urlsafe"else qi;chars=[]
 for i in range(0,len(payload),3):
  group=payload[i:i+3];value=int.from_bytes(group.ljust(3,b"\x00"),"big")
  take=len(group)+1
  for shift in(18,12,6,0)[:take]:
   chars.append(alphabet[(value>>shift)&63])
 mh=len(chars);nr=(-mh)%4
 if jb=="none"or container_mode=="padding_excluded":
  pr=0
 else:
  pr=nr
 td=("".join(chars)+"="*pr).encode()
 return td,mh,pr
def b1(td,alphabet_mode):
 alphabet=qj if alphabet_mode=="urlsafe"else qi
 try:
  text=td.decode("ascii")
 except Exception:
  return None
 sr=text.rstrip("=");pr=len(text)-len(sr)
 if pr>2 or"="in sr:
  return None
 if pr and len(text)%4:
  return None
 if len(sr)%4==1:
  return None
 if any(c not in alphabet for c in sr):
  return None
 padded=sr+"="*((-len(sr))%4);out=bytearray()
 for i in range(0,len(padded),4):
  group=padded[i:i+4];value=0
  for c in group:
   value=(value<<6)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(3,"big");take=3-group.count("=");out+=raw[:take]
 return bytes(out)
def j0(seq,line_size=64,alphabet_mode="primary",jb=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=h3(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,od(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pQ=(data_bits+7)//8;data_bytes=dict_bytes+pQ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pQ*8-data_bits)).to_bytes(pQ,"big")if pQ else b""
  else:
   sym=bytes(pQ)
  payload=dictionary+sym;byte_pad=pQ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kH=(f"-----begin {member_name}-----")
  kA=(f"-----end {member_name}-----")
 else:
  kH=(f"-----BEGIN {member_name}-----")
  kA=(f"-----END {member_name}-----")
 kG=kH.encode()+eol;kz=kA.encode()+eol
 td,mh,pr=fP(payload,alphabet_mode,
  jb,container_mode)
 if line_size:
  lines=[td[i:i+line_size]for i in range(0,len(td),line_size)]
 else:
  lines=[td]if td else[]
 pp=len(lines)
 rP=container_mode in("no_header_footer","header_footer_excluded")
 mH=b""if rP else kG
 mI=b""if rP else kz;body=b"".join(line+eol for line in lines)
 text=mH+body+mI
 split={"header":0 if rP else 8*len(kH),"header_crlf":0 if
  rP else 8*len(eol),"encoded_data_chars":8*mh,
  "padding_chars":8*pr,"encoded_line_crlfs":8*len(eol)*pp,
  "footer":0 if rP else 8*len(kA),"footer_crlf":0 if
  rP else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jd=data_bits;kF=total-jd;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rP:
   if not raw.startswith(kG):
    ok=False
   raw=raw[len(kG):]
   if not raw.endswith(kz):
    ok=False
   raw=raw[:len(raw)-len(kz)]if kz else raw
  if not eol:
   iN=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pp:
    ok=False
   iN=b"".join(rows)
  if iN!=td:
   ok=False
  jc=b1(iN,alphabet_mode)
  if jc is None:
   ok=False;jc=b""
  if jc!=payload:
   ok=False
  if len(jc)!=data_bytes:
   ok=False
  fork=jc
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gs=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gs-wlit*(t+1)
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
 elements=[];element_bases=[];mg=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mg+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mg))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kF/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kF\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pv=((0,n,"base64",data_mode,n,8*len(kG),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kH,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pp,len(kG),len(td),pr,byte_pad,
  len(text),mh,pp,len(td),len(kz),len(
  kz),len(text),line_size,data_mode,len(kG),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kH.encode()),tuple(kA.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kG)),("data_bytes",data_bytes),("lines",
  pp),("encoded_chars",len(td)),("padding_count",pr),(
  "text_bytes",len(text)))
 return{"total":total,"header":kF,"preamble":kF,
  "payload":jd,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pv,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pr,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kF,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pr,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pr,"archive_pad_bytes":pr,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pp,len(td),pr,mh)
  ,"trailer_hex":(tuple(kz),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kG),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kG),"main_block":len
  (kG),"file_block":len(kG),"archive_block_bytes":len(
  kG)+len(kz),"dir_offset":len(kG),
  "dir_length":pp,"offsets":(len(kG),),"header_bytes":
  kG,"base64_text":text,"base64_data":payload,"base64_encoded":
  td}
qg=("ABCDEFGHIJKLMNOPQRSTUVWXYZ234567")
qe=("0123456789ABCDEFGHIJKLMNOPQRSTUV")
nV={0:0,1:2,2:4,3:5,4:7,5:8}
qf={0:0,2:6,4:4,5:3,7:1}
def fL(payload,alphabet_mode,jb,container_mode):
 alphabet=qe if alphabet_mode=="hex"else qg;chars=[]
 for i in range(0,len(payload),5):
  group=payload[i:i+5];value=int.from_bytes(group.ljust(5,b"\x00"),"big")
  take=nV[len(group)]
  for shift in(35,30,25,20,15,10,5,0)[:take]:
   chars.append(alphabet[(value>>shift)&31])
 mh=len(chars);nr=(-mh)%8
 if jb=="none"or container_mode=="padding_excluded":
  pr=0
 else:
  pr=nr
 td=("".join(chars)+"="*pr).encode()
 return td,mh,pr
def bX(td,alphabet_mode):
 alphabet=qe if alphabet_mode=="hex"else qg
 try:
  text=td.decode("ascii").upper()
 except Exception:
  return None
 sr=text.rstrip("=");pr=len(text)-len(sr)
 if"="in sr:
  return None
 rem=len(sr)%8
 if rem not in qf:
  return None
 if pr and(len(text)%8 or pr!=qf[rem]):
  return None
 if any(c not in alphabet for c in sr):
  return None
 padded=sr+"="*((-len(sr))%8);out=bytearray()
 for i in range(0,len(padded),8):
  group=padded[i:i+8];value=0
  for c in group:
   value=(value<<5)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(5,"big");take=(8-group.count("="))*5//8;out+=raw[:take]
 return bytes(out)
def jW(seq,line_size=64,alphabet_mode="primary",jb=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=h3(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,od(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pQ=(data_bits+7)//8;data_bytes=dict_bytes+pQ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pQ*8-data_bits)).to_bytes(pQ,"big")if pQ else b""
  else:
   sym=bytes(pQ)
  payload=dictionary+sym;byte_pad=pQ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kH=(f"-----begin {member_name}-----")
  kA=(f"-----end {member_name}-----")
 else:
  kH=(f"-----BEGIN {member_name}-----")
  kA=(f"-----END {member_name}-----")
 kG=kH.encode()+eol;kz=kA.encode()+eol
 td,mh,pr=fL(payload,alphabet_mode,
  jb,container_mode)
 if label_mode=="lower_encoded":
  td=td.lower()
 if line_size:
  lines=[td[i:i+line_size]for i in range(0,len(td),line_size)]
 else:
  lines=[td]if td else[]
 pp=len(lines)
 rP=container_mode in("no_header_footer","header_footer_excluded")
 mH=b""if rP else kG
 mI=b""if rP else kz;body=b"".join(line+eol for line in lines)
 text=mH+body+mI
 split={"header":0 if rP else 8*len(kH),"header_crlf":0 if
  rP else 8*len(eol),"encoded_data_chars":8*mh,
  "padding_chars":8*pr,"encoded_line_crlfs":8*len(eol)*pp,
  "footer":0 if rP else 8*len(kA),"footer_crlf":0 if
  rP else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jd=data_bits;kF=total-jd;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rP:
   if not raw.startswith(kG):
    ok=False
   raw=raw[len(kG):]
   if not raw.endswith(kz):
    ok=False
   raw=raw[:len(raw)-len(kz)]if kz else raw
  if not eol:
   iN=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pp:
    ok=False
   iN=b"".join(rows)
  if iN!=td:
   ok=False
  jc=bX(iN,alphabet_mode)
  if jc is None:
   ok=False;jc=b""
  if jc!=payload:
   ok=False
  if len(jc)!=data_bytes:
   ok=False
  fork=jc
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gs=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gs-wlit*(t+1)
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
 elements=[];element_bases=[];mg=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mg+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mg))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kF/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kF\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pv=((0,n,"base32",data_mode,n,8*len(kG),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kH,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pp,len(kG),len(td),pr,byte_pad,
  len(text),mh,pp,len(td),len(kz),len(
  kz),len(text),line_size,data_mode,len(kG),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kH.encode()),tuple(kA.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kG)),("data_bytes",data_bytes),("lines",
  pp),("encoded_chars",len(td)),("padding_count",pr),(
  "text_bytes",len(text)))
 return{"total":total,"header":kF,"preamble":kF,
  "payload":jd,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pv,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pr,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kF,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pr,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pr,"archive_pad_bytes":pr,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pp,len(td),pr,mh)
  ,"trailer_hex":(tuple(kz),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kG),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kG),"main_block":len
  (kG),"file_block":len(kG),"archive_block_bytes":len(
  kG)+len(kz),"dir_offset":len(kG),
  "dir_length":pp,"offsets":(len(kG),),"header_bytes":
  kG,"base32_text":text,"base32_data":payload,"base32_encoded":
  td}
_B16="0123456789ABCDEF"
lr="0123456789abcdef"
def fK(payload,alphabet_mode,jb,container_mode):
 pairs=[_B16[b>>4]+_B16[b&15]for b in payload]
 if alphabet_mode=="lower":
  td="".join(p.lower()for p in pairs)
 elif alphabet_mode=="space":
  td=" ".join(pairs)
 elif alphabet_mode=="colon":
  td=":".join(pairs)
 elif alphabet_mode=="0x":
  td="".join("0x"+p for p in pairs)
 else:
  td="".join(pairs)
 raw=td.encode()
 return raw,len(raw),0
def bW(td,alphabet_mode):
 try:
  text=td.decode("ascii")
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
 alphabet=lr if alphabet_mode=="lower"else _B16
 if len(text)%2:
  return None
 if any(c not in alphabet for c in text):
  return None
 return bytes(int(text[i:i+2],16)for i in range(0,len(text),2))
def jV(seq,line_size=64,alphabet_mode="primary",jb=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=h3(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,od(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pQ=(data_bits+7)//8;data_bytes=dict_bytes+pQ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pQ*8-data_bits)).to_bytes(pQ,"big")if pQ else b""
  else:
   sym=bytes(pQ)
  payload=dictionary+sym;byte_pad=pQ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kH=(f"-----begin {member_name}-----")
  kA=(f"-----end {member_name}-----")
 else:
  kH=(f"-----BEGIN {member_name}-----")
  kA=(f"-----END {member_name}-----")
 kG=kH.encode()+eol;kz=kA.encode()+eol
 td,mh,pr=fK(payload,alphabet_mode,
  jb,container_mode)
 if line_size:
  lines=[td[i:i+line_size]for i in range(0,len(td),line_size)]
 else:
  lines=[td]if td else[]
 pp=len(lines)
 rP=container_mode in("no_header_footer","header_footer_excluded")
 mH=b""if rP else kG
 mI=b""if rP else kz;body=b"".join(line+eol for line in lines)
 text=mH+body+mI
 split={"header":0 if rP else 8*len(kH),"header_crlf":0 if
  rP else 8*len(eol),"encoded_data_chars":8*mh,
  "padding_chars":8*pr,"encoded_line_crlfs":8*len(eol)*pp,
  "footer":0 if rP else 8*len(kA),"footer_crlf":0 if
  rP else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jd=data_bits;kF=total-jd;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rP:
   if not raw.startswith(kG):
    ok=False
   raw=raw[len(kG):]
   if not raw.endswith(kz):
    ok=False
   raw=raw[:len(raw)-len(kz)]if kz else raw
  if not eol:
   iN=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pp:
    ok=False
   iN=b"".join(rows)
  if iN!=td:
   ok=False
  jc=bW(iN,alphabet_mode)
  if jc is None:
   ok=False;jc=b""
  if jc!=payload:
   ok=False
  if len(jc)!=data_bytes:
   ok=False
  fork=jc
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gs=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gs-wlit*(t+1)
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
 elements=[];element_bases=[];mg=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mg+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mg))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kF/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kF\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pv=((0,n,"base16",data_mode,n,8*len(kG),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kH,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pp,len(kG),len(td),pr,byte_pad,
  len(text),mh,pp,len(td),len(kz),len(
  kz),len(text),line_size,data_mode,len(kG),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kH.encode()),tuple(kA.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kG)),("data_bytes",data_bytes),("lines",
  pp),("encoded_chars",len(td)),("padding_count",pr),(
  "text_bytes",len(text)))
 return{"total":total,"header":kF,"preamble":kF,
  "payload":jd,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pv,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pr,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kF,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pr,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pr,"archive_pad_bytes":pr,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pp,len(td),pr,mh)
  ,"trailer_hex":(tuple(kz),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kG),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kG),"main_block":len
  (kG),"file_block":len(kG),"archive_block_bytes":len(
  kG)+len(kz),"dir_offset":len(kG),
  "dir_length":pp,"offsets":(len(kG),),"header_bytes":
  kG,"base16_text":text,"base16_data":payload,"base16_encoded":
  td}
def fR(payload,alphabet_mode):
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
def fQ(payload,alphabet_mode,jb,container_mode):
 groups=fR(payload,alphabet_mode)
 if alphabet_mode=="space":
  td=b" ".join(groups)
 else:
  td=b"".join(groups)
 return td,len(td),0
def b2(td,alphabet_mode):
 try:
  text=td.decode("ascii")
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
   if fR(raw,"primary")[0].decode()!=group:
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
def j1(seq,line_size=64,alphabet_mode="primary",jb=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=h3(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,od(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pQ=(data_bits+7)//8;data_bytes=dict_bytes+pQ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pQ*8-data_bits)).to_bytes(pQ,"big")if pQ else b""
  else:
   sym=bytes(pQ)
  payload=dictionary+sym;byte_pad=pQ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kH=(f"-----begin {member_name}-----")
  kA=(f"-----end {member_name}-----")
 else:
  kH=(f"-----BEGIN {member_name}-----")
  kA=(f"-----END {member_name}-----")
 if alphabet_mode=="adobe":
  kH="<~";kA="~>"
 kG=kH.encode()+eol;kz=kA.encode()+eol
 td,mh,pr=fQ(payload,alphabet_mode,
  jb,container_mode)
 if line_size:
  lines=[td[i:i+line_size]for i in range(0,len(td),line_size)]
 else:
  lines=[td]if td else[]
 pp=len(lines)
 rP=container_mode in("no_header_footer","header_footer_excluded")
 mH=b""if rP else kG
 mI=b""if rP else kz;body=b"".join(line+eol for line in lines)
 text=mH+body+mI
 split={"header":0 if rP else 8*len(kH),"header_crlf":0 if
  rP else 8*len(eol),"encoded_data_chars":8*mh,
  "padding_chars":8*pr,"encoded_line_crlfs":8*len(eol)*pp,
  "footer":0 if rP else 8*len(kA),"footer_crlf":0 if
  rP else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jd=data_bits;kF=total-jd;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rP:
   if not raw.startswith(kG):
    ok=False
   raw=raw[len(kG):]
   if not raw.endswith(kz):
    ok=False
   raw=raw[:len(raw)-len(kz)]if kz else raw
  if not eol:
   iN=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pp:
    ok=False
   iN=b"".join(rows)
  if iN!=td:
   ok=False
  jc=b2(iN,alphabet_mode)
  if jc is None:
   ok=False;jc=b""
  if jc!=payload:
   ok=False
  if len(jc)!=data_bytes:
   ok=False
  fork=jc
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gs=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gs-wlit*(t+1)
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
 elements=[];element_bases=[];mg=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mg+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mg))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kF/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kF\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pv=((0,n,"base85",data_mode,n,8*len(kG),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kH,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pp,len(kG),len(td),pr,byte_pad,
  len(text),mh,pp,len(td),len(kz),len(
  kz),len(text),line_size,data_mode,len(kG),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kH.encode()),tuple(kA.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kG)),("data_bytes",data_bytes),("lines",
  pp),("encoded_chars",len(td)),("padding_count",pr),(
  "text_bytes",len(text)))
 return{"total":total,"header":kF,"preamble":kF,
  "payload":jd,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pv,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pr,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kF,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pr,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pr,"archive_pad_bytes":pr,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pp,len(td),pr,mh)
  ,"trailer_hex":(tuple(kz),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kG),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kG),"main_block":len
  (kG),"file_block":len(kG),"archive_block_bytes":len(
  kG)+len(kz),"dir_offset":len(kG),
  "dir_length":pp,"offsets":(len(kG),),"header_bytes":
  kG,"base85_text":text,"base85_data":payload,"base85_encoded":
  td}
qh=("123456789ABCDEFGHJKLMNPQRSTUVWXYZ""abcdefghijkmnopqrstuvwxyz")
jy=("123456789abcdefghijkmnopqrstuvwxyz"
 "ABCDEFGHJKLMNPQRSTUVWXYZ")
jz=("rpshnaf39wBUDNEGHJKLM4PQRST7VWXYZ2bcde"
 "Cg65jkm8oFqi1tuvAxyz")
def eb(alphabet_mode):
 if alphabet_mode=="flickr":
  return jy
 if alphabet_mode=="ripple":
  return jz
 return qh
def fN(payload,alphabet_mode,jb,container_mode):
 alpha=eb(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,58);digits.append(alpha[rem])
 la="".join(reversed(digits));td=alpha[0]*zeros+la
 if alphabet_mode=="space":
  groups=[td[i:i+8]for i in range(0,len(td),8)];td=" ".join(groups)
 raw=td.encode()
 return raw,len(raw)-zeros,zeros
def bZ(td,alphabet_mode):
 try:
  text=td.decode("ascii")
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
 alpha=eb(alphabet_mode)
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
def jY(seq,line_size=64,alphabet_mode="primary",jb=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=h3(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,od(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pQ=(data_bits+7)//8;data_bytes=dict_bytes+pQ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pQ*8-data_bits)).to_bytes(pQ,"big")if pQ else b""
  else:
   sym=bytes(pQ)
  payload=dictionary+sym;byte_pad=pQ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kH=(f"-----begin {member_name}-----")
  kA=(f"-----end {member_name}-----")
 else:
  kH=(f"-----BEGIN {member_name}-----")
  kA=(f"-----END {member_name}-----")
 kG=kH.encode()+eol;kz=kA.encode()+eol
 td,mh,pr=fN(payload,alphabet_mode,
  jb,container_mode)
 if line_size:
  lines=[td[i:i+line_size]for i in range(0,len(td),line_size)]
 else:
  lines=[td]if td else[]
 pp=len(lines)
 rP=container_mode in("no_header_footer","header_footer_excluded")
 mH=b""if rP else kG
 mI=b""if rP else kz;body=b"".join(line+eol for line in lines)
 text=mH+body+mI
 split={"header":0 if rP else 8*len(kH),"header_crlf":0 if
  rP else 8*len(eol),"encoded_data_chars":8*mh,
  "padding_chars":8*pr,"encoded_line_crlfs":8*len(eol)*pp,
  "footer":0 if rP else 8*len(kA),"footer_crlf":0 if
  rP else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jd=data_bits;kF=total-jd;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rP:
   if not raw.startswith(kG):
    ok=False
   raw=raw[len(kG):]
   if not raw.endswith(kz):
    ok=False
   raw=raw[:len(raw)-len(kz)]if kz else raw
  if not eol:
   iN=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pp:
    ok=False
   iN=b"".join(rows)
  if iN!=td:
   ok=False
  jc=bZ(iN,alphabet_mode)
  if jc is None:
   ok=False;jc=b""
  if jc!=payload:
   ok=False
  if len(jc)!=data_bytes:
   ok=False
  fork=jc
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gs=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gs-wlit*(t+1)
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
 elements=[];element_bases=[];mg=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mg+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mg))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kF/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kF\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pv=((0,n,"base58",data_mode,n,8*len(kG),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kH,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pp,len(kG),len(td),pr,byte_pad,
  len(text),mh,pp,len(td),len(kz),len(
  kz),len(text),line_size,data_mode,len(kG),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kH.encode()),tuple(kA.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kG)),("data_bytes",data_bytes),("lines",
  pp),("encoded_chars",len(td)),("padding_count",pr),(
  "text_bytes",len(text)))
 return{"total":total,"header":kF,"preamble":kF,
  "payload":jd,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pv,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pr,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kF,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pr,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pr,"archive_pad_bytes":pr,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pp,len(td),pr,mh)
  ,"trailer_hex":(tuple(kz),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kG),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kG),"main_block":len
  (kG),"file_block":len(kG),"archive_block_bytes":len(
  kG)+len(kz),"dir_offset":len(kG),
  "dir_length":pp,"offsets":(len(kG),),"header_bytes":
  kG,"base58_text":text,"base58_data":payload,"base58_encoded":
  td}
hI=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz")
lv=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789")
lu=("abcdefghijklmnopqrstuvwxyz"
 "ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789")
def ec(alphabet_mode):
 if alphabet_mode=="upper":
  return lv
 if alphabet_mode=="lower":
  return lu
 return hI
def fO(payload,alphabet_mode,jb,container_mode):
 alpha=ec(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,62);digits.append(alpha[rem])
 la="".join(reversed(digits));td=alpha[0]*zeros+la
 if alphabet_mode=="space":
  groups=[td[i:i+8]for i in range(0,len(td),8)];td=" ".join(groups)
 raw=td.encode()
 return raw,len(raw)-zeros,zeros
def b0(td,alphabet_mode):
 try:
  text=td.decode("ascii")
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
 alpha=ec(alphabet_mode)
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
def jZ(seq,line_size=64,alphabet_mode="primary",jb=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=h3(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,od(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pQ=(data_bits+7)//8;data_bytes=dict_bytes+pQ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pQ*8-data_bits)).to_bytes(pQ,"big")if pQ else b""
  else:
   sym=bytes(pQ)
  payload=dictionary+sym;byte_pad=pQ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kH=(f"-----begin {member_name}-----")
  kA=(f"-----end {member_name}-----")
 else:
  kH=(f"-----BEGIN {member_name}-----")
  kA=(f"-----END {member_name}-----")
 kG=kH.encode()+eol;kz=kA.encode()+eol
 td,mh,pr=fO(payload,alphabet_mode,
  jb,container_mode)
 if line_size:
  lines=[td[i:i+line_size]for i in range(0,len(td),line_size)]
 else:
  lines=[td]if td else[]
 pp=len(lines)
 rP=container_mode in("no_header_footer","header_footer_excluded")
 mH=b""if rP else kG
 mI=b""if rP else kz;body=b"".join(line+eol for line in lines)
 text=mH+body+mI
 split={"header":0 if rP else 8*len(kH),"header_crlf":0 if
  rP else 8*len(eol),"encoded_data_chars":8*mh,
  "padding_chars":8*pr,"encoded_line_crlfs":8*len(eol)*pp,
  "footer":0 if rP else 8*len(kA),"footer_crlf":0 if
  rP else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jd=data_bits;kF=total-jd;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rP:
   if not raw.startswith(kG):
    ok=False
   raw=raw[len(kG):]
   if not raw.endswith(kz):
    ok=False
   raw=raw[:len(raw)-len(kz)]if kz else raw
  if not eol:
   iN=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pp:
    ok=False
   iN=b"".join(rows)
  if iN!=td:
   ok=False
  jc=b0(iN,alphabet_mode)
  if jc is None:
   ok=False;jc=b""
  if jc!=payload:
   ok=False
  if len(jc)!=data_bytes:
   ok=False
  fork=jc
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gs=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gs-wlit*(t+1)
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
 elements=[];element_bases=[];mg=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mg+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mg))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kF/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kF\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pv=((0,n,"base62",data_mode,n,8*len(kG),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kH,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pp,len(kG),len(td),pr,byte_pad,
  len(text),mh,pp,len(td),len(kz),len(
  kz),len(text),line_size,data_mode,len(kG),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kH.encode()),tuple(kA.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kG)),("data_bytes",data_bytes),("lines",
  pp),("encoded_chars",len(td)),("padding_count",pr),(
  "text_bytes",len(text)))
 return{"total":total,"header":kF,"preamble":kF,
  "payload":jd,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pv,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pr,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kF,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pr,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pr,"archive_pad_bytes":pr,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pp,len(td),pr,mh)
  ,"trailer_hex":(tuple(kz),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kG),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kG),"main_block":len
  (kG),"file_block":len(kG),"archive_block_bytes":len(
  kG)+len(kz),"dir_offset":len(kG),
  "dir_length":pp,"offsets":(len(kG),),"header_bytes":
  kG,"base62_text":text,"base62_data":payload,"base62_encoded":
  td}
lt=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"" $%*+-./:")
def fM(payload,alphabet_mode,jb,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 chars=[];i=0
 while i+1<len(data):
  value=data[i]*256+data[i+1];digits=[value%45,(value//45)%45,value//2025]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(lt[d]for d in digits);i+=2
 mJ=len(chars);jl=0
 if i<len(data):
  digits=[data[i]%45,data[i]//45]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(lt[d]for d in digits);jl=2
 td="".join(chars)
 if alphabet_mode=="space":
  groups=[td[j:j+8]for j in range(0,len(td),8)];td=" ".join(groups)
  if groups:
   mJ+=len(groups)-1
 raw=td.encode()
 return raw,mJ,jl
def bY(td,alphabet_mode):
 try:
  text=td.decode("ascii")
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
 if any(c not in lt for c in text):
  return None
 if len(text)%3==1:
  return None
 idx=[lt.index(c)for c in text];raw=bytearray()
 rg=len(idx)-(2 if len(idx)%3==2 else 0)
 for j in range(0,rg,3):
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
def jX(seq,line_size=64,alphabet_mode="primary",jb=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=h3(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,od(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pQ=(data_bits+7)//8;data_bytes=dict_bytes+pQ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pQ*8-data_bits)).to_bytes(pQ,"big")if pQ else b""
  else:
   sym=bytes(pQ)
  payload=dictionary+sym;byte_pad=pQ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kH=(f"-----begin {member_name}-----")
  kA=(f"-----end {member_name}-----")
 else:
  kH=(f"-----BEGIN {member_name}-----")
  kA=(f"-----END {member_name}-----")
 kG=kH.encode()+eol;kz=kA.encode()+eol
 td,mh,pr=fM(payload,alphabet_mode,
  jb,container_mode)
 if line_size:
  lines=[td[i:i+line_size]for i in range(0,len(td),line_size)]
 else:
  lines=[td]if td else[]
 pp=len(lines)
 rP=container_mode in("no_header_footer","header_footer_excluded")
 mH=b""if rP else kG
 mI=b""if rP else kz;body=b"".join(line+eol for line in lines)
 text=mH+body+mI
 split={"header":0 if rP else 8*len(kH),"header_crlf":0 if
  rP else 8*len(eol),"full_pair_chars":8*mh,
  "final_single_byte_chars":8*pr,"encoded_line_crlfs":8*len(eol)*
  pp,"footer":0 if rP else 8*len(kA),"footer_crlf":
  0 if rP else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jd=data_bits;kF=total-jd;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rP:
   if not raw.startswith(kG):
    ok=False
   raw=raw[len(kG):]
   if not raw.endswith(kz):
    ok=False
   raw=raw[:len(raw)-len(kz)]if kz else raw
  if not eol:
   iN=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pp:
    ok=False
   iN=b"".join(rows)
  if iN!=td:
   ok=False
  jc=bY(iN,alphabet_mode)
  if jc is None:
   ok=False;jc=b""
  if jc!=payload:
   ok=False
  if len(jc)!=data_bytes:
   ok=False
  fork=jc
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gs=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gs-wlit*(t+1)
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
 elements=[];element_bases=[];mg=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mg+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mg))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kF/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kF\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pv=((0,n,"base45",data_mode,n,8*len(kG),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kH,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pp,len(kG),len(td),pr,byte_pad,
  len(text),mh,pp,td.count(b" "),len(kz),len
  (kz),len(text),line_size,data_mode,len(kG),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kH.encode()),tuple(kA.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kG)),("data_bytes",data_bytes),("lines",
  pp),("encoded_chars",len(td)),("final_single_byte_chars",
  pr),("space_chars",td.count(b" ")),("text_bytes",len(text))
  )
 return{"total":total,"header":kF,"preamble":kF,
  "payload":jd,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pv,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pr,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kF,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pr,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pr,"archive_pad_bytes":pr,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pp,len(td),pr,mh)
  ,"trailer_hex":(tuple(kz),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kG),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kG),"main_block":len
  (kG),"file_block":len(kG),"archive_block_bytes":len(
  kG)+len(kz),"dir_offset":len(kG),
  "dir_length":pp,"offsets":(len(kG),),"header_bytes":
  kG,"base45_text":text,"space_chars":td.count(b" "),
  "base45_data":payload,"base45_encoded":td}
lz=("0123456789abcdefghijklmnopqrstu"
 "vwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ"".-:+=^!/*?&<>()[]{}@%$#")
def jP(payload,alphabet_mode,jb,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 pr=(-len(data))%4;padded=data+bytes(pr);chars=[]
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
  chars.extend(lz[d]for d in digits)
 td="".join(chars)
 if alphabet_mode=="space":
  groups=[td[j:j+8]for j in range(0,len(td),8)];td=" ".join(groups)
 raw=td.encode()
 return raw,len(raw),pr
def cU(td,alphabet_mode):
 try:
  text=td.decode("ascii")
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
 if any(c not in lz for c in text):
  return None
 if len(text)%5!=0:
  return None
 idx=[lz.index(c)for c in text];raw=bytearray()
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
def sI(seq,line_size=64,alphabet_mode="primary",jb=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=h3(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,od(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pQ=(data_bits+7)//8;data_bytes=dict_bytes+pQ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pQ*8-data_bits)).to_bytes(pQ,"big")if pQ else b""
  else:
   sym=bytes(pQ)
  payload=dictionary+sym;byte_pad=pQ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kH=(f"-----begin {member_name}-----")
  kA=(f"-----end {member_name}-----")
 else:
  kH=(f"-----BEGIN {member_name}-----")
  kA=(f"-----END {member_name}-----")
 kG=kH.encode()+eol;kz=kA.encode()+eol
 td,mh,pr=jP(payload,alphabet_mode,
  jb,container_mode)
 if line_size:
  lines=[td[i:i+line_size]for i in range(0,len(td),line_size)]
 else:
  lines=[td]if td else[]
 pp=len(lines)
 rP=container_mode in("no_header_footer","header_footer_excluded")
 mH=b""if rP else kG
 mI=b""if rP else kz;body=b"".join(line+eol for line in lines)
 text=mH+body+mI
 split={"header":0 if rP else 8*len(kH),"header_crlf":0 if
  rP else 8*len(eol),"encoded_chars":8*mh,
  "encoded_line_crlfs":8*len(eol)*pp,"footer":0 if rP else 8
  *len(kA),"footer_crlf":0 if rP else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jd=data_bits;kF=total-jd;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rP:
   if not raw.startswith(kG):
    ok=False
   raw=raw[len(kG):]
   if not raw.endswith(kz):
    ok=False
   raw=raw[:len(raw)-len(kz)]if kz else raw
  if not eol:
   iN=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pp:
    ok=False
   iN=b"".join(rows)
  if iN!=td:
   ok=False
  jc=cU(iN,alphabet_mode)
  if jc is None:
   ok=False;jc=b""
  ms=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jc)<ms:
   ok=False
  if any(jc[ms:]):
   ok=False
  jc=jc[:ms]
  if alphabet_mode=="check":
   if len(jc)<4:
    ok=False;jc=b""
   else:
    body,chk=(jc[:-4],jc[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jc=body
  if jc!=payload:
   ok=False
  if len(jc)!=data_bytes:
   ok=False
  fork=jc
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gs=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gs-wlit*(t+1)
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
 elements=[];element_bases=[];mg=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mg+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mg))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kF/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kF\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pv=((0,n,"z85",data_mode,n,8*len(kG),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kH,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pp,len(kG),len(td),pr,byte_pad,
  len(text),mh,pp,td.count(b" "),len(kz),len
  (kz),len(text),line_size,data_mode,len(kG),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kH.encode()),tuple(kA.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kG)),("data_bytes",data_bytes),("lines",
  pp),("encoded_chars",len(td)),("zero_pad_bytes",pr),
  ("space_chars",td.count(b" ")),("text_bytes",len(text)))
 return{"total":total,"header":kF,"preamble":kF,
  "payload":jd,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pv,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pr,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kF,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pr,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pr,"archive_pad_bytes":pr,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pp,len(td),pr,mh)
  ,"trailer_hex":(tuple(kz),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kG),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kG),"main_block":len
  (kG),"file_block":len(kG),"archive_block_bytes":len(
  kG)+len(kz),"dir_offset":len(kG),
  "dir_length":pp,"offsets":(len(kG),),"header_bytes":
  kG,"z85_text":text,"space_chars":td.count(b" "),
  "z85_data":payload,"z85_encoded":td}
gz=("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789!#$%&()*+,./:;<=>?""@[]^_`{|}~\"")
def gC(mode):
 if mode=="rev_alpha":
  return gz[::-1]
 return gz
def c7(data,mode):
 alpha=gC(mode);b=0;n=0;c13=0;c14=0;pairs=0;chars=[]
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
def fS(payload,alphabet_mode,jb,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 td,stats=c7(data,alphabet_mode)
 if alphabet_mode=="space":
  groups=[td[j:j+8]for j in range(0,len(td),8)];td=" ".join(groups)
 raw=td.encode()
 return raw,len(raw),stats
def b3(td,alphabet_mode):
 try:
  text=td.decode("ascii")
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
 alpha=gC(alphabet_mode)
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
 back=bytes(raw);again,_stats=c7(back,alphabet_mode)
 if again!=text:
  return None
 return back
def j2(seq,line_size=64,alphabet_mode="primary",jb=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=h3(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,od(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pQ=(data_bits+7)//8;data_bytes=dict_bytes+pQ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pQ*8-data_bits)).to_bytes(pQ,"big")if pQ else b""
  else:
   sym=bytes(pQ)
  payload=dictionary+sym;byte_pad=pQ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kH=(f"-----begin {member_name}-----")
  kA=(f"-----end {member_name}-----")
 else:
  kH=(f"-----BEGIN {member_name}-----")
  kA=(f"-----END {member_name}-----")
 kG=kH.encode()+eol;kz=kA.encode()+eol
 td,mh,stats=fS(payload,alphabet_mode,
  jb,container_mode)
 (sV,sW,pair_count,final_n,final_b,pr)=stats
 if line_size:
  lines=[td[i:i+line_size]for i in range(0,len(td),line_size)]
 else:
  lines=[td]if td else[]
 pp=len(lines)
 rP=container_mode in("no_header_footer","header_footer_excluded")
 mH=b""if rP else kG
 mI=b""if rP else kz;body=b"".join(line+eol for line in lines)
 text=mH+body+mI
 split={"header":0 if rP else 8*len(kH),"header_crlf":0 if
  rP else 8*len(eol),"encoded_chars":8*mh,
  "encoded_line_crlfs":8*len(eol)*pp,"footer":0 if rP else 8
  *len(kA),"footer_crlf":0 if rP else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jd=data_bits;kF=total-jd;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rP:
   if not raw.startswith(kG):
    ok=False
   raw=raw[len(kG):]
   if not raw.endswith(kz):
    ok=False
   raw=raw[:len(raw)-len(kz)]if kz else raw
  if not eol:
   iN=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pp:
    ok=False
   iN=b"".join(rows)
  if iN!=td:
   ok=False
  jc=b3(iN,alphabet_mode)
  if jc is None:
   ok=False;jc=b""
  ms=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jc)!=ms:
   ok=False
  if alphabet_mode=="check":
   if len(jc)<4:
    ok=False;jc=b""
   else:
    body,chk=(jc[:-4],jc[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jc=body
  if jc!=payload:
   ok=False
  if len(jc)!=data_bytes:
   ok=False
  fork=jc
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gs=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gs-wlit*(t+1)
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
 elements=[];element_bases=[];mg=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mg+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mg))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kF/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kF\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pv=((0,n,"base91",data_mode,n,8*len(kG),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kH,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pp,len(kG),len(td),pr,byte_pad,
  len(text),mh,pp,td.count(b" "),len(kz),len
  (kz),len(text),line_size,data_mode,len(kG),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kH.encode()),tuple(kA.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kG)),("data_bytes",data_bytes),("lines",
  pp),("encoded_chars",len(td)),("final_flush_chars",
  pr),("space_chars",td.count(b" ")),("text_bytes",len(text))
  ,("chunk13_count",sV),("chunk14_count",sW),("pair_count",
  pair_count),("final_n",final_n),("final_b",final_b))
 return{"total":total,"header":kF,"preamble":kF,
  "payload":jd,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pv,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pr,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kF,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pr,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pr,"archive_pad_bytes":pr,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pp,len(td),pr,mh)
  ,"trailer_hex":(tuple(kz),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kG),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kG),"main_block":len
  (kG),"file_block":len(kG),"archive_block_bytes":len(
  kG)+len(kz),"dir_offset":len(kG),
  "dir_length":pp,"offsets":(len(kG),),"header_bytes":
  kG,"base91_text":text,"space_chars":td.count(b" "),
  "base91_data":payload,"base91_encoded":td}
def jL(data,i,cur,limit,mode):
 b=data[i]
 if b in(32,9):
  if mode=="escape_ws"or i==len(data)-1:
   return 3
  nxt=jL(data,i+1,cur+1,limit,mode)
  return 3 if cur+1+nxt>limit else 1
 if(33<=b<=60 or 62<=b<=126)and not(mode=="escape_dot_dash"and b in(46,45
  )):
  return 1
 return 3
def n1(data,i,cur,limit,mode):
 b=data[i];ln=jL(data,i,cur,limit,mode)
 if ln==1:
  kind="litws"if b in(32,9)else"literal"
  return bytes([b]),kind
 fmt="=%02x"if mode=="lower_hex"else"=%02X";kind="escws"if b in(32,9)else"escaped"
 return(fmt%b).encode(),kind
def f1(data,mode,line_size,eol):
 limit=line_size-1 if line_size else 10**9;lines=[];cur=bytearray()
 counts={"literal":0,"escaped":0,"litws":0,"escws":0}
 for i in range(len(data)):
  while True:
   tok,kind=n1(data,i,len(cur),limit,mode)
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
def lO(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return f1(data,alphabet_mode,line_size,eol)
def eZ(body,mode,line_size,eol,oZ):
 if not body:
  return b""if not oZ else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(oZ):
   return None
  qS=[]
  for j,row in enumerate(rows):
   if line_size and len(row)>line_size:
    return None
   if j<len(rows)-1:
    if not row.endswith(b"="):
     return None
    s0=row[:-1]
   else:
    s0=row
   if s0[-1:]in(b" ",b"\t"):
    return None
   qS.append(s0)
 else:
  qS=[];pos=0
  for j,ln in enumerate(oZ):
   s0=body[pos:pos+ln]
   if len(s0)!=ln:
    return None
   pos+=ln
   if j<len(oZ)-1:
    if body[pos:pos+1]!=b"=":
     return None
    pos+=1
   if s0[-1:]in(b" ",b"\t"):
    return None
   qS.append(s0)
  if pos!=len(body):
   return None
 if[len(c)for c in qS]!=oZ:
  return None
 text=b"".join(qS)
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
 back=bytes(out);again,_c,_s,_l=f1(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def tU(seq,line_size=76,alphabet_mode="primary",jb=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=h3(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,od(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pQ=(data_bits+7)//8;data_bytes=dict_bytes+pQ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pQ*8-data_bits)).to_bytes(pQ,"big")if pQ else b""
  else:
   sym=bytes(pQ)
  payload=dictionary+sym;byte_pad=pQ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kH=(f"-----begin {member_name}-----")
  kA=(f"-----end {member_name}-----")
 else:
  kH=(f"-----BEGIN {member_name}-----")
  kA=(f"-----END {member_name}-----")
 kG=kH.encode()+eol;kz=kA.encode()+eol
 td,mh,stats,lines=lO(payload,alphabet_mode,
  line_size,eol)
 (o1,oF,kN,kn,pr,lE,
  max_line_len,mean_line_len)=stats
 pp=len(lines)
 rP=container_mode in("no_header_footer","header_footer_excluded")
 mH=b""if rP else kG
 mI=b""if rP else kz;body=td+(eol if lines else b"")
 text=mH+body+mI
 split={"header":0 if rP else 8*len(kH),"header_crlf":0 if
  rP else 8*len(eol),"literal_chars":8*o1,"escaped_triplets"
  :24*oF,"literal_space_tab":8*kN,"escaped_space_tab":24*
  kn,"soft_breaks":8*pr,"soft_break_crlfs":8*len(eol)*
  pr,"final_crlf":8*len(eol)if lines else 0,"footer":0 if rP
  else 8*len(kA),"footer_crlf":0 if rP else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jd=data_bits;kF=total-jd;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rP:
   if not raw.startswith(kG):
    ok=False
   raw=raw[len(kG):]
   if not raw.endswith(kz):
    ok=False
   raw=raw[:len(raw)-len(kz)]if kz else raw
  iN=raw
  if iN!=body:
   ok=False
  jc=eZ(iN,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if jc is None:
   ok=False;jc=b""
  ms=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jc)!=ms:
   ok=False
  if alphabet_mode=="check":
   if len(jc)<4:
    ok=False;jc=b""
   else:
    body,chk=(jc[:-4],jc[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jc=body
  if jc!=payload:
   ok=False
  if len(jc)!=data_bytes:
   ok=False
  fork=jc
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gs=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gs-wlit*(t+1)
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
 elements=[];element_bases=[];mg=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mg+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mg))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kF/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kF\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pv=((0,n,"qp",data_mode,n,8*len(kG),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kH,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pp,len(kG),mh,pr,byte_pad,len
  (text),mh,pp,kN,len(kz),len(
  kz),len(text),line_size,data_mode,len(kG),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kH.encode()),tuple(kA.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kG)),("data_bytes",data_bytes),("lines",
  pp),("encoded_chars",mh),("soft_breaks",pr),(
  "literal_space_tab",kN),("text_bytes",len(text)),(
  "literal_count",o1),("escaped_count",oF),(
  "escaped_space_tab",kn),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":kF,"preamble":kF,
  "payload":jd,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pv,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pr,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kF,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pr,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pr,"archive_pad_bytes":pr,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pp,mh,pr,mh),
  "trailer_hex":(tuple(kz),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kG),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kG),"main_block":len
  (kG),"file_block":len(kG),"archive_block_bytes":len(
  kG)+len(kz),"dir_offset":len(kG),
  "dir_length":pp,"offsets":(len(kG),),"header_bytes":
  kG,"qp_text":text,"space_chars":kN,"qp_data":payload,
  "qp_encoded":td}
lx=set(b"ABCDEFGHIJKLMNOPQRSTUVWXYZ"b"abcdefghijklmnopqrstuvwxyz"
 b"0123456789-._~")
qk=set(b"!$&'()*+,;=")
def hW(byte,mode):
 if mode=="escape_tilde"and byte==126:
  return False
 if byte in lx:
  return True
 if mode=="subdelims"and byte in qk:
  return True
 if mode=="path"and byte in(47,58):
  return True
 return False
def lN(byte,mode):
 if mode=="form_plus"and byte==32:
  return b"+","plus"
 if hW(byte,mode):
  return bytes([byte]),"literal"
 fmt="%%%02x"if mode=="lower_hex"else"%%%02X"
 return(fmt%byte).encode(),"escaped"
def eY(data,mode,line_size,eol):
 lines=[];cur=bytearray();counts={"literal":0,"escaped":0,"space":0,"plus":0}
 for byte in data:
  tok,kind=lN(byte,mode)
  if line_size and cur and len(cur)+len(tok)>line_size:
   lines.append(bytes(cur));cur=bytearray()
  cur+=tok;counts[kind]+=1
  if kind=="plus":
   counts["literal"]+=1
  if byte==32:
   counts["space"]+=1
 if cur:
  lines.append(bytes(cur))
 pr=len(lines)-1 if lines else 0;body=eol.join(lines)
 encoded_chars=sum(len(r)for r in lines);phys=[len(r)for r in lines]
 stats=(counts["literal"],counts["escaped"],counts["space"],counts["plus"
  ],pr,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def jK(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return eY(data,alphabet_mode,line_size,eol)
def ek(body,mode,line_size,eol,oZ):
 if not body:
  return b""if not oZ else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(oZ):
   return None
  qS=rows
 else:
  qS=[];pos=0
  for ln in oZ:
   s0=body[pos:pos+ln]
   if len(s0)!=ln:
    return None
   pos+=ln;qS.append(s0)
  if pos!=len(body):
   return None
 if[len(c)for c in qS]!=oZ:
  return None
 for row in qS:
  if line_size and len(row)>line_size:
   return None
  if row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qS)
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
  elif hW(c,mode):
   out.append(c);i+=1
  else:
   return None
 back=bytes(out);again,_c,_s,_l=eY(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def r1(seq,line_size=64,alphabet_mode="primary",jb=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=h3(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,od(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pQ=(data_bits+7)//8;data_bytes=dict_bytes+pQ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pQ*8-data_bits)).to_bytes(pQ,"big")if pQ else b""
  else:
   sym=bytes(pQ)
  payload=dictionary+sym;byte_pad=pQ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kH=(f"-----begin {member_name}-----")
  kA=(f"-----end {member_name}-----")
 else:
  kH=(f"-----BEGIN {member_name}-----")
  kA=(f"-----END {member_name}-----")
 kG=kH.encode()+eol;kz=kA.encode()+eol
 td,mh,stats,lines=jK(payload,alphabet_mode,
  line_size,eol)
 (o1,oF,kN,kn,pr,lE,
  max_line_len,mean_line_len)=stats
 pp=len(lines)
 rP=container_mode in("no_header_footer","header_footer_excluded")
 mH=b""if rP else kG
 mI=b""if rP else kz;body=td+(eol if lines else b"")
 text=mH+body+mI
 split={"header":0 if rP else 8*len(kH),"header_crlf":0 if
  rP else 8*len(eol),"literal_chars":8*o1,"percent_triplets"
  :24*oF,"line_crlfs":8*len(eol)*pr,"final_crlf":8*len(eol)
  if lines else 0,"footer":0 if rP else 8*len(kA),
  "footer_crlf":0 if rP else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jd=data_bits;kF=total-jd;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rP:
   if not raw.startswith(kG):
    ok=False
   raw=raw[len(kG):]
   if not raw.endswith(kz):
    ok=False
   raw=raw[:len(raw)-len(kz)]if kz else raw
  iN=raw
  if iN!=body:
   ok=False
  jc=ek(iN,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if jc is None:
   ok=False;jc=b""
  ms=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jc)!=ms:
   ok=False
  if alphabet_mode=="check":
   if len(jc)<4:
    ok=False;jc=b""
   else:
    body,chk=(jc[:-4],jc[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jc=body
  if jc!=payload:
   ok=False
  if len(jc)!=data_bytes:
   ok=False
  fork=jc
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gs=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gs-wlit*(t+1)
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
 elements=[];element_bases=[];mg=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mg+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mg))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kF/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kF\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pv=((0,n,"pct",data_mode,n,8*len(kG),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kH,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pp,len(kG),mh,pr,byte_pad,len
  (text),mh,pp,kN,len(kz),len(
  kz),len(text),line_size,data_mode,len(kG),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kH.encode()),tuple(kA.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kG)),("data_bytes",data_bytes),("lines",
  pp),("encoded_chars",mh),("line_breaks",pr),(
  "space_count",kN),("text_bytes",len(text)),("literal_count",
  o1),("escaped_count",oF),("plus_count",kn),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len))
 return{"total":total,"header":kF,"preamble":kF,
  "payload":jd,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pv,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pr,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kF,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pr,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pr,"archive_pad_bytes":pr,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pp,mh,pr,mh),
  "trailer_hex":(tuple(kz),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kG),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kG),"main_block":len
  (kG),"file_block":len(kG),"archive_block_bytes":len(
  kG)+len(kz),"dir_offset":len(kG),
  "dir_length":pp,"offsets":(len(kG),),"header_bytes":
  kG,"pct_text":text,"space_chars":kN,"pct_data":
  payload,"pct_encoded":td}
def hZ(mode):
 if mode=="offset0200":
  return 0x200
 if mode=="basic":
  return 0
 return 0x100
def hY(data,mode):
 offset=hZ(mode)
 return"".join(chr(offset+byte)for byte in data)
def f0(data,mode):
 mapped=hY(data,mode)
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
def el(data,mode,line_size,eol):
 raw=f0(data,mode);mapped=hY(data,mode)
 basic=sum(1 for ch in mapped if ord(ch)<128);rR=len(mapped)-basic
 to=raw.count(b"-");iP=raw.find(b"-")
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pr=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(basic,rR,to,iP,pr,encoded_chars,max(
  phys)if phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def hX(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return el(data,alphabet_mode,line_size,eol)
def dy(body,mode,line_size,eol,oZ):
 if not body:
  return b""if not oZ else None
 qS=[];pos=0
 for idx,ln in enumerate(oZ):
  s0=body[pos:pos+ln]
  if len(s0)!=ln:
   return None
  pos+=ln;qS.append(s0)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qS:
  if line_size and len(row)>line_size:
   return None
  if mode!="basic"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qS)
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
 offset=hZ(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=el(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def py(seq,line_size=64,alphabet_mode="primary",jb=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=h3(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,od(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pQ=(data_bits+7)//8;data_bytes=dict_bytes+pQ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pQ*8-data_bits)).to_bytes(pQ,"big")if pQ else b""
  else:
   sym=bytes(pQ)
  payload=dictionary+sym;byte_pad=pQ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kH=(f"-----begin {member_name}-----")
  kA=(f"-----end {member_name}-----")
 else:
  kH=(f"-----BEGIN {member_name}-----")
  kA=(f"-----END {member_name}-----")
 kG=kH.encode()+eol;kz=kA.encode()+eol
 td,mh,stats,lines=hX(payload,alphabet_mode,
  line_size,eol)
 (o1,oF,kN,kn,pr,lE,
  max_line_len,mean_line_len)=stats
 pp=len(lines)
 rP=container_mode in("no_header_footer","header_footer_excluded")
 mH=b""if rP else kG
 mI=b""if rP else kz;body=td+(eol if lines else b"")
 text=mH+body+mI
 split={"header":0 if rP else 8*len(kH),"header_crlf":0 if
  rP else 8*len(eol),"punycode_body_chars":8*(mh-
  kN),"delimiter_hyphens":8*kN,"line_crlfs":8*len(eol)*
  pr,"final_crlf":8*len(eol)if lines else 0,"footer":0 if rP
  else 8*len(kA),"footer_crlf":0 if rP else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jd=data_bits;kF=total-jd;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rP:
   if not raw.startswith(kG):
    ok=False
   raw=raw[len(kG):]
   if not raw.endswith(kz):
    ok=False
   raw=raw[:len(raw)-len(kz)]if kz else raw
  iN=raw
  if iN!=body:
   ok=False
  jc=dy(iN,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if jc is None:
   ok=False;jc=b""
  ms=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jc)!=ms:
   ok=False
  if alphabet_mode=="check":
   if len(jc)<4:
    ok=False;jc=b""
   else:
    body,chk=(jc[:-4],jc[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jc=body
  if jc!=payload:
   ok=False
  if len(jc)!=data_bytes:
   ok=False
  fork=jc
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gs=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gs-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mg=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mg+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mg))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kF/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kF\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pv=((0,n,"puny",data_mode,n,8*len(kG),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kH,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pp,len(kG),mh,pr,byte_pad,len
  (text),mh,pp,kN,len(kz),len(
  kz),len(text),line_size,data_mode,len(kG),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kH.encode()),tuple(kA.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kG)),("data_bytes",data_bytes),("lines",
  pp),("encoded_chars",mh),("line_breaks",pr),(
  "delimiter_hyphens",kN),("text_bytes",len(text)),(
  "basic_count",o1),("nonbasic_count",oF),(
  "first_hyphen_pos",kn),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":kF,"preamble":kF,
  "payload":jd,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pv,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pr,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kF,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pr,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pr,"archive_pad_bytes":pr,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pp,mh,pr,mh),
  "trailer_hex":(tuple(kz),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kG),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kG),"main_block":len
  (kG),"file_block":len(kG),"archive_block_bytes":len(
  kG)+len(kz),"dir_offset":len(kG),
  "dir_length":pp,"offsets":(len(kG),),"header_bytes":
  kG,"puny_text":text,"hyphen_chars":kN,"puny_data":
  payload,"puny_encoded":td}
def ic(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("basic","optional"):
  return 0
 return 0x100
def ib(data,mode):
 offset=ic(mode)
 return"".join(chr(offset+byte)for byte in data)
sN=set("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789'(),-./:? \t\r\n")
def h8(ch,mode):
 if mode=="optional":
  return ch in sN
 return ch.encode("utf-7")==ch.encode("ascii","ignore")and ord(ch)<128
def ia(mapped):
 import base64 as _b64;out=bytearray();i=0
 while i<len(mapped):
  ch=mapped[i]
  if ch=="+":
   out+=b"+-";i+=1
  elif ch in sN:
   out+=ch.encode();i+=1
  else:
   j=i
   while j<len(mapped)and mapped[j]not in sN and mapped[j]!="+":
    j+=1
   raw=mapped[i:j].encode("utf-16-be")
   out+=b"+"+_b64.b64encode(raw).rstrip(b"=")+b"-";i=j
 return bytes(out)
def f6(data,mode):
 mapped=ib(data,mode)
 if mode=="optional":
  return ia(mapped)
 raw=mapped.encode("utf-7")
 if mode=="imap":
  raw=raw.replace(b"/",b",")
 return raw
def lS(raw,mode):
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
def es(data,mode,line_size,eol):
 raw=f6(data,mode);mapped=ib(data,mode)
 direct=sum(1 for ch in mapped if h8(ch,mode));t9=len(mapped)-direct
 starts,terms=lS(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pr=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(direct,t9,len(starts),starts[0]if starts else-1,pr,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,len(terms),tuple(starts),tuple(terms))
 return body,encoded_chars,stats,lines
def h9(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return es(data,alphabet_mode,line_size,eol)
def dE(body,mode,line_size,eol,oZ):
 if not body:
  return b""if not oZ else None
 qS=[];pos=0
 for idx,ln in enumerate(oZ):
  s0=body[pos:pos+ln]
  if len(s0)!=ln:
   return None
  pos+=ln;qS.append(s0)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qS:
  if line_size and len(row)>line_size:
   return None
  if mode not in("basic","optional")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qS)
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
 offset=ic(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=es(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def pZ(seq,line_size=64,alphabet_mode="primary",jb=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=h3(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,od(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pQ=(data_bits+7)//8;data_bytes=dict_bytes+pQ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pQ*8-data_bits)).to_bytes(pQ,"big")if pQ else b""
  else:
   sym=bytes(pQ)
  payload=dictionary+sym;byte_pad=pQ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kH=(f"-----begin {member_name}-----")
  kA=(f"-----end {member_name}-----")
 else:
  kH=(f"-----BEGIN {member_name}-----")
  kA=(f"-----END {member_name}-----")
 kG=kH.encode()+eol;kz=kA.encode()+eol
 td,mh,stats,lines=h9(payload,alphabet_mode,
  line_size,eol)
 (o1,oF,kN,kn,pr,lE,
  max_line_len,mean_line_len,nG,pN,sy)=stats
 pp=len(lines)
 rP=container_mode in("no_header_footer","header_footer_excluded")
 mH=b""if rP else kG
 mI=b""if rP else kz;body=td+(eol if lines else b"")
 text=mH+body+mI
 split={"header":0 if rP else 8*len(kH),"header_crlf":0 if
  rP else 8*len(eol),"utf7_body_chars":8*(mh-kN-
  nG),"shift_starts":8*kN,"shift_terminators":8*
  nG,"line_crlfs":8*len(eol)*pr,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if rP else 8*len(kA),
  "footer_crlf":0 if rP else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jd=data_bits;kF=total-jd;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rP:
   if not raw.startswith(kG):
    ok=False
   raw=raw[len(kG):]
   if not raw.endswith(kz):
    ok=False
   raw=raw[:len(raw)-len(kz)]if kz else raw
  iN=raw
  if iN!=body:
   ok=False
  jc=dE(iN,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if jc is None:
   ok=False;jc=b""
  ms=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jc)!=ms:
   ok=False
  if alphabet_mode=="check":
   if len(jc)<4:
    ok=False;jc=b""
   else:
    body,chk=(jc[:-4],jc[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jc=body
  if jc!=payload:
   ok=False
  if len(jc)!=data_bytes:
   ok=False
  fork=jc
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gs=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gs-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mg=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mg+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mg))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kF/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kF\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pv=((0,n,"utf7",data_mode,n,8*len(kG),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kH,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pp,len(kG),mh,pr,byte_pad,len
  (text),mh,pp,kN,len(kz),len(
  kz),len(text),line_size,data_mode,len(kG),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kH.encode()),tuple(kA.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kG)),("data_bytes",data_bytes),("lines",
  pp),("encoded_chars",mh),("line_breaks",pr),(
  "shift_starts",kN),("text_bytes",len(text)),("direct_count",
  o1),("shifted_count",oF),("first_shift_pos",kn),
  ("max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "shift_terminators",nG),("shift_start_positions",pN),(
  "shift_terminator_positions",sy))
 return{"total":total,"header":kF,"preamble":kF,
  "payload":jd,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pv,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pr,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kF,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pr,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pr,"archive_pad_bytes":pr,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pp,mh,pr,mh),
  "trailer_hex":(tuple(kz),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kG),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kG),"main_block":len
  (kG),"file_block":len(kG),"archive_block_bytes":len(
  kG)+len(kz),"dir_offset":len(kG),
  "dir_length":pp,"offsets":(len(kG),),"header_bytes":
  kG,"utf7_text":text,"shift_chars":kN,"utf7_data":
  payload,"utf7_encoded":td}
def h7(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("xesc","chrprint"):
  return 0
 return 0x100
def h6(byte,mode):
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
def f5(data,mode):
 return"".join(h6(byte,mode)for byte in data).encode("ascii")
def lR(raw,mode):
 hexset=set(b"0123456789ABCDEFabcdef");dist=[0]*16;esc=0;first= -1;oP=0;i=0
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
    oP+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 n7=raw.count(92);u_count=raw.count(117)+raw.count(85)
 if mode=="chrprint":
  u_count=esc
 elif mode in("xesc","html"):
  u_count=0
 other=len(raw)-n7-u_count-oP
 return(n7,u_count,esc,first,oP,tuple(dist),other)
def er(data,mode,line_size,eol):
 raw=f5(data,mode)
 (n7,u_count,esc,first,oP,dist,other)=lR(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pr=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(n7,u_count,esc,first,pr,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oP,
  dist,other)
 return body,encoded_chars,stats,lines
def h5(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return er(data,alphabet_mode,line_size,eol)
def dD(body,mode,line_size,eol,oZ):
 if not body:
  return b""if not oZ else None
 qS=[];pos=0
 for idx,ln in enumerate(oZ):
  s0=body[pos:pos+ln]
  if len(s0)!=ln:
   return None
  pos+=ln;qS.append(s0)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qS:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qS)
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
 back=bytes(out);again,_c,_s,_l=er(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def pX(seq,line_size=64,alphabet_mode="primary",jb=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=h3(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,od(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pQ=(data_bits+7)//8;data_bytes=dict_bytes+pQ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pQ*8-data_bits)).to_bytes(pQ,"big")if pQ else b""
  else:
   sym=bytes(pQ)
  payload=dictionary+sym;byte_pad=pQ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kH=(f"-----begin {member_name}-----")
  kA=(f"-----end {member_name}-----")
 else:
  kH=(f"-----BEGIN {member_name}-----")
  kA=(f"-----END {member_name}-----")
 kG=kH.encode()+eol;kz=kA.encode()+eol
 td,mh,stats,lines=h5(payload,alphabet_mode,
  line_size,eol)
 (o1,oF,kN,kn,pr,lE,
  max_line_len,mean_line_len,nG,pN,sy)=stats
 pp=len(lines)
 rP=container_mode in("no_header_footer","header_footer_excluded")
 mH=b""if rP else kG
 mI=b""if rP else kz;body=td+(eol if lines else b"")
 text=mH+body+mI
 split={"header":0 if rP else 8*len(kH),"header_crlf":0 if
  rP else 8*len(eol),"backslash_chars":8*o1,"u_chars":8*
  oF,"hex_digit_chars":8*nG,"other_body_chars":8*sy,
  "line_crlfs":8*len(eol)*pr,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if rP else 8*len(kA),"footer_crlf":0 if
  rP else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jd=data_bits;kF=total-jd;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rP:
   if not raw.startswith(kG):
    ok=False
   raw=raw[len(kG):]
   if not raw.endswith(kz):
    ok=False
   raw=raw[:len(raw)-len(kz)]if kz else raw
  iN=raw
  if iN!=body:
   ok=False
  jc=dD(iN,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if jc is None:
   ok=False;jc=b""
  ms=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jc)!=ms:
   ok=False
  if alphabet_mode=="check":
   if len(jc)<4:
    ok=False;jc=b""
   else:
    body,chk=(jc[:-4],jc[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jc=body
  if jc!=payload:
   ok=False
  if len(jc)!=data_bytes:
   ok=False
  fork=jc
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gs=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gs-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mg=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mg+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mg))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kF/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kF\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pv=((0,n,"uesc",data_mode,n,8*len(kG),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kH,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pp,len(kG),mh,pr,byte_pad,len
  (text),mh,pp,kN,len(kz),len(
  kz),len(text),line_size,data_mode,len(kG),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kH.encode()),tuple(kA.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kG)),("data_bytes",data_bytes),("lines",
  pp),("encoded_chars",mh),("line_breaks",pr),(
  "escape_count",kN),("text_bytes",len(text)),("backslash_count"
  ,o1),("u_count",oF),("first_escape_pos",kn),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",nG),("hex_digit_distribution",pN),(
  "other_body_chars",sy))
 return{"total":total,"header":kF,"preamble":kF,
  "payload":jd,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pv,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pr,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kF,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pr,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pr,"archive_pad_bytes":pr,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pp,mh,pr,mh),
  "trailer_hex":(tuple(kz),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kG),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kG),"main_block":len
  (kG),"file_block":len(kG),"archive_block_bytes":len(
  kG)+len(kz),"dir_offset":len(kG),
  "dir_length":pp,"offsets":(len(kG),),"header_bytes":
  kG,"uesc_text":text,"escape_chars":kN,"uesc_data":
  payload,"uesc_encoded":td}
def hQ(byte,mode):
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
def fX(data,mode):
 return"".join(hQ(byte,mode)for byte in data).encode("ascii")
def gI(mode):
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
def lG(raw,mode):
 dist=[0]*16;ent=0;first= -1;oP=0;amp=0;hash_count=0;x_count=0;semi=0
 pat=gI(mode);i=0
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
     oP+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-amp-hash_count-x_count-oP-semi
 return(amp,hash_count,ent,first,oP,tuple(dist),other,x_count,semi
  )
def eh(data,mode,line_size,eol):
 raw=fX(data,mode)
 (amp,hash_count,ent,first,oP,dist,other,x_count,semi)=lG(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pr=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(amp,hash_count,ent,first,pr,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oP,dist,
  other,x_count,semi)
 return body,encoded_chars,stats,lines
def hP(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return eh(data,alphabet_mode,line_size,eol)
def dw(body,mode,line_size,eol,oZ):
 if not body:
  return b""if not oZ else None
 qS=[];pos=0
 for idx,ln in enumerate(oZ):
  s0=body[pos:pos+ln]
  if len(s0)!=ln:
   return None
  pos+=ln;qS.append(s0)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qS:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","css")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qS)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=gI(mode)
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
 back=bytes(out);again,_c,_s,_l=eh(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def oO(seq,line_size=64,alphabet_mode="primary",jb=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=h3(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,od(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pQ=(data_bits+7)//8;data_bytes=dict_bytes+pQ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pQ*8-data_bits)).to_bytes(pQ,"big")if pQ else b""
  else:
   sym=bytes(pQ)
  payload=dictionary+sym;byte_pad=pQ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kH=(f"-----begin {member_name}-----")
  kA=(f"-----end {member_name}-----")
 else:
  kH=(f"-----BEGIN {member_name}-----")
  kA=(f"-----END {member_name}-----")
 kG=kH.encode()+eol;kz=kA.encode()+eol
 td,mh,stats,lines=hP(payload,alphabet_mode,
  line_size,eol)
 (o1,oF,kN,kn,pr,lE,
  max_line_len,mean_line_len,nG,pN,sy,x_count,
  nz)=stats
 pp=len(lines)
 rP=container_mode in("no_header_footer","header_footer_excluded")
 mH=b""if rP else kG
 mI=b""if rP else kz;body=td+(eol if lines else b"")
 text=mH+body+mI
 split={"header":0 if rP else 8*len(kH),"header_crlf":0 if
  rP else 8*len(eol),"ampersand_chars":8*o1,"hash_chars":8*
  oF,"x_chars":8*x_count,"hex_digit_chars":8*nG,
  "semicolon_chars":8*nz,"other_body_chars":8*sy,
  "line_crlfs":8*len(eol)*pr,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if rP else 8*len(kA),"footer_crlf":0 if
  rP else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jd=data_bits;kF=total-jd;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rP:
   if not raw.startswith(kG):
    ok=False
   raw=raw[len(kG):]
   if not raw.endswith(kz):
    ok=False
   raw=raw[:len(raw)-len(kz)]if kz else raw
  iN=raw
  if iN!=body:
   ok=False
  jc=dw(iN,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if jc is None:
   ok=False;jc=b""
  ms=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jc)!=ms:
   ok=False
  if alphabet_mode=="check":
   if len(jc)<4:
    ok=False;jc=b""
   else:
    body,chk=(jc[:-4],jc[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jc=body
  if jc!=payload:
   ok=False
  if len(jc)!=data_bytes:
   ok=False
  fork=jc
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gs=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gs-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mg=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mg+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mg))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kF/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kF\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pv=((0,n,"hent",data_mode,n,8*len(kG),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kH,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pp,len(kG),mh,pr,byte_pad,len
  (text),mh,pp,kN,len(kz),len(
  kz),len(text),line_size,data_mode,len(kG),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kH.encode()),tuple(kA.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kG)),("data_bytes",data_bytes),("lines",
  pp),("encoded_chars",mh),("line_breaks",pr),(
  "entity_count",kN),("text_bytes",len(text)),("ampersand_count"
  ,o1),("hash_count",oF),("first_entity_pos",kn),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",nG),("hex_digit_distribution",pN),(
  "other_body_chars",sy),("x_count",x_count),("semicolon_count",
  nz),("body_chars",mh))
 return{"total":total,"header":kF,"preamble":kF,
  "payload":jd,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pv,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pr,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kF,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pr,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pr,"archive_pad_bytes":pr,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pp,mh,pr,mh),
  "trailer_hex":(tuple(kz),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kG),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kG),"main_block":len
  (kG),"file_block":len(kG),"archive_block_bytes":len(
  kG)+len(kz),"dir_offset":len(kG),
  "dir_length":pp,"offsets":(len(kG),),"header_bytes":
  kG,"hent_text":text,"entity_chars":kN,"hent_data":
  payload,"hent_encoded":td}
def jF(byte,mode):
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
def gD(data,mode):
 return"".join(jF(byte,mode)for byte in data).encode("ascii")
def hO(mode):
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
def nX(raw,mode):
 dist=[0]*16;ent=0;first= -1;oP=0;n7=0;tt=0;space=0
 pat=hO(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);n7+=token.count(92);space+=token.count(32)
   digits=m.group(1);lead=len(digits)-len(digits.lstrip(b"0"));tt+=lead
   for c in digits:
    oP+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-n7-oP-space
 return(n7,tt,ent,first,oP,tuple(dist),other,space,
  oP-tt)
def eQ(data,mode,line_size,eol):
 raw=gD(data,mode)
 (n7,tt,ent,first,oP,dist,other,space,se)=nX(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pr=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(n7,tt,ent,first,pr,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oP,
  dist,other,space,se)
 return body,encoded_chars,stats,lines
def jE(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return eQ(data,alphabet_mode,line_size,eol)
def ee(body,mode,line_size,eol,oZ):
 if not body:
  return b""if not oZ else None
 qS=[];pos=0
 for idx,ln in enumerate(oZ):
  s0=body[pos:pos+ln]
  if len(s0)!=ln:
   return None
  pos+=ln;qS.append(s0)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qS:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","minimal","hex4","hex5","hex6space")and row[-
   1:]in(b" ",b"\t"):
   return None
 text=b"".join(qS)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=hO(mode)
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
 back=bytes(out);again,_c,_s,_l=eQ(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def qW(seq,line_size=64,alphabet_mode="primary",jb=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=h3(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,od(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pQ=(data_bits+7)//8;data_bytes=dict_bytes+pQ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pQ*8-data_bits)).to_bytes(pQ,"big")if pQ else b""
  else:
   sym=bytes(pQ)
  payload=dictionary+sym;byte_pad=pQ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kH=(f"-----begin {member_name}-----")
  kA=(f"-----end {member_name}-----")
 else:
  kH=(f"-----BEGIN {member_name}-----")
  kA=(f"-----END {member_name}-----")
 kG=kH.encode()+eol;kz=kA.encode()+eol
 td,mh,stats,lines=jE(payload,alphabet_mode,
  line_size,eol)
 (o1,oF,kN,kn,pr,lE,
  max_line_len,mean_line_len,nG,pN,sy,x_count,
  nz)=stats
 pp=len(lines)
 rP=container_mode in("no_header_footer","header_footer_excluded")
 mH=b""if rP else kG
 mI=b""if rP else kz;body=td+(eol if lines else b"")
 text=mH+body+mI
 split={"header":0 if rP else 8*len(kH),"header_crlf":0 if
  rP else 8*len(eol),"backslash_chars":8*o1,
  "leading_zero_hex_digit_chars":8*oF,"other_hex_digit_chars":8*
  nz,"space_chars":8*x_count,"other_body_chars":8*sy,
  "line_crlfs":8*len(eol)*pr,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if rP else 8*len(kA),"footer_crlf":0 if
  rP else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jd=data_bits;kF=total-jd;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rP:
   if not raw.startswith(kG):
    ok=False
   raw=raw[len(kG):]
   if not raw.endswith(kz):
    ok=False
   raw=raw[:len(raw)-len(kz)]if kz else raw
  iN=raw
  if iN!=body:
   ok=False
  jc=ee(iN,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if jc is None:
   ok=False;jc=b""
  ms=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jc)!=ms:
   ok=False
  if alphabet_mode=="check":
   if len(jc)<4:
    ok=False;jc=b""
   else:
    body,chk=(jc[:-4],jc[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jc=body
  if jc!=payload:
   ok=False
  if len(jc)!=data_bytes:
   ok=False
  fork=jc
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gs=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gs-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mg=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mg+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mg))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kF/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kF\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pv=((0,n,"css",data_mode,n,8*len(kG),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kH,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pp,len(kG),mh,pr,byte_pad,len
  (text),mh,pp,kN,len(kz),len(
  kz),len(text),line_size,data_mode,len(kG),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kH.encode()),tuple(kA.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kG)),("data_bytes",data_bytes),("lines",
  pp),("encoded_chars",mh),("line_breaks",pr),(
  "escape_count",kN),("text_bytes",len(text)),("backslash_count"
  ,o1),("leading_zero_hex_digit_count",oF),(
  "first_escape_pos",kn),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",nG),(
  "hex_digit_distribution",pN),("other_body_chars",sy),(
  "space_count",x_count),("other_hex_digit_count",nz),(
  "body_chars",mh))
 return{"total":total,"header":kF,"preamble":kF,
  "payload":jd,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pv,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pr,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kF,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pr,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pr,"archive_pad_bytes":pr,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pp,mh,pr,mh),
  "trailer_hex":(tuple(kz),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kG),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kG),"main_block":len
  (kG),"file_block":len(kG),"archive_block_bytes":len(
  kG)+len(kz),"dir_offset":len(kG),
  "dir_length":pp,"offsets":(len(kG),),"header_bytes":
  kG,"css_text":text,"escape_chars":kN,"css_data":
  payload,"css_encoded":td}
def lK(byte,mode):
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
def hT(data,mode):
 return"".join(lK(byte,mode)for byte in data).encode("ascii")
def jI(mode):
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
def qz(raw,mode):
 dist=[0]*16;ent=0;first= -1;oP=0;n7=0;u_count=0;brace=0;oH=0
 pat=jI(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);n7+=token.count(92);u_count+=token.count(117)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    oH+=1
   for c in digits:
    oP+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-n7-u_count-brace-oP
 return(n7,u_count,ent,first,oP,tuple(dist),other,brace,
  oH)
def fY(data,mode,line_size,eol):
 raw=hT(data,mode)
 (n7,u_count,ent,first,oP,dist,other,brace,oH)=qz(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pr=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(n7,u_count,ent,first,pr,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oP,
  dist,other,brace,oH)
 return body,encoded_chars,stats,lines
def lJ(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return fY(data,alphabet_mode,line_size,eol)
def eW(body,mode,line_size,eol,oZ):
 if not body:
  return b""if not oZ else None
 qS=[];pos=0
 for idx,ln in enumerate(oZ):
  s0=body[pos:pos+ln]
  if len(s0)!=ln:
   return None
  pos+=ln;qS.append(s0)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qS:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qS)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=jI(mode)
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
 back=bytes(out);again,_c,_s,_l=fY(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def tr(seq,line_size=64,alphabet_mode="primary",jb=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=h3(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,od(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pQ=(data_bits+7)//8;data_bytes=dict_bytes+pQ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pQ*8-data_bits)).to_bytes(pQ,"big")if pQ else b""
  else:
   sym=bytes(pQ)
  payload=dictionary+sym;byte_pad=pQ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kH=(f"-----begin {member_name}-----")
  kA=(f"-----end {member_name}-----")
 else:
  kH=(f"-----BEGIN {member_name}-----")
  kA=(f"-----END {member_name}-----")
 kG=kH.encode()+eol;kz=kA.encode()+eol
 td,mh,stats,lines=lJ(payload,alphabet_mode,
  line_size,eol)
 (o1,oF,kN,kn,pr,lE,
  max_line_len,mean_line_len,nG,pN,sy,x_count,
  nz)=stats
 pp=len(lines)
 rP=container_mode in("no_header_footer","header_footer_excluded")
 mH=b""if rP else kG
 mI=b""if rP else kz;body=td+(eol if lines else b"")
 text=mH+body+mI
 split={"header":0 if rP else 8*len(kH),"header_crlf":0 if
  rP else 8*len(eol),"backslash_chars":8*o1,"u_chars":8*
  oF,"brace_chars":8*x_count,"hex_digit_chars":8*nG,
  "other_body_chars":8*sy,"line_crlfs":8*len(eol)*pr,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if rP else 8*
  len(kA),"footer_crlf":0 if rP else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jd=data_bits;kF=total-jd;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rP:
   if not raw.startswith(kG):
    ok=False
   raw=raw[len(kG):]
   if not raw.endswith(kz):
    ok=False
   raw=raw[:len(raw)-len(kz)]if kz else raw
  iN=raw
  if iN!=body:
   ok=False
  jc=eW(iN,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if jc is None:
   ok=False;jc=b""
  ms=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jc)!=ms:
   ok=False
  if alphabet_mode=="check":
   if len(jc)<4:
    ok=False;jc=b""
   else:
    body,chk=(jc[:-4],jc[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jc=body
  if jc!=payload:
   ok=False
  if len(jc)!=data_bytes:
   ok=False
  fork=jc
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gs=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gs-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mg=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mg+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mg))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kF/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kF\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pv=((0,n,"js",data_mode,n,8*len(kG),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kH,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pp,len(kG),mh,pr,byte_pad,len
  (text),mh,pp,kN,len(kz),len(
  kz),len(text),line_size,data_mode,len(kG),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kH.encode()),tuple(kA.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kG)),("data_bytes",data_bytes),("lines",
  pp),("encoded_chars",mh),("line_breaks",pr),(
  "escape_count",kN),("text_bytes",len(text)),("backslash_count"
  ,o1),("u_count",oF),("first_escape_pos",kn),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",nG),("hex_digit_distribution",pN),(
  "other_body_chars",sy),("brace_count",x_count),(
  "first_hex_digit_one_count",nz),("body_chars",mh))
 return{"total":total,"header":kF,"preamble":kF,
  "payload":jd,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pv,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pr,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kF,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pr,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pr,"archive_pad_bytes":pr,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pp,mh,pr,mh),
  "trailer_hex":(tuple(kz),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kG),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kG),"main_block":len
  (kG),"file_block":len(kG),"archive_block_bytes":len(
  kG)+len(kz),"dir_offset":len(kG),
  "dir_length":pp,"offsets":(len(kG),),"header_bytes":
  kG,"js_text":text,"escape_chars":kN,"js_data":payload
  ,"js_encoded":td}
def gP(byte,mode):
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
def e5(data,mode):
 return"".join(gP(byte,mode)for byte in data).encode("ascii")
def f3(mode):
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
def jM(raw,mode):
 dist=[0]*16;ent=0;first= -1;oP=0;n7=0;x_count=0;brace=0;oH=0
 pat=f3(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);n7+=token.count(92);x_count+=token.count(120)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    oH+=1
   for c in digits:
    oP+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-n7-x_count-brace-oP
 return(n7,x_count,ent,first,oP,tuple(dist),other,brace,
  oH)
def dA(data,mode,line_size,eol):
 raw=e5(data,mode)
 (n7,x_count,ent,first,oP,dist,other,brace,oH)=jM(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pr=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(n7,x_count,ent,first,pr,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oP,
  dist,other,brace,oH)
 return body,encoded_chars,stats,lines
def gO(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dA(data,alphabet_mode,line_size,eol)
def dg(body,mode,line_size,eol,oZ):
 if not body:
  return b""if not oZ else None
 qS=[];pos=0
 for idx,ln in enumerate(oZ):
  s0=body[pos:pos+ln]
  if len(s0)!=ln:
   return None
  pos+=ln;qS.append(s0)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qS:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qS)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=f3(mode)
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
 back=bytes(out);again,_c,_s,_l=dA(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def nw(seq,line_size=64,alphabet_mode="primary",jb=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=h3(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,od(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pQ=(data_bits+7)//8;data_bytes=dict_bytes+pQ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pQ*8-data_bits)).to_bytes(pQ,"big")if pQ else b""
  else:
   sym=bytes(pQ)
  payload=dictionary+sym;byte_pad=pQ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kH=(f"-----begin {member_name}-----")
  kA=(f"-----end {member_name}-----")
 else:
  kH=(f"-----BEGIN {member_name}-----")
  kA=(f"-----END {member_name}-----")
 kG=kH.encode()+eol;kz=kA.encode()+eol
 td,mh,stats,lines=gO(payload,alphabet_mode,
  line_size,eol)
 (o1,oF,kN,kn,pr,lE,
  max_line_len,mean_line_len,nG,pN,sy,x_count,
  nz)=stats
 pp=len(lines)
 rP=container_mode in("no_header_footer","header_footer_excluded")
 mH=b""if rP else kG
 mI=b""if rP else kz;body=td+(eol if lines else b"")
 text=mH+body+mI
 split={"header":0 if rP else 8*len(kH),"header_crlf":0 if
  rP else 8*len(eol),"backslash_chars":8*o1,"x_chars":8*
  oF,"brace_chars":8*x_count,"hex_digit_chars":8*nG,
  "other_body_chars":8*sy,"line_crlfs":8*len(eol)*pr,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if rP else 8*
  len(kA),"footer_crlf":0 if rP else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jd=data_bits;kF=total-jd;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rP:
   if not raw.startswith(kG):
    ok=False
   raw=raw[len(kG):]
   if not raw.endswith(kz):
    ok=False
   raw=raw[:len(raw)-len(kz)]if kz else raw
  iN=raw
  if iN!=body:
   ok=False
  jc=dg(iN,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if jc is None:
   ok=False;jc=b""
  ms=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jc)!=ms:
   ok=False
  if alphabet_mode=="check":
   if len(jc)<4:
    ok=False;jc=b""
   else:
    body,chk=(jc[:-4],jc[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jc=body
  if jc!=payload:
   ok=False
  if len(jc)!=data_bytes:
   ok=False
  fork=jc
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gs=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gs-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mg=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mg+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mg))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kF/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kF\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pv=((0,n,"regex",data_mode,n,8*len(kG),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kH,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pp,len(kG),mh,pr,byte_pad,len
  (text),mh,pp,kN,len(kz),len(
  kz),len(text),line_size,data_mode,len(kG),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kH.encode()),tuple(kA.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kG)),("data_bytes",data_bytes),("lines",
  pp),("encoded_chars",mh),("line_breaks",pr),(
  "escape_count",kN),("text_bytes",len(text)),("backslash_count"
  ,o1),("x_count",oF),("first_escape_pos",kn),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",nG),("hex_digit_distribution",pN),(
  "other_body_chars",sy),("brace_count",x_count),(
  "first_hex_digit_one_count",nz),("body_chars",mh))
 return{"total":total,"header":kF,"preamble":kF,
  "payload":jd,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pv,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pr,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kF,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pr,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pr,"archive_pad_bytes":pr,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pp,mh,pr,mh),
  "trailer_hex":(tuple(kz),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kG),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kG),"main_block":len
  (kG),"file_block":len(kG),"archive_block_bytes":len(
  kG)+len(kz),"dir_offset":len(kG),
  "dir_length":pp,"offsets":(len(kG),),"header_bytes":
  kG,"regex_text":text,"escape_chars":kN,"regex_data":
  payload,"regex_encoded":td}
fG={}
def sL(n):
 if n<0x80:
  return 1
 if n<0x4000:
  return 2
 if n<0x200000:
  return 3
 if n<0x10000000:
  return 4
 return min(9,5+(max(0,n.bit_length()-28)+7)//8)
def hH(packed_bytes,n,coder="lzma2",pn="identifiers",bcj
 =False,kp=False,files=1,folders=None,g9=None,
 iQ=None):
 if folders is None:
  folders=1;g9=[packed_bytes];iQ=[n]
 pack=(1+sL(0)+sL(folders)+1+sum(sL(x)for x in
  g9)+1+1+4*folders+1)
 if coder=="lzma1":
  iB=1+3+sL(5)+5
 elif coder=="copy":
  iB=1+1
 else:
  iB=1+1+sL(1)+1
 if bcj:
  iB+=1+4
 unpack=(1+1+sL(folders)+1+folders*(sL(2 if bcj else 1)+
  iB)+1+sum(sL(x)for x in iQ)+(sL(n)if bcj
  else 0)+1+1+4*folders+1)
 if pn=="none":
  name_prop=0;name_bytes=0
 elif pn=="x":
  name_bytes=4;name_prop=1+sL(1+4*files)+1+4*files
 else:
  name_bytes=24;name_prop=1+sL(1+24*files)+1+24*files
 mC=(1+sL(files)+name_prop+(32 if kp else 0)+1)
 total=1+1+pack+unpack+1+mC+1
 return{"bytes":total,"pack":pack,"unpack":unpack,"files":mC,
  "name_bytes":name_bytes,"name_prop":name_prop}
def k7(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,lg=False,sb=4,coder="lzma2",
 container_mode="primary",pn="identifiers",solid=None,bcj=False,
 kp=False):
 seq=list(seq);n=len(seq);distinct=h3(set(seq));v=len(distinct)
 wlit=max(1,od(v))if v else 0
 oy=chunk_size if coder=="lzma2"else max(1,n)
 l9=[seq[i:i+oy]for i in range(0,n,oy)]if n else[];elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;eJ=0
 lit_bits=rep_bits=exp_bits=0;uncomp_bits=0;fn=0;ja=0
 packed_bits=0;mg=0;decoded=[];ok=True;g9=[]
 for ci,chunk in enumerate(l9):
  base=ci*oy;m=len(chunk)
  if coder=="copy":
   payload=m*wlit;pad=(-payload)%8;kF=0;counts["uncompressed_chunk"]+=1
   mg+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    mg))
   element_bases.append(payload)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   uncomp_bits+=payload;ja+=pad;packed_bits+=payload+pad
   g9.append((payload+pad)//8)
   per_chunk.append((ci,m,"copy","copy",0,kF,payload,pad,0))
   decoded.extend(chunk)
   continue
  raw=[];i=0
  while i<m:
   ell,d=lM(chunk,i,window,max_len,overlap,lg)
   iL=ell<min_match
   if lazy and not iL and i+1<m:
    q6,_dn=lM(chunk,i+1,window,max_len,overlap,lg)
    if q6>=ell+1:
     iL=True
   if iL:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[1,1,1,1]if sb>0 else[];tokens=[];nH=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=2+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    rt=od(ell)
    if sb>0 and arg in ring:
     slot=ring.index(arg);charge=4+rt;tkind="rep_match"
    else:
     slot= -1;charge=20+rt;tkind="explicit_match"
    if sb>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[sb:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   nH+=charge
  if coder=="lzma1":
   choice="lzma";kF=0;payload=nH+32;pad=(-payload)%8;t6=0
   reset="lzma1"
  else:
   i2=nH+32;rF=(-i2)%8;gx=m*wlit
   nK=(-gx)%8
   if 48+i2+rF<=24+gx+nK:
    choice="lzma"
   else:
    choice="uncompressed"
   t6=(24+gx+nK-(48+i2+rF))
   if choice=="lzma":
    kF=48;payload=i2;pad=rF;reset="dict+state+props"
   else:
    kF=24;payload=gx;pad=nK;reset="uncompressed"
    t6= -t6
  chunk_headers+=kF;ja+=pad;packed_bits+=kF+payload+pad
  g9.append((kF+payload+pad+8)//8 if solid==
   "nonsolid"else 0)
  counts[choice+"_chunk"]+=1
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   kF,payload,pad,t6))
  if choice=="lzma":
   eJ+=nH;fn+=32
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1
    if tkind=="literal":
     lit_bits+=charge
    elif tkind=="rep_match":
     rep_bits+=charge
    else:
     exp_bits+=charge
    mg+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,mg))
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
   uncomp_bits+=payload;mg+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    mg))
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
 if solid=="nonsolid"and len(l9)>1:
  end_control=8*len(l9)
 packed_bits+=end_control;packed_bytes=packed_bits//8;files=1
 if solid in("solid","nonsolid"):
  files=max(1,-(-n//4096))if n else 1
 if solid=="nonsolid":
  meta=hH(packed_bytes,n,coder=coder,pn=pn,bcj=
   bcj,kp=kp,files=files,folders=len(l9)or 1,
   g9=g9 or[0],iQ=[len(c)for c in
   l9]or[0])
 else:
  meta=hH(packed_bytes,n,coder=coder,pn=pn,bcj=
   bcj,kp=kp,files=files)
 signature=256;hl=8*meta["bytes"]
 if container_mode=="encoded_header":
  tl=meta["bytes"];hd=24+8*tl+8
  enc=hH(hd//8,tl);oB=1+enc["pack"]+enc["unpack"]+1
  hl=8*oB+hd
  meta=dict(meta,bytes=oB,encoded_header_packed=hd)
 elif container_mode=="no_signature":
  signature=0
 elif container_mode=="no_metadata":
  hl=0
 elif container_mode=="no_container":
  signature=0;hl=0
 hA=eJ+uncomp_bits
 split={"signature":signature,"metadata":hl,"chunk_headers":
  chunk_headers,"tokens":hA,"end_marker":fn,
  "padding":ja,"end_control":end_control}
 total=sum(split.values());payload=hA+fn;header=total-payload
 fixed=total-hA
 if n:
  per=fixed/n
  for t in range(n):
   allocated[t]+=per
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(l9),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"packed_bits":packed_bits,"packed_bytes":
  packed_bytes,"metadata":meta,"lit_bits":lit_bits,"rep_bits":rep_bits,
  "exp_bits":exp_bits,"uncomp_bits":uncomp_bits,"files":files,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
fG={}
def gR(byte,mode):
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
def e6(data,mode):
 return"".join(gR(byte,mode)for byte in data).encode("ascii")
def f4(mode):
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
def jN(raw,mode):
 dist=[0]*16;ent=0;first= -1;oP=0;dollar=0;quote=0;n7=0;u_count=0
 zero=0;one=0;pat=f4(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);n7+=token.count(92);u_count+=token.count(117)
   rest=token.replace(digits,b"",1);zero+=rest.count(48);one+=rest.count(49)
   for c in digits:
    oP+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-n7-u_count-zero-one-oP
 return(dollar,quote,n7,u_count,zero,one,ent,first,oP,tuple
  (dist),other)
def dB(data,mode,line_size,eol):
 raw=e6(data,mode)
 (dollar,quote,n7,u_count,zero,one,ent,first,oP,dist,other)\
  =jN(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pr=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,n7,u_count,zero,one,ent,first,pr,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,oP,dist,other)
 return body,encoded_chars,stats,lines
def gQ(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dB(data,alphabet_mode,line_size,eol)
def dh(body,mode,line_size,eol,oZ):
 if not body:
  return b""if not oZ else None
 qS=[];pos=0
 for idx,ln in enumerate(oZ):
  s0=body[pos:pos+ln]
  if len(s0)!=ln:
   return None
  pos+=ln;qS.append(s0)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qS:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qS)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=f4(mode)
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
 back=bytes(out);again,_c,_s,_l=dB(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def nB(seq,line_size=64,alphabet_mode="primary",jb=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=h3(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,od(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pQ=(data_bits+7)//8;data_bytes=dict_bytes+pQ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pQ*8-data_bits)).to_bytes(pQ,"big")if pQ else b""
  else:
   sym=bytes(pQ)
  payload=dictionary+sym;byte_pad=pQ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kH=(f"-----begin {member_name}-----")
  kA=(f"-----end {member_name}-----")
 else:
  kH=(f"-----BEGIN {member_name}-----")
  kA=(f"-----END {member_name}-----")
 kG=kH.encode()+eol;kz=kA.encode()+eol
 td,mh,stats,lines=gQ(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,o1,u_count,zero_count,one_count,
  kN,kn,pr,lE,max_line_len,mean_line_len
  ,nG,pN,sy)=stats
 pp=len(lines)
 rP=container_mode in("no_header_footer","header_footer_excluded")
 mH=b""if rP else kG
 mI=b""if rP else kz;body=td+(eol if lines else b"")
 text=mH+body+mI
 split={"header":0 if rP else 8*len(kH),"header_crlf":0 if
  rP else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*o1,"u_chars":8*u_count,
  "zero_chars":8*zero_count,"one_chars":8*one_count,"hex_digit_chars":8*
  nG,"other_body_chars":8*sy,"line_crlfs":8*len(eol)*
  pr,"final_crlf":8*len(eol)if lines else 0,"footer":0 if rP
  else 8*len(kA),"footer_crlf":0 if rP else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jd=data_bits;kF=total-jd;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rP:
   if not raw.startswith(kG):
    ok=False
   raw=raw[len(kG):]
   if not raw.endswith(kz):
    ok=False
   raw=raw[:len(raw)-len(kz)]if kz else raw
  iN=raw
  if iN!=body:
   ok=False
  jc=dh(iN,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if jc is None:
   ok=False;jc=b""
  ms=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jc)!=ms:
   ok=False
  if alphabet_mode=="check":
   if len(jc)<4:
    ok=False;jc=b""
   else:
    body,chk=(jc[:-4],jc[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jc=body
  if jc!=payload:
   ok=False
  if len(jc)!=data_bytes:
   ok=False
  fork=jc
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gs=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gs-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mg=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mg+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mg))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kF/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kF\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pv=((0,n,"shell",data_mode,n,8*len(kG),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kH,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pp,len(kG),mh,pr,byte_pad,len
  (text),mh,pp,kN,len(kz),len(
  kz),len(text),line_size,data_mode,len(kG),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kH.encode()),tuple(kA.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kG)),("data_bytes",data_bytes),("lines",
  pp),("encoded_chars",mh),("line_breaks",pr),(
  "escape_count",kN),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",o1)
  ,("u_count",u_count),("zero_count",zero_count),("one_count",one_count),
  ("first_escape_pos",kn),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",nG),(
  "hex_digit_distribution",pN),("other_body_chars",sy),(
  "body_chars",mh))
 return{"total":total,"header":kF,"preamble":kF,
  "payload":jd,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pv,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pr,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kF,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pr,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pr,"archive_pad_bytes":pr,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pp,mh,pr,mh),
  "trailer_hex":(tuple(kz),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kG),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kG),"main_block":len
  (kG),"file_block":len(kG),"archive_block_bytes":len(
  kG)+len(kz),"dir_offset":len(kG),
  "dir_length":pp,"offsets":(len(kG),),"header_bytes":
  kG,"shell_text":text,"escape_chars":kN,"shell_data":
  payload,"shell_encoded":td}
hK=("primary","boundary","check","minimal","twodigit",
 "chrprint")
def gM(byte,mode):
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
def eX(data,mode):
 return"".join(gM(byte,mode)for byte in data).encode("ascii")
def fZ(mode):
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
def jJ(raw,mode):
 np=mode in hK;dist=[0]*(8 if np else 16);ent=0;first= -1
 dollar=0;quote=0;n7=0;u_count=0;x_count=0;kS=0;oP=0
 pat=fZ(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);n7+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if np:
    kS+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oP+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-n7-u_count-x_count-kS-oP
 return(dollar,quote,n7,u_count,x_count,kS,ent,first,
  oP,tuple(dist),other)
def dx(data,mode,line_size,eol):
 raw=eX(data,mode)
 (dollar,quote,n7,u_count,x_count,kS,ent,first,oP,
  dist,other)=jJ(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=gM(byte,mode).encode("ascii")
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
 pr=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,n7,u_count,x_count,kS,ent,first,
  pr,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,oP,dist,other)
 return body,encoded_chars,stats,lines
def gL(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dx(data,alphabet_mode,line_size,eol)
def db(body,mode,line_size,eol,oZ):
 if not body:
  return b""if not oZ else None
 qS=[];pos=0
 for idx,ln in enumerate(oZ):
  s0=body[pos:pos+ln]
  if len(s0)!=ln:
   return None
  pos+=ln;qS.append(s0)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qS:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qS)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=fZ(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in hK:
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
 back=bytes(out);again,_c,_s,_l=dx(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def no(seq,line_size=64,alphabet_mode="primary",jb=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=h3(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,od(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pQ=(data_bits+7)//8;data_bytes=dict_bytes+pQ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pQ*8-data_bits)).to_bytes(pQ,"big")if pQ else b""
  else:
   sym=bytes(pQ)
  payload=dictionary+sym;byte_pad=pQ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kH=(f"-----begin {member_name}-----")
  kA=(f"-----end {member_name}-----")
 else:
  kH=(f"-----BEGIN {member_name}-----")
  kA=(f"-----END {member_name}-----")
 kG=kH.encode()+eol;kz=kA.encode()+eol
 td,mh,stats,lines=gL(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,o1,u_count,x_count,octal_digit_count,
  kN,kn,pr,lE,max_line_len,mean_line_len
  ,nG,pN,sy)=stats
 pp=len(lines)
 rP=container_mode in("no_header_footer","header_footer_excluded")
 mH=b""if rP else kG
 mI=b""if rP else kz;body=td+(eol if lines else b"")
 text=mH+body+mI
 split={"header":0 if rP else 8*len(kH),"header_crlf":0 if
  rP else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*o1,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  nG,"other_body_chars":8*sy,"line_crlfs":8*len(eol)*
  pr,"final_crlf":8*len(eol)if lines else 0,"footer":0 if rP
  else 8*len(kA),"footer_crlf":0 if rP else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jd=data_bits;kF=total-jd;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rP:
   if not raw.startswith(kG):
    ok=False
   raw=raw[len(kG):]
   if not raw.endswith(kz):
    ok=False
   raw=raw[:len(raw)-len(kz)]if kz else raw
  iN=raw
  if iN!=body:
   ok=False
  jc=db(iN,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if jc is None:
   ok=False;jc=b""
  ms=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jc)!=ms:
   ok=False
  if alphabet_mode=="check":
   if len(jc)<4:
    ok=False;jc=b""
   else:
    body,chk=(jc[:-4],jc[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jc=body
  if jc!=payload:
   ok=False
  if len(jc)!=data_bytes:
   ok=False
  fork=jc
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gs=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gs-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mg=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mg+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mg))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kF/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kF\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pv=((0,n,"octal",data_mode,n,8*len(kG),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kH,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pp,len(kG),mh,pr,byte_pad,len
  (text),mh,pp,kN,len(kz),len(
  kz),len(text),line_size,data_mode,len(kG),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kH.encode()),tuple(kA.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kG)),("data_bytes",data_bytes),("lines",
  pp),("encoded_chars",mh),("line_breaks",pr),(
  "escape_count",kN),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",o1)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",kn),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  nG),("digit_distribution",pN),("other_body_chars",
  sy),("body_chars",mh))
 return{"total":total,"header":kF,"preamble":kF,
  "payload":jd,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pv,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pr,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kF,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pr,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pr,"archive_pad_bytes":pr,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pp,mh,pr,mh),
  "trailer_hex":(tuple(kz),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kG),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kG),"main_block":len
  (kG),"file_block":len(kG),"archive_block_bytes":len(
  kG)+len(kz),"dir_offset":len(kG),
  "dir_length":pp,"offsets":(len(kG),),"header_bytes":
  kG,"octal_text":text,"escape_chars":kN,"octal_data":
  payload,"octal_encoded":td}
ea=("octalesc",)
def jH(byte,mode):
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
def gJ(data,mode):
 return"".join(jH(byte,mode)for byte in data).encode("ascii")
def hR(mode):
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
def nZ(raw,mode):
 np=mode in ea;dist=[0]*(8 if np else 16);ent=0
 first= -1;dollar=0;quote=0;n7=0;u_count=0;x_count=0;kS=0;oP=0
 pat=hR(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);n7+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if np:
    kS+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oP+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-n7-u_count-x_count-kS-oP
 return(dollar,quote,n7,u_count,x_count,kS,ent,first,
  oP,tuple(dist),other)
def eU(data,mode,line_size,eol):
 raw=gJ(data,mode)
 (dollar,quote,n7,u_count,x_count,kS,ent,first,oP,
  dist,other)=nZ(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=jH(byte,mode).encode("ascii")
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
 pr=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,n7,u_count,x_count,kS,ent,first,
  pr,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,oP,dist,other)
 return body,encoded_chars,stats,lines
def jG(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return eU(data,alphabet_mode,line_size,eol)
def ej(body,mode,line_size,eol,oZ):
 if not body:
  return b""if not oZ else None
 qS=[];pos=0
 for idx,ln in enumerate(oZ):
  s0=body[pos:pos+ln]
  if len(s0)!=ln:
   return None
  pos+=ln;qS.append(s0)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qS:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qS)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=hR(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in ea:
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
 back=bytes(out);again,_c,_s,_l=eU(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def rj(seq,line_size=64,alphabet_mode="primary",jb=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=h3(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,od(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pQ=(data_bits+7)//8;data_bytes=dict_bytes+pQ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pQ*8-data_bits)).to_bytes(pQ,"big")if pQ else b""
  else:
   sym=bytes(pQ)
  payload=dictionary+sym;byte_pad=pQ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kH=(f"-----begin {member_name}-----")
  kA=(f"-----end {member_name}-----")
 else:
  kH=(f"-----BEGIN {member_name}-----")
  kA=(f"-----END {member_name}-----")
 kG=kH.encode()+eol;kz=kA.encode()+eol
 td,mh,stats,lines=jG(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,o1,u_count,x_count,octal_digit_count,
  kN,kn,pr,lE,max_line_len,mean_line_len
  ,nG,pN,sy)=stats
 pp=len(lines)
 rP=container_mode in("no_header_footer","header_footer_excluded")
 mH=b""if rP else kG
 mI=b""if rP else kz;body=td+(eol if lines else b"")
 text=mH+body+mI
 split={"header":0 if rP else 8*len(kH),"header_crlf":0 if
  rP else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*o1,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  nG,"other_body_chars":8*sy,"line_crlfs":8*len(eol)*
  pr,"final_crlf":8*len(eol)if lines else 0,"footer":0 if rP
  else 8*len(kA),"footer_crlf":0 if rP else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jd=data_bits;kF=total-jd;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rP:
   if not raw.startswith(kG):
    ok=False
   raw=raw[len(kG):]
   if not raw.endswith(kz):
    ok=False
   raw=raw[:len(raw)-len(kz)]if kz else raw
  iN=raw
  if iN!=body:
   ok=False
  jc=ej(iN,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if jc is None:
   ok=False;jc=b""
  ms=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jc)!=ms:
   ok=False
  if alphabet_mode=="check":
   if len(jc)<4:
    ok=False;jc=b""
   else:
    body,chk=(jc[:-4],jc[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jc=body
  if jc!=payload:
   ok=False
  if len(jc)!=data_bytes:
   ok=False
  fork=jc
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gs=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gs-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mg=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mg+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mg))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kF/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kF\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pv=((0,n,"hex",data_mode,n,8*len(kG),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kH,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pp,len(kG),mh,pr,byte_pad,len
  (text),mh,pp,kN,len(kz),len(
  kz),len(text),line_size,data_mode,len(kG),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kH.encode()),tuple(kA.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kG)),("data_bytes",data_bytes),("lines",
  pp),("encoded_chars",mh),("line_breaks",pr),(
  "escape_count",kN),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",o1)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",kn),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  nG),("digit_distribution",pN),("other_body_chars",
  sy),("body_chars",mh))
 return{"total":total,"header":kF,"preamble":kF,
  "payload":jd,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pv,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pr,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kF,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pr,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pr,"archive_pad_bytes":pr,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pp,mh,pr,mh),
  "trailer_hex":(tuple(kz),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kG),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kG),"main_block":len
  (kG),"file_block":len(kG),"archive_block_bytes":len(
  kG)+len(kz),"dir_offset":len(kG),
  "dir_length":pp,"offsets":(len(kG),),"header_bytes":
  kG,"hex_text":text,"escape_chars":kN,"hex_data":
  payload,"hex_encoded":td}
gA=("primary","boundary","check","minimal","prefix0b",
 "grouped","chrprint")
cM=("octalesc",)
def fV(byte,mode):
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
def ed(data,mode):
 return"".join(fV(byte,mode)for byte in data).encode("ascii")
def eO(mode):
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
def fT(m,mode):
 if mode=="grouped":
  return m.group(1)+m.group(2)
 return m.group(1)
def hM(raw,mode):
 j6=mode in gA;np=mode in cM
 if j6:
  dist=[0]*2
 elif np:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;b_count=0;one_count=0;n7=0;zero_count=0;x_count=0
 kS=0;oP=0;iu=0;pat=eO(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=fT(m,mode);b_count+=token.count(98)
   n7+=token.count(92);x_count+=token.count(120)
   if j6:
    iu+=len(digits);zero_count+=digits.count(48)
    one_count+=digits.count(49);dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif np:
    kS+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oP+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-b_count-one_count-n7-zero_count-x_count-kS\
  -oP
 return(b_count,one_count,n7,zero_count,x_count,kS,ent,
  first,oP,tuple(dist),other,iu)
def c8(data,mode,line_size,eol):
 raw=ed(data,mode)
 (b_count,one_count,n7,zero_count,x_count,kS,ent,first,
  oP,dist,other,iu)=hM(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=fV(byte,mode).encode("ascii")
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
 pr=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(b_count,one_count,n7,zero_count,x_count,kS,ent,
  first,pr,encoded_chars,max(phys)if phys else 0,round(sum(phys)/
  len(phys),12)if phys else 0.0,oP,dist,other,iu)
 return body,encoded_chars,stats,lines
def fU(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return c8(data,alphabet_mode,line_size,eol)
def cN(body,mode,line_size,eol,oZ):
 if not body:
  return b""if not oZ else None
 qS=[];pos=0
 for idx,ln in enumerate(oZ):
  s0=body[pos:pos+ln]
  if len(s0)!=ln:
   return None
  pos+=ln;qS.append(s0)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qS:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qS)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=eO(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=fT(m,mode)
   if mode in gA:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in cM:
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
 back=bytes(out);again,_c,_s,_l=c8(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def j5(seq,line_size=64,alphabet_mode="primary",jb=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=h3(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,od(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pQ=(data_bits+7)//8;data_bytes=dict_bytes+pQ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pQ*8-data_bits)).to_bytes(pQ,"big")if pQ else b""
  else:
   sym=bytes(pQ)
  payload=dictionary+sym;byte_pad=pQ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kH=(f"-----begin {member_name}-----")
  kA=(f"-----end {member_name}-----")
 else:
  kH=(f"-----BEGIN {member_name}-----")
  kA=(f"-----END {member_name}-----")
 kG=kH.encode()+eol;kz=kA.encode()+eol
 td,mh,stats,lines=fU(payload,alphabet_mode,
  line_size,eol)
 (b_count,one_count,o1,zero_count,x_count,octal_digit_count,
  kN,kn,pr,lE,max_line_len,mean_line_len
  ,nG,pN,sy,binary_digit_count)=stats
 pp=len(lines)
 rP=container_mode in("no_header_footer","header_footer_excluded")
 mH=b""if rP else kG
 mI=b""if rP else kz;body=td+(eol if lines else b"")
 text=mH+body+mI
 split={"header":0 if rP else 8*len(kH),"header_crlf":0 if
  rP else 8*len(eol),"b_chars":8*b_count,"one_bit_chars":8*
  one_count,"backslash_chars":8*o1,"zero_bit_chars":8*zero_count,
  "x_chars":8*x_count,"octal_digit_chars":8*octal_digit_count,
  "hex_digit_chars":8*nG,"other_body_chars":8*sy,
  "line_crlfs":8*len(eol)*pr,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if rP else 8*len(kA),"footer_crlf":0 if
  rP else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jd=data_bits;kF=total-jd;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rP:
   if not raw.startswith(kG):
    ok=False
   raw=raw[len(kG):]
   if not raw.endswith(kz):
    ok=False
   raw=raw[:len(raw)-len(kz)]if kz else raw
  iN=raw
  if iN!=body:
   ok=False
  jc=cN(iN,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if jc is None:
   ok=False;jc=b""
  ms=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jc)!=ms:
   ok=False
  if alphabet_mode=="check":
   if len(jc)<4:
    ok=False;jc=b""
   else:
    body,chk=(jc[:-4],jc[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jc=body
  if jc!=payload:
   ok=False
  if len(jc)!=data_bytes:
   ok=False
  fork=jc
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gs=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gs-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mg=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mg+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mg))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kF/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kF\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pv=((0,n,"binary",data_mode,n,8*len(kG),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kH,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pp,len(kG),mh,pr,byte_pad,len
  (text),mh,pp,kN,len(kz),len(
  kz),len(text),line_size,data_mode,len(kG),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kH.encode()),tuple(kA.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kG)),("data_bytes",data_bytes),("lines",
  pp),("encoded_chars",mh),("line_breaks",pr),(
  "escape_count",kN),("text_bytes",len(text)),("b_count",b_count
  ),("one_count",one_count),("backslash_count",o1),("zero_count",
  zero_count),("x_count",x_count),("octal_digit_count",octal_digit_count)
  ,("first_escape_pos",kn),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",nG),(
  "digit_distribution",pN),("other_body_chars",sy),(
  "body_chars",mh),("binary_digit_count",binary_digit_count))
 return{"total":total,"header":kF,"preamble":kF,
  "payload":jd,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pv,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pr,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kF,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pr,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pr,"archive_pad_bytes":pr,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pp,mh,pr,mh),
  "trailer_hex":(tuple(kz),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kG),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kG),"main_block":len
  (kG),"file_block":len(kG),"archive_block_bytes":len(
  kG)+len(kz),"dir_offset":len(kG),
  "dir_length":pp,"offsets":(len(kG),),"header_bytes":
  kG,"binary_text":text,"escape_chars":kN,"binary_data"
  :payload,"binary_encoded":td}
fC=("primary","boundary","check","minimal","chrprint")
ct=("primary","boundary","check","minimal","chrprint",
 "dent")
ca=("binesc",)
cu=("octalesc",)
def eT(byte,mode):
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
def du(data,mode):
 return"".join(eT(byte,mode)for byte in data).encode("ascii"
  )
def ef(mode):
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
def eR(m,mode):
 return m.group(1)
def gE(raw,mode):
 iH=mode in ct;j6=mode in ca
 np=mode in cu
 if iH:
  dist=[0]*10
 elif j6:
  dist=[0]*2
 elif np:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;d_count=0;decimal_digit_count=0;n7=0;binary_digit_count=0
 x_count=0;kS=0;oP=0;pat=ef(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=eR(m,mode);d_count+=token.count(100)
   n7+=token.count(92);x_count+=token.count(120)
   if iH:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif j6:
    binary_digit_count+=len(digits);dist[0]+=digits.count(48)
    dist[1]+=digits.count(49)
   elif np:
    kS+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oP+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-d_count-decimal_digit_count-n7-binary_digit_count-x_count\
  -kS-oP
 total_digit_count=decimal_digit_count+binary_digit_count+kS+oP
 return(d_count,decimal_digit_count,n7,binary_digit_count,x_count,
  kS,ent,first,oP,tuple(dist),other,total_digit_count)
def cO(data,mode,line_size,eol):
 raw=du(data,mode)
 (d_count,decimal_digit_count,n7,binary_digit_count,x_count,
  kS,ent,first,oP,dist,other,total_digit_count)=gE(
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
 pr=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(d_count,decimal_digit_count,n7,binary_digit_count,x_count,
  kS,ent,first,pr,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,oP,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def eS(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cO(data,alphabet_mode,line_size,eol)
def cz(body,mode,line_size,eol,oZ):
 if not body:
  return b""if not oZ else None
 qS=[];pos=0
 for idx,ln in enumerate(oZ):
  s0=body[pos:pos+ln]
  if len(s0)!=ln:
   return None
  pos+=ln;qS.append(s0)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qS:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qS)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=ef(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=eR(m,mode)
   if mode in fC:
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in ca:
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
 back=bytes(out);again,_c,_s,_l=cO(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def iG(seq,line_size=64,alphabet_mode="primary",jb=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=h3(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,od(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pQ=(data_bits+7)//8;data_bytes=dict_bytes+pQ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pQ*8-data_bits)).to_bytes(pQ,"big")if pQ else b""
  else:
   sym=bytes(pQ)
  payload=dictionary+sym;byte_pad=pQ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kH=(f"-----begin {member_name}-----")
  kA=(f"-----end {member_name}-----")
 else:
  kH=(f"-----BEGIN {member_name}-----")
  kA=(f"-----END {member_name}-----")
 kG=kH.encode()+eol;kz=kA.encode()+eol
 td,mh,stats,lines=eS(payload,alphabet_mode,
  line_size,eol)
 (d_count,decimal_digit_count,o1,binary_digit_count,x_count,
  octal_digit_count,kN,kn,pr,lE,
  max_line_len,mean_line_len,nG,pN,sy,
  total_digit_count)=stats
 pp=len(lines)
 rP=container_mode in("no_header_footer","header_footer_excluded")
 mH=b""if rP else kG
 mI=b""if rP else kz;body=td+(eol if lines else b"")
 text=mH+body+mI
 split={"header":0 if rP else 8*len(kH),"header_crlf":0 if
  rP else 8*len(eol),"d_chars":8*d_count,"decimal_digit_chars":8*
  decimal_digit_count,"backslash_chars":8*o1,"binary_digit_chars":
  8*binary_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*nG,"other_body_chars":8*
  sy,"line_crlfs":8*len(eol)*pr,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if rP else 8*len(kA),
  "footer_crlf":0 if rP else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jd=data_bits;kF=total-jd;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rP:
   if not raw.startswith(kG):
    ok=False
   raw=raw[len(kG):]
   if not raw.endswith(kz):
    ok=False
   raw=raw[:len(raw)-len(kz)]if kz else raw
  iN=raw
  if iN!=body:
   ok=False
  jc=cz(iN,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if jc is None:
   ok=False;jc=b""
  ms=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jc)!=ms:
   ok=False
  if alphabet_mode=="check":
   if len(jc)<4:
    ok=False;jc=b""
   else:
    body,chk=(jc[:-4],jc[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jc=body
  if jc!=payload:
   ok=False
  if len(jc)!=data_bytes:
   ok=False
  fork=jc
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gs=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gs-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mg=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mg+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mg))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kF/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kF\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pv=((0,n,"decimal",data_mode,n,8*len(kG),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kH,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pp,len(kG),mh,pr,byte_pad,len
  (text),mh,pp,kN,len(kz),len(
  kz),len(text),line_size,data_mode,len(kG),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kH.encode()),tuple(kA.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kG)),("data_bytes",data_bytes),("lines",
  pp),("encoded_chars",mh),("line_breaks",pr),(
  "escape_count",kN),("text_bytes",len(text)),("d_count",d_count
  ),("decimal_digit_count",decimal_digit_count),("backslash_count",
  o1),("binary_digit_count",binary_digit_count),("x_count",x_count
  ),("octal_digit_count",octal_digit_count),("first_escape_pos",
  kn),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",nG),("digit_distribution",
  pN),("other_body_chars",sy),("body_chars",mh),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":kF,"preamble":kF,
  "payload":jd,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pv,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pr,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kF,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pr,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pr,"archive_pad_bytes":pr,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pp,mh,pr,mh),
  "trailer_hex":(tuple(kz),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kG),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kG),"main_block":len
  (kG),"file_block":len(kG),"archive_block_bytes":len(
  kG)+len(kz),"dir_offset":len(kG),
  "dir_length":pp,"offsets":(len(kG),),"header_bytes":
  kG,"decimal_text":text,"escape_chars":kN,
  "decimal_data":payload,"decimal_encoded":td}
fJ=("primary","boundary","check","minimal","chrprint")
cx=("primary","boundary","check","minimal","chrprint")
bU=("descesc","dent")
cd=("binesc",)
cy=("octalesc",)
def e7(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def ep(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def e9(byte,mode):
 if mode=="minimal":
  return"\\t"+ep(byte)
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
  return"\\t"+e7(byte)
 return"\\t"+e7(byte)
def dC(data,mode):
 return"".join(e9(byte,mode)for byte in data).encode("ascii"
  )
def eq(mode):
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
def di(m,mode):
 return m.group(1)
def gT(raw,mode):
 jr=mode in cx
 iH=mode in bU
 j6=mode in cd;np=mode in cy
 if jr:
  dist=[0]*3
 elif iH:
  dist=[0]*10
 elif j6:
  dist=[0]*2
 elif np:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;t_count=0;ternary_digit_count=0;n7=0;decimal_digit_count=0
 x_count=0;kS=0;oP=0;pat=eq(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=di(m,mode)
   t_count+=token.count(116);n7+=token.count(92);x_count+=token.count(120)
   if jr:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif iH:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif j6:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif np:
    kS+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oP+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-t_count-ternary_digit_count-n7-decimal_digit_count\
  -x_count-kS-oP
 total_digit_count=ternary_digit_count+decimal_digit_count+kS+oP
 return(t_count,ternary_digit_count,n7,decimal_digit_count,x_count
  ,kS,ent,first,oP,tuple(dist),other,total_digit_count)
def cT(data,mode,line_size,eol):
 raw=dC(data,mode)
 (t_count,ternary_digit_count,n7,decimal_digit_count,x_count,
  kS,ent,first,oP,dist,other,total_digit_count)=gT(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=e9(byte,mode).encode("ascii")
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
 pr=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(t_count,ternary_digit_count,n7,decimal_digit_count,x_count
  ,kS,ent,first,pr,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,oP,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def e8(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cT(data,alphabet_mode,line_size,eol)
def cC(body,mode,line_size,eol,oZ):
 if not body:
  return b""if not oZ else None
 qS=[];pos=0
 for idx,ln in enumerate(oZ):
  s0=body[pos:pos+ln]
  if len(s0)!=ln:
   return None
  pos+=ln;qS.append(s0)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qS:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qS)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=eq(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=di(m,mode)
   if mode in fJ:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in cd:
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
 back=bytes(out);again,_c,_s,_l=cT(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def jq(seq,line_size=64,alphabet_mode="primary",jb=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=h3(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,od(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pQ=(data_bits+7)//8;data_bytes=dict_bytes+pQ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pQ*8-data_bits)).to_bytes(pQ,"big")if pQ else b""
  else:
   sym=bytes(pQ)
  payload=dictionary+sym;byte_pad=pQ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kH=(f"-----begin {member_name}-----")
  kA=(f"-----end {member_name}-----")
 else:
  kH=(f"-----BEGIN {member_name}-----")
  kA=(f"-----END {member_name}-----")
 kG=kH.encode()+eol;kz=kA.encode()+eol
 td,mh,stats,lines=e8(payload,alphabet_mode,
  line_size,eol)
 (t_count,ternary_digit_count,o1,decimal_digit_count,x_count,
  octal_digit_count,kN,kn,pr,lE,
  max_line_len,mean_line_len,nG,pN,sy,
  total_digit_count)=stats
 pp=len(lines)
 rP=container_mode in("no_header_footer","header_footer_excluded")
 mH=b""if rP else kG
 mI=b""if rP else kz;body=td+(eol if lines else b"")
 text=mH+body+mI
 split={"header":0 if rP else 8*len(kH),"header_crlf":0 if
  rP else 8*len(eol),"t_chars":8*t_count,"ternary_digit_chars":8*
  ternary_digit_count,"backslash_chars":8*o1,"decimal_digit_chars"
  :8*decimal_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*nG,"other_body_chars":8*
  sy,"line_crlfs":8*len(eol)*pr,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if rP else 8*len(kA),
  "footer_crlf":0 if rP else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jd=data_bits;kF=total-jd;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rP:
   if not raw.startswith(kG):
    ok=False
   raw=raw[len(kG):]
   if not raw.endswith(kz):
    ok=False
   raw=raw[:len(raw)-len(kz)]if kz else raw
  iN=raw
  if iN!=body:
   ok=False
  jc=cC(iN,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if jc is None:
   ok=False;jc=b""
  ms=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jc)!=ms:
   ok=False
  if alphabet_mode=="check":
   if len(jc)<4:
    ok=False;jc=b""
   else:
    body,chk=(jc[:-4],jc[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jc=body
  if jc!=payload:
   ok=False
  if len(jc)!=data_bytes:
   ok=False
  fork=jc
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gs=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gs-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mg=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mg+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mg))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kF/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kF\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pv=((0,n,"ternary",data_mode,n,8*len(kG),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kH,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pp,len(kG),mh,pr,byte_pad,len
  (text),mh,pp,kN,len(kz),len(
  kz),len(text),line_size,data_mode,len(kG),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kH.encode()),tuple(kA.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kG)),("data_bytes",data_bytes),("lines",
  pp),("encoded_chars",mh),("line_breaks",pr),(
  "escape_count",kN),("text_bytes",len(text)),("t_count",t_count
  ),("ternary_digit_count",ternary_digit_count),("backslash_count",
  o1),("decimal_digit_count",decimal_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  kn),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",nG),("digit_distribution",
  pN),("other_body_chars",sy),("body_chars",mh),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":kF,"preamble":kF,
  "payload":jd,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pv,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pr,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kF,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pr,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pr,"archive_pad_bytes":pr,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pp,mh,pr,mh),
  "trailer_hex":(tuple(kz),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kG),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kG),"main_block":len
  (kG),"file_block":len(kG),"archive_block_bytes":len(
  kG)+len(kz),"dir_offset":len(kG),
  "dir_length":pp,"offsets":(len(kG),),"header_bytes":
  kG,"ternary_text":text,"escape_chars":kN,
  "ternary_data":payload,"ternary_encoded":td}
dt=("primary","boundary","check","minimal","chrprint")
bK=("primary","boundary","check","minimal",
 "chrprint")
bE=("ternesc",)
bD=("descesc","dent")
bH=("binesc",)
bL=("octalesc",)
def dc(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def cQ(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def bA(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def de(byte,mode):
 if mode=="minimal":
  return"\\q"+cQ(byte)
 if mode=="ternesc":
  return"\\t"+bA(byte)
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
  return"\\q"+dc(byte)
 return"\\q"+dc(byte)
def cA(data,mode):
 return"".join(de(byte,mode)for byte in data).encode(
  "ascii")
def cR(mode):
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
def ce(m,mode):
 return m.group(1)
def em(raw,mode):
 fw=mode in bK
 jr=mode in bE
 iH=mode in bD
 j6=mode in bH
 np=mode in bL
 if fw:
  dist=[0]*4
 elif jr:
  dist=[0]*3
 elif iH:
  dist=[0]*10
 elif j6:
  dist=[0]*2
 elif np:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;q_count=0;quaternary_digit_count=0;n7=0;ternary_digit_count=0
 x_count=0;kS=0;oP=0;pat=cR(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=ce(m,mode)
   q_count+=token.count(113);n7+=token.count(92);x_count+=token.count(120)
   if fw:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif jr:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif iH:
    for c in digits:
     dist[c-48]+=1
   elif j6:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif np:
    kS+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oP+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-q_count-quaternary_digit_count-n7-ternary_digit_count\
  -x_count-kS-oP
 total_digit_count=quaternary_digit_count+ternary_digit_count+kS\
  +oP
 return(q_count,quaternary_digit_count,n7,ternary_digit_count,
  x_count,kS,ent,first,oP,tuple(dist),other,
  total_digit_count)
def b4(data,mode,line_size,eol):
 raw=cA(data,mode)
 (q_count,quaternary_digit_count,n7,ternary_digit_count,x_count,
  kS,ent,first,oP,dist,other,total_digit_count)=em(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=de(byte,mode).encode("ascii")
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
 pr=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(q_count,quaternary_digit_count,n7,ternary_digit_count,
  x_count,kS,ent,first,pr,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oP,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def dd(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return b4(data,alphabet_mode,line_size,eol)
def bM(body,mode,line_size,eol,oZ):
 if not body:
  return b""if not oZ else None
 qS=[];pos=0
 for idx,ln in enumerate(oZ):
  s0=body[pos:pos+ln]
  if len(s0)!=ln:
   return None
  pos+=ln;qS.append(s0)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qS:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qS)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=cR(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=ce(m,mode)
   if mode in dt:
    value=int(digits,4)
   elif mode in bE:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in bH:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in bL:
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
 back=bytes(out);again,_c,_s,_l=b4(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def fv(seq,line_size=64,alphabet_mode="primary",jb
 ="primary",line_mode="crlf",label_mode="primary",container_mode=
 "primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=h3(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,od(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pQ=(data_bits+7)//8;data_bytes=dict_bytes+pQ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pQ*8-data_bits)).to_bytes(pQ,"big")if pQ else b""
  else:
   sym=bytes(pQ)
  payload=dictionary+sym;byte_pad=pQ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kH=(f"-----begin {member_name}-----")
  kA=(f"-----end {member_name}-----")
 else:
  kH=(f"-----BEGIN {member_name}-----")
  kA=(f"-----END {member_name}-----")
 kG=kH.encode()+eol;kz=kA.encode()+eol
 td,mh,stats,lines=dd(payload,alphabet_mode,
  line_size,eol)
 (q_count,quaternary_digit_count,o1,ternary_digit_count,x_count,
  octal_digit_count,kN,kn,pr,lE,
  max_line_len,mean_line_len,nG,pN,sy,
  total_digit_count)=stats
 pp=len(lines)
 rP=container_mode in("no_header_footer","header_footer_excluded")
 mH=b""if rP else kG
 mI=b""if rP else kz;body=td+(eol if lines else b"")
 text=mH+body+mI
 split={"header":0 if rP else 8*len(kH),"header_crlf":0 if
  rP else 8*len(eol),"q_chars":8*q_count,"quaternary_digit_chars":8
  *quaternary_digit_count,"backslash_chars":8*o1,
  "ternary_digit_chars":8*ternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*nG,
  "other_body_chars":8*sy,"line_crlfs":8*len(eol)*pr,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if rP else 8*
  len(kA),"footer_crlf":0 if rP else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jd=data_bits;kF=total-jd;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rP:
   if not raw.startswith(kG):
    ok=False
   raw=raw[len(kG):]
   if not raw.endswith(kz):
    ok=False
   raw=raw[:len(raw)-len(kz)]if kz else raw
  iN=raw
  if iN!=body:
   ok=False
  jc=bM(iN,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if jc is None:
   ok=False;jc=b""
  ms=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jc)!=ms:
   ok=False
  if alphabet_mode=="check":
   if len(jc)<4:
    ok=False;jc=b""
   else:
    body,chk=(jc[:-4],jc[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jc=body
  if jc!=payload:
   ok=False
  if len(jc)!=data_bytes:
   ok=False
  fork=jc
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gs=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gs-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mg=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mg+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mg))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kF/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kF\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pv=((0,n,"quaternary",data_mode,n,8*len(kG),8*data_bytes
  ,byte_pad,data_bytes),)
 header_vals=(kH,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pp,len(kG),mh,pr,byte_pad,len
  (text),mh,pp,kN,len(kz),len(
  kz),len(text),line_size,data_mode,len(kG),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kH.encode()),tuple(kA.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kG)),("data_bytes",data_bytes),("lines",
  pp),("encoded_chars",mh),("line_breaks",pr),(
  "escape_count",kN),("text_bytes",len(text)),("q_count",q_count
  ),("quaternary_digit_count",quaternary_digit_count),("backslash_count",
  o1),("ternary_digit_count",ternary_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  kn),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",nG),("digit_distribution",
  pN),("other_body_chars",sy),("body_chars",mh),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":kF,"preamble":kF,
  "payload":jd,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pv,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pr,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kF,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pr,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pr,"archive_pad_bytes":pr,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pp,mh,pr,mh),
  "trailer_hex":(tuple(kz),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kG),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kG),"main_block":len
  (kG),"file_block":len(kG),"archive_block_bytes":len(
  kG)+len(kz),"dir_offset":len(kG),
  "dir_length":pp,"offsets":(len(kG),),"header_bytes":
  kG,"quaternary_text":text,"escape_chars":kN,
  "quaternary_data":payload,"quaternary_encoded":td}
fH=("primary","boundary","check","minimal","chrprint")
cv=("primary","boundary","check","minimal","chrprint")
bF=("quatesc",)
bT=("ternesc",)
bS=("descesc","dent")
cb=("binesc",)
cw=("octalesc",)
def e0(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def en(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def bB(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def bN(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def e2(byte,mode):
 if mode=="minimal":
  return"\\5"+en(byte)
 if mode=="quatesc":
  return"\\q"+bB(byte)
 if mode=="ternesc":
  return"\\t"+bN(byte)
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
  return"\\5"+e0(byte)
 return"\\5"+e0(byte)
def dz(data,mode):
 return"".join(e2(byte,mode)for byte in data).encode("ascii"
  )
def eo(mode):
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
def df(m,mode):
 return m.group(1)
def gN(raw,mode):
 jg=mode in cv
 fw=mode in bF
 jr=mode in bT
 iH=mode in bS
 j6=mode in cb;np=mode in cw
 if jg:
  dist=[0]*5
 elif fw:
  dist=[0]*4
 elif jr:
  dist=[0]*3
 elif iH:
  dist=[0]*10
 elif j6:
  dist=[0]*2
 elif np:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;five_count=0;senary_digit_count=0;n7=0
 quaternary_digit_count=0;x_count=0;kS=0;oP=0
 pat=eo(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=df(m,mode)
   if jg:
    five_count+=token.count(53)
   n7+=token.count(92);x_count+=token.count(120)
   if jg:
    senary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif fw:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif jr:
    for c in digits:
     dist[c-48]+=1
   elif iH:
    for c in digits:
     dist[c-48]+=1
   elif j6:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif np:
    kS+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oP+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-five_count-senary_digit_count-n7-quaternary_digit_count\
  -x_count-kS-oP
 total_digit_count=senary_digit_count+quaternary_digit_count+kS+oP
 return(five_count,senary_digit_count,n7,quaternary_digit_count,
  x_count,kS,ent,first,oP,tuple(dist),other,
  total_digit_count)
def cS(data,mode,line_size,eol):
 raw=dz(data,mode)
 (five_count,senary_digit_count,n7,quaternary_digit_count,x_count,
  kS,ent,first,oP,dist,other,total_digit_count)=gN(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=e2(byte,mode).encode("ascii")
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
 pr=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(five_count,senary_digit_count,n7,quaternary_digit_count,
  x_count,kS,ent,first,pr,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oP,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def e1(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cS(data,alphabet_mode,line_size,eol)
def cB(body,mode,line_size,eol,oZ):
 if not body:
  return b""if not oZ else None
 qS=[];pos=0
 for idx,ln in enumerate(oZ):
  s0=body[pos:pos+ln]
  if len(s0)!=ln:
   return None
  pos+=ln;qS.append(s0)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qS:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qS)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=eo(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=df(m,mode)
   if mode in fH:
    value=int(digits,5)
   elif mode in bF:
    value=int(digits,4)
   elif mode in bT:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in cb:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in cw:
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
def jf(seq,line_size=64,alphabet_mode="primary",jb=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=h3(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,od(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pQ=(data_bits+7)//8;data_bytes=dict_bytes+pQ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pQ*8-data_bits)).to_bytes(pQ,"big")if pQ else b""
  else:
   sym=bytes(pQ)
  payload=dictionary+sym;byte_pad=pQ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kH=(f"-----begin {member_name}-----")
  kA=(f"-----end {member_name}-----")
 else:
  kH=(f"-----BEGIN {member_name}-----")
  kA=(f"-----END {member_name}-----")
 kG=kH.encode()+eol;kz=kA.encode()+eol
 td,mh,stats,lines=e1(payload,alphabet_mode,
  line_size,eol)
 (five_count,senary_digit_count,o1,quaternary_digit_count,x_count,
  octal_digit_count,kN,kn,pr,lE,
  max_line_len,mean_line_len,nG,pN,sy,
  total_digit_count)=stats
 pp=len(lines)
 rP=container_mode in("no_header_footer","header_footer_excluded")
 mH=b""if rP else kG
 mI=b""if rP else kz;body=td+(eol if lines else b"")
 text=mH+body+mI
 split={"header":0 if rP else 8*len(kH),"header_crlf":0 if
  rP else 8*len(eol),"five_chars":8*five_count,"senary_digit_chars"
  :8*senary_digit_count,"backslash_chars":8*o1,
  "quaternary_digit_chars":8*quaternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*nG,
  "other_body_chars":8*sy,"line_crlfs":8*len(eol)*pr,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if rP else 8*
  len(kA),"footer_crlf":0 if rP else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jd=data_bits;kF=total-jd;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rP:
   if not raw.startswith(kG):
    ok=False
   raw=raw[len(kG):]
   if not raw.endswith(kz):
    ok=False
   raw=raw[:len(raw)-len(kz)]if kz else raw
  iN=raw
  if iN!=body:
   ok=False
  jc=cB(iN,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if jc is None:
   ok=False;jc=b""
  ms=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jc)!=ms:
   ok=False
  if alphabet_mode=="check":
   if len(jc)<4:
    ok=False;jc=b""
   else:
    body,chk=(jc[:-4],jc[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jc=body
  if jc!=payload:
   ok=False
  if len(jc)!=data_bytes:
   ok=False
  fork=jc
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gs=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gs-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mg=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mg+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mg))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kF/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kF\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pv=((0,n,"quinary",data_mode,n,8*len(kG),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kH,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pp,len(kG),mh,pr,byte_pad,len
  (text),mh,pp,kN,len(kz),len(
  kz),len(text),line_size,data_mode,len(kG),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kH.encode()),tuple(kA.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kG)),("data_bytes",data_bytes),("lines",
  pp),("encoded_chars",mh),("line_breaks",pr),(
  "escape_count",kN),("text_bytes",len(text)),("five_count",
  five_count),("senary_digit_count",senary_digit_count),(
  "backslash_count",o1),("quaternary_digit_count",
  quaternary_digit_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",kn),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  nG),("digit_distribution",pN),("other_body_chars",
  sy),("body_chars",mh),("total_digit_count",
  total_digit_count))
 return{"total":total,"header":kF,"preamble":kF,
  "payload":jd,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pv,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pr,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kF,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pr,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pr,"archive_pad_bytes":pr,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pp,mh,pr,mh),
  "trailer_hex":(tuple(kz),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kG),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kG),"main_block":len
  (kG),"file_block":len(kG),"archive_block_bytes":len(
  kG)+len(kz),"dir_offset":len(kG),
  "dir_length":pp,"offsets":(len(kG),),"header_bytes":
  kG,"quinary_text":text,"escape_chars":kN,
  "quinary_data":payload,"quinary_encoded":td}
def cJ(seq,line_size=64,alphabet_mode="primary",
 jb="primary",line_mode="crlf",label_mode="primary",
 container_mode="primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=h3(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,od(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pQ=(data_bits+7)//8;data_bytes=dict_bytes+pQ
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pQ*8-data_bits)).to_bytes(pQ,"big")if pQ else b""
  else:
   sym=bytes(pQ)
  payload=dictionary+sym;byte_pad=pQ*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kH=(f"-----begin {member_name}-----")
  kA=(f"-----end {member_name}-----")
 else:
  kH=(f"-----BEGIN {member_name}-----")
  kA=(f"-----END {member_name}-----")
 kG=kH.encode()+eol;kz=kA.encode()+eol
 td,mh,stats,lines=bP(payload,
  alphabet_mode,line_size,eol)
 (x_marker_count,triquadragesary_digit_count,o1,
  duoquadragesary_digit_count,x_count,octal_digit_count,kN,
  kn,pr,lE,max_line_len,mean_line_len,nG,
  pN,sy,total_digit_count)=stats
 pp=len(lines)
 rP=container_mode in("no_header_footer","header_footer_excluded")
 mH=b""if rP else kG
 mI=b""if rP else kz;body=td+(eol if lines else b"")
 text=mH+body+mI
 split={"header":0 if rP else 8*len(kH),"header_crlf":0 if
  rP else 8*len(eol),"x_marker_chars":8*x_marker_count,
  "triquadragesary_digit_chars":8*triquadragesary_digit_count,
  "backslash_chars":8*o1,"duoquadragesary_digit_chars":8*
  duoquadragesary_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*nG,"other_body_chars":8*
  sy,"line_crlfs":8*len(eol)*pr,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if rP else 8*len(kA),
  "footer_crlf":0 if rP else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jd=data_bits;kF=total-jd;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rP:
   if not raw.startswith(kG):
    ok=False
   raw=raw[len(kG):]
   if not raw.endswith(kz):
    ok=False
   raw=raw[:len(raw)-len(kz)]if kz else raw
  iN=raw
  if iN!=body:
   ok=False
  jc=by(iN,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if jc is None:
   ok=False;jc=b""
  ms=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jc)!=ms:
   ok=False
  if alphabet_mode=="check":
   if len(jc)<4:
    ok=False;jc=b""
   else:
    body,chk=(jc[:-4],jc[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jc=body
  if jc!=payload:
   ok=False
  if len(jc)!=data_bytes:
   ok=False
  fork=jc
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gs=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gs-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mg=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mg+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mg))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kF/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kF\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pv=((0,n,"icosididary",data_mode,n,8*len(kG),8*
  data_bytes,byte_pad,data_bytes),)
 header_vals=(kH,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pp,len(kG),mh,pr,byte_pad,len
  (text),mh,pp,kN,len(kz),len(
  kz),len(text),line_size,data_mode,len(kG),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kH.encode()),tuple(kA.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kG)),("data_bytes",data_bytes),("lines",
  pp),("encoded_chars",mh),("line_breaks",pr),(
  "escape_count",kN),("text_bytes",len(text)),("x_marker_count",
  x_marker_count),("triquadragesary_digit_count",
  triquadragesary_digit_count),("backslase_count",o1),(
  "duoquadragesary_digit_count",duoquadragesary_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  kn),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",nG),("digit_distribution",
  pN),("other_body_chars",sy),("body_chars",mh),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":kF,"preamble":kF,
  "payload":jd,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pv,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pr,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kF,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pr,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pr,"archive_pad_bytes":pr,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pp,mh,pr,mh),
  "trailer_hex":(tuple(kz),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kG),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kG),"main_block":len
  (kG),"file_block":len(kG),"archive_block_bytes":len(
  kG)+len(kz),"dir_offset":len(kG),
  "dir_length":pp,"offsets":(len(kG),),"header_bytes":
  kG,"triquadragesary_text":text,"escape_chars":kN,
  "triquadragesary_data":payload,"triquadragesary_encoded":td}
def bR(ids):
 key=tuple(ids)
 if key in fG:
  return fG[key]
 result=a8(list(ids));fG[key]=result
 return result
def a8(ids):
 freq=kB(ids);n,v=len(ids),len(freq);vk=vk_of(freq)
 freqs=list(freq.values());v1,v2=vk.get(1,0),vk.get(2,0)
 h=eG(freq)if n else 0.0;h_bits=h/math.log(2)
 ln_v=math.log(v)if v>1 else 0.0;even=ratio(h,ln_v)
 plugin=(r12(h),r12(h_bits),r12(h/math.log(10)),r12(math.exp(h))if n else
  0.0,r12(even),r12(1-even)if ln_v>0 else 0.0,r12(ln_v-h)if v else 0.0)
 core=cJ(ids)
 cg=float(cJ(ids,alphabet_mode=
  "duoquadragesc")["total"])
 b6=float(cJ(ids,alphabet_mode=
  "henaquadragesc")["total"])
 dr=float(cJ(ids,alphabet_mode=
  "quadragesc")["total"])
 b5=float(cJ(ids,alphabet_mode=
  "enneatriacontesc")["total"])
 cn=float(cJ(ids,alphabet_mode=
  "octatriacontesc")["total"])
 b7=float(cJ(ids,alphabet_mode=
  "heptatriacontesc")["total"])
 cm=float(cJ(ids,alphabet_mode=
  "hexatriacontesc")["total"])
 b8=float(cJ(ids,alphabet_mode=
  "pentatriacontesc")["total"])
 b9=float(cJ(ids,alphabet_mode=
  "tetratriacontesc")["total"])
 cL=float(cJ(ids,alphabet_mode=
  "tritriacontesc")["total"])
 cX=float(cJ(ids,alphabet_mode=
  "dotriacontesc")["total"])
 cF=float(cJ(ids,alphabet_mode=
  "hentriacontesc")["total"])
 d8=float(cJ(ids,alphabet_mode=
  "triacontesc")["total"])
 dm=float(cJ(ids,alphabet_mode=
  "enneaicosesc")["total"])
 dZ=float(cJ(ids,alphabet_mode=
  "octaicosesc")["total"])
 do=float(cJ(ids,alphabet_mode=
  "heptaicosesc")["total"])
 dU=float(cJ(ids,alphabet_mode=
  "hexaicosesc")["total"])
 dq=float(cJ(ids,alphabet_mode=
  "pentaicosesc")["total"])
 cH=float(cJ(ids,alphabet_mode=
  "icositetresc")["total"])
 dp=float(cJ(ids,alphabet_mode=
  "icositriesc")["total"])
 dV=float(cJ(ids,alphabet_mode=
  "icosididesc")["total"])
 dW=float(cJ(ids,alphabet_mode=
  "icosihenesc")["total"])
 he=float(cJ(ids,alphabet_mode="icosaesc")[
  "total"])
 dK=float(cJ(ids,alphabet_mode=
  "enneaesc")["total"])
 eE=float(cJ(ids,alphabet_mode="octaesc")
  ["total"])
 dS=float(cJ(ids,alphabet_mode=
  "heptaesc")["total"])
 ex=float(cJ(ids,alphabet_mode="hexaesc")
  ["total"])
 d0=float(cJ(ids,alphabet_mode=
  "pentaesc")["total"])
 d7=float(cJ(ids,alphabet_mode=
  "tetraesc")["total"])
 fy=float(cJ(ids,alphabet_mode="triesc")[
  "total"])
 fi=float(cJ(ids,alphabet_mode="duoesc")[
  "total"])
 gy=float(cJ(ids,alphabet_mode="unesc")[
  "total"])
 i7=float(cJ(ids,alphabet_mode="nonesc")[
  "total"])
 gk=float(cJ(ids,alphabet_mode="octesc")[
  "total"])
 fx=float(cJ(ids,alphabet_mode="septesc")[
  "total"])
 ji=float(cJ(ids,alphabet_mode="senesc")[
  "total"])
 hr=float(jf(ids)["total"])
 eH=float(fv(ids)["total"])
 hz=float(jq(ids)["total"])
 gY=float(iG(ids)["total"])
 iv=float(j5(ids)["total"])
 oQ=float(rj(ids)["total"]);kT=float(no(ids)["total"])
 k9=float(nB(ids)["total"])
 kX=float(nw(ids)["total"]);ro=float(tr(ids)["total"])
 op=float(qW(ids)["total"]);mQ=float(oO(ids)["total"])
 nJ=float(pX(ids)["total"]);nN=float(pZ(ids)["total"])
 nt=float(py(ids)["total"]);pu=float(r1(ids)["total"])
 r6=float(tU(ids)["total"]);ir=float(j2(ids)["total"])
 p6=float(sI(ids)["total"])
 il=float(jX(ids)["total"])
 io=float(jZ(ids)["total"])
 im=float(jY(ids)["total"])
 iq=float(j1(ids)["total"])
 ij=float(jV(ids)["total"])
 ik=float(jW(ids)["total"])
 ip=float(j0(ids)["total"])
 nR=float(p5(ids)["total"]);p4=float(sG(ids)["total"])
 p1=float(sD(ids)["total"]);oS=float(rl(ids)["total"])
 oR=float(rk(ids)["total"]);oM=float(rh(ids)["total"])
 p2=float(sE(ids)["total"]);pt=float(r0(ids)["total"])
 qb=float(sK(ids)["total"]);n5=float(qH(ids)["total"])
 oY=float(rv(ids)["total"]);n6=float(qI(ids)["total"])
 oc=float(qO(ids)["total"]);pC=float(r7(ids)["total"])
 qG=float(sS(ids)["total"]);mf=float(oo(ids)["total"])
 pT=float(sx(ids)["total"])
 jj=float(k7(ids)["total"])
 p9=float(sJ(ids)["total"]);nS=float(qa(ids)["total"])
 mK=float(oN(ids)["total"]);sH=float(uq(ids)["total"])
 kb=float(l0(ids)["total"]);pe=float(rI(ids)["total"])
 f7=float(gU(ids,0.5)[0])if n else 0.0
 kP=float(m7(ids)["total"])
 m8=float(pb(ids)["total"]);m5=float(o8(ids)["total"])
 o7=float(rE(ids)["total"]);m6=float(o9(ids)["total"])
 pa=float(rG(ids)["total"])
 jm=float(ld(ids)["total"])
 o6=float(rB(ids)["total"]);nT=float(qc(ids)["total"])
 ix=float(ka(ids)["total"])
 gZ=float(iI(ids)["total"]);b_lz=float(core["total"])
 per_token=ratio(b_lz,n);occ_lengths=core["allocated"];tb=mm(ids)
 pm_c=tP(ids);gol=kD(ids);rans_c=pB(ids);tans_c=pS(ids)
 oX,_,_=iT(freq)
 mR=float(sum(f*oX[x]for x,f in freq.items()))
 hw=float(sum(f*(0 if f==n else math.ceil(-math.log2(f/n)))for
  f in freq.values()))if n else 0.0
 ts=n*h_bits;_,rD=tw(ids);bwt=qN(ids);ppm=r4(ids)
 ctw=qX(ids);rep=go(ids);dmc=q3(ids)
 m9=float(pd(ids)["total"])
 i9=[("triquadragesary",b_lz),("duoquadragesary",
  cg),("henaquadragesary",b6),(
  "quadragesary",dr),("enneatriacontary",
  b5),("octatriacontary",cn),(
  "heptatriacontary",b7),("hexatriacontary",
  cm),("pentatriacontary",b8),(
  "tetratriacontary",b9),("tritriacontary",
  cL),("dotriacontary",cX),(
  "hentriacontary",cF),("triacontary",d8
  ),("enneaicosary",dm),("octaicosary",dZ)
  ,("heptaicosary",do),("hexaicosary",dU),
  ("pentaicosary",dq),("icositetradary",
  cH),("icositridary",dp),(
  "icosididary",dV),("icosihenary",dW),(
  "icosary",he),("enneadecary",dK),(
  "octodecary",eE),("heptadecary",dS),(
  "hexadecary",ex),("pentadecary",d0),(
  "tetradecary",d7),("tridecary",fy),(
  "duodecary",fi),("undecary",gy),("nonary",
  i7),("octonary",gk),("septenary",fx)
  ,("senary",ji),("quinary",hr),("quaternary",
  eH),("ternary",hz),("decimal",gY),(
  "binary",iv),("hex",oQ),("octal",kT),("shell"
  ,k9),("regex",kX),("js",ro),("css",op),(
  "hent",mQ),("uesc",nJ),("utf7",nN),("puny",
  nt),("pct",pu),("qp",r6),("base91",ir),(
  "z85",p6),("base45",il),("base62",io),(
  "base58",im),("base85",iq),("base16",ij),
  ("base32",ik),("base64",ip),("yenc",nR),(
  "xxe",p4),("uue",p1),("hqx",oS),("hog",oR),
  ("grp",oM),("wad",p2),("pak",pt),("zoo",qb)
  ,("arc",n5),("lha",oY),("arj",n6),("cab",oc
  ),("rar",pC),("ar",qG),("cpio",mf),("tar",
  pT),("7z",jj),("zip",p9),("zlib",nS),(
  "gzip",mK),("xz",sH),("bzip2",kb),("lzx",
  pe),("lznt1",kP),("lzrw",m8),("lzjb",m5
  ),("lzf",o7),("lzma",m6),("lzo",pa),("snappy",
  jm),("lz4",o6),("zstd",nT),("brotli",
  ix),("deflate",gZ),("lzss",m9),("lzw",
  float(rH(ids)["total"])),("lz77",m9),("adaptive_huffman",
  float(gV(ids))),("elias_delta",float(tb["totals"][
  "delta"])),("elias_gamma",float(tb["totals"]["gamma"])),(
  "elias_omega",float(tb["totals"]["omega"])),("package_merge",float
  (pm_c["total"])),("golomb",float(gol["total"])),("huffman",mR),
  ("shannon_length",hw),("fixed_length",float(n*od(v))
  if v>1 else 0.0),("byte_8n",float(8*n)),("arithmetic_ideal",ts),(
  "arithmetic_terminated",ts+2 if n else 0.0),("adaptive_arithmetic"
  ,f7),("tans",tans_c["total_bits"]),("rans",rans_c[
  "total_bits"]),("dmc",dmc["total_bits"]),("repair",rep["b_fixed"]),(
  "ctw",ctw["total_bits"]),("ppm",ppm["total_bits"]),("bwt_mtf",bwt[
  "b_mtf"]),("lz78",rD)]
 ke=tuple((label,r12(other),r12(b_lz-other),r12(ratio(b_lz,other
  )),r12(other-b_lz),r12(ratio(other,b_lz)))for label,other in
  i9)
 elems=core["elements"];counts=core["counts"];o3=counts.get("literal",0)
 rep_n=0;mt=0;ud=o3;i1=core["archive_blocks"]
 gw=core["extra_n"];sX=core["chunks"]
 def pP(vals):
  return(r12(tE(vals)),r12(pl(vals)),min(vals)if vals else 0,
   max(vals)if vals else 0,r12(tQ(vals)))
 def ou(vals):
  cnts=Counter(vals)
  return tuple((x,cnts[x],r12(ratio(cnts[x],len(vals))))for x in sorted(
   cnts))
 def ma(pairs):
  tot=sum(c for _lab,c in pairs)
  return tuple((lab,c,r12(ratio(c,tot)))for lab,c in pairs)
 lit_freq=core["lit_freq"];rx=[(x,lit_freq.get(x,0))for x in core["distinct"]]
 tu=sorted(rx,key=lambda r:(-r[1],repr(r[0])))[:10]
 mZ=sorted(rx,key=lambda r:(r[1],repr(r[0])))[:10]
 width_v=od(v)if v>1 else 0;header=core["header"];payload=core["payload"]
 split=core["split"]
 nD=tuple((label,bits,r12(ratio(bits,b_lz)))for label,bits in((
  "header",split["header"]),("header_crlf",split["header_crlf"]),(
  "x_marker_chars",split["x_marker_chars"]),(
  "triquadragesary_digit_chars",split["triquadragesary_digit_chars"]),(
  "backslash_chars",split["backslash_chars"]),(
  "duoquadragesary_digit_chars",split["duoquadragesary_digit_chars"]),(
  "x_chars",split["x_chars"]),("octal_digit_chars",split[
  "octal_digit_chars"]),("hex_digit_chars",split["hex_digit_chars"]),(
  "other_body_chars",split["other_body_chars"]),("line_crlfs",split[
  "line_crlfs"]),("final_crlf",split["final_crlf"]),("footer",split[
  "footer"]),("footer_crlf",split["footer_crlf"]),))
 t6=tuple((label,r12(other),r12(other-b_lz),r12(ratio(other,b_lz)))
  for label,other in(("fixed_length",float(n*width_v)),("stored",float(8+
  8*n)),("byte_8n",float(8*n))))
 ml_vals=core["ml_vals"];of_vals=core["of_vals"];kc=[e[6]for e in elems]
 hp=(core["total"],r12(per_token),r12(ratio(payload,n)),r12(
  per_token-h_bits),r12(ratio(per_token,h_bits)),r12(ratio(h_bits,
  per_token)),r12(b_lz-ts),header,payload,r12(ratio(header,b_lz)),
  r12(ratio(payload,b_lz)),ud,o3,rep_n,mt,sX,
  i1,gw,n,r12(ratio(ud,n)),r12(ratio(n,n)),r12
  (ratio(rep_n+mt,ud)),pP(ml_vals),pP(of_vals)
  ,pP(kc),ou(ml_vals),ou(of_vals),ou
  (core["rep_slots"]),ou([e[2]for e in elems]),nD,(core[
  "wlit"],core["chunk_size"],core["window"]),(sX,i1,
  gw),(ud,sX,n),tuple(tu),tuple(mZ),(
  core["decode_ok"],core["covered"],core["consumed"],core["trailing"]),
  t6,ma((("ml_2",sum(1 for x in ml_vals if x==2)),("ml_3",
  sum(1 for x in ml_vals if x==3)),("ml_4_6",sum(1 for x in ml_vals if 4
  <=x<=6)),("ml_7_12",sum(1 for x in ml_vals if 7<=x<=12)),("ml_13_32",
  sum(1 for x in ml_vals if 13<=x<=32)),("ml_33_plus",sum(1 for x in
  ml_vals if x>=33)))),ma((("of_1",sum(1 for x in of_vals if x==1
  )),("of_2",sum(1 for x in of_vals if x==2)),("of_3_4",sum(1 for x in
  of_vals if 3<=x<=4)),("of_5_8",sum(1 for x in of_vals if 5<=x<=8)),(
  "of_9_32",sum(1 for x in of_vals if 9<=x<=32)),("of_33_plus",sum(1 for
  x in of_vals if x>=33)))),tuple((lab,c,r12(ratio(c,tot)))for lab,c,tot
  in(("entry",sX,sX),("header_block",i1,sX),(
  "extra_block",gw,sX),("token",ud,ud),(
  "literal",o3,ud),("rep_match",rep_n,ud),(
  "explicit_match",mt,ud),("match",rep_n+mt,ud)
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
 li=(list(elems[:10]),list(elems[max(0,len(elems)-10):]))
 ks=sorted({k for k in(1,2,4,8,16,32,64,128,256)if k<=n}|({n}if n else
  set()))
 kV,prev=[],None
 for k in ks:
  pc=cJ(ids[:k]);pay_k=pc["total"];elem_k=len(pc["elements"])
  vals=(float(pay_k),ratio(pay_k,k),ratio(pay_k,k))
  if prev is None:
   s7=(0.0,)*6
  else:
   s7=(r12(vals[0]-prev[0]),r12(ratio(vals[0],prev[0])),r12(vals[1]-
    prev[1]),r12(ratio(vals[1],prev[1])),r12(vals[2]-prev[2]),r12(ratio(
    vals[2],prev[2])))
  kV.append((k,elem_k,pay_k,r12(vals[1]),r12(vals[2]))+s7);prev=vals
 cr=(hp,ke,li,tuple(
  kV))
 primary=per_token
 def lj(label,seq=None,**kw):
  if seq is None:
   seq=ids
  seq=list(seq);c=cJ(seq,**kw);bpt=ratio(c["total"],len(seq))
  return(label,c["total"],r12(bpt),c["header"],c["payload"],len(c[
   "elements"]),c["counts"].get("rep_match",0)+c["counts"].get(
   "explicit_match",0),c["counts"].get("uncompressed_chunk",0),r12(bpt-
   per_token),r12(ratio(bpt,per_token)),c["decode_ok"])
 hapax={x for x,f in freq.items()if f==1};dis={x for x,f in freq.items()if f<2}
 def l3(cap_k):
  seen=Counter();out=[]
  for x in ids:
   seen[x]+=1;out.append(x if seen[x]<=cap_k else"__overflow__")
  return out
 jt=[lj("line_76",line_size=76),lj("line_72",
  line_size=72),lj("no_wrapping",line_size=0),lj(
  "escape_boundary_60",alphabet_mode="boundary",line_size=60),lj
  ("minimal_triquadragesary",alphabet_mode="minimal"),lj(
  "duoquadragesary_escape",alphabet_mode="duoquadragesc"),lj(
  "henaquadragesary_escape",alphabet_mode="henaquadragesc"),lj(
  "quadragesary_escape",alphabet_mode="quadragesc"),lj(
  "enneatriacontary_escape",alphabet_mode="enneatriacontesc"),lj
  ("octatriacontary_escape",alphabet_mode="octatriacontesc"),lj(
  "heptatriacontary_escape",alphabet_mode="heptatriacontesc"),lj
  ("hexatriacontary_escape",alphabet_mode="hexatriacontesc"),lj(
  "pentatriacontary_escape",alphabet_mode="pentatriacontesc"),lj
  ("tetratriacontary_escape",alphabet_mode="tetratriacontesc"),
  lj("tritriacontary_escape",alphabet_mode="tritriacontesc"),
  lj("dotriacontary_escape",alphabet_mode="dotriacontesc"),
  lj("hentriacontary_escape",alphabet_mode="hentriacontesc"),
  lj("triacontary_escape",alphabet_mode="triacontesc"),
  lj("enneaicosary_escape",alphabet_mode="enneaicosesc"),
  lj("octaicosary_escape",alphabet_mode="octaicosesc"),
  lj("heptaicosary_escape",alphabet_mode="heptaicosesc"),
  lj("hexaicosary_escape",alphabet_mode="hexaicosesc"),
  lj("pentaicosary_escape",alphabet_mode="pentaicosesc"),
  lj("icositetradary_escape",alphabet_mode="icositetresc"),
  lj("icositridary_escape",alphabet_mode="icositriesc"),
  lj("icosididary_escape",alphabet_mode="icosididesc"),
  lj("icosihenary_escape",alphabet_mode="icosihenesc"),
  lj("icosary_escape",alphabet_mode="icosaesc"),lj(
  "enneadecary_escape",alphabet_mode="enneaesc"),lj(
  "octodecary_escape",alphabet_mode="octaesc"),lj(
  "heptadecary_escape",alphabet_mode="heptaesc"),lj(
  "hexadecary_escape",alphabet_mode="hexaesc"),lj(
  "pentadecary_escape",alphabet_mode="pentaesc"),lj(
  "tetradecary_escape",alphabet_mode="tetraesc"),lj(
  "tridecary_escape",alphabet_mode="triesc"),lj(
  "duodecary_escape",alphabet_mode="duoesc"),lj(
  "undecary_escape",alphabet_mode="unesc"),lj("nonary_escape",
  alphabet_mode="nonesc"),lj("octonary_escape",alphabet_mode=
  "octesc"),lj("septenary_escape",alphabet_mode="septesc"),
  lj("senary_escape",alphabet_mode="senesc"),lj(
  "quinary_escape",alphabet_mode="quinesc"),lj(
  "quaternary_escape",alphabet_mode="quatesc"),lj(
  "ternary_escape",alphabet_mode="ternesc"),lj("decimal_escape",
  alphabet_mode="descesc"),lj("decimal_entity",alphabet_mode=
  "dent"),lj("binary_escape",alphabet_mode="binesc"),lj
  ("hex_escape",alphabet_mode="hexesc"),lj("octal_escape",
  alphabet_mode="octalesc"),lj("shell_escape",alphabet_mode=
  "shellesc"),lj("regex_escape",alphabet_mode="regexesc"),
  lj("js_escape",alphabet_mode="jsesc"),lj("css_escape"
  ,alphabet_mode="cssesc"),lj("html_entity",alphabet_mode="hent"
  ),lj("chr_printable",alphabet_mode="chrprint"),lj(
  "checksum_double_sha256",alphabet_mode="check"),lj("lf",
  line_mode="lf"),lj("longer_label",label_mode="longer"),
  lj("no_header_footer",container_mode="no_header_footer"),
  lj("header_footer_excluded",container_mode=
  "header_footer_excluded"),lj("crlfs_excluded",container_mode=
  "crlfs_excluded"),lj("container_excluded",container_mode=
  "data_only"),lj("data_8bit",data_mode="byte8"),lj(
  "data_utf8_newline",data_mode="utf8"),lj("data_dictionary",
  data_mode="dictionary"),lj("reversed",list(reversed(ids))),
  lj("hapax_merged",["__hapax__"if x in hapax else x for x in
  ids]),lj("hapax_removed",[x for x in ids if x not in hapax]),
  lj("dis_merged",["__dis__"if x in dis else x for x in ids])]
 for cap_k in(2,3,5):
  jt.append(lj(f"cap_{cap_k}_overflow",l3(
   cap_k)))
 half=n//2
 tL=[lj("first_half",ids[:half]),lj("second_half",
  ids[half:]),lj("even_positions",ids[1::2]),lj(
  "odd_positions",ids[0::2])]
 if hapax:
  ox=h3(hapax)[0];q4=[x for x in ids if x!=ox]
 else:
  q4=list(ids)
 s9=[]
 for x in ids:
  s9.append(x)
  if x in hapax:
   s9.append(x)
 k5=[lj("drop_one_hapax_type",q4),lj(
  "duplicate_hapax",s9)]
 variants=(tuple(jt),tuple(tL),tuple(k5))
 sgt=t8(freq)if n else{"h":0.0,"p0":0.0}
 so=(sgt["h"]-sgt["p0"]*math.log(sgt["p0"]/v1)if sgt["p0"]>0 and v1
  >0 else sgt["h"])
 sb_h=ny(freq)[0];katz_h=iV(freq)[0];jm_h=mp(jm_qs(freqs))
 kn_h,mkn_h,_=mW(freq);wb_h,p3,_=nP(freq)
 tf,sg,sd_b=fd(ids);huff_l=ratio(mR,n)
 pK=ratio(hw,n);ti=float(od(v))if v>1 else 0.0
 jQ=(gU(ids,0.5)[0]/n if n else 0.0);lz_pt=ratio(rD,n)
 lz_c=len(m4(ids)["phrases"]);ty=lz_c*math.log2(n)/n if n>1 else 0.0
 ln2=math.log(2);ppm_pt=ratio(ppm["total_bits"],n)
 tR=ratio(sum(ppm["escape_counts"].values()),n)
 tf=[("triquadragesary",ratio(b_lz,n)*ln2),("duoquadragesary",ratio(
  cg,n)*ln2),("henaquadragesary",ratio(
  b6,n)*ln2),("quadragesary",ratio(dr
  ,n)*ln2),("enneatriacontary",ratio(b5,n)*ln2),(
  "octatriacontary",ratio(cn,n)*ln2),(
  "heptatriacontary",ratio(b7,n)*ln2),(
  "hexatriacontary",ratio(cm,n)*ln2),(
  "pentatriacontary",ratio(b8,n)*ln2),(
  "tetratriacontary",ratio(b9,n)*ln2),(
  "tritriacontary",ratio(cL,n)*ln2),("dotriacontary",
  ratio(cX,n)*ln2),("hentriacontary",ratio(
  cF,n)*ln2),("triacontary",ratio(d8,n)*
  ln2),("enneaicosary",ratio(dm,n)*ln2),("octaicosary",
  ratio(dZ,n)*ln2),("heptaicosary",ratio(
  do,n)*ln2),("hexaicosary",ratio(dU,n)*
  ln2),("pentaicosary",ratio(dq,n)*ln2),("icositetradary"
  ,ratio(cH,n)*ln2),("icositridary",ratio(
  dp,n)*ln2),("icosididary",ratio(dV,n)*
  ln2),("icosihenary",ratio(dW,n)*ln2),("icosary",ratio(
  he,n)*ln2),("enneadecary",ratio(dK,n)*ln2),(
  "octodecary",ratio(eE,n)*ln2),("heptadecary",ratio(
  dS,n)*ln2),("hexadecary",ratio(ex,n)*ln2),
  ("pentadecary",ratio(d0,n)*ln2),("tetradecary",ratio(
  d7,n)*ln2),("tridecary",ratio(fy,n)*ln2),(
  "duodecary",ratio(fi,n)*ln2),("undecary",ratio(
  gy,n)*ln2),("nonary",ratio(i7,n)*ln2),("octonary"
  ,ratio(gk,n)*ln2),("septenary",ratio(fx,n)*ln2
  ),("senary",ratio(ji,n)*ln2),("quinary",ratio(hr,n
  )*ln2),("quaternary",ratio(eH,n)*ln2),("ternary",ratio(
  hz,n)*ln2),("decimal",ratio(gY,n)*ln2),("binary",
  ratio(iv,n)*ln2),("hex",ratio(oQ,n)*ln2),("octal",
  ratio(kT,n)*ln2),("shell",ratio(k9,n)*ln2),("regex",
  ratio(kX,n)*ln2),("js",ratio(ro,n)*ln2),("css",ratio(
  op,n)*ln2),("hent",ratio(mQ,n)*ln2),("uesc",ratio(
  nJ,n)*ln2),("utf7",ratio(nN,n)*ln2),("puny",ratio(
  nt,n)*ln2),("pct",ratio(pu,n)*ln2),("qp",ratio(r6,
  n)*ln2),("base91",ratio(ir,n)*ln2),("z85",ratio(p6,n)*
  ln2),("base45",ratio(il,n)*ln2),("base62",ratio(io,
  n)*ln2),("base58",ratio(im,n)*ln2),("base85",ratio(
  iq,n)*ln2),("base16",ratio(ij,n)*ln2),("base32",
  ratio(ik,n)*ln2),("base64",ratio(ip,n)*ln2),("yenc"
  ,ratio(nR,n)*ln2),("xxe",ratio(p4,n)*ln2),("uue",ratio(
  p1,n)*ln2),("hqx",ratio(oS,n)*ln2),("hog",ratio(oR
  ,n)*ln2),("grp",ratio(oM,n)*ln2),("wad",ratio(p2,n)*ln2),
  ("pak",ratio(pt,n)*ln2),("zoo",ratio(qb,n)*ln2),("arc",
  ratio(n5,n)*ln2),("lha",ratio(oY,n)*ln2),("arj",ratio(
  n6,n)*ln2),("cab",ratio(oc,n)*ln2),("rar",ratio(pC
  ,n)*ln2),("ar",ratio(qG,n)*ln2),("cpio",ratio(mf,n)*ln2),
  ("tar",ratio(pT,n)*ln2),("7z",ratio(jj,n)*ln2),("zip",
  ratio(p9,n)*ln2),("zlib",ratio(nS,n)*ln2),("gzip",ratio(
  mK,n)*ln2),("xz",ratio(sH,n)*ln2),("bzip2",ratio(
  kb,n)*ln2),("lzx",ratio(pe,n)*ln2),("lznt1",ratio(
  kP,n)*ln2),("lzrw",ratio(m8,n)*ln2),("lzjb",ratio(
  m5,n)*ln2),("lzf",ratio(o7,n)*ln2),("lzma",ratio(
  m6,n)*ln2),("lzo",ratio(pa,n)*ln2),("snappy",ratio(
  jm,n)*ln2),("lz4",ratio(o6,n)*ln2),("zstd",ratio(
  nT,n)*ln2),("brotli",ratio(ix,n)*ln2),("deflate",
  ratio(gZ,n)*ln2),("lzss",ratio(m9,n)*ln2),("lzw",
  ratio(rH(ids)["total"],n)*ln2),("lz77",ratio(m9,n)*ln2),(
  "adaptive_huffman",ratio(gV(ids),n)*ln2),("elias_delta",
  ratio(tb["totals"]["delta"],n)*ln2),("elias_gamma",ratio(tb[
  "totals"]["gamma"],n)*ln2),("elias_omega",ratio(tb["totals"][
  "omega"],n)*ln2),("package_merge",ratio(pm_c["total"],n)*ln2),(
  "package_merge_l",10.0 if n else 0.0),("golomb",ratio(gol["total"],n)*
  ln2),("golomb_m",float(gol["m"])if n else 0.0),("tans",ratio(tans_c[
  "total_bits"],n)*ln2),("tans_e",float(tans_c["e"])if n else 0.0),(
  "rans",ratio(rans_c["total_bits"],n)*ln2),("rans_e",float(rans_c["e"])
  if n else 0.0),("dmc",ratio(dmc["total_bits"],n)*ln2),("dmc_states",
  float(len(dmc["states"]))if n else 0.0),("repair",rep["per_token"]*ln2)
  ,("repair_g_over_n",rep["g_over_n"]),("ctw",ratio(ctw["total_bits"],n)*
  ln2),("ppm",ppm_pt*ln2),("ppm_escapes_per_token",tR),("bwt_mtf",
  bwt["per_token"]*ln2),("bwt_run_count_share",ratio(bwt["run_count"],bwt
  ["m"])),("lz78",lz_pt*ln2),("lz78_normalized_complexity",ty),(
  "huffman",huff_l*ln2),("shannon_length",pK*ln2),("fixed_length",
  ti*ln2),("arithmetic_ideal",h_bits*ln2),("arithmetic_terminated",
  ratio(ts+2,n)*ln2 if n else 0.0),("adaptive_arithmetic_alpha_0p5",
  jQ*ln2),("simple_good_turing",sgt["h"]),(
  "simple_good_turing_full",so),("stupid_backoff",sb_h),(
  "katz_backoff",katz_h),("jelinek_mercer",jm_h),("kneser_ney",kn_h),(
  "modified_kneser_ney",mkn_h),("witten_bell",wb_h),("witten_bell_full",
  p3),("perks",iJ(freqs,ratio(1,v))[0]),("laplace",
  iJ(freqs,1.0)[0]),("jeffreys",iJ(freqs,0.5)[0]),(
  "wolpert_wolf",iJ(freqs,1/math.sqrt(n)if n else 0.0)[0]),(
  "nsb",tJ(freqs)["primary"])]+tf
 nu={"package_merge_l","golomb_m","tans_e","rans_e","simpson",
  "gini_simpson","berger_parker","lz78_normalized_complexity",
  "bwt_run_count_share","ppm_escapes_per_token","repair_g_over_n",
  "dmc_states"}
 t7=sd_b/ln2;entropy_comp=[]
 for label,val in tf:
  val_b=val if label in nu else val/ln2
  entropy_comp.append((label,r12(val_b),r12(val_b-h_bits),r12(ratio(val_b
   ,h_bits)),r12(val_b-per_token),r12(ratio(val_b,per_token)),r12(ratio(
   val_b-h_bits,t7)),r12(ratio(val_b-per_token,t7))))
 exp_h=math.exp(h)if n else 0.0;two_lz=2.0**min(per_token,1000.0)if n else 0.0
 richness_comp=[(label,r12(val),r12(val-exp_h),r12(ratio(val,exp_h)),r12(
  val-two_lz),r12(ratio(val,two_lz)))for label,val in sg]
 shares=(r12(ratio(v1,v)),r12(ratio(v2,v)),r12(ratio(v-v1,v)),r12(ratio(
  v1,n)),r12(ratio(2*v2,n)))
 first_pos={}
 for _i,_x in enumerate(ids,1):
  first_pos.setdefault(_x,_i)
 spectrum=[];qY=oq=s4=cum_lz=0.0
 for k in range(1,11):
  group=[x for x in freq if freq[x]==k];count=len(group);qY+=ratio(count,v)
  oq+=ratio(k*count,n)
  oK=(count*(k/n)*(-math.log(k/n))/h if n and h>0 else 0.0);s4+=oK
  idx=[i for i,x in enumerate(ids)if freq[x]==k]
  rC=ratio(sum(occ_lengths[i]for i in idx),b_lz);cum_lz+=rC
  spectrum.append((k,count,r12(ratio(count,v)),r12(ratio(k*count,n)),r12(
   qY),r12(oq),r12(oK),r12(s4),r12(rC),r12
   (cum_lz),r12(tE([occ_lengths[i]for i in idx])),r12(tE([
   first_pos[x]for x in group]))))
 gt=[x for x in freq if freq[x]>10]
 gt_ent=sum((freq[x]/n)*(-math.log(freq[x]/n))/h for x in gt)if n and h>0 else 0.0
 gt_idx=[i for i,x in enumerate(ids)if freq[x]>10]
 gt_lz=ratio(sum(occ_lengths[i]for i in gt_idx),b_lz)
 spectrum.append(("gt10",len(gt),r12(ratio(len(gt),v)),r12(ratio(sum(freq
  [x]for x in gt),n)),r12(ratio(v,v)),r12(ratio(n,n)),r12(gt_ent),r12(
  s4+gt_ent),r12(gt_lz),r12(cum_lz+gt_lz),r12(tE([occ_lengths[i
  ]for i in gt_idx])),r12(tE([first_pos[x]for x in gt]))))
 on=(h_bits,per_token)
 iK=h3(x for x,f in freq.items()if f>=3);per_id=[]
 tW,tV={},{}
 for ident in iK:
  f=freq[ident];p=ratio(f,n);pI= -math.log2(p)if p>0 else 0.0
  term= -p*math.log(p)if p>0 else 0.0;tM=list(ids);tM.remove(ident)
  sB=[x for x in ids if x!=ident]
  def leave(seq):
   sm=kB(seq)
   hb=(eG(sm)/math.log(2)if seq else 0.0)
   vals=(hb,ratio(cJ(seq)["total"],len(seq)))
   out=[r12(x)for x in vals]
   for val,base in zip(vals,on):
    out.append(r12(val-base));out.append(r12(ratio(val,base)))
   return tuple(out),vals
  occ,rU=leave(tM);typ,sA=leave(sB)
  tW[ident]=sA[1]-on[1];tV[ident]=rU[1]-on[1]
  lV=sum(occ_lengths[i]for i,x in enumerate(ids)if x==ident)
  per_id.append((ident,f,r12(p),r12(pI),r12(term),r12(ratio(term,h
   )),core["covering_counts"].get(ident,0),core["covered_counts"].get(
   ident,0),r12(lV),r12(ratio(lV,b_lz)))+occ+typ)
 if iK:
  n8=[lambda d:d< -0.1,lambda d:-0.1<=d< -0.01,lambda d:-0.01<=d<0
   ,lambda d:0<=d<0.01,lambda d:0.01<=d<0.1,lambda d:d>=0.1]
  sT=[h3(x for x in iK if test(tW[x]))for
   test in n8]
  oA=sorted(iK,key=lambda x:(-freq[x],repr(x)))
  q5=sorted(iK,key=lambda x:(freq[x],repr(x)))
  def entry(x):
   p=ratio(freq[x],n)
   return(x,freq[x],r12(-math.log2(p))if p>0 else 0.0,r12(sum(occ_lengths
    [i]for i,y in enumerate(ids)if y==x)),r12(tW[x]),r12(tV[x])
    )
  eligible=(len(iK),stats4([tW[x]for x in iK]),
   stats4([tV[x]for x in iK]),[(len(bd),bd)for bd in
   sT],[entry(x)for x in oA[:10]],[entry(x)for x in q5[
   :10]],per_id)
 else:
  eligible=(0,(0.0,)*4,(0.0,)*4,[(0,[])]*6,[],[],[])
 if n and v:
  vals=list(freq.values())
  summary=[r12(v/n),r12(n/v),r12(pl(vals)),r12(tQ(vals))]
  bands={"above_mean":h3(x for x,f in freq.items()if f*v>n),
   "at_mean":h3(x for x,f in freq.items()if f*v==n),
   "below_mean":h3(x for x,f in freq.items()if f*v<n)}
 else:
  summary=[0.0,0.0,0.0,0.0];bands={"above_mean":[],"at_mean":[],"below_mean":[]}
 return{"plugin":plugin,"triquadragesary":cr,"primary"
  :r12(primary),"variants":variants,"entropy_comp":entropy_comp,
  "richness_comp":richness_comp,"shares":shares,"spectrum":spectrum,
  "eligible":eligible,"summary":summary,"bands":bands}
def nI(ids):
 freq=kB(ids);n=len(ids)
 if not n:
  return[0.0,0.0,0.0]
 desc=sorted(freq.values(),reverse=True)
 return[r12(sum(desc[:min(k,len(desc))])/n)for k in(1,5,10)]
def ov():
 return[p.read_text(errors="replace")for p in sorted(REPO.rglob("*.md"))]
def ki():
 out=[]
 for text in ov():
  out+=re.findall(r"analyze_results identifier-triquadragesary-escape",
   text,flags=re.IGNORECASE)
 return out
def fh():
 return sum(len(re.findall(r"identifier-triquadragesary-escape",t,flags=
  re.IGNORECASE))for t in ov())
def test_analyze_results_identifier_triquadragesary_escape_total():
 ids=dY();assert len(ids)==EXPECTED_TOTAL
 assert len(set(ids))==EXPECTED_DISTINCT
def test_analyze_results_identifier_triquadragesary_escape_maximum():
 ids=dY()
 assert max(kB(ids).values())==EXPECTED_MAX_FREQUENCY
 assert ii(ids,EXPECTED_MAX_FREQUENCY)==EXPECTED_MAX_SORTED
def test_analyze_results_identifier_triquadragesary_escape_minimum():
 ids=dY()
 assert min(kB(ids).values())==EXPECTED_MIN_FREQUENCY
 assert ii(ids,EXPECTED_MIN_FREQUENCY)==EXPECTED_MIN_SORTED
def test_analyze_results_identifier_triquadragesary_escape_plugin():
 tT=bR(dY())
 assert tT["plugin"]==EXPECTED_PLUGIN;h=EXPECTED_PLUGIN[0]
 assert abs(EXPECTED_PLUGIN[1]-h/math.log(2))<1e-9
 assert abs(EXPECTED_PLUGIN[3]-math.exp(h))<1e-9
def test_analyze_results_identifier_triquadragesary_escape_primary():
 tT=bR(dY())
 assert tT["triquadragesary"]==EXPECTED_TRIQUADRAGESARY
 assert tT["primary"]==EXPECTED_PRIMARY;prim=EXPECTED_TRIQUADRAGESARY[0]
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
  "triquadragesary_digit_chars","backslash_chars",
  "duoquadragesary_digit_chars","x_chars","octal_digit_chars",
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
 assert sum(prim[42][22][17][1])==2*prim[42][23];assert len(prim[42][22][17][1])==43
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
 assert prim[42][39]==(0,11,0);assert len(EXPECTED_TRIQUADRAGESARY[1])==122
 assert EXPECTED_TRIQUADRAGESARY[1][0][0]=="triquadragesary"
 assert EXPECTED_TRIQUADRAGESARY[1][1][0]=="duoquadragesary"
 assert EXPECTED_TRIQUADRAGESARY[1][2][0]=="henaquadragesary"
 assert EXPECTED_TRIQUADRAGESARY[1][3][0]=="quadragesary"
 assert EXPECTED_TRIQUADRAGESARY[1][4][0]=="enneatriacontary"
 assert EXPECTED_TRIQUADRAGESARY[1][5][0]=="octatriacontary"
 assert EXPECTED_TRIQUADRAGESARY[1][6][0]=="heptatriacontary"
 assert EXPECTED_TRIQUADRAGESARY[1][7][0]=="hexatriacontary"
 assert EXPECTED_TRIQUADRAGESARY[1][8][0]=="pentatriacontary"
 assert EXPECTED_TRIQUADRAGESARY[1][9][0]=="tetratriacontary"
 assert EXPECTED_TRIQUADRAGESARY[1][10][0]=="tritriacontary"
 assert EXPECTED_TRIQUADRAGESARY[1][11][0]=="dotriacontary"
 assert EXPECTED_TRIQUADRAGESARY[1][12][0]=="hentriacontary"
 assert EXPECTED_TRIQUADRAGESARY[1][13][0]=="triacontary"
 assert EXPECTED_TRIQUADRAGESARY[1][14][0]=="enneaicosary"
 assert EXPECTED_TRIQUADRAGESARY[1][15][0]=="octaicosary"
 assert EXPECTED_TRIQUADRAGESARY[1][16][0]=="heptaicosary"
 assert EXPECTED_TRIQUADRAGESARY[1][17][0]=="hexaicosary"
 assert EXPECTED_TRIQUADRAGESARY[1][18][0]=="pentaicosary"
 assert EXPECTED_TRIQUADRAGESARY[1][19][0]=="icositetradary"
 assert EXPECTED_TRIQUADRAGESARY[1][20][0]=="icositridary"
 assert EXPECTED_TRIQUADRAGESARY[1][21][0]=="icosididary"
 assert EXPECTED_TRIQUADRAGESARY[1][22][0]=="icosihenary"
 assert EXPECTED_TRIQUADRAGESARY[1][23][0]=="icosary"
 assert EXPECTED_TRIQUADRAGESARY[1][24][0]=="enneadecary"
 assert EXPECTED_TRIQUADRAGESARY[1][25][0]=="octodecary"
 assert EXPECTED_TRIQUADRAGESARY[1][26][0]=="heptadecary"
 assert EXPECTED_TRIQUADRAGESARY[1][27][0]=="hexadecary"
 assert EXPECTED_TRIQUADRAGESARY[1][28][0]=="pentadecary"
 assert EXPECTED_TRIQUADRAGESARY[1][29][0]=="tetradecary"
 assert EXPECTED_TRIQUADRAGESARY[1][30][0]=="tridecary"
 assert EXPECTED_TRIQUADRAGESARY[1][31][0]=="duodecary"
 assert EXPECTED_TRIQUADRAGESARY[1][32][0]=="undecary"
 assert EXPECTED_TRIQUADRAGESARY[1][33][0]=="nonary"
 assert EXPECTED_TRIQUADRAGESARY[1][34][0]=="octonary"
 assert EXPECTED_TRIQUADRAGESARY[1][35][0]=="septenary"
 assert EXPECTED_TRIQUADRAGESARY[1][36][0]=="senary"
 assert EXPECTED_TRIQUADRAGESARY[1][37][0]=="quinary"
 assert EXPECTED_TRIQUADRAGESARY[1][38][0]=="quaternary"
 assert EXPECTED_TRIQUADRAGESARY[1][39][0]=="ternary"
 assert EXPECTED_TRIQUADRAGESARY[1][40][0]=="decimal"
 assert EXPECTED_TRIQUADRAGESARY[1][41][0]=="binary"
 assert EXPECTED_TRIQUADRAGESARY[1][42][0]=="hex"
 assert EXPECTED_TRIQUADRAGESARY[1][43][0]=="octal"
 assert EXPECTED_TRIQUADRAGESARY[1][44][0]=="shell"
 assert EXPECTED_TRIQUADRAGESARY[1][45][0]=="regex"
 assert EXPECTED_TRIQUADRAGESARY[1][46][0]=="js"
 assert EXPECTED_TRIQUADRAGESARY[1][47][0]=="css"
 assert EXPECTED_TRIQUADRAGESARY[1][48][0]=="hent"
 assert EXPECTED_TRIQUADRAGESARY[1][49][0]=="uesc"
 assert EXPECTED_TRIQUADRAGESARY[1][50][0]=="utf7"
 assert EXPECTED_TRIQUADRAGESARY[1][51][0]=="puny"
 assert EXPECTED_TRIQUADRAGESARY[1][52][0]=="pct"
 assert EXPECTED_TRIQUADRAGESARY[1][53][0]=="qp"
 assert EXPECTED_TRIQUADRAGESARY[1][54][0]=="base91"
 assert EXPECTED_TRIQUADRAGESARY[1][55][0]=="z85"
 assert EXPECTED_TRIQUADRAGESARY[1][56][0]=="base45"
 assert EXPECTED_TRIQUADRAGESARY[1][57][0]=="base62"
 assert EXPECTED_TRIQUADRAGESARY[1][58][0]=="base58"
 assert EXPECTED_TRIQUADRAGESARY[1][59][0]=="base85"
 assert EXPECTED_TRIQUADRAGESARY[1][60][0]=="base16"
 assert EXPECTED_TRIQUADRAGESARY[1][61][0]=="base32"
 assert EXPECTED_TRIQUADRAGESARY[1][62][0]=="base64"
 assert EXPECTED_TRIQUADRAGESARY[1][63][0]=="yenc"
 assert EXPECTED_TRIQUADRAGESARY[1][64][0]=="xxe"
 assert EXPECTED_TRIQUADRAGESARY[1][65][0]=="uue"
 assert EXPECTED_TRIQUADRAGESARY[1][66][0]=="hqx"
 assert EXPECTED_TRIQUADRAGESARY[1][67][0]=="hog"
 assert EXPECTED_TRIQUADRAGESARY[1][68][0]=="grp"
 assert EXPECTED_TRIQUADRAGESARY[1][69][0]=="wad"
 assert EXPECTED_TRIQUADRAGESARY[1][70][0]=="pak"
 assert EXPECTED_TRIQUADRAGESARY[1][71][0]=="zoo"
 assert EXPECTED_TRIQUADRAGESARY[1][72][0]=="arc"
 assert EXPECTED_TRIQUADRAGESARY[1][73][0]=="lha"
 assert EXPECTED_TRIQUADRAGESARY[1][74][0]=="arj"
 assert EXPECTED_TRIQUADRAGESARY[1][75][0]=="cab"
 assert EXPECTED_TRIQUADRAGESARY[1][76][0]=="rar"
 assert EXPECTED_TRIQUADRAGESARY[1][77][0]=="ar"
 assert EXPECTED_TRIQUADRAGESARY[1][78][0]=="cpio"
 assert EXPECTED_TRIQUADRAGESARY[1][79][0]=="tar"
 assert EXPECTED_TRIQUADRAGESARY[1][80][0]=="7z"
 assert EXPECTED_TRIQUADRAGESARY[1][81][0]=="zip"
 assert EXPECTED_TRIQUADRAGESARY[1][82][0]=="zlib"
 assert EXPECTED_TRIQUADRAGESARY[1][83][0]=="gzip"
 assert prim[42][22][7][0]=="x_marker_count"
 assert prim[42][22][8][0]=="triquadragesary_digit_count"
 assert prim[42][22][9][0]=="backslase_count"
 assert prim[42][22][10][0]=="duoquadragesary_digit_count"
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
 assert EXPECTED_TRIQUADRAGESARY[1][84][0]=="xz"
 for row in EXPECTED_TRIQUADRAGESARY[1]:
  assert abs(row[2]-(prim[0]-row[1]))<1e-9;assert abs(row[4]-(row[1]-prim[0]))<1e-9
 token=EXPECTED_TRIQUADRAGESARY[2];assert len(token[0])==min(10,prim[11]+prim[17])
 assert len(token[1])==min(10,prim[11]+prim[17])
 for elem in token[0]+token[1]:
  assert elem[2]in("literal","rep_match","explicit_match","uncompressed")
  assert elem[6]>0
  if elem[2]=="literal":
   assert elem[4]==1
  elif elem[2]in("rep_match","explicit_match"):
   assert elem[4]>=2;assert elem[5]>=1
def test_analyze_results_identifier_triquadragesary_escape_prefix():
 rows=EXPECTED_TRIQUADRAGESARY[3];prim=EXPECTED_TRIQUADRAGESARY[0]
 assert rows[-1][0]==EXPECTED_TOTAL;assert rows[-1][2]==prim[0]
 for row in rows:
  assert abs(row[3]-row[2]/row[0])<1e-9;assert abs(row[4]-row[2]/row[0])<1e-9
def test_analyze_results_identifier_triquadragesary_escape_variants():
 tT=bR(dY())
 assert tT["variants"]==EXPECTED_VARIANTS;rows=EXPECTED_VARIANTS[0]
 assert len(rows)==72
 for row in rows:
  assert row[3]+row[4]==row[1];assert row[5]>=row[7]
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
  assert row[10]is True or(row[0]=="data_8bit"and EXPECTED_DISTINCT>256),row[
   0]
def test_analyze_results_identifier_triquadragesary_escape_nv_sens():
 nv=EXPECTED_VARIANTS[1]
 assert[r[0]for r in nv]==["first_half","second_half","even_positions",
  "odd_positions"]
 for row in nv:
  assert row[3]+row[4]==row[1];assert row[10]is True
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
 sens=EXPECTED_VARIANTS[2];assert len(sens)==2
 for row in sens:
  assert row[10]is True;assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_triquadragesary_escape_comp():
 tT=bR(dY())
 assert tT["entropy_comp"]==EXPECTED_ENTROPY_COMP
 assert len(EXPECTED_ENTROPY_COMP)==155
 assert[r[0]for r in EXPECTED_ENTROPY_COMP[:6]]==["triquadragesary",
  "duoquadragesary","henaquadragesary","quadragesary","enneatriacontary",
  "octatriacontary"]
 for row in EXPECTED_ENTROPY_COMP:
  assert abs(row[2]-(row[1]-EXPECTED_PLUGIN[1]))<1e-9
  assert abs(row[4]-(row[1]-EXPECTED_PRIMARY))<1e-9
 assert tT["richness_comp"]==EXPECTED_RICHNESS_COMP
 assert len(EXPECTED_RICHNESS_COMP)==14;assert tT["shares"]==EXPECTED_SHARES
 assert abs(EXPECTED_RICHNESS_COMP[-1][1]-EXPECTED_DISTINCT/
  EXPECTED_TOTAL)<1e-9
def test_analyze_results_identifier_triquadragesary_escape_spectrum():
 tT=bR(dY())
 assert tT["spectrum"]==EXPECTED_SPECTRUM
 assert[r[0]for r in EXPECTED_SPECTRUM]==list(range(1,11))+["gt10"]
 assert sum(r[1]for r in EXPECTED_SPECTRUM)==EXPECTED_DISTINCT
 assert EXPECTED_SPECTRUM[-1][4]==1.0;assert EXPECTED_SPECTRUM[-1][5]==1.0
 assert EXPECTED_SPECTRUM[-1][9]==1.0
def test_analyze_results_identifier_triquadragesary_escape_eligible():
 tT=bR(dY())
 assert tT["eligible"]==EXPECTED_ELIGIBLE
def test_analyze_results_identifier_triquadragesary_escape_elig_ids():
 qK=[]
 for count,band in EXPECTED_ELIGIBLE[3]:
  assert count==len(band);assert band==sorted(band);qK+=band
 assert len(EXPECTED_ELIGIBLE[3])==6;assert len(qK)==EXPECTED_ELIGIBLE[0]
 assert len(set(qK))==len(qK);per_id=EXPECTED_ELIGIBLE[6]
 assert[e[0]for e in per_id]==sorted(qK);assert all(e[1]>=3 for e in per_id)
 for entry in per_id:
  assert len(entry)==22;assert abs(entry[2]-entry[1]/EXPECTED_TOTAL)<1e-9
  assert abs(entry[3]+math.log2(entry[2]))<1e-9;assert entry[6]>=1
  assert entry[7]<=entry[1];assert entry[8]>=0.0;assert 0.0<=entry[9]<=1.0
  assert abs(entry[14]-(entry[11]-EXPECTED_PRIMARY))<1e-9
  assert abs(entry[20]-(entry[17]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_triquadragesary_escape_elig_order():
 top_f=[e[1]for e in EXPECTED_ELIGIBLE[4]]
 qM=[e[1]for e in EXPECTED_ELIGIBLE[5]]
 assert top_f==sorted(top_f,reverse=True);assert qM==sorted(qM)
 for stats in EXPECTED_ELIGIBLE[1:3]:
  assert stats[2]<=stats[1]<=stats[3];assert stats[2]<=stats[0]<=stats[3]
def test_analyze_results_identifier_triquadragesary_escape_summary():
 tT=bR(dY())
 assert tT["summary"]==EXPECTED_SUMMARY
 assert abs(EXPECTED_SUMMARY[0]-EXPECTED_DISTINCT/EXPECTED_TOTAL)<1e-9
 assert abs(EXPECTED_SUMMARY[1]-EXPECTED_TOTAL/EXPECTED_DISTINCT)<1e-9
def test_analyze_results_identifier_triquadragesary_escape_bands():
 tT=bR(dY())
 assert tT["bands"]==EXPECTED_BANDS
 counts={k:len(v)for k,v in EXPECTED_BANDS.items()}
 assert counts==EXPECTED_BAND_COUNTS;assert sum(counts.values())==EXPECTED_DISTINCT
def test_analyze_results_identifier_triquadragesary_escape_top_shares():
 ids=dY();assert nI(ids)==EXPECTED_TOP_SHARES
 assert EXPECTED_TOP_SHARES[0]<=EXPECTED_TOP_SHARES[1]
 assert EXPECTED_TOP_SHARES[1]<=EXPECTED_TOP_SHARES[2]
def test_analyze_results_identifier_triquadragesary_escape_top10():
 freq=kB(dY())
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_TOP10
def test_analyze_results_identifier_triquadragesary_escape_bottom10():
 freq=kB(dY())
 ranked=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_BOTTOM10
def test_analyze_results_identifier_triquadragesary_escape_dist():
 freq=kB(dY())
 dist=dict(sorted(Counter(freq.values()).items()));assert dist==EXPECTED_FOF
 assert sum(dist.values())==EXPECTED_DISTINCT
 assert sum(f*c for f,c in dist.items())==EXPECTED_TOTAL
def test_analyze_results_identifier_triquadragesary_escape_probes():
 gamma=0.5772156649015328606;assert abs(s8(1)+gamma)<1e-9
 assert abs(sz(1)-math.pi**2/6)<1e-9;assert gh(5)=="00101"
 assert gd(5)=="01101";assert gl(4)=="101000"
 assert da(1)==[0];assert da(2)==[1]
 assert da(3)==[0,0];assert da(4)==[1,0]
 assert fa(0)==8
 assert bP(b"","primary",64,b"\r\n")==(b"",0,(0,0,0,
  0,0,0,0,-1,0,0,0,0.0,0,(0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0
  ,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0),0,0),[])
 assert bP(b"\x00","primary",64,b"\r\n")[0]==b"\\x00"
 assert bP(b"Hello","primary",64,b"\r\n")[0]==b"\\x1T\\x2F\\x2M"b"\\x2M\\x2P"
 assert bP(b"\x00\xff","primary",64,b"\r\n")[0]==b"\\x00\\x5e"
 assert bP(b"\x00\x01\x0a\xff","minimal",64,b"\r\n")[
  0]==b"\\x0\\x1\\xA\\x5e"
 assert bP(b"\x00\xff","heptaicosesc",64,b"\r\n")[0]\
  ==b"\\a00\\a9C"
 assert by(b"\\a00\\a9C\r\n","heptaicosesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert by(b"\\a9D\r\n","heptaicosesc",64,
  b"\r\n",[4])is None
 assert bP(b"\x00\xff","duoquadragesc",64,b"\r\n")[0
  ]==b"\\x00\\x63"
 assert by(b"\\x00\\x63\r\n","duoquadragesc",64
  ,b"\r\n",[8])==b"\x00\xff"
 assert by(b"\\x64\r\n","duoquadragesc",64,
  b"\r\n",[4])is None
 assert bP(b"\x00\xff","henaquadragesc",64,b"\r\n")[
  0]==b"\\x00\\x69"
 assert by(b"\\x00\\x69\r\n","henaquadragesc",
  64,b"\r\n",[8])==b"\x00\xff"
 assert by(b"\\x6A\r\n","henaquadragesc",64,
  b"\r\n",[4])is None
 assert bP(b"\x00\xff","quadragesc",64,b"\r\n")[0]==b"\\x00\\x6F"
 assert by(b"\\x00\\x6F\r\n","quadragesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert by(b"\\x6G\r\n","quadragesc",64,b"\r\n"
  ,[4])is None
 assert bP(b"\x00\xff","enneatriacontesc",64,b"\r\n"
  )[0]==b"\\x00\\x6L"
 assert by(b"\\x00\\x6L\r\n","enneatriacontesc"
  ,64,b"\r\n",[8])==b"\x00\xff"
 assert by(b"\\x6M\r\n","enneatriacontesc",64,
  b"\r\n",[4])is None
 assert bP(b"\x00\xff","octatriacontesc",64,b"\r\n")[
  0]==b"\\x00\\x6R"
 assert by(b"\\x00\\x6R\r\n","octatriacontesc",
  64,b"\r\n",[8])==b"\x00\xff"
 assert by(b"\\x6S\r\n","octatriacontesc",64,
  b"\r\n",[4])is None
 assert bP(b"\x00\xff","heptatriacontesc",64,b"\r\n"
  )[0]==b"\\x00\\x6X"
 assert by(b"\\x00\\x6X\r\n","heptatriacontesc"
  ,64,b"\r\n",[8])==b"\x00\xff"
 assert by(b"\\x6Y\r\n","heptatriacontesc",64,
  b"\r\n",[4])is None
 assert bP(b"\x00\xff","hexatriacontesc",64,b"\r\n")[
  0]==b"\\x00\\x73"
 assert by(b"\\x00\\x73\r\n","hexatriacontesc",
  64,b"\r\n",[8])==b"\x00\xff"
 assert by(b"\\x74\r\n","hexatriacontesc",64,
  b"\r\n",[4])is None
 assert bP(b"\x00\xff","pentatriacontesc",64,b"\r\n"
  )[0]==b"\\x00\\x7A"
 assert by(b"\\x00\\x7A\r\n","pentatriacontesc"
  ,64,b"\r\n",[8])==b"\x00\xff"
 assert by(b"\\x7B\r\n","pentatriacontesc",64,
  b"\r\n",[4])is None
 assert bP(b"\x00\xff","tetratriacontesc",64,b"\r\n"
  )[0]==b"\\v00\\v7H"
 assert by(b"\\v00\\v7H\r\n","tetratriacontesc"
  ,64,b"\r\n",[8])==b"\x00\xff"
 assert by(b"\\v7I\r\n","tetratriacontesc",64,
  b"\r\n",[4])is None
 assert bP(b"\x00\xff","tritriacontesc",64,b"\r\n")[
  0]==b"\\b00\\b7O"
 assert by(b"\\b00\\b7O\r\n","tritriacontesc",
  64,b"\r\n",[8])==b"\x00\xff"
 assert by(b"\\b7P\r\n","tritriacontesc",64,
  b"\r\n",[4])is None
 assert bP(b"\x00\xff","dotriacontesc",64,b"\r\n")[0
  ]==b"\\r00\\r7V"
 assert by(b"\\r00\\r7V\r\n","dotriacontesc",64
  ,b"\r\n",[8])==b"\x00\xff"
 assert by(b"\\r80\r\n","dotriacontesc",64,
  b"\r\n",[4])is None
 assert bP(b"\x00\xff","hentriacontesc",64,b"\r\n")[
  0]==b"\\f00\\f87"
 assert by(b"\\f00\\f87\r\n","hentriacontesc",
  64,b"\r\n",[8])==b"\x00\xff"
 assert by(b"\\f88\r\n","hentriacontesc",64,
  b"\r\n",[4])is None
 assert bP(b"\x00\xff","triacontesc",64,b"\r\n")[0]\
  ==b"\\m00\\m8F"
 assert by(b"\\m00\\m8F\r\n","triacontesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert by(b"\\m8G\r\n","triacontesc",64,
  b"\r\n",[4])is None
 assert bP(b"\x00\xff","enneaicosesc",64,b"\r\n")[0]\
  ==b"\\l00\\l8N"
 assert by(b"\\l00\\l8N\r\n","enneaicosesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert by(b"\\l8O\r\n","enneaicosesc",64,
  b"\r\n",[4])is None
 assert bP(b"\x00\xff","octaicosesc",64,b"\r\n")[0]\
  ==b"\\j00\\j93"
 assert by(b"\\j00\\j93\r\n","octaicosesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert by(b"\\j94\r\n","octaicosesc",64,
  b"\r\n",[4])is None
 assert bP(b"\x00\xff","hexaicosesc",64,b"\r\n")[0]\
  ==b"\\z00\\z9L"
 assert by(b"\\z00\\z9L\r\n","hexaicosesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert by(b"\\z9M\r\n","hexaicosesc",64,
  b"\r\n",[4])is None
 assert bP(b"\x00\xff","pentaicosesc",64,b"\r\n")[0]\
  ==b"\\y00\\yA5"
 assert by(b"\\y00\\yA5\r\n","pentaicosesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert by(b"\\yA6\r\n","pentaicosesc",64,
  b"\r\n",[4])is None
 assert bP(b"\x00\xff","icositetresc",64,b"\r\n")[0]\
  ==b"\\k00\\kAF"
 assert by(b"\\k00\\kAF\r\n","icositetresc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert by(b"\\kB0\r\n","icositetresc",64,
  b"\r\n",[4])is None
 assert bP(b"\x00\xff","icositriesc",64,b"\r\n")[0]\
  ==b"\\g00\\gB2"
 assert by(b"\\g00\\gB2\r\n","icositriesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert by(b"\\gB3\r\n","icositriesc",64,
  b"\r\n",[4])is None
 assert bP(b"\x00\xff","icosididesc",64,b"\r\n")[0]\
  ==b"\\v00\\vBD"
 assert by(b"\\v00\\vBD\r\n","icosididesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert by(b"\\vBE\r\n","icosididesc",64,
  b"\r\n",[4])is None
 assert bP(b"\x00\xff","icosihenesc",64,b"\r\n")[0]\
  ==b"\\w00\\wC3"
 assert by(b"\\w00\\wC3\r\n","icosihenesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert by(b"\\wC4\r\n","icosihenesc",64,
  b"\r\n",[4])is None
 assert bP(b"\x00\xff","icosaesc",64,b"\r\n")[0]==b"\\i00\\iCF"
 assert by(b"\\i00\\iCF\r\n","icosaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert by(b"\\iCG\r\n","icosaesc",64,b"\r\n",[
  4])is None
 assert bP(b"\x00\xff","enneaesc",64,b"\r\n")[0]==b"\\n00\\nD8"
 assert by(b"\\n00\\nD8\r\n","enneaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert by(b"\\nD9\r\n","enneaesc",64,b"\r\n",[
  4])is None
 assert bP(b"\x00\xff","octaesc",64,b"\r\n")[0]==b"\\o00\\oE3"
 assert by(b"\\o00\\oE3\r\n","octaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert by(b"\\oE4\r\n","octaesc",64,b"\r\n",[4
  ])is None
 assert bP(b"\x00\xff","heptaesc",64,b"\r\n")[0]==b"\\e00\\eF0"
 assert by(b"\\e00\\eF0\r\n","heptaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert by(b"\\eF1\r\n","heptaesc",64,b"\r\n",[
  4])is None
 assert bP(b"\x00\xff","hexaesc",64,b"\r\n")[0]==b"\\h00\\hFF"
 assert by(b"\\h00\\hFF\r\n","hexaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert by(b"\\hff\r\n","hexaesc",64,b"\r\n",[4
  ])is None
 assert bP(b"\x00\xff","pentaesc",64,b"\r\n")[0]==b"\\p000\\p120"
 assert by(b"\\p000\\p120\r\n","pentaesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert by(b"\\p121\r\n","pentaesc",64,b"\r\n",
  [5])is None
 assert bP(b"\x00\xff","tetraesc",64,b"\r\n")[0]==b"\\q000\\q143"
 assert by(b"\\q000\\q143\r\n","tetraesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert by(b"\\q144\r\n","tetraesc",64,b"\r\n",
  [5])is None
 assert bP(b"\x00\xff","triesc",64,b"\r\n")[0]==b"\\t000\\t168"
 assert by(b"\\t000\\t168\r\n","triesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert by(b"\\t169\r\n","triesc",64,b"\r\n",[5
  ])is None
 assert bP(b"\x00\xff","duoesc",64,b"\r\n")[0]==b"\\d000\\d193"
 assert bP(b"\x00\xff","unesc",64,b"\r\n")[0]==b"\\u000\\u212"
 assert bP(b"\x00\xff","nonesc",64,b"\r\n")[0]==b"\\9000\\9313"
 assert bP(b"\x00\xff","octesc",64,b"\r\n")[0]==b"\\8000\\8377"
 assert bP(b"\x00\xff","septesc",64,b"\r\n")[0]==b"\\7000\\7513"
 assert bP(b"\x00\xff","ternesc",64,b"\r\n")[0]==b"\\t000000\\t100110"
 assert bP(b"Hi&<>$'\\\x00","chrprint",64,b"\r\n")[0
  ]==b"Hi&<>$'\\x26\\x00"
 assert by(b"\\x00\r\n","primary",64,b"\r\n",[4
  ])==b"\x00"
 assert by(b"\\x1T\\x2F\r\n","primary",64,
  b"\r\n",[8])==b"He"
 assert by(b"\\x5e\r\n","primary",64,b"\r\n",[4
  ])==b"\xff"
 assert by(b"\\x0a\r\n","primary",64,b"\r\n",[4
  ])==b"$"
 assert by(b"\\x0b\r\n","primary",64,b"\r\n",[4
  ])==b"%"
 assert by(b"\\x0c\r\n","primary",64,b"\r\n",[4
  ])==b"&"
 assert by(b"\\x0d\r\n","primary",64,b"\r\n",[4
  ])==b"'"
 assert by(b"\\x0e\r\n","primary",64,b"\r\n",[4
  ])==b"("
 assert by(b"\\x0f\r\n","primary",64,b"\r\n",[4
  ])==b")"
 assert by(b"\\x0g\r\n","primary",64,b"\r\n",[4
  ])==b"*"
 assert by(b"\\x0h\r\n","primary",64,b"\r\n",[4
  ])is None
 assert by(b"\\x0i\r\n","primary",64,b"\r\n",[4
  ])is None
 assert by(b"\\x0j\r\n","primary",64,b"\r\n",[4
  ])is None
 assert by(b"\\x0k\r\n","primary",64,b"\r\n",[4
  ])is None
 assert by(b"\\x0l\r\n","primary",64,b"\r\n",[4
  ])is None
 assert by(b"\\x0m\r\n","primary",64,b"\r\n",[4
  ])is None
 assert by(b"\\x0n\r\n","primary",64,b"\r\n",[4
  ])is None
 assert by(b"\\x0o\r\n","primary",64,b"\r\n",[4
  ])is None
 assert by(b"\\x0p\r\n","primary",64,b"\r\n",[4
  ])is None
 assert by(b"\\x0q\r\n","primary",64,b"\r\n",[4
  ])is None
 assert by(b"\\x0r\r\n","primary",64,b"\r\n",[4
  ])is None
 assert by(b"\\x0s\r\n","primary",64,b"\r\n",[4
  ])is None
 assert by(b"\\x0t\r\n","primary",64,b"\r\n",[4
  ])is None
 assert by(b"\\x0u\r\n","primary",64,b"\r\n",[4
  ])is None
 assert by(b"\\x0v\r\n","primary",64,b"\r\n",[4
  ])is None
 assert by(b"\\x0w\r\n","primary",64,b"\r\n",[4
  ])is None
 assert by(b"\\x0x\r\n","primary",64,b"\r\n",[4
  ])is None
 assert by(b"\\x0y\r\n","primary",64,b"\r\n",[4
  ])is None
 assert by(b"\\x0z\r\n","primary",64,b"\r\n",[4
  ])is None
 assert by(b"\\x5f\r\n","primary",64,b"\r\n",[4
  ])is None
 assert by(b"\\xgg\r\n","primary",64,b"\r\n",[4
  ])is None
 assert by(b"\\x0Z\r\n","primary",64,b"\r\n",[4
  ])==b"#"
 assert by(b"\\v00\r\n","primary",64,b"\r\n",[4
  ])is None
 assert by(b"x00\r\n","primary",64,b"\r\n",[3])is None
 assert by(b"\\x0\r\n","primary",64,b"\r\n",[3]
  )is None
 assert by(b"\\x0\\x1\\xA\\x5e\r\n","minimal",
  64,b"\r\n",[13])==b"\x00\x01\x0a\xff"
 assert by(b"\\x00\r\n","minimal",64,b"\r\n",[4
  ])is None
 assert by(b"\\d000\\d193\r\n","duoesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert by(b"\\d194\r\n","duoesc",64,b"\r\n",[5
  ])is None
 assert by(b"\\u000\\u212\r\n","unesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert by(b"\\u213\r\n","unesc",64,b"\r\n",[5]
  )is None
 assert by(b"\\9000\\9313\r\n","nonesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert by(b"\\9314\r\n","nonesc",64,b"\r\n",[5
  ])is None
 assert by(b"\\8000\\8377\r\n","octesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert by(b"\\8400\r\n","octesc",64,b"\r\n",[5
  ])is None
 assert by(b"\\7000\\7513\r\n","septesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert by(b"\\7514\r\n","septesc",64,b"\r\n",[
  5])is None
 assert by(b"\\t000000\\t100110\r\n","ternesc",
  64,b"\r\n",[16])==b"\x00\xff"
 assert by(b"\\t100111\r\n","ternesc",64,
  b"\r\n",[8])is None
 assert bP(b"\x00\xff","quinesc",64,b"\r\n")[0]==b"\\50000\\52010"
 assert by(b"\\50000\\52010\r\n","quinesc",64,
  b"\r\n",[12])==b"\x00\xff"
 assert bP(b"\x00\xff","quatesc",64,b"\r\n")[0]==b"\\q0000\\q3333"
 assert by(b"\\q0000\\q3333\r\n","quatesc",64,
  b"\r\n",[12])==b"\x00\xff"
 assert by(b"Hi&<>$'\\x26\\x00\r\n","chrprint",
  64,b"\r\n",[15])==b"Hi&<>$'\\\x00"
 assert by(b"\\x00 \r\n","primary",64,b"\r\n",[
  5])is None
 assert by(b"\\x00\t\r\n","primary",64,b"\r\n",
  [5])is None
 assert by(b"\xff\\n00\r\n","primary",64,
  b"\r\n",[5])is None
 oe=bP(b"foob","check",64,b"\r\n")
 r8=by(oe[0]+b"\r\n","check",64,
  b"\r\n",[len(r)for r in oe[3]])
 assert r8[:4]==b"foob";assert len(r8)==8
 single=cJ(["a","a","a","a","a"]);assert single["decode_ok"]is True
 assert single["chunks"]==1;assert single["total"]==sum(single["split"].values())
 assert single["header"]+single["payload"]==single["total"]
 assert single["header_vals"][1]=="IDENTIFIERS";assert single["header_vals"][2]==64
 assert single["header_bytes"]==(b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["triquadragesary_text"].startswith(
  b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["triquadragesary_text"].endswith(
  b"-----END IDENTIFIERS-----\r\n")
 assert single["fields"][7]==("x_marker_count",single["data_bytes"])
 assert single["fields"][8]==("triquadragesary_digit_count",2*single[
  "data_bytes"])
 assert single["fields"][9]==("backslase_count",single["data_bytes"])
 assert single["fields"][10]==("duoquadragesary_digit_count",0)
 assert single["fields"][11]==("x_count",0)
 assert single["fields"][12]==("octal_digit_count",0)
 assert single["fields"][16]==("hex_digit_count",0)
 assert single["fields"][20]==("total_digit_count",2*single["data_bytes"]
  )
 assert single["fields"][5][1]==single["data_bytes"]
 assert single["fields"][13][1]==0;assert single["fields"][14][1]<=64
 pair=cJ(["a","b","a","b","a","b"]);assert pair["decode_ok"]is True
 assert pair["wlit"]==1;seq=["_a"]*20+["B"]*5+["c","d","e"]
 core=cJ(seq);assert core["decode_ok"]is True
 assert core["covered"]==len(seq);assert core["trailing"]==0
 assert core["header"]+core["payload"]==core["total"]
 rz=cJ([f"x{i}"for i in range(70)])
 assert rz["chunks"]==1;assert rz["decode_ok"]is True
 for kw in({"line_size":76},{"line_size":72},{"line_size":0},{
  "alphabet_mode":"boundary","line_size":60},{"alphabet_mode":"minimal"},
  {"alphabet_mode":"duoquadragesc"},{"alphabet_mode":"henaquadragesc"},{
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
  assert cJ(seq,**kw)["decode_ok"]is True,kw
 assert jf(seq)["decode_ok"]is True
 assert fv(seq)["decode_ok"]is True
 assert jq(seq)["decode_ok"]is True
 assert nB(seq)["decode_ok"]is True
 assert nw(seq)["decode_ok"]is True;assert tr(seq)["decode_ok"]is True
 assert qW(seq)["decode_ok"]is True;assert oO(seq)["decode_ok"]is True
 assert py(seq)["decode_ok"]is True;assert r1(seq)["decode_ok"]is True
 assert j2(seq)["decode_ok"]is True;assert sI(seq)["decode_ok"]is True
 assert jX(seq)["decode_ok"]is True
 assert jX(seq)["decode_ok"]is True
 assert jZ(seq)["decode_ok"]is True;assert sE(seq)["decode_ok"]is True
 assert r0(seq)["decode_ok"]is True;assert qH(seq)["decode_ok"]is True
 assert qI(seq)["decode_ok"]is True;assert qO(seq)["decode_ok"]is True
 assert r7(seq)["decode_ok"]is True;assert sS(seq)["decode_ok"]is True
 assert oo(seq)["decode_ok"]is True
 assert k7(seq)["decode_ok"]is True;assert sJ(seq)["decode_ok"]is True
 assert qa(seq)["decode_ok"]is True;assert oN(seq)["decode_ok"]is True
 assert uq(seq)["decode_ok"]is True;assert l0(seq)["decode_ok"]is True
 assert rI(seq)["decode_ok"]is True;assert m7(seq)["decode_ok"]is True
 assert o8(seq)["decode_ok"]is True;assert rE(seq)["decode_ok"]is True
 assert o9(seq)["decode_ok"]is True;assert rG(seq)["decode_ok"]is True
 assert ld(seq)["decode_ok"]is True;assert rB(seq)["decode_ok"]is True
 assert qc(seq)["decode_ok"]is True
 assert ka(seq)["decode_ok"]is True
 assert iI(seq)["decode_ok"]is True
 assert pd(seq)["decode_ok"]is True;assert sR(seq)["decode_ok"]is True
 assert gV(seq)==sR(seq)["total"];empty=bR([])
 assert empty["primary"]==0.0;assert empty["eligible"][0]==0
 assert empty["summary"]==[0.0,0.0,0.0,0.0];assert empty["triquadragesary"][3]==()
 sc=bR(["a"]*20);assert sc["eligible"][0]==1
 assert sc["plugin"][0]==0.0;assert sc["primary"]>0.0
 pm=["a","b","a","c","a","b"];mixed=bR(pm)
 assert mixed["primary"]>0.0
 h_bits= -(0.5*math.log2(0.5)+(1/3)*math.log2(1/3)+(1/6)*math.log2(1/6))
 assert abs(mixed["plugin"][1]-h_bits)<1e-9;assert tP(seq)["decode_ok"]is True
 assert kD(seq)["decode_ok"]is True
 assert pS(seq)["decode_ok"]is True;assert pB(seq)["decode_ok"]is True
 assert mm(seq)["decode_ok"]is True;assert rH(seq)["decode_ok"]is True
def test_analyze_results_identifier_triquadragesary_escape_first_last():
 ids=dY();assert ids[:10]==EXPECTED_FIRST10
 assert ids[-10:]==EXPECTED_LAST10
 digest=hashlib.sha256(repr(ids).encode()).hexdigest();assert digest==EXPECTED_SHA256
 assert ki()==EXPECTED_DOC_ANCHORS
 assert fh()==EXPECTED_DOC_OCCURRENCES
