"""Static parity contract (#9914): scripts/analyze_results.py identifier-hexaquadragesary-escape
item-sequence codelength profile vs documented
anchors (none invented); assumptions in PR body.
EXPECTED tables and comparator core segment live in
analyze_results_ident_hexaquadragesary_expected.py (split to stay under the 1048576-byte
inventory threshold)."""
import ast
import hashlib
import heapq
import math
import re
from collections import Counter
from pathlib import Path
from analyze_results_ident_hexaquadragesary_expected import (
    EXPECTED_TOTAL,
    EXPECTED_DISTINCT,
    EXPECTED_MAX_FREQUENCY,
    EXPECTED_MAX_SORTED,
    EXPECTED_MIN_FREQUENCY,
    EXPECTED_MIN_SORTED,
    EXPECTED_PLUGIN,
    EXPECTED_HEXAQUADRAGESARY,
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
    bU,
    bC,
    aL,
    a3,
    aK,
    a6,
    aA,
    aE,
    aC,
    ac,
    ad,
    aw,
    at,
    ak,
    aO,
    aj,
    av,
    al,
    au,
    am,
    an,
    a0,
    aN,
    aB,
    aM,
    a1,
    a2,
    bu,
    aY,
    bb,
    aZ,
    ba,
    a4,
    a5,
    bl,
    bj,
    bp,
    bA,
    bo,
    bk,
    bB,
    bv,
    bc,
    bw,
    bt,
    bz,
    bD,
    bQ,
    bN,
    aa,
    ab,
    ar,
    ao,
    af,
    aJ,
    ae,
    aq,
    ag,
    ap,
    ah,
    aG,
    aU,
    aF,
    aX,
    ax,
    aD,
    az,
    ai,
    aR,
    aI,
    ay,
    aH,
    aS,
    aT,
    bq,
    aP,
    a8,
    aQ,
    a7,
    aV,
    aW,
    bh,
    be,
    bn,
    bx,
    bm,
    bg,
    by,
    br,
    a9,
    bs,
    bS,
    bH,
    bO,
    bG,
    cd,
    bF,
    bR,
    bE,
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
def ed():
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
def kN(ids):
 return Counter(ids)
def iw(ids,target):
 return sorted(x for x,f in kN(ids).items()if f==target)
def py(vals):
 if not vals:
  return 0.0
 vals=sorted(vals);h=(len(vals)-1)*0.5;lo,hi=math.floor(h),math.ceil(h)
 return vals[lo]+(h-lo)*(vals[hi]-vals[lo])
def tQ(vals):
 return sum(vals)/len(vals)if vals else 0.0
def t2(vals):
 if not vals:
  return 0.0
 mu=tQ(vals)
 return math.sqrt(sum((v-mu)**2 for v in vals)/len(vals))
def stats4(vals):
 if not vals:
  return(0.0,0.0,0.0,0.0)
 return(r12(tQ(vals)),r12(py(vals)),r12(min(vals)),r12(max(
  vals)))
def vk_of(freq):
 return Counter(f for f in freq.values()if f>0)
def eS(freq):
 freq={x:f for x,f in freq.items()if f>0};n=sum(freq.values())
 if not n:
  return 0.0
 return-sum((f/n)*math.log(f/n)for f in freq.values())
def tk(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result-=1.0/x;x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(math.log(x)-0.5*inv-inv2/12.0+inv2**2/120.0-inv2**3/252.0)
 return result
def sL(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result+=1.0/(x*x);x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(inv+0.5*inv2+inv*inv2/6.0-inv2**2*inv/30.0+inv2**3*inv/42.0)
 return result
ALPHAS=[10**(-3+0.25*j)for j in range(17)]
def tV(freqs,n=None,v=None,js=None,pj=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 if js is None:
  js=list(range(17))
 if pj is None:
  pj=[0.0]*len(js)
 rows=[]
 for j,lp in zip(js,pj):
  a=ALPHAS[j];big_a=n+v*a
  if big_a>0 and v>0:
   e_val=tk(big_a+1)-sum(((f+a)/big_a)*tk(f+a+1)for f in freqs)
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
 primary=sum(r["w"]*r["e"]for r in rows);tM=rows[0]if rows else None
 for r in rows:
  if tM is None or r["w"]>tM["w"]:
   tM=r
 return{"rows":rows,"primary":primary,"map":tM,"n":n,"v":v}
jH=0.5772156649015328606
def eH(k):
 rv=sum(1/j for j in range(1,k));psi_k= -jH+rv
 alt=sum(((-1)**(j-1))/j for j in range(1,k))
 rA=(math.log(2)-((-1)**(k-1))*(math.log(2)-alt))
 return-psi_k+((-1)**k)*rA
def eL(freq):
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
def fq(ids):
 freq=kN(ids);n,v=len(ids),len(freq)
 mD=("miller_madow","panzeri_treves","grassberger",
  "hausser_strimmer","chao_shen","basharin_sd","jackknife_entropy",
  "simpson","gini_simpson","renyi_2","berger_parker")
 ld=("chao1","chao1_bc","zelterman","chao_bunge10","chao_lee",
  "efron_thisted10","good_toulmin10","jackknife1","jackknife2",
  "bootstrap","good_turing_v_over_c","margalef","menhinick","ttr")
 if not n or not v:
  return([(label,0.0)for label in mD],[(label,0.0)for label in
   ld],0.0)
 vk=vk_of(freq);v1,v2=vk.get(1,0),vk.get(2,0);h=eS(freq)
 corr=(v-1)/(2*n);s_val=sum(n/f for f in freq.values())
 tZ=h+corr+(s_val-1)/(12*n*n)
 grassberger=sum((f/n)*(math.log(n)+eH(f))for f in freq.
  values())
 q6=1-v1/n;h_cs=0.0
 for f in freq.values():
  ph=q6*f/n;denom=1-(1-ph)**n
  if ph>0 and denom>0:
   h_cs-=ph*math.log(ph)/denom
 m2=sum((f/n)*math.log(f/n)**2 for f in freq.values());q_var=max(m2-h*h,0.0)
 sd_b=math.sqrt(q_var/n+(v-1)/(2*n*n))
 if n>=2:
  rM=0.0
  for ident,f in freq.items():
   ua=dict(freq);ua[ident]-=1;rM+=(f/n)*eS(ua)
  o7=n*h-(n-1)*rM
 else:
  o7=h
 ps=[f/n for f in freq.values()];simpson=sum(p*p for p in ps)
 ts=[("miller_madow",h+corr),("panzeri_treves",tZ),(
  "grassberger",grassberger),("hausser_strimmer",eL(freq)),
  ("chao_shen",h_cs),("basharin_sd",sd_b),("jackknife_entropy",o7)
  ,("simpson",simpson),("gini_simpson",1-simpson),("renyi_2",-math.log(
  simpson)if simpson>0 else 0.0),("berger_parker",max(ps)),]
 chao1=(v+v1**2/(2*v2)if v2>0 else v+v1*(v1-1)/2);chao1_bc=v+v1*(v1-1)/(2*(v2+1))
 lam_z=2*v2/v1 if v1 else 0.0;q_z=1-math.exp(-lam_z)
 zelterman=v/q_z if q_z>0 else float(v);n_rare=sum(k*vk.get(k,0)for k in range(1,11))
 q_rare=sum(k*k*vk.get(k,0)for k in range(1,11))
 theta=(1-v1*q_rare/n_rare**2 if n_rare else 0.0)
 uh=sum(1 for f in freq.values()if f>10)
 th=sum(1 for f in freq.values()if 2<=f<=10)
 mg=(uh+th/theta if theta>0 else float(v))
 if q6>0 and n>1:
  kk=sum(f*(f-1)for f in freq.values());gamma2=max(v/q6*kk/(n*(n-1))-1.0,0.0)
  chao_lee=v/q6+v1/q6*gamma2
 else:
  chao_lee=float(v)
 s10=v+sum(((-1)**(k+1))*vk.get(k,0)for k in range(1,11));jack1=v+v1*(n-1)/n
 jack2=(v+v1*(2*n-3)/n-v2*(n-2)**2/(n*(n-1))if n>=2 else 0.0)
 bootstrap=v+sum((1-f/n)**n for f in freq.values())
 kQ=(v/q6 if q6>0 else float(v))
 su=[("chao1",chao1),("chao1_bc",chao1_bc),("zelterman",zelterman),
  ("chao_bunge10",mg),("chao_lee",chao_lee),("efron_thisted10",
  float(s10)),("good_toulmin10",float(s10)),("jackknife1",jack1),(
  "jackknife2",jack2),("bootstrap",bootstrap),("good_turing_v_over_c",
  kQ),("margalef",(v-1)/math.log(n)if n>1 else 0.0),("menhinick"
  ,v/math.sqrt(n)),("ttr",v/n),]
 return ts,su,sd_b
def iV(freqs,beta,n=None,v=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 big_a=n+v*beta
 if big_a<=0 or not freqs:
  return 0.0,0.0,big_a
 h_val=tk(big_a+1)-sum(((f+beta)/big_a)*tk(f+beta+1)for f in
  freqs)
 hq= -sum(((f+beta)/big_a)*math.log((f+beta)/big_a)for f in freqs if f+
  beta>0)
 return h_val,hq,big_a
def hR(freqs,ub):
 freqs=[f for f in freqs if f>0];n=sum(freqs)
 if not n or ub>=1:
  return 0.0
 return-sum((1-ub)*(f/n)*math.log((1-ub)*(f/n))for f in freqs)
def uA(freqs,ub,split):
 base=hR(freqs,ub)
 if ub>0 and split>0:
  return base+ub*math.log(split/ub)
 return base
def n1(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values());n=sum(freqs)
 if not n:
  return 0.0,0.0,0.0
 v1=sum(1 for f in freqs if f==1);ub=v1/(n+v1)if n+v1>0 else 0.0
 return(hR(freqs,ub),uA(freqs,ub,v1),ub)
def mE(qs):
 return-sum(q*math.log(q)for q in qs if q>0)
def kx(ps,qs):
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
def kn_qs(freqs,rf=0.75,lam=None,lower=None):
 freqs=[f for f in freqs if f>0];n,v=sum(freqs),len(freqs)
 if not n or not v:
  return[],0.0
 if lam is None:
  lam=rf*v/n
 if lower is None:
  lower=[1/v]*v
 qs=[max(f-rf,0.0)/n+lam*u for f,u in zip(freqs,lower)]
 return qs,lam
def hz(freq):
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
 _,_,_,_,c1,c2,c3=hz(freq)
 def disc(f):
  return c1 if f==1 else c2 if f==2 else c3
 lam=sum(disc(f)for f in freqs)/n;qs=[max(f-disc(f),0.0)/n+lam/v for f in freqs]
 return qs,lam
def na(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0,0.0
 qs,lam=kn_qs(freqs);qms,_=mkn_qs(freq)
 return mE(qs),mE(qms),lam
def i8(freq):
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
def m9(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0
 return(mE(jm_qs(freqs)),i8(freq))
def rC(freq,p7=5,rf=0.75,lower=None,n_q=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"alpha":0.0,"r":0.0,"qs":[],"seen":[],"sum_seen":0.0}
 seen=[f>p7 for f in freqs];ti=n if n_q is None else n_q
 qs=[(f-rf)/ti if s else 0.0 for f,s in zip(freqs,seen)]
 sum_seen=sum(q for q,s in zip(qs,seen)if s);ub=1.0-sum_seen
 if not any(not s for s in seen):
  alpha=0.0
  if sum_seen>0:
   qs=[q/sum_seen if s else 0.0 for q,s in zip(qs,seen)];sum_seen=sum(qs)
 else:
  if lower is None:
   u_val=1.0/(v if v_u is None else v_u)if(v if v_u is None else v_u)else 0.0
   lower=[u_val]*v
  um=sum(u for u,s in zip(lower,seen)if not s)
  alpha=ub/um if um else 0.0
  qs=[q if s else alpha*u for q,s,u in zip(qs,seen,lower)]
 return{"h":mE(qs),"alpha":alpha,"r":ub,"qs":qs,"seen":seen,
  "sum_seen":sum_seen}
def i7(freq):
 raw=rC(freq)
 return raw["h"],raw["alpha"],raw["r"]
def sb_raw(freq,p7=5,alpha=0.4,lower=None,n_s=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"z":0.0,"qs":[],"rs":[],"seen":[]}
 seen=[f>p7 for f in freqs];ti=n if n_s is None else n_s
 if lower is None:
  vv=v if v_u is None else v_u;u_val=1.0/vv if vv else 0.0;lower=[u_val]*v
 rs=[f/ti if s and ti else alpha*u if not s else 0.0 for f,s,u
  in zip(freqs,seen,lower)]
 z=sum(rs);qs=[r/z if z else 0.0 for r in rs]
 return{"h":mE(qs),"z":z,"qs":qs,"rs":rs,"seen":seen}
def nK(freq):
 raw=sb_raw(freq)
 return raw["h"],raw["z"]
def gE(freq,kmax=10,sR=False,use_z=True,lv=
 None):
 freq={x:f for x,f in freq.items()if f>0};vk=vk_of(freq)
 r6=sorted(k for k,c in vk.items()if c>0);z_of_k={}
 for idx,k in enumerate(r6):
  q=r6[idx-1]if idx else 0;t=(r6[idx+1]if idx+1<len(r6)else 2*k-q)
  z_of_k[k]=ratio(2*vk[k],t-q)
 ks=[k for k in r6 if kmax is None or k<=kmax]
 if not ks:
  return ks,z_of_k,0.0,0.0,0.0,[]
 ys=[math.log(z_of_k[k])if use_z and z_of_k[k]>0 else math.log(vk[k])if
  not use_z else 0.0 for k in ks]
 xs=[math.log(k)for k in ks]
 if lv is not None:
  b=lv;a=tQ([y-b*x for x,y in zip(xs,ys)])
 elif len(ks)<2:
  b,a=0.0,ys[0]
 else:
  ws=[vk[k]if sR else 1.0 for k in ks];sw=sum(ws)
  mx=sum(w*x for w,x in zip(ws,xs))/sw;my=sum(w*y for w,y in zip(ws,ys))/sw
  denom=sum(w*(x-mx)**2 for w,x in zip(ws,xs))
  b=(sum(w*(x-mx)*(y-my)for w,x,y in zip(ws,xs,ys))/denom if denom else
   0.0)
  a=my-b*mx
 residuals=[y-(a+b*x)for x,y in zip(xs,ys)];my=tQ(ys)
 ss_tot=sum((y-my)**2 for y in ys);ss_res=sum(r*r for r in residuals)
 r2=1-ss_res/ss_tot if ss_tot>0 else 0.0
 return ks,z_of_k,a,b,r2,residuals
def pV(k,b):
 if k<1:
  return 0.0
 return(k+1)*(1+1/k)**b
def uk(freq,kmax=10,sR=False,use_z=True,lv=None,
 ub=None,rf="smoothed"):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 ks,z_of_k,a,b,r2,residuals=gE(freq,kmax=kmax,sR=
  sR,use_z=use_z,lv=lv)
 if not n or not v:
  return{"h":0.0,"p0":0.0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":z_of_k,
   "residuals":residuals,"qs":[],"fstars":[],"sum_fstar":0.0}
 vk=vk_of(freq);v1=vk.get(1,0);p0=ratio(v1,n)if ub is None else ub
 def rr(k):
  if rf=="none":
   return float(k)
  if rf=="raw_turing"and vk.get(k+1,0)>0 and vk.get(k,0):
   return(k+1)*vk[k+1]/vk[k]
  return pV(k,b)
 fstars=[rr(f)for f in freqs];sum_fstar=sum(fstars)
 qs=[(1-p0)*fs/sum_fstar if sum_fstar else 0.0 for fs in fstars]
 return{"h":mE(qs),"p0":p0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":
  z_of_k,"residuals":residuals,"qs":qs,"fstars":fstars,"sum_fstar":
  sum_fstar}
def lr(freq):
 raw=uk(freq)
 return raw["h"],raw["p0"],raw["a"],raw["b"]
def eO(ids):
 left={x:set()for x in set(ids)};right={x:set()for x in set(ids)}
 for prev,cur in zip(ids,ids[1:]):
  left[cur].add(prev);right[prev].add(cur)
 return({x:len(s)for x,s in left.items()},{x:len(s)for x,s in right.items
  ()})
def i5(uB):
 items=sorted(uB.items())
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
def dc(lengths):
 out={};code,prev=0,0
 for ident,length in sorted(lengths.items(),key=lambda kv:(kv[1],kv[0])):
  code<<=(length-prev);out[ident]=format(code,"b").zfill(length);code+=1;prev=length
 return out
def jx(freq):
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
def fD(freq):
 freq={x:f for x,f in freq.items()if f>0};n,v=sum(freq.values()),len(freq)
 if not n or not v:
  return(0.0,0.0,0.0,0)
 lengths,_,_=i5(freq);h_bits=eS(freq)/math.log(2)
 length=sum(f*lengths[x]for x,f in freq.items())/n
 return(length,h_bits,length-h_bits,max(lengths.values()))
def g6(ids,alpha,ks=()):
 v=len(set(ids));counts={};total=0.0;prefix={};wanted=set(ks)
 for t,ident in enumerate(ids,start=1):
  before=counts.get(ident,0.0)+alpha;denom=(t-1)+alpha*v
  if denom>0 and before>0:
   total-=math.log2(before/denom)
  counts[ident]=counts.get(ident,0.0)+1
  if t in wanted:
   prefix[t]=total
 return total,prefix
def os(x):
 return math.ceil(math.log2(x))if x>1 else 0
def nh(seq):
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
def tI(seq,n0=None):
 parse=nh(seq);v=(len(set(seq))if n0 is None else n0)
 literal=os(max(v,1))
 bits=sum(os(max(b,1))+literal for b in parse["bounds"])
 if parse["incomplete"]is not None:
  bits+=os(max(parse["dict_size"],1))
 return parse,float(bits)
def tJ(seq):
 n=len(seq);freq=kN(seq)
 h_bits=(eS(freq)/math.log(2)if n else 0.0);parse,bits=tI(seq)
 c=len(parse["phrases"]);norm=(c*math.log2(n)/n if n>1 else 0.0)
 return(h_bits,c,bits,ratio(bits,n),norm)
def nQ(x):
 return(1,x)if isinstance(x,str)else(0,x)
def lm(seq):
 sent="__sentinel__";t4=set(seq)
 while sent in t4:
  sent+="_"
 return sent
def jC(ranks):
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
def dw(ranks):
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
def ny(seq,alphabet):
 lst=list(alphabet);out=[]
 for x in seq:
  idx=lst.index(x);out.append(idx)
  if idx:
   lst.pop(idx);lst.insert(0,x)
 return out
def ug(seq):
 runs=[]
 for x in seq:
  if runs and runs[-1][0]==x:
   runs[-1]=(x,runs[-1][1]+1)
  else:
   runs.append((x,1))
 return runs
def de(counts,total):
 if not total:
  return 0.0
 return-sum((c/total)*math.log2(c/total)for c in counts if c)
def qZ(seq,hH="first",rZ=None):
 seq=list(seq);n=len(seq);alphabet=sorted(set(seq),key=nQ)
 if hH=="none":
  sent=None;ext=seq;rank={x:i for i,x in enumerate(alphabet)}
  order=dw([rank[x]for x in ext])
  last=[ext[i-1]for i in order]if n else[];primary_index=order.index(0)if n else 0
 else:
  sent=lm(seq);ext=seq+[sent]
  if hH=="last":
   rank={x:i for i,x in enumerate(alphabet)};rank[sent]=len(alphabet)
  else:
   rank={sent:0};rank.update({x:i+1 for i,x in enumerate(alphabet)})
  order=jC([rank[x]for x in ext]);last=[ext[i-1]for i in order]
  primary_index=order.index(0)
 m=len(ext);runs=ug(last)
 if rZ is not None:
  ji=list(rZ)
 elif sent is not None:
  ji=[sent]+alphabet
 else:
  ji=alphabet
 mtf=ny(last,ji)
 h_mtf_bits=de(Counter(mtf).values(),m);b_mtf=m*h_mtf_bits
 h_l_bits=de(Counter(last).values(),m);starts={}
 for pos,x in enumerate(sorted(last,key=lambda y:rank[y])):
  starts.setdefault(x,pos)
 seen=Counter();lf=[]
 for x in last:
  lf.append(starts[x]+seen[x]);seen[x]+=1
 oy=[];idx=primary_index
 for _ in range(m):
  oy.append(last[idx]);idx=lf[idx]
 t9=oy[::-1]
 return{"n":n,"m":m,"sentinel":sent,"primary_index":primary_index,"last":
  last,"runs":runs,"run_count":len(runs),"mtf":mtf,"zero_share":ratio(mtf
  .count(0),m),"h_mtf_bits":h_mtf_bits,"b_mtf":b_mtf,"per_token":ratio(
  b_mtf,n),"h_l_bits":h_l_bits,"b_bwt0":m*h_l_bits,"lf":lf,"inverse_ok":
  t9==ext,}
def sh(seq,px=2,method="C",nX=True,rX=None):
 seq=list(seq);n=len(seq);uw=len(set(seq))
 ux=(uw if rX is None else rX)
 contexts={o:{}for o in range(px+1)};bits=[];probs=[];coded=[]
 escape_counts=Counter()
 for t,x in enumerate(seq):
  prob=1.0;k6=None
  for order in range(px,-1,-1):
   if order>t:
    escape_counts[order]+=1
    continue
   ctx=tuple(seq[t-order:t])if order else();te=contexts[order].get(ctx)
   if not te:
    escape_counts[order]+=1
    continue
   total=sum(te.values());distinct=len(te);c=te.get(x,0)
   if c>0:
    if method=="A":
     factor=c/(total+1)
    elif method=="B":
     factor=(c-0.5)/total
    elif method=="D":
     factor=(2*c-1)/(2*total)
    else:
     factor=c/(total+distinct)
    prob*=factor;k6=order
    break
   if method=="A":
    factor=1/(total+1)
   elif method in("B","D"):
    factor=distinct/(2*total)
   else:
    factor=distinct/(total+distinct)
   prob*=factor;escape_counts[order]+=1
  if k6 is None:
   k6= -1;prob*=(1/ux if ux>0 else 1.0)
  probs.append(prob);bits.append(-math.log2(prob)if prob>0 else 0.0)
  coded.append(k6)
  if nX or k6<0:
   top=px
  else:
   top=k6
  for order in range(min(top,t)+1):
   ctx=tuple(seq[t-order:t])if order else()
   te=contexts[order].setdefault(ctx,Counter());te[x]+=1
 return{"bits":bits,"probs":probs,"coded":coded,"escape_counts":
  escape_counts,"contexts":contexts,"total_bits":sum(bits)}
def pk(a,b):
 m=max(a,b)
 return m+math.log(math.exp(a-m)+math.exp(b-m))
def q9(seq,pw=2,alpha=0.5,prior=0.5,ma=None):
 seq=list(seq);n=len(seq);uw=len(set(seq))
 uv=(uw if ma is None else ma);nodes={};bits=[];probs=[]
 kt_bits=[[],[],[]]
 def tU(ctx):
  node=nodes.get(ctx)
  if node is None:
   node={"counts":Counter(),"total":0,"log_pe":0.0,"log_pw":0.0,
    "sum_child":0.0}
   nodes[ctx]=node
  return node
 for t,x in enumerate(seq):
  path=[tuple(seq[t-d:t])if d else()for d in range(min(pw,t)+1)]
  for ctx in path:
   tU(ctx)
  for d in range(3):
   ctx=(tuple(seq[t-d:t])if d and t>=d else());node=nodes.get(ctx)
   c=node["counts"].get(x,0)if node else 0;total=node["total"]if node else 0
   q=((c+alpha)/(total+alpha*uv)if uv>0 else 1.0)
   kt_bits[d].append(-math.log2(q)if q>0 else 0.0)
  le=nodes[()]["log_pw"]
  for ctx in path:
   node=nodes[ctx]
   if uv>0:
    node["log_pe"]+=math.log((node["counts"].get(x,0)+alpha)/(node[
     "total"]+alpha*uv))
  ov=None;ou=None
  for depth in range(len(path)-1,-1,-1):
   node=nodes[path[depth]];old_pw=node["log_pw"]
   if depth==pw:
    new_pw=node["log_pe"]
   else:
    if ov is not None:
     node["sum_child"]+=(ou-ov)
    new_pw=pk(math.log(prior)+node["log_pe"],math.log(1-prior)+
     node["sum_child"])
   node["log_pw"]=new_pw;ov,ou=old_pw,new_pw
  delta=nodes[()]["log_pw"]-le;probs.append(math.exp(delta))
  bits.append(-delta/math.log(2))
  for ctx in path:
   node=nodes[ctx];node["counts"][x]+=1;node["total"]+=1
 return{"bits":bits,"probs":probs,"total_bits":sum(bits),"nodes":nodes,
  "kt_bits":kt_bits}
def r3(node,depth,pw=2,prior=0.5):
 if depth==pw:
  return 1.0
 return math.exp(math.log(prior)+node["log_pe"]-node["log_pw"])
def la(seq,tie="min_repr",ms="overlap",p7=2,cap=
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
  if ms=="nonoverlap":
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
  if best<p7:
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
def hf(sym,rules):
 if sym[0]=="T":
  return[sym[1]]
 a,b=rules[sym[1]]
 return hf(a,rules)+hf(b,rules)
def gB(seq,**kw):
 seq=list(seq);n=len(seq);v=len(set(seq));core=la(seq,**kw)
 r_count=len(core["rules"]);m=len(core["final"]);g=m+2*r_count;alphabet=v+r_count
 b_fixed=float(g*os(alphabet))if alphabet>1 else 0.0
 return{"core":core,"n":n,"v":v,"r_count":r_count,"m":m,"g":g,"alphabet":
  alphabet,"b_fixed":b_fixed,"per_token":ratio(b_fixed,n),"g_over_n":
  ratio(g,n)}
def rh(seq,alpha0=0.5,p7=4,beta=0.5,guard=True,reset=True):
 seq=list(seq);v=len(set(seq))
 def pB(b,total):
  return{"b":b,"e":{},"C":total,"next":{},"default":0,"tc":{},"visits":0}
 states=[pB(alpha0,v*alpha0)];current=0;clones=0;bits=[];probs=[];coded_at=[]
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
  dx=states[dest]["visits"]-(1 if dest==current else 0);cloned=False
  if st["tc"][x]>=p7 and(not guard or dx>st["tc"][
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
def pL(vals,q):
 if not vals:
  return 0.0
 s=sorted(vals)
 if len(s)==1:
  return float(s[0])
 pos=q*(len(s)-1);lo=math.floor(pos);hi=math.ceil(pos)
 if lo==hi:
  return float(s[int(pos)])
 return s[lo]+(s[hi]-s[lo])*(pos-lo)
def ih(syms):
 try:
  return sorted(syms)
 except TypeError:
  return sorted(syms,key=repr)
def qB(freq,m,alloc="primary"):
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
def pN(seq,m=None,alloc="primary",gk="asc",tw=
 False,lower=1<<23,flush=4):
 seq=list(seq);freq=kN(seq);n,v=len(seq),len(freq)
 if m is None:
  m=4096 if v<=4096 else 1
  while m<2*v:
   m<<=1
 elif m<v:
  m=1
  while m<2*v:
   m<<=1
 mbits=int(math.log2(m))if m>0 else 0
 if gk=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=ih(freq)
 q=qB(freq,m,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/m)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/m)*math.log2(q[x]/m)for x in alphabet)if v else 0.0)
 pD=(list(range(n))if tw else list(range(n-1,-1,-1)));state=lower
 emitted=[];rows=[]
 for pos in pD:
  x=seq[pos];before=state;qq,cc=q[x],cum[x];x_max=((lower>>mbits)<<8)*qq;cnt=0
  while state>=x_max:
   emitted.append(state&255);state>>=8;cnt+=1
  state=((state//qq)<<mbits)+(state%qq)+cc
  rows.append((pos+1,x,qq,cc,before,cnt,state))
 x_final=state;tm=len(emitted)
 if not n:
  total_bits=0.0
 elif flush is None:
  total_bits=8*tm+math.log2(x_final)
 else:
  total_bits=float(8*(tm+flush))
 stack=list(emitted);dstate=x_final;decoded=[];sE=[None]*m if v else[]
 for x in alphabet:
  for slot in range(cum[x],cum[x]+q[x]):
   sE[slot]=x
 ok=True
 for _ in range(n):
  slot=dstate&(m-1);x=sE[slot]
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
 rn=list(reversed(seq))if tw else list(seq)
 decode_ok=bool(ok and decoded==rn)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"m":m,"mbits":
  mbits,"lower":lower,"ideal":ideal,"cross":cross,"h_q":h_q,"x_final":
  x_final,"emitted":emitted,"e":tm,"total_bits":total_bits,"rows":
  rows,"decode_ok":decode_ok,"decode_final":dstate,"consumed":tm-len
  (stack),"decoded":decoded}
def ii(slot,table_l,r_bits,spread):
 if spread=="bitrev":
  rank=0;x=slot
  for _ in range(r_bits):
   rank=(rank<<1)|(x&1);x>>=1
  return rank
 return(slot*spread)%table_l
def p5(seq,table_l=None,alloc="primary",gk="asc",
 tw=False,end_state=None,jA=None,spread=2654435761):
 seq=list(seq);freq=kN(seq);n,v=len(seq),len(freq)
 if table_l is None:
  table_l=4096 if v<=4096 else 1
  while table_l<2*v:
   table_l<<=1
 elif table_l<v:
  table_l=1
  while table_l<2*v:
   table_l<<=1
 r_bits=int(math.log2(table_l))if table_l>0 else 0
 if gk=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=ih(freq)
 q=qB(freq,table_l,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/table_l)*math.log2(q[x]/table_l)for x in alphabet)if v
  else 0.0)
 ends=[cum[x]+q[x]for x in alphabet];slot_symbol=[];slot_rank=[]
 for slot in range(table_l):
  rank=ii(slot,table_l,r_bits,spread);slot_rank.append(rank)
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
 pD=(list(range(n))if tw else list(range(n-1,-1,-1)));cur=end_state
 emitted=[];rows=[];nb_by_pos=[0]*n
 for pos in pD:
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
 initial=cur;tm=sum(nb_by_pos)
 if jA is None:
  jA=r_bits
 total_bits=float(jA+tm)if n else 0.0;stack=list(emitted)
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
 rn=list(reversed(seq))if tw else list(seq)
 decode_ok=bool(ok and decoded==rn and dstate==end_state and not
  stack)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"l":table_l,"r":
  r_bits,"ideal":ideal,"cross":cross,"h_q":h_q,"slot_symbol":slot_symbol,
  "slot_rank":slot_rank,"slots_of":slots_of,"slot_j":slot_j,"slot_t":
  slot_t,"slot_nb":slot_nb,"initial":initial,"end_state":end_state,
  "emitted":emitted,"e":tm,"total_bits":total_bits,"rows":rows,
  "nb_by_pos":nb_by_pos,"decode_ok":decode_ok,"decode_final":dstate,
  "consumed":tm if decode_ok else 0,"decoded":decoded,"visits":
  visits,"spread":spread}
def hp(m):
 b=0 if m==1 else(m-1).bit_length()
 return b,(1<<b)-m
def ho(n,m):
 q,rem=divmod(n,m)
 if m==1:
  return q+1
 b,cutoff=hp(m)
 return q+1+(b-1 if rem<cutoff else b)
def fB(n,m,unary="zeros_one"):
 q,rem=divmod(n,m)
 if unary=="ones_zero":
  prefix="1"*q+"0"
 else:
  prefix="0"*q+"1"
 if m==1:
  return prefix
 b,cutoff=hp(m)
 if rem<cutoff:
  return prefix+(format(rem,f"0{b-1}b")if b>1 else"")
 return prefix+format(rem+cutoff,f"0{b}b")
def hE(ids,freq,mode="freq_desc"):
 if mode=="id_asc":
  return ih(freq)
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
def kP(ids,pM="freq_desc",tv=None,unary="zeros_one"):
 ids=list(ids);freq=kN(ids);order=hE(ids,freq,pM)
 ranks={x:i for i,x in enumerate(order)};occ_ranks=[ranks[x]for x in ids]
 if tv is not None:
  m_star=tv
 elif ids:
  m_star=min(range(1,65),key=lambda m:(sum(ho(r,m)for r in
   occ_ranks),m))
 else:
  m_star=1
 lengths=[ho(r,m_star)for r in occ_ranks]
 codewords={x:fB(ranks[x],m_star,unary)for x in order}
 bits="".join(codewords[x]for x in ids);decoded=[];pos=0
 b,cutoff=hp(m_star);ok=True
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
def fy(v):
 return 2*(v.bit_length()-1)+1
def fx(v):
 fl=v.bit_length()-1
 return fy(fl+1)+fl
def fz(v):
 total=1;k=v
 while k>1:
  bits=k.bit_length();total+=bits;k=bits-1
 return total
def hk(v):
 a,b=1,2;k=2
 while b<=v:
  a,b=b,a+b;k+=1
 return k
def gu(v):
 fl=v.bit_length()-1
 return"0"*fl+format(v,"b")
def gp(v):
 fl=v.bit_length()-1;suffix=(format(v-(1<<fl),f"0{fl}b")if fl else"")
 return gu(fl+1)+suffix
def gy(v):
 groups=[];k=v
 while k>1:
  groups.append(format(k,"b"));k=len(groups[-1])-1
 return"".join(reversed(groups))+"0"
def dA(v):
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
def gH(v):
 return"0"*(v-1)+"1"
jG=(("delta",gp,fx),("gamma",
 gu,fy),("omega",gy,fz)
 ,("fibonacci",dA,hk),("unary",gH,
 lambda v:v))
def gS(bits,pos):
 z=0
 while pos<len(bits)and bits[pos]=="0":
  z+=1;pos+=1
 if pos+z+1>len(bits):
  return None,pos
 return int(bits[pos:pos+z+1],2),pos+z+1
def gR(bits,pos):
 head,pos=gS(bits,pos)
 if head is None:
  return None,pos
 fl=head-1
 if pos+fl>len(bits):
  return None,pos
 suffix=int(bits[pos:pos+fl],2)if fl else 0
 return(1<<fl)+suffix,pos+fl
def gT(bits,pos):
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
fL={"delta":gR,"gamma":gS,"omega":
 gT}
def mB(ids,pM="freq_desc",offset=0):
 ids=list(ids);freq=kN(ids);order=hE(ids,freq,pM)
 ranks={x:i+1 for i,x in enumerate(order)};coded={x:ranks[x]+offset for x in order}
 totals,codewords,lengths={},{},{}
 for label,cw_fn,len_fn in jG:
  codewords[label]={x:cw_fn(coded[x])for x in order}
  lengths[label]={x:len_fn(coded[x])for x in order}
  totals[label]=sum(lengths[label][x]for x in ids)
 occ_lengths=[lengths["delta"][x]for x in ids];decode={}
 for label in("delta","gamma","omega"):
  bits="".join(codewords[label][x]for x in ids);inv={coded[x]:x for x in order}
  decoded,pos,ok=[],0,True
  for _ in ids:
   value,pos=fL[label](bits,pos)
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
def nF(freq,limit=10,o8=False,sH=False,
 gv=False):
 freq={x:f for x,f in freq.items()if f>0};v=len(freq)
 if not v:
  return{},True,limit
 feasible=v<=(1<<limit);used=limit if feasible else os(v)
 if v==1:
  return{next(iter(freq)):1},feasible,used
 asc=ih(freq);rank={x:i for i,x in enumerate(asc)}
 def un(x):
  return-rank[x]if sH else rank[x]
 uo=[(freq[x],0,un(x),x)for x in asc]
 uo.sort(key=lambda t:(t[0],t[1],t[2]))
 if gv:
  queue=sorted(uo,key=lambda t:(-t[0],repr(t[3])))
 else:
  queue=list(uo)
 for _level in range(used,1,-1):
  sc=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];sc.append((a[0]+b[0],1,len(sc),(a,b)))
  merged=uo+sc
  merged.sort(key=lambda t:(t[0],-t[1]if o8 else t[1],t[2]));queue=merged
 lengths={x:0 for x in freq}
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*v-2]:
  count(item)
 return lengths,feasible,used
def t1(ids,limit=10,**kw):
 ids=list(ids);freq=kN(ids)
 lengths,feasible,used=nF(freq,limit,**kw);codewords={}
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
qp="\uffffNYT"
def qA(counts,distinct,nA,kU,hu):
 rank={x:i for i,x in enumerate(distinct)};heap=[]
 for x in distinct:
  if x in counts or hu is not None:
   weight=counts.get(x,0)+(hu or 0.0)
   heap.append((weight,0,x,rank[x],("leaf",x)))
 if kU:
  heap.append((nA,0,qp,len(distinct),("leaf",qp)))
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
def lM(seq,bitstring,distinct,width,m7,nA,
 nJ,hu):
 counts={};pos=0;decoded=[];v=len(distinct)
 for _ in range(len(seq)):
  tB=(nJ or hu is not None or len(counts)<v)
  root,_paths,s1=qA(counts,distinct,nA,tB,
   hu)
  if root is None:
   return False,pos,len(bitstring)-pos
  node=root
  while node[0]!="leaf":
   if pos>=len(bitstring):
    return False,pos,0
   bit=bitstring[pos];pos+=1;node=node[1]if bit=="0"else node[2]
  if node[1]==qp:
   if width:
    chunk=bitstring[pos:pos+width]
    if len(chunk)<width:
     return False,pos,0
    pos+=width;idx=int(chunk,2)
   else:
    idx=0
   if idx>=len(m7):
    return False,pos,len(bitstring)-pos
   symbol=m7[idx]
  else:
   symbol=node[1]
  decoded.append(symbol);counts[symbol]=counts.get(symbol,0)+1
 ok=decoded==list(seq)and pos==len(bitstring)
 return ok,pos,len(bitstring)-pos
def s4(seq,nA=1.0,nJ=False,kV="id_asc",
 lB=False,hQ=False,hu=None):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct)
 if lB:
  width=os(v+1)
 else:
  width=os(v)
 if kV=="first":
  m7=[]
  for x in seq:
   if x not in m7:
    m7.append(x)
 else:
  m7=list(distinct)
 rz={x:i for i,x in enumerate(m7)};counts={};rows=[];on=[]
 attributed={};first_pos={};first_bits={};split=[0,0,0];new_count=0;repeat_count=0
 cum=0
 for pos,x in enumerate(seq,1):
  lg=x in counts;iQ=counts.get(x,0)
  if hQ:
   counts[x]=iQ+1
  tB=(nJ or hu is not None or len(counts)<v)
  _root,paths,s1=qA(counts,distinct,nA,tB,
   hu)
  if lg:
   repeat_count+=1
  else:
   new_count+=1;first_pos[x]=pos
  if hu is not None or lg or hQ:
   code=paths[x]
   if lg:
    split[2]+=len(code)
   else:
    split[0]+=len(code)
  else:
   r5=paths[qp];fixed=format(rz[x],"b").zfill(width)if width else""
   code=r5+fixed;split[0]+=len(r5);split[1]+=width
  if not lg:
   first_bits[x]=len(code)
  cum+=len(code);on.append(code);attributed[x]=attributed.get(x,0)+len(code)
  rows.append((pos,x,lg,iQ,code,len(code),cum))
  if not hQ:
   counts[x]=iQ+1
 bitstring="".join(on)
 ht=(nJ or hu is not None or len(counts)<v)
 _root,final_paths,final_depths=qA(counts,distinct,nA,
  ht,hu)
 if hQ:
  decode_ok=False;consumed=0;trailing=len(bitstring)
 elif seq:
  decode_ok,consumed,trailing=lM(seq,bitstring,distinct,width,
   m7,nA,nJ,hu)
 else:
  decode_ok,consumed,trailing=True,0,0
 return{"total":cum,"rows":rows,"bitstring":bitstring,"occ_lengths":[r[5]
  for r in rows],"attributed":attributed,"first_pos":first_pos,
  "first_bits":first_bits,"split":tuple(split),"new_count":new_count,
  "repeat_count":repeat_count,"final_paths":final_paths,"final_depths":
  final_depths,"decode_ok":decode_ok,"consumed":consumed,"trailing":
  trailing,"width":width,"distinct":distinct}
def g7(seq):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct);width=os(v)
 rank={x:i for i,x in enumerate(distinct)};counts={};total=0;pop=heapq.heappop
 push=heapq.heappush;tz=heapq.heapify
 for x in seq:
  nyt=x not in counts;leaves=[(c,0,s,rank[s],s==x)for s,c in counts.items()]
  if len(counts)<v:
   leaves.append((1.0,0,qp,v,nyt))
  tz(leaves);seqn=v+1;depth=0
  while len(leaves)>1:
   w1,h1,m1,_a,c1=pop(leaves);w2,h2,m2,_b,c2=pop(leaves);q3=c1 or c2
   if q3:
    depth+=1
   push(leaves,(w1+w2,1+(h1 if h1>h2 else h2),m1 if m1<m2 else m2,seqn,
    q3))
   seqn+=1
  total+=depth+(width if nyt else 0);counts[x]=counts.get(x,0)+1
 return total
def lY(seq,i,window,max_len,overlap,ly):
 n=len(seq);qX,best_d=0,0;tO=min(max_len,n-i)
 for d in range(1,min(window,i)+1):
  ell=0;limit=tO if overlap else min(tO,d)
  while ell<limit and seq[i+ell]==seq[i-d+ell]:
   ell+=1
  if ell>qX or(ly and ell==qX and ell>0):
   qX,best_d=ell,d
   if qX==tO and not ly:
    break
 return qX,best_d
def pr(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,ly=False,i9=True,nu=True,hx=
 "sorted",width_v=None):
 seq=list(seq);n=len(seq);v=len(set(seq))if width_v is None else width_v
 width=os(v)if v>1 else 0;nf=(1 if i9 else 0)+width
 oE=os(window)if window>1 else 0
 rE=os(max_len-min_match+1)if max_len>=min_match else 0;tokens=[]
 allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter();cum=0;i=0
 while i<n:
  ell,d=lY(seq,i,window,max_len,overlap,ly)
  iX=ell<min_match
  if lazy and not iX and i+1<n:
   rk,s0=lY(seq,i+1,window,max_len,overlap,ly
    )
   if rk>=ell+1:
    iX=True
  if iX:
   charge=nf;cum+=charge
   tokens.append((i+1,"literal",seq[i],1,charge,cum,(seq[i],)));allocated[i]+=charge
   lit_counts[seq[i]]+=1;i+=1
  else:
   charge=((1 if nu else 0)+oE+rE);cum+=charge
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
def h9(seq,order):
 freq=kN(seq)
 if order=="freq_desc":
  return[x for x,_f in sorted(freq.items(),key=lambda kv:(-kv[1],repr(kv[
   0])))]
 if order=="first":
  seen=[]
  for x in seq:
   if x not in seen:
    seen.append(x)
  return seen
 return ih(freq)
def nn(codes,initial,offset=0,cap=None,q1=None,nw=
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
  out.extend(cur);skip=(nw is not None and len(prev)>=nw)
  if not skip:
   if cap is not None and q1=="freeze"and next_code>=cap:
    pass
   else:
    dictionary[next_code]=prev+(cur[0],);next_code+=1
    if cap is not None and q1=="reset"and next_code>=cap and cap>len(
     initial):
     dictionary={offset+i:(x,)for i,x in enumerate(initial)}
     next_code=offset+len(initial)
  prev=cur
 return{"ok":ok,"out":out,"kwkwk":kwkwk,"final_size":len(dictionary),
  "next_code":next_code}
def rT(seq,order="sorted",offset=0,cap=None,q1=None,
 nw=None,n2="primary",width_v=None):
 seq=list(seq);n=len(seq);initial=h9(seq,order);v=len(initial)
 dictionary={(x,):offset+i for i,x in enumerate(initial)};next_code=offset+v;raw=[]
 additions=[]
 if n:
  w=(seq[0],);start=1
  for i in range(1,n):
   c=seq[i]
   if nw is not None and len(w)>=nw:
    raw.append((start,dictionary[w],w,next_code));w=(c,);start=i+1
   elif w+(c,)in dictionary:
    w=w+(c,)
   else:
    raw.append((start,dictionary[w],w,next_code))
    if cap is not None and q1=="freeze"and next_code>=cap:
     pass
    else:
     phrase=w+(c,);dictionary[phrase]=next_code
     additions.append((next_code,phrase,len(phrase),len(raw)));next_code+=1
     if cap is not None and q1=="reset"and next_code>=cap and cap>v:
      dictionary={(x,):offset+j for j,x in enumerate(initial)};next_code=offset+v
    w=(c,);start=i+1
  raw.append((start,dictionary[w],w,next_code))
 final_size=len(dictionary);widths=[]
 for _start,code,s3,tT in raw:
  if n2=="fixed_final":
   width=os(max(2,final_size))
  elif n2=="fixed_initial":
   vv=v if width_v is None else width_v;width=max(1,os(vv))
  elif n2=="code_value":
   width=max(1,code.bit_length())
  elif v<=1:
   width=1
  elif offset:
   width=max(1,os(tT+1))
  else:
   width=max(1,os(tT))
  widths.append(width)
 emissions=[];allocated=[0.0]*n;contain_counts=Counter();multi_counts=Counter();cum=0
 for idx,((start,code,phrase,tT),width)in enumerate(zip(raw,widths),
  1):
  cum+=width;emissions.append((idx,start,code,phrase,len(phrase),width,cum,tT))
  for j,x in enumerate(phrase):
   allocated[start-1+j]+=width/len(phrase)
   if len(phrase)>1:
    multi_counts[x]+=1
  for x in set(phrase):
   contain_counts[x]+=1
 dec=nn([e[2]for e in emissions],initial,offset=offset,cap=cap,
  q1=q1,nw=nw)
 return{"total":cum,"emissions":emissions,"additions":additions,
  "allocated":allocated,"contain_counts":contain_counts,"multi_counts":
  multi_counts,"final_size":final_size,"final_next_code":next_code,
  "decode_ok":dec["ok"]and dec["out"]==seq,"covered":len(dec["out"]),
  "trailing":0,"kwkwk":dec["kwkwk"],"decoder_final_size":dec["final_size"
  ]}
def c5(freq,alphabet,limit=15):
 used=[x for x in alphabet if freq.get(x,0)>0];lengths={x:0 for x in alphabet}
 m=len(used)
 if not m:
  return lengths
 if m==1:
  lengths[used[0]]=1
  return lengths
 feasible=m<=(1<<limit);nY=limit if feasible else os(m)
 order={x:i for i,x in enumerate(alphabet)}
 uo=sorted([(freq[x],0,order[x],x)for x in used],key=lambda t:(t[0],
  t[1],t[2]))
 queue=list(uo)
 for _level in range(nY,1,-1):
  sc=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];sc.append((a[0]+b[0],1,len(sc),(a,b)))
  queue=sorted(uo+sc,key=lambda t:(t[0],t[1],t[2]))
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*m-2]:
  count(item)
 return lengths
def lP(lengths,alphabet):
 codes={};code,prev=0,0
 for x in sorted((x for x in alphabet if lengths.get(x,0)>0),key=lambda x
  :(lengths[x],alphabet.index(x))):
  ln=lengths[x];code<<=(ln-prev);codes[x]=format(code,"b").zfill(ln);code+=1;prev=ln
 return codes
def iU(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,ly=False,header_mode="primary",kA=4,rV=15,
 rq=False,mS=False,q2=False,jb=False,
 d5=None):
 seq=list(seq);n=len(seq);distinct=ih(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if jb:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lY(seq,i,window,max_len,overlap,ly)
  iX=ell<min_match
  if lazy and not iX and i+1<n:
   rk,_dn=lY(seq,i+1,window,max_len,overlap,ly)
   if rk>=ell+1:
    iX=True
  if iX:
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
 if q2:
  alphabet=(distinct+len_syms+[("dist",d)for d in dist_alphabet]+[("eob",
   )])
  freq=Counter(ll_freq)
  for d,c in dist_freq.items():
   freq[("dist",d)]+=c
  lengths=c5(freq,alphabet,rV)
  ll_lengths={x:lengths[x]for x in ll_alphabet}
  dist_lengths={d:lengths[("dist",d)]for d in dist_alphabet}
  codes=lP(lengths,alphabet)
  rK={x:codes[x]for x in ll_alphabet if x in codes}
  mA={d:codes[("dist",d)]for d in dist_alphabet if("dist",d)in
   codes}
 else:
  if rq:
   w_ll=os(v+16)if v+16>1 else 1;ll_lengths={x:w_ll for x in ll_alphabet}
  else:
   ll_lengths=c5(ll_freq,ll_alphabet,rV)
  if mS:
   dist_lengths={d:6 for d in dist_alphabet}
  else:
   dist_lengths=c5(dist_freq,dist_alphabet,rV)
  rK=lP(ll_lengths,ll_alphabet)
  mA=lP(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 elif header_mode=="three_only":
  header=3
 elif q2:
  header=3+kA*len(alphabet)
 else:
  ng=(len(ll_alphabet)if d5 is None else
   d5)
  header=(3+kA*ng+kA*window)
 tokens=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;mb=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   ll_len=ll_lengths[arg];d_len=0;charge=ll_len;shown=arg
   mb.append(rK[arg]);lit_counts[arg]+=1;covering_counts[arg]+=1
  else:
   ll_len=ll_lengths[("len",ell)];d_len=dist_lengths[arg];charge=ll_len+d_len
   shown=(ell,arg);mb.append(rK[("len",ell)])
   mb.append(mA[arg])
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
 mb.append(rK[("eob",)]);bits="".join(mb)
 rev_ll={c:x for x,c in rK.items()}
 sr={c:x for x,c in mA.items()}
 max_ll=max((len(c)for c in rev_ll),default=0)
 max_d=max((len(c)for c in sr),default=0);decoded=[];pos=0;ok=True;trailing=0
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
    if bits[pos:end]in sr:
     hit_d=bits[pos:end]
     break
   if hit_d is None:
    ok=False
    break
   pos+=len(hit_d);d=sr[hit_d]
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
def e1(seq,pos,hl,mode):
 if mode=="single":
  return 0
 if hl:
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
  if hl:
   return 0
  return 1 if base in(1,2)else 2
 if mode=="eight":
  return 2*base+(pos%2)
 raise ValueError(mode)
def dl(mode):
 return{"primary":4,"single":1,"two":3,"eight":8}[mode]
def kn(seq,window=128,max_len=24,min_match=2,overlap=True,lazy=
 False,ly=False,iP="primary",pR=4,kA=4
 ,header_mode="primary",rV=15,jb=False):
 seq=list(seq);n=len(seq);distinct=ih(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if jb:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lY(seq,i,window,max_len,overlap,ly)
  iX=ell<min_match
  if lazy and not iX and i+1<n:
   rk,_dn=lY(seq,i+1,window,max_len,overlap,ly)
   if rk>=ell+1:
    iX=True
  if iX:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 iO=[];t0=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   t0.append((start,arg))
  else:
   pY=t0[0][0]if t0 else start
   iO.append((pY,list(t0),ell,arg));t0=[]
 if t0:
  iO.append((t0[0][0],list(t0),0,0))
 n_ctx=dl(iP);lit_freq=[Counter()for _ in range(n_ctx)]
 lit_contexts={};hl=True
 for _start,lits,_ell,_d in iO:
  for pos1,sym in lits:
   ctx=e1(seq,pos1-1,hl,iP);hl=False
   lit_contexts[pos1]=ctx;lit_freq[ctx][sym]+=1
 lit_lengths=[c5(lit_freq[c],distinct,64 if rV is
  None else rV)for c in range(n_ctx)]
 pd=[lP(lit_lengths[c],distinct)for c in range(n_ctx)]
 ox=sorted({(len(lits),ell)for _s,lits,ell,_d in iO})
 cmd_alphabet=ox+[("eob",)];cmd_freq=Counter()
 for _s,lits,ell,_d in iO:
  cmd_freq[(len(lits),ell)]+=1
 cmd_freq[("eob",)]+=1
 cmd_lengths=c5(cmd_freq,cmd_alphabet,64 if rV is
  None else rV)
 ow=lP(cmd_lengths,cmd_alphabet)
 dist_alphabet=([("short",k)for k in range(pR)]+[("dist",d)for d
  in range(1,window+1)])
 dist_freq=Counter();ring=[];ring_hits=[0]*pR;explicit=0;iM=[]
 for _s,_lits,ell,d in iO:
  if not ell:
   iM.append(None)
   continue
  if pR and d in ring:
   slot=ring.index(d);sym=("short",slot);ring_hits[slot]+=1
  else:
   sym=("dist",d);explicit+=1
  dist_freq[sym]+=1;iM.append(sym)
  if pR:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:pR]
 dist_lengths=c5(dist_freq,dist_alphabet,64 if rV
  is None else rV)
 mA=lP(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 else:
  header=(6+2+kA*(n_ctx*v+len(cmd_alphabet)+len(dist_alphabet))+
   10*(len(cmd_alphabet)-1))
 commands=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;mb=[]
 for idx,(start,lits,ell,d)in enumerate(iO,1):
  pair=(len(lits),ell);tc=cmd_lengths[pair];mb.append(ow[pair])
  rI=[];contexts=[]
  for pos1,sym in lits:
   ctx=lit_contexts[pos1];contexts.append(ctx);ln=lit_lengths[ctx][sym]
   rI.append(ln);mb.append(pd[ctx][sym]);allocated[pos1-1]+=ln
   lit_counts[sym]+=1
  rg=0
  if ell:
   sym_d=iM[idx-1];rg=dist_lengths[sym_d]
   mb.append(mA[sym_d]);mr=start+len(lits)
   for j in range(ell):
    allocated[mr-1+j]+=(tc+rg)/ell
    covered_counts[seq[mr-1+j]]+=1
  charge=tc+sum(rI)+rg;payload+=charge
  commands.append((idx,start,len(lits),ell,d,tuple(contexts),tc,
   rg,tuple(rI),sum(rI),charge,payload))
  iR=[sym for _p,sym in lits]
  if ell:
   cs=start+len(lits);iR+=seq[cs-1:cs-1+ell]
  for x in set(iR):
   covering_counts[x]+=1
 eob_len=cmd_lengths[("eob",)];payload+=eob_len
 mb.append(ow[("eob",)]);bits="".join(mb)
 uc={c:x for x,c in ow.items()}
 ud=[{c:x for x,c in codes.items()}for codes in pd]
 sr={c:x for x,c in mA.items()}
 tN=max((len(c)for c in uc),default=0)
 tP=[max((len(c)for c in rev),default=0)for rev in ud]
 rW=max((len(c)for c in sr),default=0)
 def sm(rev,pos,maxlen):
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];pos=0;ok=True;trailing=0;rc=[];dV=True
 while True:
  sym,pos2=sm(uc,pos,tN)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   trailing=len(bits)-pos
   break
  ins,ell=sym
  for _ in range(ins):
   if iP=="single":
    ctx=0
   elif dV:
    base=0;ctx=(2*base+(len(decoded)%2)if iP=="eight"else base)
   else:
    prev=decoded[-1]
    if isinstance(prev,str)and prev.startswith("_"):
     base=1
    elif isinstance(prev,str)and prev[:1].isupper():
     base=2
    else:
     base=3
    if iP=="primary":
     ctx=base
    elif iP=="two":
     ctx=1 if base in(1,2)else 2
    else:
     ctx=2*base+(len(decoded)%2)
   dV=False;lit,pos2=sm(ud[ctx],pos,tP[ctx])
   if lit is None:
    ok=False
    break
   pos=pos2;decoded.append(lit)
  if not ok:
   break
  if ell:
   dsym,pos2=sm(sr,pos,rW)
   if dsym is None:
    ok=False
    break
   pos=pos2
   if dsym[0]=="short":
    if dsym[1]>=len(rc):
     ok=False
     break
    d=rc[dsym[1]]
   else:
    d=dsym[1]
   if d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
   if pR:
    rc=[d]+[x for x in rc if x!=d];rc=rc[:pR]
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
def lR(uB,alphabet,table_l):
 v=len(alphabet)
 if not v:
  return{}
 q={x:1 for x in alphabet};rest=table_l-v
 ur=sum(uB.get(x,0)for x in alphabet)
 if rest<=0 or ur<=0:
  return q
 raw={x:rest*uB.get(x,0)/ur for x in alphabet}
 base={x:math.floor(raw[x])for x in alphabet}
 for x in alphabet:
  q[x]+=base[x]
 rem=rest-sum(base.values())
 order=sorted(alphabet,key=lambda x:(-(raw[x]-base[x]),-uB.get(x,0),
  repr(x)))
 for x in order[:rem]:
  q[x]+=1
 return q
def qo(seq,window=128,max_len=24,min_match=3,overlap=True,lazy=
 False,ly=False,pR=3,fse_l=4096,ja="fse",
 kA=4,header_mode="primary",rV=15,jb=False):
 seq=list(seq);n=len(seq);distinct=ih(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if jb:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lY(seq,i,window,max_len,overlap,ly)
  iX=ell<min_match
  if lazy and not iX and i+1<n:
   rk,_dn=lY(seq,i+1,window,max_len,overlap,ly)
   if rk>=ell+1:
    iX=True
  if iX:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 sB=[];t0=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   t0.append((start,arg))
  else:
   p1=t0[0][0]if t0 else start
   sB.append((p1,list(t0),ell,arg));t0=[]
 if t0:
  sB.append((t0[0][0],list(t0),0,0))
 hv=[];kY=[]
 for _s,lits,_ell,_d in sB:
  for pos1,sym in lits:
   hv.append(pos1);kY.append(sym)
 lit_n=len(kY);lit_freq=Counter(kY);table_l=fse_l
 while table_l<max(2,v):
  table_l<<=1
 r_bits=int(math.log2(table_l));q=lR(lit_freq,distinct,table_l);cum={};run=0
 for x in distinct:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in distinct};nb_by_pos={}
 if ja=="huffman":
  lit_lengths=c5(lit_freq,distinct,64 if rV is
   None else rV)
  for pos1,sym in zip(hv,kY):
   nb_by_pos[pos1]=lit_lengths[sym]
  renorm_bits=sum(nb_by_pos.values());final_bits=0;lit_bits=renorm_bits
  kO=list(kY);fse_ok=True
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
   x=kY[idx];found=None
   for nb in range(r_bits+1):
    t=cur>>nb
    if q[x]<=t<2*q[x]and nb==r_bits-(t.bit_length()-1):
     found=(t-q[x],nb,t)
     break
   if found is None:
    raise ValueError("FSE encode state")
   j,nb,t=found;emitted.append(cur-(t<<nb));nb_by_pos[hv[idx]]=nb
   cur=table_l+slots_of[x][j]
  initial=cur;renorm_bits=sum(nb_by_pos.values());final_bits=r_bits if lit_n else 0
  lit_bits=renorm_bits+final_bits;stack=list(emitted);dstate=initial;kO=[]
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
   kO.append(x);t=slot_t[slot];nb=slot_nb[slot]
   value=stack.pop()if stack else 0;dstate=(t<<nb)+value
  fse_ok=bool(fse_ok and kO==kY and dstate==table_l and
   not stack)
 ll_values=sorted({len(lits)for _s,lits,_e,_d in sB})
 ll_alphabet=ll_values+[("eob",)]
 ll_freq=Counter(len(lits)for _s,lits,_e,_d in sB);ll_freq[("eob",)]+=1
 ml_alphabet=sorted({ell for _s,_l,ell,_d in sB if ell})
 ml_freq=Counter(ell for _s,_l,ell,_d in sB if ell);ring=[]
 ring_hits=[0]*pR;explicit=0;repeat_n=0;nM=[]
 for _s,_lits,ell,d in sB:
  if not ell:
   nM.append(None)
   continue
  if pR and d in ring:
   slot=ring.index(d);sym=("R",slot+1);ring_hits[slot]+=1;repeat_n+=1
  else:
   sym=("OF",d);explicit+=1
  nM.append(sym)
  if pR:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:pR]
 nD={s for s in nM if s}
 of_alphabet=([("R",k+1)for k in range(pR)if("R",k+1)in nD
  ]+sorted((s for s in nD if s[0]=="OF"),key=lambda s:s[1]))
 of_freq=Counter(s for s in nM if s)
 limit=64 if rV is None else rV
 ll_lengths=c5(ll_freq,ll_alphabet,limit)
 ml_lengths=c5(ml_freq,ml_alphabet,limit)
 of_lengths=c5(of_freq,of_alphabet,limit)
 rK=lP(ll_lengths,ll_alphabet)
 rY=lP(ml_lengths,ml_alphabet)
 r8=lP(of_lengths,of_alphabet)
 dZ=sum(1 for s in of_alphabet if s[0]=="OF")
 if header_mode=="excluded":
  header=0
 else:
  header=(8+kA*(v+len(ll_alphabet)+len(ml_alphabet)+len(
   of_alphabet))+6*(len(ll_values)+len(ml_alphabet))+8*dZ)
 sequences=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 sz=0;mv=0;mb=[];kG=ratio(final_bits,lit_n)
 for idx,(start,lits,ell,d)in enumerate(sB,1):
  ll=len(lits);ll_len=ll_lengths[ll];ml_len=ml_lengths[ell]if ell else 0
  of_sym=nM[idx-1];of_len=of_lengths[of_sym]if ell else 0
  lit_nb=sum(nb_by_pos[pos1]for pos1,_sym in lits)
  for pos1,_sym in lits:
   allocated[pos1-1]+=nb_by_pos[pos1]+kG
  if ell:
   mr=start+ll
   for j in range(ell):
    allocated[mr-1+j]+=(ll_len+ml_len+of_len)/ell
    covered_counts[seq[mr-1+j]]+=1
  charge=lit_nb+ll_len+ml_len+of_len;mv+=charge
  sz+=ll_len+ml_len+of_len;mb.append(rK[ll])
  if ell:
   mb.append(rY[ell]);mb.append(r8[of_sym])
  mp=(of_sym[0]+str(of_sym[1])if of_sym and of_sym[0]=="R"else d)
  sequences.append((idx,start,ll,ell,d,mp,lit_nb,ll_len,ml_len,
   of_len,charge,mv))
  iR=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;iR+=seq[cs-1:cs-1+ell]
  for x in set(iR):
   covering_counts[x]+=1
 eob_len=ll_lengths[("eob",)];sz+=eob_len;mb.append(rK[("eob",)])
 bits="".join(mb);payload=lit_bits+sz
 rev_ll={c:x for x,c in rK.items()};rev_ml={c:x for x,c in rY.items()}
 rev_of={c:x for x,c in r8.items()}
 def sm(rev,pos):
  maxlen=max((len(c)for c in rev),default=0)
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];pf=list(kO);pos=0;ok=fse_ok;rc=[]
 while ok:
  sym,pos2=sm(rev_ll,pos)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   break
  ll=sym
  if ll>len(pf):
   ok=False
   break
  decoded.extend(pf[:ll]);pf=pf[ll:]
  if len(decoded)==n:
   continue
  if len(decoded)>n:
   ok=False
   break
  ml,pos2=sm(rev_ml,pos)
  if ml is None:
   ok=False
   break
  pos=pos2;of_sym,pos2=sm(rev_of,pos)
  if of_sym is None:
   ok=False
   break
  pos=pos2
  if of_sym[0]=="R":
   if of_sym[1]-1>=len(rc):
    ok=False
    break
   d=rc[of_sym[1]-1]
  else:
   d=of_sym[1]
  if d>len(decoded)or not d:
   ok=False
   break
  for _ in range(ml):
   decoded.append(decoded[-d])
  if pR:
   rc=[d]+[x for x in rc if x!=d];rc=rc[:pR]
 trailing=len(bits)-pos;consumed=lit_bits+pos
 ok=bool(ok and decoded==seq and not pf and pos==sz==len(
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
def rN(seq,window=256,max_len=64,min_match=4,overlap=True,lazy=
 False,ly=False,jk=16,ja="fixed",nT=
 8,header_mode="primary",jb=False):
 seq=list(seq);n=len(seq);distinct=ih(set(seq));v=len(distinct)
 width_v=max(1,os(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if jb:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lY(seq,i,window,max_len,overlap,ly)
  iX=ell<min_match
  if lazy and not iX and i+1<n:
   rk,_dn=lY(seq,i+1,window,max_len,overlap,ly)
   if rk>=ell+1:
    iX=True
  if iX:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 sB=[];t0=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   t0.append((start,arg))
  else:
   p1=t0[0][0]if t0 else start
   sB.append((p1,list(t0),ell,arg));t0=[]
 if t0:
  sB.append((t0[0][0],list(t0),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in sB for _p,sym in lits)
 if ja=="huffman":
  lit_lengths=c5(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def oS(x):
  return 0 if x<15 else(x-15)//255+1
 header=0 if header_mode=="excluded"else 64;sequences=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();mv=0
 split={"token":0,"ll_ext":0,"ml_ext":0,"offset":0,"literal":0}
 for idx,(start,lits,ell,d)in enumerate(sB,1):
  ll=len(lits);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
  ll_ext=8*oS(ll);ml_ext=8*oS(ell-4)if ell else 0
  r9=jk if ell else 0
  charge=(nT+ll_ext+ml_ext+r9+lit_bits);mv+=charge
  split["token"]+=nT;split["ll_ext"]+=ll_ext;split["ml_ext"]+=ml_ext
  split["offset"]+=r9;split["literal"]+=lit_bits
  for pos1,sym in lits:
   allocated[pos1-1]+=lit_lengths[sym]
  if ell:
   mr=start+ll;per=(nT+ll_ext+ml_ext+r9)/ell
   for j in range(ell):
    allocated[mr-1+j]+=per;covered_counts[seq[mr-1+j]]+=1
  sequences.append((idx,start,ll,ell,d,nT,lit_bits,ll_ext,ml_ext,
   r9,charge,mv))
  iR=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;iR+=seq[cs-1:cs-1+ell]
  for x in set(iR):
   covering_counts[x]+=1
 payload=mv;decoded=[]
 pf=[sym for _s,lits,_e,_d in sB for _p,sym in lits];ok=True
 for _start,lits,ell,d in sB:
  ll=len(lits)
  if ll>len(pf):
   ok=False
   break
  decoded.extend(pf[:ll]);pf=pf[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=header+payload;ok=bool(ok and decoded==seq and not pf)
 return{"total":total,"header":header,"payload":payload,"sequences":
  sequences,"raw":raw,"allocated":allocated,"lit_freq":lit_freq,
  "lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def lw(seq,window=65536,max_len=64,min_match=4,overlap=True,lazy
 =False,ly=False,oz="cheapest",ja="fixed",
 hB="primary",sI="primary",jb=False):
 seq=list(seq);n=len(seq);distinct=ih(set(seq));v=len(distinct)
 width_v=max(1,os(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if jb:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lY(seq,i,window,max_len,overlap,ly)
  iX=ell<min_match
  if lazy and not iX and i+1<n:
   rk,_dn=lY(seq,i+1,window,max_len,overlap,ly)
   if rk>=ell+1:
    iX=True
  if iX:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 oL=[];t0=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   t0.append((start,arg))
  else:
   if t0:
    oL.append((t0[0][0],list(t0),0,0));t0=[]
   oL.append((start,[],ell,arg))
 if t0:
  oL.append((t0[0][0],list(t0),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in oL for _p,sym in lits)
 if ja=="huffman":
  lit_lengths=c5(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def p4(ll):
  if sI=="extended":
   return 2
  if ll-1<60:
   return 1
  return min(5,1+max(1,(ll-1).bit_length()//8+(1 if(ll-1).bit_length()%8
   else 0)))
 def kt(ell,d):
  if oz=="copy2":
   return 24,"copy_2"
  if oz=="copy4":
   return 40,"copy_4"
  if 4<=ell<=11 and d<2048:
   return 16,"copy_1"
  if d<65536:
   return 24,"copy_2"
  return 40,"copy_4"
 preamble=0
 if hB!="excluded":
  varint=max(1,(n.bit_length()+6)//7 if n else 1);preamble=8*varint
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 mv=0
 split={"preamble":preamble,"literal_tag":0,"literal_payload":0,"copy_1":
  0,"copy_2":0,"copy_4":0}
 for idx,(start,lits,ell,d)in enumerate(oL,1):
  if lits:
   ll=len(lits);tag=8*p4(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;mv+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    mv))
   iR=[sym for _p,sym in lits]
  else:
   charge,label=kt(ell,d);mv+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,mv))
   iR=seq[start-1:start-1+ell]
  for x in set(iR):
   covering_counts[x]+=1
 payload=mv;decoded=[]
 pf=[sym for _s,lits,_e,_d in oL for _p,sym in lits];ok=True
 for _start,lits,ell,d in oL:
  ll=len(lits)
  if ll>len(pf):
   ok=False
   break
  decoded.extend(pf[:ll]);pf=pf[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=preamble+payload;ok=bool(ok and decoded==seq and not pf)
 return{"total":total,"header":preamble,"preamble":preamble,"payload":
  payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq":
  lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def rS(seq,window=65536,max_len=64,min_match=3,overlap=True,lazy=
 False,ly=False,oz="cheapest",ja="fixed",
 header_mode="primary",sI="primary",jb=False):
 seq=list(seq);n=len(seq);distinct=ih(set(seq));v=len(distinct)
 width_v=max(1,os(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if jb:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lY(seq,i,window,max_len,overlap,ly)
  iX=ell<min_match
  if lazy and not iX and i+1<n:
   rk,_dn=lY(seq,i+1,window,max_len,overlap,ly)
   if rk>=ell+1:
    iX=True
  if iX:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 oL=[];t0=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   t0.append((start,arg))
  else:
   if t0:
    oL.append((t0[0][0],list(t0),0,0));t0=[]
   oL.append((start,[],ell,arg))
 if t0:
  oL.append((t0[0][0],list(t0),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in oL for _p,sym in lits)
 if ja=="huffman":
  lit_lengths=c5(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def p4(ll):
  if sI=="extended":
   return 2
  if ll<=18:
   return 1
  return 1+(ll-18+254)//255
 def kt(ell,d):
  if oz=="medium":
   return 24,"medium_copy"
  if oz=="long":
   extra=(max(0,ell-33)+254)//255
   return 24+8*extra,"long_copy"
  if ell<=8 and d<=16384:
   return 16,"short_copy"
  if ell<=33 and d<=49151:
   return 24,"medium_copy"
  extra=(max(0,ell-33)+254)//255
  return 24+8*extra,"long_copy"
 mZ=0
 if header_mode!="excluded":
  mZ=48
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 mv=0
 split={"header":mZ//2,"literal_tag":0,"literal_payload":0,
  "short_copy":0,"medium_copy":0,"long_copy":0,"eos":mZ//2}
 for idx,(start,lits,ell,d)in enumerate(oL,1):
  if lits:
   ll=len(lits);tag=8*p4(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;mv+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    mv))
   iR=[sym for _p,sym in lits]
  else:
   charge,label=kt(ell,d);mv+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,mv))
   iR=seq[start-1:start-1+ell]
  for x in set(iR):
   covering_counts[x]+=1
 payload=mv;decoded=[]
 pf=[sym for _s,lits,_e,_d in oL for _p,sym in lits];ok=True
 for _start,lits,ell,d in oL:
  ll=len(lits)
  if ll>len(pf):
   ok=False
   break
  decoded.extend(pf[:ll]);pf=pf[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=mZ+payload;ok=bool(ok and decoded==seq and not pf)
 return{"total":total,"header":mZ,"preamble":mZ,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def po(seq,window=4096,max_len=273,min_match=2,overlap=True,lazy=
 False,ly=False,sn=4,ja="fixed",header_mode=
 "primary",jb=False):
 seq=list(seq);n=len(seq);distinct=ih(set(seq));v=len(distinct)
 width_v=max(1,os(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if jb:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=lY(seq,i,window,max_len,overlap,ly)
  iX=ell<min_match
  if lazy and not iX and i+1<n:
   rk,_dn=lY(seq,i+1,window,max_len,overlap,ly)
   if rk>=ell+1:
    iX=True
  if iX:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 lit_freq=Counter(arg for _s,kind,arg,_e in raw if kind=="literal")
 if ja=="huffman":
  lit_lengths=c5(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 104
 end_marker=0 if header_mode=="excluded"else 32;mY=header+end_marker
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 mv=0
 split={"header":header,"literal":0,"rep_match":0,"explicit_match":0,
  "end_marker":end_marker}
 ring=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   charge=2+lit_lengths[arg];pQ= -1;d=0;split["literal"]+=charge
   allocated[start-1]+=charge;iR=[arg]
  else:
   d=arg;rF=os(ell)
   if sn>0 and d in ring:
    pQ=ring.index(d);charge=4+rF;split["rep_match"]+=charge
   else:
    pQ= -1;charge=20+rF;split["explicit_match"]+=charge
   if sn>0:
    if d in ring:
     ring.remove(d)
    ring.insert(0,d);del ring[sn:]
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   iR=seq[start-1:start-1+ell]
  mv+=charge
  elements.append((idx,kind,start,ell,d,pQ,charge,mv))
  for x in set(iR):
   covering_counts[x]+=1
 payload=mv;decoded=[];ok=True
 for _s,kind,arg,ell in raw:
  if kind=="literal":
   decoded.append(arg)
  else:
   if not arg or arg>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-arg])
 total=mY+payload;ok=bool(ok and decoded==seq)
 return{"total":total,"header":mY,"preamble":mY,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "ring":list(ring),"covered_counts":covered_counts,"covering_counts":
  covering_counts,"distinct":distinct,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0}
def rQ(seq,window=8192,max_len=262,min_match=3,overlap=True,lazy=
 False,ly=False,ue=32,ja="fixed",header_mode=
 "primary",p7=8,jb=False):
 seq=list(seq);n=len(seq);distinct=ih(set(seq));v=len(distinct)
 width_v=max(1,os(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if jb:
   raw.append(("literal",i));i+=1
   continue
  ell,d=lY(seq,i,window,max_len,overlap,ly)
  iX=ell<min_match
  if lazy and not iX and i+1<n:
   rk,_dn=lY(seq,i+1,window,max_len,overlap,ly)
   if rk>=ell+1:
    iX=True
  if iX:
   raw.append(("literal",i));i+=1
  else:
   raw.append(("match",i,d,ell));i+=ell
 grouped=[];j=0
 while j<len(raw):
  if raw[j][0]=="match":
   grouped.append(raw[j]);j+=1
   continue
  start=raw[j][1];run=0
  while(j<len(raw)and raw[j][0]=="literal"and run<ue):
   run+=1;j+=1
  grouped.append(("literal",start,run))
 lit_freq=Counter()
 for item in grouped:
  if item[0]=="literal":
   for x in seq[item[1]:item[1]+item[2]]:
    lit_freq[x]+=1
 if ja=="huffman":
  lit_lengths=c5(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;elements=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();mv=0
 split={"control":0,"literal_payload":0,"short_match":0,"long_match":0}
 for idx,item in enumerate(grouped,1):
  if item[0]=="literal":
   _k,start,ll=item;jp=sum(lit_lengths[x]for x in seq[start:start+ll])
   charge=8+jp;split["control"]+=8;split["literal_payload"]+=jp
   per=charge/ll
   for t in range(ll):
    allocated[start+t]+=per
   iR=seq[start:start+ll]
   elements.append((idx,"literal",start+1,ll,0,charge,mv+charge))
  else:
   _k,start,d,ell=item
   if ell<=p7:
    charge=16;split["short_match"]+=charge
   else:
    charge=24;split["long_match"]+=charge
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   iR=seq[start:start+ell]
   elements.append((idx,"match",start+1,ell,d,charge,mv+charge))
  mv+=charge
  for x in set(iR):
   covering_counts[x]+=1
 payload=mv;decoded=[];ok=True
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
def pn(seq,window=1024,max_len=10,min_match=3,overlap=True,lazy=
 False,ly=False,block=8,ja="fixed",header_mode=
 "primary",match_charge=16,jb=False):
 seq=list(seq);n=len(seq);distinct=ih(set(seq));v=len(distinct)
 width_v=max(1,os(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if jb:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=lY(seq,i,window,max_len,overlap,ly)
  iX=ell<min_match
  if lazy and not iX and i+1<n:
   rk,_dn=lY(seq,i+1,window,max_len,overlap,ly)
   if rk>=ell+1:
    iX=True
  if iX:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if ja=="huffman":
  lit_lengths=c5(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;tC=len(raw)
 blocks=(tC+block-1)//block if tC else 0;full_blocks=tC//block
 partial_items=tC%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();mv=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  kl=block if idx<=full_blocks*block else partial_items
  nt=8.0/kl if kl else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+nt
   allocated[start]+=charge;iR=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+nt;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   iR=seq[start:start+ell]
  mv+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),mv if mv!=int(mv)else int(
   mv)))
  for x in set(iR):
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
def pq(seq,window=4096,max_len=18,min_match=3,overlap=True,lazy=
 False,ly=False,block=8,ja="fixed",header_mode=
 "primary",match_charge=16,jb=False):
 seq=list(seq);n=len(seq);distinct=ih(set(seq));v=len(distinct)
 width_v=max(1,os(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if jb:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=lY(seq,i,window,max_len,overlap,ly)
  iX=ell<min_match
  if lazy and not iX and i+1<n:
   rk,_dn=lY(seq,i+1,window,max_len,overlap,ly)
   if rk>=ell+1:
    iX=True
  if iX:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if ja=="huffman":
  lit_lengths=c5(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;tC=len(raw)
 blocks=(tC+block-1)//block if tC else 0;full_blocks=tC//block
 partial_items=tC%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();mv=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  kl=block if idx<=full_blocks*block else partial_items
  nt=8.0/kl if kl else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+nt
   allocated[start]+=charge;iR=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+nt;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   iR=seq[start:start+ell]
  mv+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),mv if mv!=int(mv)else int(
   mv)))
  for x in set(iR):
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
def h8(pos):
 for limit,bits in((16,12),(32,11),(64,10),(128,9),(256,8),(512,7),(1024,
  6),(2048,5)):
  if pos<limit:
   return bits
 return 4
def nk(seq,window=4096,chunk_size=4096,min_match=3,overlap=True,
 lazy=False,ly=False,block=8,ja="fixed",header_mode=
 "primary",match_charge=16,jb=False,d0=None):
 seq=list(seq);n=len(seq);distinct=ih(set(seq));v=len(distinct)
 width_v=max(1,os(v))if v>1 else 1
 chunks=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[];raw=[]
 for ci,chunk in enumerate(chunks):
  base=ci*chunk_size;i=0
  while i<len(chunk):
   if jb:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
    continue
   lb=d0 if d0 else h8(i);cap=(1<<lb)+2
   eff_w=min(window,i,1<<(16-lb))
   ell,d=lY(chunk,i,eff_w,cap,overlap,ly);iX=ell<min_match
   if lazy and not iX and i+1<len(chunk):
    lb2=d0 if d0 else h8(i+1)
    rk,_dn=lY(chunk,i+1,min(window,i+1,1<<(16-lb2)),(1<<lb2
     )+2,overlap,ly)
    if rk>=ell+1:
     iX=True
   if iX:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
   else:
    raw.append((ci,"match",base+i,i,ell,d,lb));i+=ell
 lit_freq=Counter()
 for _ci,kind,start,_pos,_ell,_d,_lb in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if ja=="huffman":
  lit_lengths=c5(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 16*len(chunks)
 fG=[0]*len(chunks)
 for item in raw:
  fG[item[0]]+=1
 blocks=sum((c+block-1)//block for c in fG)
 full_blocks=sum(c//block for c in fG)
 partial_blocks=sum(1 for c in fG if c%block)
 partial_items=fG[-1]%block if fG else 0;q5=Counter()
 km=[];m8=[]
 for item in raw:
  ci=item[0];jq=q5[ci];q5[ci]+=1;bi=jq//block
  m8.append((ci,bi))
 kj=Counter(m8);block_starts=[];li=set()
 for item,key in zip(raw,m8):
  if key not in li:
   li.add(key);block_starts.append(item[2]+1)
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 mv=0.0
 split={"chunk_header":header,"flag_mask":8*blocks,"literal":0,"match":0}
 gA=[0]*len(chunks)
 for idx,(ci,kind,start,pos,ell,d,lb)in enumerate(raw,1):
  nt=8.0/kj[m8[idx-1]]
  i4=(16.0/fG[ci]if header else 0.0)
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base
   charge=base+nt+i4;allocated[start]+=charge
   iR=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+nt+i4
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   iR=seq[start:start+ell]
  gA[ci]+=base;mv+=charge
  elements.append((idx,ci,kind,start+1,pos,ell,d,lb,charge if charge!=int
   (charge)else int(charge),mv if mv!=int(mv)else
   int(mv)))
  for x in set(iR):
   covering_counts[x]+=1
 for ci in range(len(chunks)):
  s7=(fG[ci]+block-1)//block
  gA[ci]+=8*s7+(16 if header else 0)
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
 per_chunk=tuple((ci,min(chunk_size,n-ci*chunk_size),fG[ci],
  sum(1 for r in raw if r[0]==ci and r[1]=="literal"),sum(1 for r in raw
  if r[0]==ci and r[1]=="match"),gA[ci])for ci in range(len(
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
def oc(of,ring,lc):
 if lc and of in ring:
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
 if lc:
  ring[:]=[of,ring[0],ring[1]]
 return slot,extra,value
def rU(seq,window=32768,block_size=32768,min_match=2,max_len=257,
 overlap=True,lazy=False,ly=False,lc=True,ja=
 "huffman",header_mode="primary",mK=0,jb=False):
 seq=list(seq);n=len(seq);distinct=ih(set(seq));v=len(distinct)
 rz={x:i for i,x in enumerate(distinct)}
 width_v=max(1,os(v))if v>1 else 1
 md=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 raw=[]
 for bi,block in enumerate(md):
  base=bi*block_size;ring=[1,1,1];i=0
  while i<len(block):
   if jb:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,rz[block[i]],None
     ))
    i+=1
    continue
   ell,d=lY(block,i,window,max_len,overlap,ly)
   iX=ell<min_match
   if lazy and not iX and i+1<len(block):
    rk,_dn=lY(block,i+1,window,max_len,overlap,ly)
    if rk>=ell+1:
     iX=True
   if iX:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,rz[block[i]],None
     ))
    i+=1
   else:
    slot,extra,value=oc(d,ring,lc);lh=min(ell-2,7)
    ls=ell-10 if ell>=10 else None
    raw.append((bi,"match",base+i,ell,d,slot,lh,extra,value,v+slot*8+lh,
     ls))
    i+=ell
 lit_freq=Counter()
 for item in raw:
  if item[1]=="literal":
   lit_freq[seq[item[2]]]+=1
 fF=[0]*len(md)
 for item in raw:
  fF[item[0]]+=1
 jf=[];gw=[];block_headers=[]
 for bi in range(len(md)):
  items=[r for r in raw if r[0]==bi];pv=Counter(r[9]for r in items)
  rG=Counter(r[10]for r in items if r[10]is not None)
  ml,_,_=i5(pv);ll,_,_=i5(rG)
  jf.append(ml);gw.append(ll)
  block_headers.append(0 if header_mode=="excluded"else 24+4*len(
   pv)+4*len(rG))
 header=sum(block_headers);elements=[];element_bases=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();mv=0.0
 split={"block_header":header,"main_tree":0,"length_tree":0,
  "extra_offset":0}
 gz=list(block_headers)
 for idx,(bi,kind,start,ell,d,slot,lh,extra,_value,sym,ls)in enumerate(
  raw,1):
  if kind=="literal"and ja=="fixed":
   pu=width_v
  else:
   pu=jf[bi][sym]
  kW=gw[bi][ls]if ls is not None else 0
  mJ=extra+(mK if kind=="match"and slot>=3 else 0)
  split["main_tree"]+=pu;split["length_tree"]+=kW
  split["extra_offset"]+=mJ;kf=pu+kW+mJ
  element_bases.append(kf)
  i4=(block_headers[bi]/fF[bi]if fF[
   bi]else 0.0)
  charge=kf+i4
  if kind=="literal":
   allocated[start]+=charge;iR=seq[start:start+1]
  else:
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   iR=seq[start:start+ell]
  gz[bi]+=kf;mv+=charge
  elements.append((idx,bi,kind,start+1,ell,d,slot,lh,extra,charge if
   charge!=int(charge)else int(charge),mv if mv!=int(
   mv)else int(mv)))
  for x in set(iR):
   covering_counts[x]+=1
 payload=split["main_tree"]+split["length_tree"]+split["extra_offset"];decoded=[]
 ok=True
 for bi,block in enumerate(md):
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
     if lc:
      ring[:]=[of,ring[0],ring[1]]
    else:
     e=slot-3;of=(1<<e)+value
     if lc:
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
 per_block=tuple((bi,min(block_size,n-bi*block_size),fF[bi],
  sum(1 for r in raw if r[0]==bi and r[1]=="literal"),sum(1 for r in raw
  if r[0]==bi and r[1]=="match"),gz[bi])for bi in range(len(
  md)))
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"raw":raw,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"width_v":width_v,"split":
  split,"blocks":len(md),"block_size":block_size,"window":window,
  "min_match":min_match,"max_len":max_len,"block_headers":block_headers,
  "main_distinct":sum(len(x)for x in jf),"length_distinct":sum(
  len(x)for x in gw),"covered_counts":covered_counts,
  "covering_counts":covering_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "per_block":per_block}
def dm(uf):
 bits=bin(uf+1)[3:]
 return[int(ch)for ch in reversed(bits)]
def me(seq,block_size=4096,us=True,ut=True,uu=True
 ,gC=False,group_size=50,header_mode="primary",kJ=
 False):
 seq=list(seq);n=len(seq);distinct=ih(set(seq))
 md=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 elements=[];element_bases=[];element_ends=[];allocated=[0.0]*n
 covering_counts=Counter();covered_counts=Counter()
 split={"block_header":0,"selector":0,"table_header":0,"coded":0};block_headers=[]
 block_overheads=[];per_block=[];tR=[];zero_runs=[];huff_lengths=[]
 counts=Counter();a_sizes=[];i3=0;mv=0.0;decoded=[];ok=True
 for bi,block in enumerate(md):
  base=bi*block_size;gm=ih(set(block));sent=lm(block)
  if gC:
   alphabet=[sent]+gm
  else:
   alphabet=gm+[sent]
  a_size=len(alphabet);a_sizes.append(a_size)
  rank={x:i for i,x in enumerate(alphabet)}
  if us:
   ext=block+[sent];order=dw([rank[x]for x in ext])
   last=[ext[i-1]for i in order];primary_index=order.index(0)
   ku=[base+i-1 if i else None for i in order]
  else:
   ext=list(block);last=list(block);primary_index=0
   ku=[base+j for j in range(len(block))]
  if ut:
   mtf=ny(last,alphabet)
  else:
   mtf=[]
  tR.extend(mtf)
  fp=([ln for val,ln in ug(mtf)if val==0]if ut
   else[])
  zero_runs.extend(fp);coded=[]
  if ut:
   j=0
   while j<len(mtf):
    if mtf[j]==0 and uu:
     uf=1
     while j+uf<len(mtf)and mtf[j+uf]==0:
      uf+=1
     cover=tuple(range(j,j+uf))
     for sym in dm(uf):
      coded.append((sym,"runa"if sym==0 else"runb",cover))
     j+=uf
    elif mtf[j]==0:
     coded.append((0,"zero",(j,)));j+=1
    else:
     coded.append((mtf[j]+1,"nonzero",(j,)));j+=1
   eob=a_size+1;kq=a_size+2
  else:
   for j,x in enumerate(last):
    coded.append((rank[x],"bwt",(j,)))
   eob=a_size;kq=a_size+1
  coded.append((eob,"eob",()));freq=Counter(sym for sym,_k,_c in coded)
  if kJ:
   width=max(1,os(kq))if kq>1 else 1
   lengths={sym:(width if freq.get(sym)else 0)for sym in range(
    kq)}
   nR=0
  else:
   lengths=c5(freq,list(range(kq)),20);nR=5
   si=lengths[0]
   for sym in range(kq):
    nR+=1+2*abs(lengths[sym]-si);si=lengths[sym]
  huff_lengths.extend(lengths[sym]for sym in range(kq))
  groups= -(-len(coded)//group_size);i3+=groups;hG=3+15+groups
  kR=0 if header_mode=="excluded"else 48+16+16*(-(-a_size//16))
  mq=sum(lengths[sym]for sym,_k,_c in coded)
  sb=(kR+hG+nR);block_headers.append(kR)
  block_overheads.append(sb);split["block_header"]+=kR
  split["selector"]+=hG;split["table_header"]+=nR
  split["coded"]+=mq
  per_block.append((bi,len(block),a_size,primary_index,len(
   fp),len(coded),groups,sb+mq))
  spread=(sb+lengths[eob])/len(block)
  for t in range(len(block)):
   allocated[base+t]+=spread
  for sym,kind,cover in coded:
   counts[kind]+=1;element_bases.append(lengths[sym])
   if kind=="eob":
    element_ends.append(len(block))
   else:
    element_ends.append(max(cover)+1)
   charge=lengths[sym]+sb/len(coded);mv+=charge
   elements.append((len(elements)+1,bi,sym,kind,charge if charge!=int(
    charge)else int(charge),mv if mv!=int(mv)else
    int(mv)))
   if kind=="eob":
    continue
   share=lengths[sym]/len(cover);pT=set()
   for j in cover:
    pos=ku[j]
    if pos is None:
     for t in range(len(block)):
      allocated[base+t]+=share/len(block)
    else:
     allocated[pos]+=share;pT.add(seq[pos])
   for x in pT:
    covering_counts[x]+=1
  if ut:
   for j,v in enumerate(mtf):
    if v==0 and ku[j]is not None:
     covered_counts[seq[ku[j]]]+=1
  uo=[sym for sym,_k,_c in coded]
  if kJ:
   bitstr="".join(format(sym,"b").zfill(width)for sym in uo)
   got=[int(bitstr[i:i+width],2)for i in range(0,len(bitstr),width)]
   consumed=len(bitstr)
  else:
   codes=lP(lengths,list(range(kq)))
   bitstr="".join(codes[sym]for sym in uo)
   rev={c:sym for sym,c in codes.items()};got=[];cur=""
   for ch in bitstr:
    cur+=ch
    if cur in rev:
     got.append(rev[cur]);cur=""
   consumed=len(bitstr)-len(cur)
   if cur:
    ok=False
  if got!=uo or consumed!=mq:
   ok=False
  if ut:
   tS=[];t0=[]
   for sym in got:
    if sym==eob:
     break
    if uu and sym in(0,1):
     t0.append(sym)
     continue
    if t0:
     uf=sum((d+1)*(1<<k)for k,d in enumerate(t0))
     tS.extend([0]*uf);t0=[]
    tS.append(0 if sym==0 else sym-1)
   if t0:
    uf=sum((d+1)*(1<<k)for k,d in enumerate(t0))
    tS.extend([0]*uf)
   lst=list(alphabet);rD=[]
   for idx in tS:
    x=lst[idx];rD.append(x)
    if idx:
     lst.pop(idx);lst.insert(0,x)
  else:
   rD=[alphabet[sym]for sym in got if sym!=eob]
  if us:
   starts={}
   for pos,x in enumerate(sorted(rD,key=lambda y:rank[y])):
    starts.setdefault(x,pos)
   seen=Counter();lf=[]
   for x in rD:
    lf.append(starts[x]+seen[x]);seen[x]+=1
   oy=[];idx=primary_index
   for _ in range(len(rD)):
    oy.append(rD[idx]);idx=lf[idx]
   t9=oy[::-1];oo=t9[:-1]
   if t9!=ext:
    ok=False
  else:
   oo=rD
  if oo!=block:
   ok=False
  decoded.extend(oo)
 header=split["block_header"];total=sum(split.values());payload=total-header
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"element_ends":
  element_ends,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"blocks":len(md),"block_size":block_size,"group_size":
  group_size,"block_headers":block_headers,"block_overheads":
  block_overheads,"per_block":tuple(per_block),"mtf":tR,"zero_runs":
  zero_runs,"huff_lengths":huff_lengths,"counts":counts,"a_sizes":a_sizes
  ,"groups":i3,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def fn(value):
 return 8*(-(-max(1,value.bit_length())//7))
def uC(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,ly=False,sn=4,eF=
 False,ej=True,mk="choice",container_mode=
 "primary",hw=2):
 seq=list(seq);n=len(seq);distinct=ih(set(seq));v=len(distinct)
 wlit=max(1,os(v))if v else 0
 mn=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[
  ]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;chunk_payloads=0;mv=0;decoded=[]
 ok=True
 for ci,chunk in enumerate(mn):
  base=ci*chunk_size;m=len(chunk);raw=[];i=0
  while i<m:
   ell,d=lY(chunk,i,window,max_len,overlap,ly)
   iX=ell<min_match
   if lazy and not iX and i+1<m:
    rk,_dn=lY(chunk,i+1,window,max_len,overlap,ly)
    if rk>=ell+1:
     iX=True
   if iX:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[];tokens=[];nT=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=hw+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    rF=os(ell)
    if sn>0 and arg in ring:
     slot=ring.index(arg);charge=4+rF;tkind="rep_match"
    else:
     slot= -1;charge=20+rF;tkind="explicit_match"
    if sn>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[sn:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   nT+=charge
  props=8 if(ej or ci==0)else 0;k0=40+props
  je=nT+32;hO=24;gJ=m*wlit
  if mk=="uncompressed":
   choice="uncompressed"
  elif mk=="lzma":
   choice="lzma"
  else:
   choice=("lzma"if k0+je<=hO+
    gJ else"uncompressed")
  if eF or ci==0:
   reset="dict+state+props"
  elif ej:
   reset="state+props"
  else:
   reset="none"
  if choice=="lzma":
   kR=k0;jp=je
  else:
   kR=hO;jp=gJ;reset="uncompressed"
  chunk_headers+=kR;chunk_payloads+=jp
  ui=(hO+gJ-kR-jp)
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   kR,jp,ui))
  counts[choice+"_chunk"]+=1;spread=kR/m
  for t in range(m):
   allocated[base+t]+=spread
  if choice=="lzma":
   mC=32/m
   for t in range(m):
    allocated[base+t]+=mC
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1;mv+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,mv))
    element_bases.append(charge);iR=chunk[start:start+ell];per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    for x in set(iR):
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
   mv+=jp
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,
    jp,mv))
   element_bases.append(jp)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   out=list(chunk)
  if out!=chunk:
   ok=False
  decoded.extend(out)
 end_control=8;block_padding=(-(64+chunk_headers+chunk_payloads+end_control))%32
 mh=64
 unpadded= -(-(64+chunk_headers+chunk_payloads+end_control+mh)//8
  )
 varints=(fn(1),fn(unpadded),fn(n)
  )
 o6=8+sum(varints);m6=o6+(-o6)%32+32
 split={"stream_header":96,"block_header":64,"chunk_headers":
  chunk_headers,"chunk_payloads":chunk_payloads,"end_control":end_control
  ,"block_padding":block_padding,"check":mh,"index":m6,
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
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(mn),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"unpadded":unpadded,"varints":varints,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
fQ=(3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,
 83,99,115,131,163,195,227,258)
eY=(0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,
 0)
eX=(1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,
 769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577)
em=(0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11
 ,12,12,13,13)
def et(ml):
 if ml<=3:
  return 257,3,0
 if ml>=258:
  return 285,258,0
 for idx in range(len(fQ)-1):
  if fQ[idx]<=ml<fQ[idx+1]:
   return(257+idx,fQ[idx],eY[idx])
 return 285,258,0
def dH(of):
 of=min(max(of,1),32768)
 for idx in range(len(eX)-1):
  if eX[idx]<=of<eX[idx+1]:
   return(idx,eX[idx],em[idx])
 return(29,eX[29],em[29])
def oa(lengths):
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
def oZ(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,ly=False,mc="dynamic",container_mode="primary",
 k2=None,d4=0):
 seq=list(seq);n=len(seq);distinct=ih(set(seq));v=len(distinct)
 wlit=max(1,os(v))if v else 0
 if k2:
  chunks=[seq[i:i+k2]for i in range(0,n,k2)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"gzip_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 mv=0;decoded=[];ok=True;rp=tuple(0 for _ in range(286))
 mP=tuple(0 for _ in range(30));ro=tuple(0 for _ in range(19))
 oU=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*k2 if k2 else 0);m=len(chunk)
  go=ih(set(chunk))
  sym_of={x:i for i,x in enumerate(go)};raw=[]
  if mc=="stored":
   raw=[]
  elif mc=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=lY(chunk,i,window,max_len,overlap,ly);emit=ell<min_match
    if lazy and not emit and i+1<m:
     rk,_dn=lY(chunk,i+1,window,max_len,overlap,ly
      )
     if rk>=ell+1:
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
    ll_freq[et(ell)[0]]+=1;dist_freq[dH(arg)[0]]+=1
  if mc!="stored":
   ll_freq[256]+=1
  if mc in("dynamic","static"):
   jc=c5(ll_freq,list(range(286)),15)
   gq=c5(dist_freq,list(range(30)),15)
  elif mc=="fixed":
   jc={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   gq={x:5 for x in range(30)}
  else:
   jc={x:0 for x in range(286)};gq={x:0 for x in range(30)}
  tH=[jc[x]for x in range(286)]
  oF=[gq[x]for x in range(30)]
  if mc in("dynamic","static"):
   rle=oa(tH+oF);tb=Counter(sym for sym,_t,_e in rle)
   iL=c5(tb,list(range(19)),7)
   table=sum(iL[sym]+extra for sym,_t,extra in rle);block_header=74
  elif mc=="fixed":
   rle=[];iL={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];iL={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   rp=tuple(tH);mP=tuple(oF)
   ro=tuple(iL[x]for x in range(19));oU=list(rle)
  nT=0;nx=0;jg=0
  if mc=="stored":
   nT=m*wlit;mv+=nT
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,nT,
    mv))
   element_bases.append(nT)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=jc[sym_of[arg]];nx+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=et(ell);dsym,_db,dextra=dH(arg)
     charge=(jc[lsym]+lextra+gq[dsym]+dextra);jg+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     iR=chunk[start:start+ell]
     for x in set(iR):
      covering_counts[x]+=1
     for x in iR:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    nT+=charge;mv+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     mv))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  rm=(0 if mc=="stored"else jc[256])
  if mc!="stored":
   mv+=rm
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,rm,
    mv))
   element_bases.append(rm);counts["eob"]+=1
  if mc=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+nT+rm))%8
  gzip_header=80+d4;trailer=64;hK=table
  if container_mode=="no_container":
   gzip_header=0;trailer=0
  elif container_mode=="no_header":
   gzip_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   hK=0
  jh=(gzip_header+block_header+hK+nT+
   rm+padding+trailer)
  split["gzip_header"]+=gzip_header;split["block_header"]+=block_header
  split["table"]+=hK;split["tokens"]+=nT;split["eob"]+=rm
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,nx+jg,nx,jg
   ,gzip_header,block_header,hK,nT,rm,padding,
   trailer,jh))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":rp
  ,"dist_lengths":mP,"cl_lengths":ro,"rle":oU,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def qm(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,ly=False,mc="dynamic",container_mode="primary",
 k2=None,d4=0,cinfo=7,flevel=2,fdict=False):
 seq=list(seq);n=len(seq);distinct=ih(set(seq));v=len(distinct)
 wlit=max(1,os(v))if v else 0
 if k2:
  chunks=[seq[i:i+k2]for i in range(0,n,k2)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"zlib_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 mv=0;decoded=[];ok=True;rp=tuple(0 for _ in range(286))
 mP=tuple(0 for _ in range(30));ro=tuple(0 for _ in range(19))
 oU=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*k2 if k2 else 0);m=len(chunk)
  go=ih(set(chunk))
  sym_of={x:i for i,x in enumerate(go)};raw=[]
  if mc=="stored":
   raw=[]
  elif mc=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=lY(chunk,i,window,max_len,overlap,ly);emit=ell<min_match
    if lazy and not emit and i+1<m:
     rk,_dn=lY(chunk,i+1,window,max_len,overlap,ly
      )
     if rk>=ell+1:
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
    ll_freq[et(ell)[0]]+=1;dist_freq[dH(arg)[0]]+=1
  if mc!="stored":
   ll_freq[256]+=1
  if mc in("dynamic","static"):
   jc=c5(ll_freq,list(range(286)),15)
   gq=c5(dist_freq,list(range(30)),15)
  elif mc=="fixed":
   jc={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   gq={x:5 for x in range(30)}
  else:
   jc={x:0 for x in range(286)};gq={x:0 for x in range(30)}
  tH=[jc[x]for x in range(286)]
  oF=[gq[x]for x in range(30)]
  if mc in("dynamic","static"):
   rle=oa(tH+oF);tb=Counter(sym for sym,_t,_e in rle)
   iL=c5(tb,list(range(19)),7)
   table=sum(iL[sym]+extra for sym,_t,extra in rle);block_header=74
  elif mc=="fixed":
   rle=[];iL={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];iL={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   rp=tuple(tH);mP=tuple(oF)
   ro=tuple(iL[x]for x in range(19));oU=list(rle)
  nT=0;nx=0;jg=0
  if mc=="stored":
   nT=m*wlit;mv+=nT
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,nT,
    mv))
   element_bases.append(nT)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=jc[sym_of[arg]];nx+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=et(ell);dsym,_db,dextra=dH(arg)
     charge=(jc[lsym]+lextra+gq[dsym]+dextra);jg+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     iR=chunk[start:start+ell]
     for x in set(iR):
      covering_counts[x]+=1
     for x in iR:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    nT+=charge;mv+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     mv))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  rm=(0 if mc=="stored"else jc[256])
  if mc!="stored":
   mv+=rm
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,rm,
    mv))
   element_bases.append(rm);counts["eob"]+=1
  if mc=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+nT+rm))%8
  zlib_header=16+d4;trailer=32;hK=table
  if container_mode=="no_container":
   zlib_header=0;trailer=0
  elif container_mode=="no_header":
   zlib_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   hK=0
  jh=(zlib_header+block_header+hK+nT+
   rm+padding+trailer)
  split["zlib_header"]+=zlib_header;split["block_header"]+=block_header
  split["table"]+=hK;split["tokens"]+=nT;split["eob"]+=rm
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,nx+jg,nx,jg
   ,zlib_header,block_header,hK,nT,rm,padding,
   trailer,jh))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":rp
  ,"dist_lengths":mP,"cl_lengths":ro,"rle":oU,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,"cmf"
  :(cinfo<<4)|8,"flg":((flevel<<6)|(32 if fdict else 0)|((-(((cinfo<<4)|8
  )*256+(flevel<<6)+(32 if fdict else 0)))%31))}
def sV(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,ly=False,mc="dynamic",container_mode="primary",
 k2=None,d4=0):
 seq=list(seq);n=len(seq);distinct=ih(set(seq));v=len(distinct)
 wlit=max(1,os(v))if v else 0
 if k2:
  chunks=[seq[i:i+k2]for i in range(0,n,k2)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"local_header":0,"central_directory":0,"eocd":0,"extra":0,
  "block_header":0,"table":0,"tokens":0,"eob":0,"padding":0}
 mv=0;decoded=[];ok=True;rp=tuple(0 for _ in range(286))
 mP=tuple(0 for _ in range(30));ro=tuple(0 for _ in range(19))
 oU=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*k2 if k2 else 0);m=len(chunk)
  go=ih(set(chunk))
  sym_of={x:i for i,x in enumerate(go)};raw=[]
  if mc=="stored":
   raw=[]
  elif mc=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=lY(chunk,i,window,max_len,overlap,ly);emit=ell<min_match
    if lazy and not emit and i+1<m:
     rk,_dn=lY(chunk,i+1,window,max_len,overlap,ly
      )
     if rk>=ell+1:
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
    ll_freq[et(ell)[0]]+=1;dist_freq[dH(arg)[0]]+=1
  if mc!="stored":
   ll_freq[256]+=1
  if mc in("dynamic","static"):
   jc=c5(ll_freq,list(range(286)),15)
   gq=c5(dist_freq,list(range(30)),15)
  elif mc=="fixed":
   jc={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   gq={x:5 for x in range(30)}
  else:
   jc={x:0 for x in range(286)};gq={x:0 for x in range(30)}
  tH=[jc[x]for x in range(286)]
  oF=[gq[x]for x in range(30)]
  if mc in("dynamic","static"):
   rle=oa(tH+oF);tb=Counter(sym for sym,_t,_e in rle)
   iL=c5(tb,list(range(19)),7)
   table=sum(iL[sym]+extra for sym,_t,extra in rle);block_header=74
  elif mc=="fixed":
   rle=[];iL={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];iL={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   rp=tuple(tH);mP=tuple(oF)
   ro=tuple(iL[x]for x in range(19));oU=list(rle)
  nT=0;nx=0;jg=0
  if mc=="stored":
   nT=m*wlit;mv+=nT
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,nT,
    mv))
   element_bases.append(nT)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=jc[sym_of[arg]];nx+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=et(ell);dsym,_db,dextra=dH(arg)
     charge=(jc[lsym]+lextra+gq[dsym]+dextra);jg+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     iR=chunk[start:start+ell]
     for x in set(iR):
      covering_counts[x]+=1
     for x in iR:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    nT+=charge;mv+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     mv))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  rm=(0 if mc=="stored"else jc[256])
  if mc!="stored":
   mv+=rm
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,rm,
    mv))
   element_bases.append(rm);counts["eob"]+=1
  if mc=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+nT+rm))%8
  local_header=328;central_directory=456;eocd=176 if mi==0 else 0
  extra=d4 if mi==0 else 0;hK=table
  if container_mode=="no_container":
   local_header=0;central_directory=0;eocd=0;extra=0
  elif container_mode=="no_local":
   local_header=0
  elif container_mode=="no_cd":
   central_directory=0
  elif container_mode=="no_eocd":
   eocd=0
  elif container_mode=="no_table":
   hK=0
  jh=(local_header+central_directory+eocd+extra+block_header+
   hK+nT+rm+padding)
  split["local_header"]+=local_header;split["central_directory"]+=central_directory
  split["eocd"]+=eocd;split["extra"]+=extra;split["block_header"]+=block_header
  split["table"]+=hK;split["tokens"]+=nT;split["eob"]+=rm
  split["padding"]+=padding;counts["member"]+=1;counts["rle"]+=len(rle)
  per_member.append((mi,m,nx+jg,nx,jg
   ,local_header,block_header,hK,nT,rm,padding,
   central_directory,eocd,extra,jh))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":rp
  ,"dist_lengths":mP,"cl_lengths":ro,"rle":oU,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "container":(split["local_header"]+split["central_directory"]+split[
  "eocd"]+split["extra"]),"filename_len":11,"entries":len(chunks),
  "method":(0 if mc=="stored"else 8)}
jO=(("name",100),("mode",8),("uid",8),("gid",8),("size",12),(
 "mtime",12),("chksum",8),("typeflag",1),("linkname",100),("magic",6),(
 "version",2),("uname",32),("gname",32),("devmajor",8),("devminor",8),(
 "prefix",155),("padding",12))
def j0(name,size,fmt="ustar",typeflag=b"0",prefix=b""):
 magic=b"ustar "if fmt=="gnu"else b"ustar\x00"
 version=b" \x00"if fmt=="gnu"else b"00"
 parts=[name,b"0000644\x00",b"0000000\x00",b"0000000\x00",("%011o\x00"%
  size).encode(),b"00000000000\x00",b"        ",typeflag,b"",magic,
  version,b"",b"",b"0000000\x00",b"0000000\x00",prefix,b""]
 out=b""
 for(_label,width),val in zip(jO,parts):
  out+=val[:width].ljust(width,b"\x00")
 assert len(out)==512
 return out
def g4(header):
 return sum(header)
def sJ(seq,blocking=20,end_blocks=2,record_padding=True,fmt="ustar"
 ,container_mode="primary",data_mode="wlit",mG=None):
 seq=list(seq);n=len(seq);distinct=ih(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,os(v))if v else 0
 if mG:
  chunks=[seq[i:i+mG]for i in range(0,n,mG)]or[[]]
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
 hh=0;kD=0
 if fmt in("pax","longname"):
  hh=1;kD=1024
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pH=[]
 ft=0;g9=0;gn=0;kR=0;fu=0
 mv=0;decoded=[];ok=True;i0=None;mQ=0;sg=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m
  elif data_mode=="utf8":
   data_bytes=sum(len(str(x).encode())+1 for x in chunk);data_bits=8*data_bytes
  elif data_mode=="dictionary":
   sG=m*wlit;data_bytes=dict_bytes+(sG+7)//8;data_bits=sG
  else:
   data_bits=m*wlit;data_bytes=(data_bits+7)//8
  byte_pad=data_bytes*8-data_bits if data_mode in("wlit","dictionary")else 0
  if data_mode=="dictionary":
   byte_pad=(data_bytes-dict_bytes)*8-data_bits
  iI=((data_bytes+511)//512)*512 if data_bytes else 0
  op=iI-data_bytes
  hdr=j0(name if fmt!="longname"else b"identifiers",data_bytes,
   fmt="gnu"if fmt=="gnu"else"ustar",prefix=prefix)
  if ei==0:
   i0=hdr;mQ=data_bytes
  kR+=4096;fu+=8*iI;ft+=data_bits
  g9+=byte_pad;gn+=op;counts["entry"]+=1
  counts["literal"]+=m;counts["data_block"]+=iI//512
  pH.append((ei,m,fmt,data_mode,m,4096,8*iI,8*op+
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   mv+=wlit if data_mode in("wlit","dictionary")else 8
   charge=wlit if data_mode in("wlit","dictionary")else 8
   elements.append((len(elements)+1,ei,"literal",sg+t+1,1,(x,index[
    x]),charge,mv))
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
  sg+=m
 rl=8*512*end_blocks
 subtotal_bytes=512*hh+(512 if hh else 0)+sum(512+(
  (r[8]+511)//512)*512 if r[8]else 512 for r in pH)+512*end_blocks
 if record_padding and blocking:
  record_bytes=(-subtotal_bytes)%(512*blocking)
 else:
  record_bytes=0
 k8=8*record_bytes;mJ=8*kD;oQ=len(chunks)
 split={"header_name":800*oQ,"header_rest":3296*oQ,
  "extra_entry":mJ,"data_bits":ft,"dictionary":8*
  dict_bytes*oQ if data_mode=="dictionary"else 0,"byte_padding":
  g9,"block_padding":8*(sum((((r[8]+511)//512)*512-r[8])if r[8
  ]else 0 for r in pH)),"end_blocks":rl,"record_padding":
  k8}
 if data_mode in("byte8","utf8"):
  pass
 total=sum(split.values());payload=ft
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
 checksum=g4(i0)if i0 else 0;total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":oQ,
  "chunk_size":mG or 0,"window":blocking,"per_chunk":tuple(
  pH),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":fu,"packed_bytes":
  fu//8,"metadata":{"bytes":total_bytes,"pack":oQ,
  "unpack":end_blocks,"files":oQ+hh,"name_bytes":len(
  name)},"lit_bits":ft,"rep_bits":g9,"exp_bits":
  split["block_padding"],"uncomp_bits":k8,"files":oQ+
  hh,"fixed":fixed,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"checksum":checksum
  ,"checksum_octal":"%06o"%checksum,"data_bytes":mQ,
  "data_blocks_bytes":((mQ+511)//512)*512 if mQ else 0,
  "total_bytes":total_bytes,"blocking":blocking,"end_blocks":end_blocks,
  "record_bytes":record_bytes,"subtotal_bytes":subtotal_bytes,
  "dict_bytes":dict_bytes,"decode_ok":ok,"covered":len(decoded),
  "consumed":total if ok else 0,"trailing":0}
hV=(("magic",6),("ino",8),("mode",8),("uid",8),("gid",8),(
 "nlink",8),("mtime",8),("filesize",8),("devMajor",8),("devMinor",8),(
 "rdevMajor",8),("rdevMinor",8),("namesize",8),("check",8))
def hZ(name,size,fmt="newc",ino=1,mode=0o100644,nlink=1,check=0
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
def n8(fmt,m0,r0):
 total=m0+r0+1
 if fmt in("newc","newc_crc"):
  return(-total)%4
 if fmt=="binary":
  return total%2
 return 0
def f8(fmt,data_bytes):
 if fmt in("newc","newc_crc"):
  return(-data_bytes)%4
 if fmt=="binary":
  return data_bytes%2
 return 0
def oB(seq,fmt="newc",trailer=True,archive_block=512,pA=
 "primary",extra_entry=None,container_mode="primary",data_mode="wlit",
 mG=None):
 seq=list(seq);n=len(seq);distinct=ih(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,os(v))if v else 0
 if mG:
  chunks=[seq[i:i+mG]for i in range(0,n,mG)]or[[]]
 else:
  chunks=[seq]
 if pA=="short":
  name=b"x"
 elif pA=="long":
  name=b"a"*101
 else:
  name=b"identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pH=[]
 ft=0;g9=0;mv=0;decoded=[];ok=True;sg=0
 split={"header_magic":0,"header_fields":0,"name":0,"name_padding":0,
  "extra_entry":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0,"trailer_header":0,"trailer_name":0,"trailer_padding":
  0,"archive_padding":0}
 mR=();mQ=0;kH=0;gs=0;subtotal_bytes=0
 def kD(kind):
  if kind=="directory":
   return(b"d",0o040755,b"",2)
  if kind=="symlink":
   return(b"link",0o120777,b"identifiers",2)
  return(name,0o100644,b"",1)
 def og(kind):
  nonlocal subtotal_bytes;ename,emode,edata,eino=kD(kind)
  hdr,_vals=hZ(ename,len(edata),fmt=fmt,ino=eino,mode=emode)
  npad=n8(fmt,len(hdr),len(ename));dpad=f8(fmt,len(edata))
  uq=len(hdr)+len(ename)+1+npad+len(edata)+dpad;split["extra_entry"]+=8*uq
  subtotal_bytes+=uq;counts["extra_entry"]+=1
 if extra_entry in("directory","symlink"):
  og(extra_entry)
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;p3=(data_bits+7)//8;data_bytes=dict_bytes+p3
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
  hdr,vals=hZ(name,data_bytes,fmt=fmt,check=check)
  npad=n8(fmt,len(hdr),len(name));dpad=f8(fmt,data_bytes)
  if ei==0:
   mR=vals;mQ=data_bytes;kH=check;gs=dpad
  tL=6 if fmt!="binary"else 2;split["header_magic"]+=8*tL
  split["header_fields"]+=8*(len(hdr)-tL);split["name"]+=8*(len(name)+1)
  split["name_padding"]+=8*npad;split["data_bits"]+=data_bits
  split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
  split["byte_padding"]+=byte_pad;split["data_padding"]+=8*dpad
  kz=len(hdr)+len(name)+1+npad+data_bytes+dpad;subtotal_bytes+=kz
  ft+=data_bits;g9+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  pH.append((ei,m,fmt,data_mode,m,8*(len(hdr)+len(name)+1+npad),8*
   (data_bytes+dpad),byte_pad+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mv+=charge
   elements.append((len(elements)+1,ei,"literal",sg+t+1,1,(x,index[
    x]),charge,mv))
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
  sg+=m
 if extra_entry=="hardlink":
  og("hardlink")
 trailer_vals=()
 if trailer:
  thdr,trailer_vals=hZ(b"TRAILER!!!",0,fmt=fmt,ino=0,mode=0)
  tpad=n8(fmt,len(thdr),10);split["trailer_header"]=8*len(thdr)
  split["trailer_name"]=8*11;split["trailer_padding"]=8*tpad
  subtotal_bytes+=len(thdr)+11+tpad
 if archive_block:
  j3=(-subtotal_bytes)%archive_block
 else:
  j3=0
 split["archive_padding"]=8*j3;total=sum(split.values())
 jp=ft
 if container_mode=="data_only":
  total=jp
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
 header=total-jp
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);oQ=len(chunks)
 extra_n=counts.get("extra_entry",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  jp,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  oQ,"chunk_size":mG or 0,"window":archive_block,
  "per_chunk":tuple(pH),"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*(mQ+gs),
  "packed_bytes":mQ+gs,"metadata":{"bytes":
  total_bytes,"pack":oQ,"unpack":1 if trailer else 0,"files":
  oQ+extra_n+(1 if trailer else 0),"name_bytes":len(name)},
  "lit_bits":ft,"rep_bits":g9,"exp_bits":split[
  "data_padding"],"uncomp_bits":split["archive_padding"],"files":
  oQ+extra_n,"extra_n":extra_n,"archive_blocks":total_bytes//512
  if archive_block==512 else(total_bytes+511)//512,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":kH,"check_hex":"%08x"%kH,
  "data_bytes":mQ,"data_padded_bytes":mQ+gs,
  "total_bytes":total_bytes,"archive_block":archive_block,"trailer":1 if
  trailer else 0,"archive_pad_bytes":j3,"subtotal_bytes":
  subtotal_bytes,"dict_bytes":dict_bytes,"header_vals":mR,
  "header_hex":tuple("%08x"%x for x in mR),"trailer_vals":
  trailer_vals,"trailer_hex":tuple("%08x"%x for x in trailer_vals),
  "magic":"070702"if fmt=="newc_crc"else"070707"if fmt in("odc","binary")
  else"070701","namesize":len(name)+1,"mode":0o100644,
  "header_name_padded":pH[0][5]//8 if pH else 0,
  "trailer_padded":(split["trailer_header"]+split["trailer_name"]+split[
  "trailer_padding"])//8,"decode_ok":ok,"covered":len(decoded),"consumed"
  :total if ok else 0,"trailing":0}
lD=(("name",16),("mtime",12),("uid",6),("gid",6),("mode",8),(
 "size",10),("end_magic",2))
n6=b"!<arch>\n"
fM=b"!<thin>\n"
def lN(name_field,size,mtime=0,uid=0,gid=0,mode="100644"):
 vals=(name_field,mtime,uid,gid,mode,size,"`\n")
 renders=(name_field.ljust(16),str(mtime).ljust(12),str(uid).ljust(6),str
  (gid).ljust(6),mode.ljust(8),str(size).ljust(10),"`\n")
 hdr="".join(renders).encode();assert len(hdr)==60,renders
 return hdr,vals,renders
def hX(data_bytes):
 return data_bytes%2
def s5(seq,fmt="primary",pA="primary",extra_member=None,
 container_mode="primary",data_mode="wlit",mG=None,nonzero=False):
 seq=list(seq);n=len(seq);distinct=ih(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,os(v))if v else 0
 if mG:
  chunks=[seq[i:i+mG]for i in range(0,n,mG)]or[[]]
 else:
  chunks=[seq]
 if pA=="short":
  member_name="x/"
 elif pA=="no_slash":
  member_name="identifiers"
 elif pA=="long":
  member_name="a"*101
 else:
  member_name="identifiers/"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pH=[]
 ft=0;g9=0;mv=0;decoded=[];ok=True;sg=0
 split={"global_magic":64,"header_name":0,"header_mtime":0,"header_uid":0
  ,"header_gid":0,"header_mode":0,"header_size":0,"header_end_magic":0,
  "extra_member":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0}
 mR=();hm=();mQ=0;gs=0;mL=()
 hj=();mtime,uid,gid=(1,1000,1000)if nonzero else(0,0,0)
 def oh(lx):
  nonlocal mL,hj
  hdr,vals,renders=lN("//",len(lx),mtime=mtime,uid=uid,
   gid=gid)
  dpad=hX(len(lx));uq=60+len(lx)+dpad
  split["extra_member"]+=8*uq;counts["extra_member"]+=1;mL=vals
  hj=renders
 if fmt=="gnu"or pA=="long":
  oh((member_name+"\n").encode())
 if extra_member=="symbol_table":
  hdr,vals,renders=lN("/",4,mtime=mtime,uid=uid,gid=gid)
  split["extra_member"]+=8*(60+4);counts["extra_member"]+=1;mL=vals
  hj=renders
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;p3=(data_bits+7)//8;data_bytes=dict_bytes+p3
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
   name_field="#1/11";nO=data_bytes+11;split["extra_member"]+=88
   dpad=hX(nO)
  elif fmt=="gnu"or pA=="long":
   name_field="/0";nO=data_bytes;dpad=hX(data_bytes)
  else:
   name_field=member_name;nO=data_bytes;dpad=hX(data_bytes)
  if fmt=="thin":
   dpad=0
  hdr,vals,renders=lN(name_field,nO,mtime=mtime,uid=uid,
   gid=gid)
  if ei==0:
   mR=vals;hm=renders;mQ=data_bytes;gs=dpad
  split["header_name"]+=128;split["header_mtime"]+=96;split["header_uid"]+=48
  split["header_gid"]+=48;split["header_mode"]+=64;split["header_size"]+=80
  split["header_end_magic"]+=16
  if fmt=="thin":
   split["data_bits"]+=0;split["byte_padding"]+=0
  else:
   split["data_bits"]+=data_bits
   split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
   split["byte_padding"]+=byte_pad
  split["data_padding"]+=8*dpad;ft+=data_bits
  g9+=byte_pad if fmt!="thin"else 0;counts["entry"]+=1
  counts["literal"]+=m;stored=0 if fmt=="thin"else data_bytes
  pH.append((ei,m,fmt,data_mode,m,480,8*(stored+dpad),(byte_pad if
   fmt!="thin"else 0)+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mv+=charge
   elements.append((len(elements)+1,ei,"literal",sg+t+1,1,(x,index[
    x]),charge,mv))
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
  sg+=m
 total=sum(split.values());jp=0 if fmt=="thin"else ft
 if container_mode=="data_only":
  total=jp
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
 header=total-jp
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);oQ=len(chunks)
 extra_n=counts.get("extra_member",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  jp,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  oQ,"chunk_size":mG or 0,"window":68,"per_chunk":tuple(
  pH),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*((0 if fmt=="thin"else mQ)+
  gs),"packed_bytes":(0 if fmt=="thin"else mQ)+
  gs,"metadata":{"bytes":total_bytes,"pack":oQ,
  "unpack":extra_n,"files":oQ+extra_n,"name_bytes":len(member_name
  )},"lit_bits":ft,"rep_bits":g9,"exp_bits":split
  ["data_padding"],"uncomp_bits":split["extra_member"],"files":oQ+
  extra_n,"extra_n":extra_n,"archive_blocks":oQ+extra_n,"fixed":
  header,"covering_counts":covering_counts,"covered_counts":
  covered_counts,"distinct":distinct,"check":mQ,"check_hex":str(
  mQ).ljust(10),"data_bytes":mQ,"data_padded_bytes":
  mQ+gs,"total_bytes":total_bytes,"archive_block":2,
  "trailer":0,"archive_pad_bytes":gs,"subtotal_bytes":
  total_bytes,"dict_bytes":dict_bytes,"header_vals":mR,
  "header_hex":hm,"trailer_vals":mL,"trailer_hex":
  hj,"magic":"!<thin>"if fmt=="thin"else"!<arch>","namesize":
  len(member_name),"mode":"100644","header_name_padded":60,
  "trailer_padded":8,"member_name":member_name,"end_magic":(0x60,0x0A),
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
fU=(0x52,0x61,0x72,0x21,0x1A,0x07,0x01,0x00)
eZ=(0x52,0x61,0x72,0x21,0x1A,0x07,0x00)
def oe(value):
 out=[];value=int(value)
 while True:
  byte=value&0x7F;value>>=7
  if value:
   out.append(byte|0x80)
  else:
   out.append(byte)
   return bytes(out)
def ig(value):
 return len(oe(value))
def l4(data):
 crc=0xFFFFFFFF
 for byte in data:
  crc^=byte
  for _ in range(8):
   crc=(crc>>1)^(0xEDB88320 if crc&1 else 0)
 return crc^0xFFFFFFFF
def l3(fields):
 size=len(fields);body=oe(size)+fields;crc=l4(body)
 return crc.to_bytes(4,"little")+body,crc,size
def fg(solid=False):
 fields=(oe(1)+oe(0)+oe(1 if solid else 0))
 return l3(fields)
def ge():
 fields=(oe(5)+oe(0)+oe(0))
 return l3(fields)
def ff(name,data_bytes,sO=None):
 if sO is None:
  sO=data_bytes
 name_b=name.encode();vals=(2,2,data_bytes,0,sO,32,0,2,len(name_b))
 fields=b"".join(oe(x)for x in vals)+name_b;block,crc,size=l3(fields)
 renders=tuple(tuple(oe(x))for x in vals)+(tuple(name_b),)
 widths=(("crc32",4),("header_size",ig(size)),("type",1),(
  "header_flags",1),("data_size",ig(data_bytes)),("file_flags",
  1),("unpacked_size",ig(sO)),("attributes",1),(
  "compression_info",1),("host_os",1),("name_length",ig(len(
  name_b))),("name",len(name_b)))
 return block,crc,size,vals,renders,widths
def sk(seq,rar4=False,solid=False,extra_block=None,pA=
 "primary",container_mode="primary",data_mode="wlit",mG=None,
 hJ=False):
 seq=list(seq);n=len(seq);distinct=ih(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,os(v))if v else 0
 if mG or hJ:
  size=mG or 4096;chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pA=="short":
  member_name="x"
 elif pA=="long":
  member_name="a"*101
 elif pA=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pH=[]
 ft=0;g9=0;mv=0;decoded=[];ok=True;sg=0
 split={"signature":0,"main_header":0,"file_crc":0,"file_header_size":0,
  "file_type":0,"file_header_flags":0,"file_data_size":0,"file_flags":0,
  "file_unpacked":0,"file_attributes":0,"file_compression":0,"file_host":
  0,"file_name_length":0,"file_name":0,"extra_block":0,"data_bits":0,
  "dictionary":0,"byte_padding":0,"end_header":0}
 kF={"recovery":24,"encryption":32,"comment":16}
 extra_n=1 if extra_block else 0
 if extra_block:
  split["extra_block"]+=8*kF[extra_block];counts["extra_member"]+=1
 first={};uz=len(chunks)if hJ else 1;pX=7 if rar4 else 8
 nq=13 if rar4 else 8;split["signature"]+=8*pX*uz
 split["main_header"]+=8*nq*uz;split["end_header"]+=64*uz
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;p3=(data_bits+7)//8;data_bytes=dict_bytes+p3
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
  directory=pA=="directory";stored=0 if directory else data_bytes
  sO=0 if directory else data_bytes
  block,crc,hsize,vals,renders,widths=ff(member_name,stored,
   sO)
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
  ft+=data_bits;g9+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  pH.append((ei,m,"rar4"if rar4 else"rar5",data_mode,m,8*len(block
   ),8*stored,byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mv+=charge
   elements.append((len(elements)+1,ei,"literal",sg+t+1,1,(x,index[
    x]),charge,mv))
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
  sg+=m
 total=sum(split.values())
 jp=0 if pA=="directory"else ft
 if container_mode=="data_only":
  total=jp
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_signature":
  total-=split["signature"];split["signature"]=0
 elif container_mode=="no_headers":
  oI=("main_header","file_crc","file_header_size","file_type",
   "file_header_flags","file_data_size","file_flags","file_unpacked",
   "file_attributes","file_compression","file_host","file_name_length",
   "file_name","extra_block","end_header")
  total-=sum(split[k]for k in oI)
  for k in oI:
   split[k]=0
 elif container_mode=="no_end":
  total-=split["end_header"];split["end_header"]=0
 header=total-jp
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);oQ=len(chunks);total_bytes=total//8
 main_block,main_crc,ns=fg(solid)
 oO,tq,oP=ge()
 return{"total":total,"header":header,"preamble":header,"payload":
  jp,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  oQ,"chunk_size":(mG or 4096)if(mG or
  hJ)else 0,"window":51,"per_chunk":tuple(pH),"counts":
  counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*first["stored"],"packed_bytes":first["stored"],
  "metadata":{"bytes":total_bytes,"pack":oQ,"unpack":extra_n,
  "files":oQ+extra_n,"name_bytes":len(member_name)},"lit_bits":
  ft,"rep_bits":g9,"exp_bits":split["extra_block"
  ],"uncomp_bits":split["dictionary"],"files":oQ+extra_n,"extra_n"
  :extra_n,"archive_blocks":oQ+extra_n,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":first["data_bytes"],"check_hex":tuple(
  oe(first["data_bytes"])),"data_bytes":first["data_bytes"],
  "data_padded_bytes":first["stored"],"total_bytes":total_bytes,
  "archive_block":2+oQ+extra_n+(2*(uz-1)if hJ else
  0),"trailer":8,"archive_pad_bytes":0,"subtotal_bytes":total_bytes,
  "dict_bytes":dict_bytes,"header_vals":first["vals"]+(first["hsize"],
  first["crc"],1 if solid else 0,main_crc,ns,tq,oP),
  "header_hex":first["renders"],"trailer_vals":(5,0,0,oP,tq),
  "trailer_hex":tuple(tuple(oe(x))for x in(5,0,0)),"magic":
  eZ if rar4 else fU,"namesize":len(member_name)
  ,"mode":32,"header_name_padded":first["block_bytes"],"trailer_padded":8
  ,"member_name":member_name,"end_magic":(5,0,0),"fields":first["widths"]
  ,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
fN=tuple(b"MSCF")
def qH(value):
 return int(value).to_bytes(2,"little")
def qI(value):
 return int(value).to_bytes(4,"little")
def q0(seq,hN=0,reserved_area=False,pJ=False,
 set_id=0,o5=0,pA="primary",container_mode="primary",
 data_mode="wlit",mG=None,kK=None,block_size=32768):
 seq=list(seq);n=len(seq);distinct=ih(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,os(v))if v else 0
 size=mG or kK
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pA=="short":
  member_name="x"
 elif pA=="long":
  member_name="a"*101
 elif pA=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 directory=pA=="directory";files=len(chunks)
 folders=files if kK else 1
 kD=12 if reserved_area else 24 if pJ else 0
 extra_n=1 if reserved_area else 2 if pJ else 0
 flags=0x0004 if reserved_area else 0x0003 if pJ else 0
 coff_files=36+kD+8*folders;iK=16+len(member_name)+1
 data_start=coff_files+iK*files;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();pH=[];mm=[];ft=0
 g9=0;mv=0;decoded=[];ok=True;sg=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;p3=(data_bits+7)//8;data_bytes=dict_bytes+p3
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
  mm.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"blocks":blocks,"byte_pad":byte_pad,"payload":payload}
   )
  ft+=data_bits;g9+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  pH.append((ei,m,"cab",data_mode,m,8*iK,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mv+=charge
   elements.append((len(elements)+1,ei,"literal",sg+t+1,1,(x,index[
    x]),charge,mv))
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
  sg+=m
 total_blocks=sum(r["blocks"]for r in mm)
 jB=sum(r["stored"]for r in mm)
 total_bytes=data_start+jB+8*total_blocks;folder_starts=[]
 cursor=data_start
 if kK:
  for row in mm:
   folder_starts.append(cursor);cursor+=8*row["blocks"]+row["stored"]
 else:
  folder_starts=[data_start]
 df=[r["blocks"]for r in mm]if kK else[
  total_blocks]
 split={"cfheader_signature":32,"cfheader_reserved1":32,
  "cfheader_cb_cabinet":32,"cfheader_reserved2":32,"cfheader_coff_files":
  32,"cfheader_reserved3":32,"cfheader_version_minor":8,
  "cfheader_version_major":8,"cfheader_c_folders":16,"cfheader_c_files":
  16,"cfheader_flags":16,"cfheader_set_id":16,"cfheader_i_cabinet":16,
  "reserved_area":8*12 if reserved_area else 0,"prev_next_strings":8*24
  if pJ else 0,"cffolder_coff_cab_start":32*folders,
  "cffolder_c_cf_data":16*folders,"cffolder_type_compress":16*folders,
  "cffile_cb_file":32*files,"cffile_uoff_folder_start":32*files,
  "cffile_i_folder":16*files,"cffile_date":16*files,"cffile_time":16*
  files,"cffile_attribs":16*files,"cffile_name":8*len(member_name)*files,
  "cffile_nul":8*files,"extra_entry":0,"cfdata_headers":64*total_blocks,
  "data_bits":0 if directory else ft,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":g9}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());jp=0 if directory else ft
 if container_mode=="data_only":
  total=jp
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
 header=total-jp
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=mm[0]
 kI=min(block_size,first["stored"])
 archive_blocks=1+folders+files+total_blocks
 header_vals=(0,total_bytes,0,coff_files,0,3,1,folders,files,flags,set_id
  ,o5,folder_starts[0],total_blocks,hN,first["stored"],
  0,0,0x0021,0,0x20)
 header_hex=(tuple(b"MSCF"),tuple(qI(total_bytes)),tuple(qI(
  coff_files)),tuple(qI(folder_starts[0])),tuple(qH(
  total_blocks)),tuple(qH(hN)),tuple(qI(first[
  "stored"])),tuple(member_name.encode()),(0,))
 fields=(("cfheader",36),("cffolder",8),("cffile_fixed",16),("name",len(
  member_name)),("nul",1),("cfdata_header",8))
 return{"total":total,"header":header,"preamble":header,"payload":
  jp,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":block_size,"per_chunk":tuple(pH)
  ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jB,"packed_bytes":jB,"metadata":{
  "bytes":total_bytes,"pack":folders,"unpack":total_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":ft,"rep_bits":
  g9,"exp_bits":split["reserved_area"]+split[
  "prev_next_strings"],"uncomp_bits":split["dictionary"],"files":files,
  "extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(qI(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  jB,"total_bytes":total//8,"trailer":8,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0,kI,kI,first["blocks"]),
  "trailer_hex":(tuple(qI(0)),tuple(qH(kI)),tuple(
  qH(kI))),"magic":fN,"namesize":len(
  member_name),"mode":0x20,"header_name_padded":iK,
  "trailer_padded":8,"member_name":member_name,"end_magic":(hN
  ,flags,coff_files),"fields":fields,"decode_ok":ok,"covered":len(decoded
  ),"consumed":total if ok else 0,"trailing":0,"folders":folders,
  "folder_starts":tuple(folder_starts),"folder_blocks":tuple(
  df),"data_start":data_start,"coff_files":coff_files,
  "total_blocks":total_blocks}
sY=(0x60,0xEA)
def qF(value):
 return int(value).to_bytes(2,"little")
def qG(value):
 return int(value).to_bytes(4,"little")
def qE(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def qU(seq,method=0,oV=None,extended=False,fo=0
 ,file_comment=0,pA="primary",container_mode="primary",data_mode=
 "wlit",mG=None):
 seq=list(seq);n=len(seq);distinct=ih(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,os(v))if v else 0
 size=mG
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pA=="short":
  member_name="x"
 elif pA=="long":
  member_name="a"*101
 elif pA=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 iv="identifiers.arj";directory=pA=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);nr={"volume":0x04,"chapter":0x08}.get(oV,0)
 file_flags=0x01 if oV=="garble"else 0
 extra_n=((1 if extended else 0)+(1 if fo else 0)+(1 if
  file_comment else 0))
 main_block=(34+len(iv)+1+fo+1+4+2+(16 if extended
  else 0))
 file_block=(34+len(member_name)+1+file_comment+1+4+2);elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();pH=[];mm=[];ft=0
 g9=0;mv=0;decoded=[];ok=True;sg=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;p3=(data_bits+7)//8;data_bytes=dict_bytes+p3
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
  mm.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  ft+=data_bits;g9+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  pH.append((ei,m,"arj",data_mode,m,8*file_block,8*stored,byte_pad
   if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mv+=charge
   elements.append((len(elements)+1,ei,"literal",sg+t+1,1,(x,index[
    x]),charge,mv))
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
  sg+=m
 jB=sum(r["stored"]for r in mm)
 total_bytes=main_block+files*file_block+jB+4
 split={"main_header_id":16,"main_basic_size":16,"main_first_size":8,
  "main_archiver_version":8,"main_min_version":8,"main_host_os":8,
  "main_arj_flags":8,"main_security_version":8,"main_file_type":8,
  "main_reserved":8,"main_time_created":32,"main_time_modified":32,
  "main_archive_size":32,"main_security_offset":32,"main_filespec_pos":16
  ,"main_security_length":16,"main_encryption_version":8,
  "main_last_chapter":8,"main_name":8*len(iv),"main_name_nul":8
  ,"main_comment":8*fo,"main_comment_nul":8,"main_crc":32,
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
  directory else ft,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":g9,
  "end_marker_id":16,"end_marker_size":16}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());jp=0 if directory else ft
 if container_mode=="data_only":
  total=jp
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
 header=total-jp
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=mm[0];archive_blocks=files+2
 np=(qF(0xEA60)+qF(30)+bytes([30,11,1,2,nr,0,
  2,0])+qG(0)+qG(0)+qG(total_bytes)+qG(0)+
  qF(0)+qF(0)+bytes([0,0]))
 assert len(np)==34
 main_crc=qE(np+iv.encode()+b"\x00"+b"c"*
  fo+b"\x00")
 mN=(qF(0xEA60)+qF(30)+bytes([30,11,1,2,file_flags,
  method,1 if directory else 0,0])+qG(0)+qG(first["stored"])+
  qG(first["stored"])+qG(qE(first["payload"]))+qF
  (0)+qF(0x20)+qF(0))
 assert len(mN)==34
 file_crc=qE(mN+member_name.encode()+b"\x00"+b"c"*
  file_comment+b"\x00")
 header_vals=(0xEA60,30,30,11,1,2,nr,0,2,0,0,0,total_bytes,0,0,0,
  0,0,main_crc,16 if extended else 0,0xEA60,30,30,11,1,2,file_flags,
  method,1 if directory else 0,0,0,first["stored"],first["stored"],
  qE(first["payload"]),0,0x20,0,file_crc,0)
 header_hex=(tuple(np),tuple(iv.encode()),(0,),tuple(
  qG(main_crc)),tuple(mN),tuple(member_name.encode()),(0,),
  tuple(qG(file_crc)),tuple(qF(0xEA60)+qF(0)))
 fields=(("main_header",main_block),("file_header",file_block),(
  "end_marker",4))
 return{"total":total,"header":header,"preamble":header,"payload":
  jp,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":114,"per_chunk":tuple(pH),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jB,"packed_bytes":jB,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":ft,"rep_bits":
  g9,"exp_bits":split["main_comment"]+split["file_comment"]+
  split["main_extended_data"],"uncomp_bits":split["dictionary"],"files":
  files,"extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(qG(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  jB,"total_bytes":total//8,"trailer":4,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0xEA60,0,method,nr,file_flags),"trailer_hex":(
  tuple(qF(0xEA60)),tuple(qF(0)),tuple(qG(main_crc))),
  "magic":sY,"namesize":len(member_name),"mode":0x20,
  "header_name_padded":file_block,"trailer_padded":4,"member_name":
  member_name,"end_magic":(method,nr,file_flags),"fields":fields,
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0,"main_block":main_block,"file_block":file_block,"main_crc"
  :main_crc,"file_crc":file_crc}
jN="-lh0-"
def qM(value):
 return int(value).to_bytes(2,"little")
def qN(value):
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
def gW(mode):
 if mode=="extended16":
  return bytes(16)
 if mode=="directory":
  return b"\x02identifiers/\x00"
 if mode=="comment16":
  return b"\x3f"+b"c"*16+b"\x00"
 return b""
def rH(seq,method="-lh0-",level=1,hg=None,pA=
 "primary",container_mode="primary",data_mode="wlit",mG=None):
 seq=list(seq);n=len(seq);distinct=ih(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,os(v))if v else 0
 size=mG
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pA=="short":
  member_name="x"
 elif pA=="long":
  member_name="a"*101
 elif pA=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 directory=pA=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extended_data=gW(hg)
 extra_n=1 if hg else 0
 if level==0:
  header_block=22+len(member_name)
 elif level==2:
  header_block=28+len(member_name)
 else:
  header_block=27+len(member_name)
 header_block+=len(extended_data)
 d6=(20+len(member_name)if level==0 else 25+len(
  member_name))
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pH=[]
 mm=[];ft=0;g9=0;mv=0;decoded=[];ok=True
 sg=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;p3=(data_bits+7)//8;data_bytes=dict_bytes+p3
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
  mm.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  ft+=data_bits;g9+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  pH.append((ei,m,"lha",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mv+=charge
   elements.append((len(elements)+1,ei,"literal",sg+t+1,1,(x,index[
    x]),charge,mv))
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
  sg+=m
 jB=sum(r["stored"]for r in mm)
 total_bytes=files*header_block+jB+1;ty=0 if level==0 else 1
 split={"header_size":(16 if level==2 else 8)*files,"header_checksum":8*
  files,"method_id":40*files,"compressed_size":32*files,"original_size":
  32*files,"timestamp":32*files,"file_attribute":8*files,"level":8*files,
  "filename_length":8*files,"filename":8*len(member_name)*files,"crc16":
  16*ty*files,"os_id":8*ty*files,"extended_size":16*ty*
  files,"extended_data":8*len(extended_data)*files,"extra_entry":0,
  "data_bits":0 if directory else ft,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":g9,"end_marker":8}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());jp=0 if directory else ft
 if container_mode=="data_only":
  total=jp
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
 header=total-jp
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=mm[0];archive_blocks=files+1
 crc16=lX(first["payload"])
 body=(method.encode()+qN(first["stored"])+qN(first["stored"]
  )+qN(0)+bytes([0x20,level,len(member_name)])+member_name.encode()
  )
 if level:
  body+=(qM(crc16)+b"U"+qM(len(extended_data)))
 assert len(body)==d6;checksum=sum(body)%256
 nO=(qM(d6)if level==2 else bytes([
  d6]))
 header_bytes=(nO+bytes([checksum])+body+extended_data)
 assert len(header_bytes)==header_block
 header_vals=(d6,checksum,method,first["stored"],first[
  "stored"],0,0x20,level,len(member_name),crc16 if level else 0,0x55 if
  level else 0,len(extended_data)if level else 0,total_bytes,files,
  header_block,1)
 header_hex=(tuple(nO),(checksum,),tuple(method.encode()),tuple(
  qN(first["stored"])),tuple(member_name.encode()),tuple(qM(
  crc16)),(0x55,)if level else(),tuple(qM(len(extended_data))),(0,)
  )
 fields=(("header",header_block),("end_marker",1))
 return{"total":total,"header":header,"preamble":header,"payload":
  jp,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":39,"per_chunk":tuple(pH),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jB,"packed_bytes":jB,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":ft,"rep_bits":
  g9,"exp_bits":split["extended_data"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(method.encode()),"data_bytes":first["data_bytes"],
  "data_padded_bytes":jB,"total_bytes":total//8,"trailer":1,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,level,len(
  extended_data),files),"trailer_hex":((0,),tuple(method.encode()),tuple(
  qM(crc16))),"magic":tuple(method.encode()),"namesize":len(
  member_name),"mode":0x20,"header_name_padded":header_block,
  "trailer_padded":1,"member_name":member_name,"end_magic":(method,level,
  len(extended_data)),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "header_checksum":checksum,"crc16":crc16,"header_bytes":header_bytes}
jJ=2
jI=0x1A
def qC(value):
 return int(value).to_bytes(2,"little")
def qD(value):
 return int(value).to_bytes(4,"little")
def lO(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def qT(seq,method=2,pA="primary",container_mode="primary",
 data_mode="wlit",mG=None):
 seq=list(seq);n=len(seq);distinct=ih(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,os(v))if v else 0
 size=mG
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pA=="short":
  member_name="x"
 elif pA=="long13":
  member_name="a"*13
 elif pA=="truncated":
  member_name=("a"*101)[:13]
 elif pA=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 mM=member_name[:13];tW=13-len(mM)
 directory=pA=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=29;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();pH=[];mm=[];ft=0
 g9=0;mv=0;decoded=[];ok=True;sg=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;p3=(data_bits+7)//8;data_bytes=dict_bytes+p3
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
  mm.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  ft+=data_bits;g9+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  pH.append((ei,m,"arc",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mv+=charge
   elements.append((len(elements)+1,ei,"literal",sg+t+1,1,(x,index[
    x]),charge,mv))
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
  sg+=m
 jB=sum(r["stored"]for r in mm)
 total_bytes=files*header_block+jB+2
 split={"marker":8*files,"method":8*files,"filename":8*len(mM)*
  files,"nul_padding":8*tW*files,"compressed_size":32*files,
  "dos_date":16*files,"dos_time":16*files,"crc16":16*files,
  "original_size":32*files,"extra_entry":0,"data_bits":0 if directory
  else ft,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":g9,
  "end_marker":16}
 total=sum(split.values());jp=0 if directory else ft
 if container_mode=="data_only":
  total=jp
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
 header=total-jp
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=mm[0];archive_blocks=files+1
 crc16=lO(first["payload"]);field=mM.encode()+bytes(tW)
 assert len(field)==13
 header_bytes=(bytes([0x1A,method])+field+qD(first["stored"])+
  qC(0x0021)+qC(0)+qC(crc16)+qD(first["stored"]))
 assert len(header_bytes)==header_block;checksum=crc16
 header_vals=(0x1A,method,mM,first["stored"],0x0021,0,crc16,first
  ["stored"],total_bytes,files,header_block,2,len(mM),tW,13,
  method)
 header_hex=((0x1A,),(method,),tuple(field),tuple(qD(first["stored"
  ])),tuple(qC(0x0021)),tuple(qC(crc16)),tuple(qD(first
  ["stored"])),(0x1A,0),(13,))
 fields=(("header",header_block),("end_marker",2))
 return{"total":total,"header":header,"preamble":header,"payload":
  jp,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":31,"per_chunk":tuple(pH),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jB,"packed_bytes":jB,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":ft,"rep_bits":
  g9,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":jB,"total_bytes":total//8,"trailer":2,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0x1A,0,method,tW,files),
  "trailer_hex":((0x1A,0),tuple(field),tuple(qC(crc16))),"magic":(
  0x1A,method),"namesize":len(mM),"mode":method,
  "header_name_padded":header_block,"trailer_padded":2,"member_name":
  member_name,"end_magic":(method,len(mM),tW),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc16":
  crc16,"header_bytes":header_bytes}
jP=0
qz=0xFDC4A7DC
def qQ(value):
 return int(value).to_bytes(2,"little")
def qR(value):
 return int(value).to_bytes(4,"little")
def l7(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def l8(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def sW(seq,method=0,pA="primary",container_mode="primary",
 data_mode="wlit",mG=None,fo=0,he=0,
 uy=0,deleted=0):
 seq=list(seq);n=len(seq);distinct=ih(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,os(v))if v else 0
 size=mG
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pA=="short":
  member_name="x"
 elif pA=="long13":
  member_name="a"*13
 elif pA=="truncated":
  member_name=("a"*101)[:13]
 else:
  member_name="identifiers"
 mM=member_name[:13];tW=13-len(mM);directory=False;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks)
 extra_n=((1 if fo else 0)+(1 if he else 0)+(1 if
  uy else 0))
 header_block=56;archive_block_bytes=34;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();pH=[];mm=[];ft=0
 g9=0;mv=0;decoded=[];ok=True;sg=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;p3=(data_bits+7)//8;data_bytes=dict_bytes+p3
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
  mm.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  ft+=data_bits;g9+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  pH.append((ei,m,"zoo",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mv+=charge
   elements.append((len(elements)+1,ei,"literal",sg+t+1,1,(x,index[
    x]),charge,mv))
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
  sg+=m
 jB=sum(r["stored"]for r in mm)
 kD=fo+files*(he+uy)
 total_bytes=archive_block_bytes+fo+files*header_block+kD\
  -fo+jB
 split={"archive_tag":32,"first_offset":32,"zero":32,"major_version":8,
  "minor_version":8,"archive_comment_offset":32,"archive_comment_length":
  16,"reserved":96,"archive_padding":16,"entry_tag":32*files,
  "next_offset":32*files,"entry_offset":32*files,"dos_date":16*files,
  "dos_time":16*files,"crc16":16*files,"original_size":32*files,
  "compressed_size":32*files,"entry_major":8*files,"entry_minor":8*files,
  "deleted":8*files,"structure":8*files,"entry_comment_offset":32*files,
  "entry_comment_length":16*files,"filename":8*len(mM)*files,
  "nul_padding":8*tW*files,"variable_dir_length":8*files,"timezone":
  8*files,"crc32":32*files,"entry_padding":8*files,"extra_entry":8*
  kD,"data_bits":0 if directory else ft,
  "dictionary":8*dict_bytes if data_mode=="dictionary"and not directory
  else 0,"byte_padding":g9}
 total=sum(split.values());jp=0 if directory else ft
 iu=tuple(k for k in split if k in("archive_tag","first_offset"
  ,"zero","major_version","minor_version","archive_comment_offset",
  "archive_comment_length","reserved","archive_padding"))
 mF=tuple(k for k in split if k not in iu and k not in(
  "extra_entry","data_bits","dictionary","byte_padding"))
 if container_mode=="data_only":
  total=jp
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in iu)
  for k in iu:
   split[k]=0
 elif container_mode=="no_entry_header":
  total-=sum(split[k]for k in mF)
  for k in mF:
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
 header=total-jp
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=mm[0];archive_blocks=files+1
 crc16=l7(first["payload"]);field=mM.encode()+bytes(tW)
 assert len(field)==13;first_offset=archive_block_bytes+fo;offsets=[]
 pos=first_offset
 for r in mm:
  offsets.append(pos);pos+=header_block+uy+he+r["stored"]
 assert pos==total_bytes,(pos,total_bytes);crc16=l7(first["payload"])
 crc32=l8(first["payload"])
 db=archive_block_bytes if fo else 0
 dY=(offsets[0]+header_block+uy if he else
  0)
 next_offset=offsets[1]if files>1 else 0
 g8=(qR(qz)+qR(first_offset)+qR(0)+
  bytes([2,10])+qR(db)+qQ(fo)+
  bytes(12)+bytes(2))
 assert len(g8)==34
 kz=(qR(qz)+qR(next_offset)+qR(offsets[0
  ])+qQ(0x0021)+qQ(0)+qQ(crc16)+qR(first["stored"
  ])+qR(first["stored"])+bytes([2,10,deleted,0])+qR(
  dY)+qQ(he)+field+bytes([uy,0])+
  qR(crc32)+bytes(1))
 assert len(kz)==header_block;header_bytes=g8+kz
 checksum=crc16
 header_vals=(qz,first_offset,0,2,10,db,
  fo,12,qz,next_offset,offsets[0],0x0021,0,crc16,first
  ["stored"],first["stored"],2,10,deleted,0,dY,
  he,mM,uy,0,crc32,total_bytes,files,
  archive_block_bytes,header_block,len(mM),tW,13,method)
 header_hex=(tuple(qR(qz)),tuple(qR(first_offset)),
  tuple(qR(0)),(2,),(10,),tuple(qR(db)),
  tuple(qQ(fo)),tuple(bytes(12)),tuple(bytes(2)),tuple
  (qR(qz)),tuple(qR(next_offset)),tuple(qR(
  offsets[0])),tuple(qQ(0x0021)),tuple(qQ(0)),tuple(qQ(
  crc16)),tuple(qR(first["stored"])),tuple(qR(first["stored"]
  )),(2,),(10,),(deleted,),(0,),tuple(qR(dY)),tuple(
  qQ(he)),tuple(field),(uy,),(0,),tuple(qR(
  crc32)),tuple(bytes(1)))
 fields=(("archive_header",archive_block_bytes),("entry_header",
  header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  jp,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":90,"per_chunk":tuple(pH),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jB,"packed_bytes":jB,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":ft,"rep_bits":
  g9,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":jB,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,deleted,tW,files)
  ,"trailer_hex":((0,),tuple(field),tuple(qQ(crc16))),"magic":(
  qz,),"namesize":len(mM),"mode":method,
  "header_name_padded":header_block,"trailer_padded":0,"member_name":
  member_name,"end_magic":(method,len(mM),tW),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc32":
  crc32,"archive_block_bytes":archive_block_bytes,"first_offset":
  first_offset,"offsets":tuple(offsets),"crc16":crc16,"header_bytes":
  header_bytes}
lI=b"PACK"
def qO(value):
 return int(value).to_bytes(4,"little")
def se(seq,pA="primary",container_mode="primary",data_mode=
 "wlit",mG=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=ih(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,os(v))if v else 0
 size=mG
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pA=="short":
  member_name="x"
 elif pA=="long56":
  member_name="a"*56
 elif pA=="truncated":
  member_name=("a"*101)[:56]
 else:
  member_name="identifiers"
 mM=member_name[:56];tW=56-len(mM);dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=64;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pH=[]
 mm=[];ft=0;g9=0;mv=0;decoded=[];ok=True
 sg=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;p3=(data_bits+7)//8;data_bytes=dict_bytes+p3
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
  mm.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  ft+=data_bits;g9+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  pH.append((ei,m,"pak",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mv+=charge
   elements.append((len(elements)+1,ei,"literal",sg+t+1,1,(x,index[
    x]),charge,mv))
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
  sg+=m
 jB=sum(r["stored"]for r in mm);kD=0
 total_bytes=archive_block_bytes+jB+files*header_block
 split={"magic":32,"directory_offset":32,"directory_length":32,"filename"
  :8*len(mM)*files,"nul_padding":8*tW*files,"file_offset":32
  *files,"file_length":32*files,"extra_entry":0,"data_bits":
  ft,"dictionary":8*dict_bytes if data_mode=="dictionary"
  else 0,"byte_padding":g9}
 total=sum(split.values());jp=ft
 iu=("magic","directory_offset","directory_length")
 mF=("filename","nul_padding","file_offset","file_length")
 if container_mode=="data_only":
  total=jp
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in iu)
  for k in iu:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in mF)
  for k in mF:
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
 header=total-jp
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=mm[0];archive_blocks=files+1
 field=mM.encode()+bytes(tW);assert len(field)==56
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in mm:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in mm:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 g8=(lI+qO(dir_offset)+qO(dir_length))
 assert len(g8)==12
 kz=(field+qO(offsets[0])+qO(first["stored"]))
 assert len(kz)==header_block;header_bytes=g8+kz
 header_vals=("PACK",dir_offset,dir_length,mM,offsets[0],first[
  "stored"],total_bytes,files,archive_block_bytes,header_block,len(
  mM),tW,56,0,layout,data_mode)
 header_hex=(tuple(lI),tuple(qO(dir_offset)),tuple(qO
  (dir_length)),tuple(field),tuple(qO(offsets[0])),tuple(qO(
  first["stored"])))
 fields=(("archive_header",archive_block_bytes),("directory",header_block
  ))
 return{"total":total,"header":header,"preamble":header,"payload":
  jp,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":76,"per_chunk":tuple(pH),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jB,"packed_bytes":jB,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":ft,"rep_bits":
  g9,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":jB,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,tW,files),
  "trailer_hex":((0,),tuple(field)),"magic":("PACK",),"namesize":len(
  mM),"mode":0,"header_name_padded":header_block,"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(mM),tW),
  "fields":fields,"decode_ok":ok,"covered":len(decoded),"consumed":total
  if ok else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"crc32":0,"archive_block_bytes":
  archive_block_bytes,"dir_offset":dir_offset,"dir_length":dir_length,
  "offsets":tuple(offsets),"header_bytes":header_bytes}
lK=b"PWAD"
def qP(value):
 return int(value).to_bytes(4,"little")
def sQ(seq,pA="primary",no="primary",container_mode=
 "primary",data_mode="wlit",mG=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=ih(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,os(v))if v else 0
 size=mG
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pA=="short":
  member_name="X"
 elif pA=="lower":
  member_name="identifi"
 elif pA=="truncated":
  member_name="identifiers".upper()[:8]
 else:
  member_name="IDENTIFI"
 mM=member_name[:8];tW=8-len(mM)
 magic=b"IWAD"if no=="iwad"else lK;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pH=[]
 mm=[];ft=0;g9=0;mv=0;decoded=[];ok=True
 sg=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;p3=(data_bits+7)//8;data_bytes=dict_bytes+p3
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
  mm.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  ft+=data_bits;g9+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  pH.append((ei,m,"wad",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mv+=charge
   elements.append((len(elements)+1,ei,"literal",sg+t+1,1,(x,index[
    x]),charge,mv))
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
  sg+=m
 jB=sum(r["stored"]for r in mm);kD=0
 total_bytes=archive_block_bytes+jB+files*header_block
 split={"magic":32,"numlumps":32,"infotableofs":32,"filepos":32*files,
  "size":32*files,"name_field":8*len(mM)*files,"nul_padding":8*
  tW*files,"extra_entry":0,"data_bits":ft,"dictionary":
  8*dict_bytes if data_mode=="dictionary"else 0,"byte_padding":
  g9}
 total=sum(split.values());jp=ft
 iu=("magic","numlumps","infotableofs")
 mF=("filepos","size","name_field","nul_padding")
 if container_mode=="data_only":
  total=jp
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in iu)
  for k in iu:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in mF)
  for k in mF:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_filepos_size":
  drop=("filepos","size");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-jp
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=mm[0];archive_blocks=files+1
 field=mM.encode()+bytes(tW);assert len(field)==8
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in mm:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in mm:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 g8=(magic+qP(files)+qP(dir_offset))
 assert len(g8)==12
 kz=(qP(offsets[0])+qP(first["stored"])+field)
 assert len(kz)==header_block;header_bytes=g8+kz
 header_vals=(magic.decode(),files,dir_offset,mM,offsets[0],first
  ["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  mM),tW,8,0,layout,data_mode)
 header_hex=(tuple(magic),tuple(qP(files)),tuple(qP(
  dir_offset)),tuple(qP(offsets[0])),tuple(qP(first["stored"]
  )),tuple(field))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  jp,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":28,"per_chunk":tuple(pH),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jB,"packed_bytes":jB,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":ft,"rep_bits":
  g9,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":jB,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,tW,files),
  "trailer_hex":((0,),tuple(field)),"magic":(magic.decode(),),"namesize":
  len(mM),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  mM),tW),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
fP=b"KenSilverman"
def qJ(value):
 return int(value).to_bytes(4,"little")
def ru(seq,pA="primary",sD="primary",container_mode=
 "primary",data_mode="wlit",mG=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=ih(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,os(v))if v else 0
 size=mG
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pA=="short":
  member_name="X.DAT"
 elif pA=="lower":
  member_name="identifi.dat"
 elif pA=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFI.DAT"
 mM=member_name[:12];tW=12-len(mM)
 signature=b"kensilverman"if sD=="lower_sig"else fP;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=16;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pH=[]
 mm=[];ft=0;g9=0;mv=0;decoded=[];ok=True
 sg=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;p3=(data_bits+7)//8;data_bytes=dict_bytes+p3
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
  mm.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  ft+=data_bits;g9+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  pH.append((ei,m,"grp",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mv+=charge
   elements.append((len(elements)+1,ei,"literal",sg+t+1,1,(x,index[
    x]),charge,mv))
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
  sg+=m
 jB=sum(r["stored"]for r in mm);kD=0
 total_bytes=archive_block_bytes+jB+files*header_block
 split={"signature":96,"numfiles":32,"name_field":8*len(mM)*files
  ,"nul_padding":8*tW*files,"size":32*files,"extra_entry":0,
  "data_bits":ft,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":g9}
 total=sum(split.values());jp=ft
 iu=("signature","numfiles");mF=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=jp
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in iu)
  for k in iu:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in mF)
  for k in mF:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-jp
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=mm[0];archive_blocks=files+1
 field=mM.encode()+bytes(tW);assert len(field)==12
 if layout=="dir_after":
  offsets=[];pos=16
  for r in mm:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=16;offsets=[];pos=16+files*header_block
  for r in mm:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 g8=(signature+qJ(files));assert len(g8)==16
 kz=(field+qJ(first["stored"]));assert len(kz)==header_block
 header_bytes=g8+kz
 header_vals=(signature.decode(),files,dir_offset,mM,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  mM),tW,12,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(qJ(files)),tuple(qJ(
  dir_offset)),tuple(field),tuple(qJ(first["stored"])),tuple(
  qJ(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  jp,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":32,"per_chunk":tuple(pH),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jB,"packed_bytes":jB,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":ft,"rep_bits":
  g9,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":jB,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,tW,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(mM),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  mM),tW),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
fR=b"DHF"
def qK(value):
 return int(value).to_bytes(4,"little")
def rx(seq,pA="primary",sD="primary",container_mode=
 "primary",data_mode="wlit",mG=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=ih(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,os(v))if v else 0
 size=mG
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pA=="short":
  member_name="X.DAT"
 elif pA=="lower":
  member_name="identifiers.d"
 elif pA=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFIERS.D"
 mM=member_name[:13];tW=13-len(mM)
 signature=b"dhf"if sD=="lower_sig"else fR;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=17;archive_block_bytes=7;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pH=[]
 mm=[];ft=0;g9=0;mv=0;decoded=[];ok=True
 sg=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;p3=(data_bits+7)//8;data_bytes=dict_bytes+p3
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
  mm.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  ft+=data_bits;g9+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  pH.append((ei,m,"hog",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mv+=charge
   elements.append((len(elements)+1,ei,"literal",sg+t+1,1,(x,index[
    x]),charge,mv))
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
  sg+=m
 jB=sum(r["stored"]for r in mm);kD=0
 total_bytes=archive_block_bytes+jB+files*header_block
 split={"signature":24,"numfiles":32,"name_field":8*len(mM)*files
  ,"nul_padding":8*tW*files,"size":32*files,"extra_entry":0,
  "data_bits":ft,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":g9}
 total=sum(split.values());jp=ft
 iu=("signature","numfiles");mF=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=jp
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in iu)
  for k in iu:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in mF)
  for k in mF:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-jp
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=mm[0];archive_blocks=files+1
 field=mM.encode()+bytes(tW);assert len(field)==13
 if layout=="dir_after":
  offsets=[];pos=7
  for r in mm:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=7;offsets=[];pos=7+files*header_block
  for r in mm:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 g8=(signature+qK(files));assert len(g8)==7
 kz=(field+qK(first["stored"]));assert len(kz)==header_block
 header_bytes=g8+kz
 header_vals=(signature.decode(),files,dir_offset,mM,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  mM),tW,13,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(qK(files)),tuple(qK(
  dir_offset)),tuple(field),tuple(qK(first["stored"])),tuple(
  qK(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  jp,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":24,"per_chunk":tuple(pH),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jB,"packed_bytes":jB,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":ft,"rep_bits":
  g9,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":jB,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,tW,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(mM),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  mM),tW),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
jM=b"(This file must be converted with BinHex 4.0)"
gN=("!\"#$%&'()*+,-012345689@ABCDEFGHIJKLMN"
 "PQRSTUVXYZ[`abcdefhijklmpqr")
assert len(gN)==64
assert len(jM)==45
def lT(data):
 crc=0
 for byte in data:
  crc^=byte<<8
  for _ in range(8):
   crc=((crc<<1)^0x1021)&0xFFFF if crc&0x8000 else(crc<<1)&0xFFFF
 return crc
def e7(data):
 out=bytearray();escaped=0
 for byte in data:
  out.append(byte)
  if byte==0x90:
   out.append(0);escaped+=1
 return bytes(out),escaped
def h6(data):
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
def lU(data,sy):
 out=bytearray();i=0
 while i<len(data):
  byte=data[i]
  if byte==0x90:
   if i+1>=len(data):
    return None
   nxt=data[i+1]
   if nxt==0:
    out.append(0x90);i+=2
   elif sy and out:
    out.extend([out[-1]]*nxt);i+=2
   else:
    return None
  else:
   out.append(byte);i+=1
 return bytes(out)
def ry(seq,j5="primary",line_mode="lf",wrap=64,pA=
 "primary",p9="primary",hF="empty",sx="escape",
 container_mode="primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ih(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,os(v))if v else 0
 if pA=="short":
  member_name="X.DAT"
 elif pA=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 p8="BINA"if p9=="bina_muse"else"TEXT"
 tf="MUSE"if p9=="bina_muse"else"????";dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  p3=(data_bits+7)//8;data_bytes=dict_bytes+p3
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(p3*8-data_bits)).to_bytes(p3,"big")if p3 else b""
  else:
   sym=bytes(p3)
  payload=dictionary+sym;byte_pad=p3*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 sp=payload if hF=="copy"else b"";name_bytes=member_name.encode()
 m3=(bytes([len(name_bytes)])+name_bytes+bytes([0])+p8.
  encode()+tf.encode()+(0).to_bytes(2,"big")+data_bytes.to_bytes(4,
  "big")+len(sp).to_bytes(4,"big"))
 mX=lT(m3);rb=lT(payload)
 ju=lT(sp);header=m3+mX.to_bytes(2,"big")
 assert len(header)==22+len(name_bytes)
 if container_mode=="no_header":
  binary=(payload+rb.to_bytes(2,"big")+sp+ju.
   to_bytes(2,"big"))
 elif container_mode=="no_crcs":
  binary=m3+payload+sp
 else:
  binary=(header+payload+rb.to_bytes(2,"big")+sp+ju
   .to_bytes(2,"big"))
 iF=len(binary)
 if sx=="run":
  rle,escaped=h6(binary)
 else:
  rle,escaped=e7(binary)
 pS=len(rle);encoded_chars=(8*pS+5)//6
 sd=encoded_chars*6-8*pS
 acc=int.from_bytes(rle,"big")<<sd if pS else 0;chars=[]
 for pos in range(encoded_chars):
  shift=6*(encoded_chars-1-pos);chars.append(gN[(acc>>shift)&63])
 tp="".join(chars).encode();assert len(tp)==encoded_chars
 width=wrap if wrap else max(1,encoded_chars)
 lines=[tp[i:i+width]for i in range(0,encoded_chars,width)]or[b""]
 nc=len(lines)if encoded_chars else 0
 if not encoded_chars:
  lines=[]
 eol=b"\r\n"if line_mode=="crlf"else b"\n";banner=jM
 if j5 in("no_banner","banner_excluded"):
  j6=b"";j4=0;gl=0
 elif j5=="banner_no_lf":
  j6=banner;j4=8*len(banner);gl=0
 else:
  j6=banner+eol;j4=8*len(banner);gl=8*len(eol)
 if j5=="colons_lfs_excluded":
  text=banner+tp
  split={"banner":j4,"banner_lf":0,"opening_colon":0,
   "encoded_chars":8*encoded_chars,"line_lfs":0,"closing_colon":0,
   "final_lf":0}
 else:
  body=eol.join(lines)
  if lines:
   body+=eol
  text=(j6+b":"+body+b":"+eol)
  split={"banner":j4,"banner_lf":gl,"opening_colon":
   8,"encoded_chars":8*encoded_chars,"line_lfs":8*len(eol)*nc,
   "closing_colon":8,"final_lf":8*len(eol)}
 total=sum(split.values());assert total==8*len(text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split};split["encoded_chars"]=0
 jp=data_bits;kR=total-jp;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if j5 not in("no_banner","banner_excluded",
   "colons_lfs_excluded"):
   if j5=="banner_no_lf":
    assert raw.startswith(banner);raw=raw[len(banner):]
   else:
    assert raw.startswith(banner+eol);raw=raw[len(banner)+len(eol):]
  elif j5=="colons_lfs_excluded":
   assert raw.startswith(banner);raw=raw[len(banner):]
  if j5!="colons_lfs_excluded":
   assert raw.startswith(b":");assert raw.endswith(b":"+eol);raw=raw[1:-1-len(eol)]
   raw=raw.replace(eol,b"")
  if raw!=tp:
   ok=False
  rev={c:i for i,c in enumerate(gN)};value=0
  for byte in raw:
   value=(value<<6)|rev[chr(byte)]
  if sd and value&((1<<sd)-1):
   ok=False
  sv=(value>>sd).to_bytes(pS,"big")if pS else b""
  if sv!=rle:
   ok=False
  kg=lU(sv,sx=="run")
  if kg!=binary:
   ok=False
  if container_mode=="no_header":
   fork=kg[:data_bytes]if kg else b""
   rest=kg[data_bytes:]if kg else b""
   if len(rest)!=4+len(sp):
    ok=False
   elif int.from_bytes(rest[:2],"big")!=rb:
    ok=False
   elif rest[2:2+len(sp)]!=sp:
    ok=False
   elif int.from_bytes(rest[2+len(sp):],"big")!=ju:
    ok=False
  elif container_mode=="no_crcs":
   fork=kg[len(m3):len(m3)+data_bytes]if kg else b""
   if kg[:len(m3)]!=m3:
    ok=False
  else:
   if kg[:len(header)]!=header:
    ok=False
   fork=kg[len(header):len(header)+data_bytes]if kg else b""
   tail=kg[len(header)+data_bytes:]if kg else b""
   if len(tail)!=4+len(sp):
    ok=False
   elif int.from_bytes(tail[:2],"big")!=rb:
    ok=False
   elif tail[2:2+len(sp)]!=sp:
    ok=False
   elif int.from_bytes(tail[2+len(sp):],"big")!=ju:
    ok=False
   if lT(m3)!=mX:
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
    packed=int.from_bytes(sym,"big");gF=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gF-wlit*(t+1)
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
 elements=[];element_bases=[];mv=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mv+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mv))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kR/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kR\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pH=((0,n,"hqx",data_mode,n,8*len(header),8*data_bytes,byte_pad,
  data_bytes),)
 header_vals=(jM.decode(),member_name,0,p8,tf,0,
  data_bytes,len(sp),mX,rb,ju,iF,
  pS,escaped,encoded_chars,nc,sd,len(text),wrap,
  data_mode,len(header),byte_pad)
 header_hex=(tuple(name_bytes),tuple(p8.encode()),tuple(tf.
  encode()),tuple(mX.to_bytes(2,"big")),tuple(rb.to_bytes(2
  ,"big")),tuple(ju.to_bytes(2,"big")))
 fields=(("banner",45),("header",len(header)),("data_fork",data_bytes),(
  "resource_fork",len(sp)),("encoded_chars",encoded_chars),("lines"
  ,nc))
 return{"total":total,"header":kR,"preamble":kR,
  "payload":jp,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":0,"window":wrap,"per_chunk":pH,
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*pS,"packed_bytes":pS,"metadata":{"bytes":
  len(text),"pack":1,"unpack":2,"files":1,"name_bytes":len(member_name)},
  "lit_bits":data_bits,"rep_bits":byte_pad,"exp_bits":8*escaped,
  "uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,"archive_blocks":2,
  "fixed":kR,"covering_counts":Counter(seq),"covered_counts":
  Counter(),"distinct":distinct,"check":iF,"check_hex":tuple(
  name_bytes),"data_bytes":data_bytes,"data_padded_bytes":data_bytes,
  "total_bytes":total//8 if container_mode!="data_only"else data_bytes,
  "trailer":0,"subtotal_bytes":iF,"archive_pad_bytes":sd,
  "archive_block":2,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(mX,rb,
  ju,escaped),"trailer_hex":(tuple(mX.to_bytes(2,"big")
  ),tuple(name_bytes)),"magic":(jM.decode(),),"namesize":len(
  member_name),"mode":0,"header_name_padded":len(header),"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(member_name),0),
  "fields":fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,
  "consumed":total if ok else 0,"trailing":0,"header_block":len(header),
  "main_block":len(header),"file_block":len(header),"crc32":0,
  "archive_block_bytes":41,"dir_offset":len(header),"dir_length":
  nc,"offsets":(len(header),),"header_bytes":header,"hqx_text":
  text,"hqx_binary":binary,"hqx_rle":rle,"hqx_encoded":tp}
def dS(data,qk):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];spaces=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    spaces+=1;out.append(96 if qk=="backtick"else 32)
   else:
    out.append(32+group)
 return bytes(out),pad,spaces
def dR(chars,qk):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if byte==32 or byte==96:
    group=0;want=96 if qk=="backtick"else 32
    if byte!=want:
     return None
   else:
    group=byte-32
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def sP(seq,pI="644",pA="primary",line_mode="lf",
 qk="space",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=ih(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,os(v))if v else 0
 if pA=="short":
  member_name="X.DAT"
 elif pA=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=pI;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  p3=(data_bits+7)//8;data_bytes=dict_bytes+p3
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(p3*8-data_bits)).to_bytes(p3,"big")if p3 else b""
  else:
   sym=bytes(p3)
  payload=dictionary+sym;byte_pad=p3*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
 kT=f"begin {perm} {member_name}";kS=kT.encode()+eol
 qj=b"`"if qk=="backtick"else b" ";zero_line=qj+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 nz=len(chunks);hd=[];oX=0;space_count=0;mz=[]
 for chunk in chunks:
  enc,pad,spaces=dS(chunk,qk);oX+=pad
  space_count+=spaces;hd.append(enc)
  if container_mode=="length_excluded":
   mz.append(enc)
  else:
   mz.append(bytes([32+len(chunk)])+enc)
 tp=b"".join(hd);encoded_chars=len(tp)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 r1=container_mode in("no_header_end","header_end_excluded")
 mT=b""if r1 else kS;mU=b""if r1 else end_line
 body=b"".join(line+eol for line in mz)
 text=mT+body+zero_line+mU
 split={"header":0 if r1 else 8*len(kT),"header_lf":0 if
  r1 else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*nz,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*nz,"zero_line":8*len(zero_line),
  "end_line":0 if r1 else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jp=data_bits;kR=total-jp;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not r1:
   if not raw.startswith(kS):
    ok=False
   raw=raw[len(kS):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  jo=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=qj:
    length=raw[0]-32;to=4*((length+2)//3)
    mj=dR(raw[1:1+to],qk)
    if mj is None or length<1:
     ok=False
     break
    parts.append(mj[:length]);raw=raw[1+to:]
   if raw!=qj:
    ok=False
   jo=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=qj:
    ok=False;fr=lines
   else:
    fr=lines[:-1]
   if len(fr)!=nz:
    ok=False
   parts=[]
   for line in fr:
    if container_mode=="length_excluded":
     mj=dR(line,qk)
     if mj is None:
      ok=False;mj=b""
     parts.append(mj)
    else:
     if not line:
      ok=False
      continue
     length=line[0]-32
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     mj=dR(line[1:],qk)
     if mj is None:
      ok=False;mj=b""
     parts.append(mj[:length])
   jo=b"".join(parts)
   if container_mode=="length_excluded":
    jo=jo[:data_bytes]
  if jo!=payload:
   ok=False
  fork=jo
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gF=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gF-wlit*(t+1)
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
 elements=[];element_bases=[];mv=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mv+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mv))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kR/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kR\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pH=((0,n,"uue",data_mode,n,8*len(kS),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kT,member_name,int(perm),qk,chunk_size,
  data_bytes,nz,len(kS),encoded_chars,oX,byte_pad
  ,len(text),nz,nz,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(kS),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(kT.encode()),tuple(qj),tuple(b"end"))
 fields=(("header",len(kS)),("data_bytes",data_bytes),("chunks",
  nz),("encoded_chars",encoded_chars),("length_chars",nz)
  ,("text_bytes",len(text)))
 return{"total":total,"header":kR,"preamble":kR,
  "payload":jp,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":pH,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oX,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kR,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oX,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oX,"archive_pad_bytes":oX,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nz,encoded_chars,oX,
  space_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode()
  )),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(kS),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kS),"main_block":len
  (kS),"file_block":len(kS),"crc32":0,
  "archive_block_bytes":len(kS)+len(zero_line)+len(end_line),
  "dir_offset":len(kS),"dir_length":nz,"offsets":(len(
  kS),),"header_bytes":kS,"uue_text":text,"uue_data":
  payload,"uue_encoded":tp}
hS=(b"+-0123456789ABCDEFGHIJKLMNOPQR"
 b"STUVWXYZabcdefghijklmnopqrstuv"b"wxyz")
def dU(data,alphabet_mode):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];lC=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    lC+=1
   if alphabet_mode=="uue":
    out.append(32+group)
   else:
    out.append(hS[group])
 return bytes(out),pad,lC
def dT(chars,alphabet_mode):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if alphabet_mode=="uue":
    group=byte-32
   elif byte in hS:
    group=hS.index(byte)
   else:
    return None
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def sS(seq,pI="644",pA="primary",line_mode="lf",
 alphabet_mode="xxe",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=ih(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,os(v))if v else 0
 if pA=="short":
  member_name="X.DAT"
 elif pA=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=pI;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  p3=(data_bits+7)//8;data_bytes=dict_bytes+p3
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(p3*8-data_bits)).to_bytes(p3,"big")if p3 else b""
  else:
   sym=bytes(p3)
  payload=dictionary+sym;byte_pad=p3*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
 kT=f"begin {perm} {member_name}";kS=kT.encode()+eol
 qj=b" "if alphabet_mode=="uue"else b"+";zero_line=qj+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 nz=len(chunks);hd=[];oX=0;zero_count=0;mz=[]
 for chunk in chunks:
  enc,pad,zeros=dU(chunk,alphabet_mode);oX+=pad
  zero_count+=zeros;hd.append(enc)
  if container_mode=="length_excluded":
   mz.append(enc)
  else:
   if alphabet_mode=="uue":
    kX=bytes([32+len(chunk)])
   else:
    kX=hS[len(chunk):len(chunk)+1]
   mz.append(kX+enc)
 tp=b"".join(hd);encoded_chars=len(tp)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 r1=container_mode in("no_header_end","header_end_excluded")
 mT=b""if r1 else kS;mU=b""if r1 else end_line
 body=b"".join(line+eol for line in mz)
 text=mT+body+zero_line+mU
 split={"header":0 if r1 else 8*len(kT),"header_lf":0 if
  r1 else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*nz,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*nz,"zero_line":8*len(zero_line),
  "end_line":0 if r1 else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jp=data_bits;kR=total-jp;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not r1:
   if not raw.startswith(kS):
    ok=False
   raw=raw[len(kS):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  jo=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=qj:
    if alphabet_mode=="uue":
     length=raw[0]-32
    elif raw[0]in hS:
     length=hS.index(raw[0])
    else:
     length= -1
    to=4*((length+2)//3)
    mj=dT(raw[1:1+to],alphabet_mode)
    if mj is None or length<1:
     ok=False
     break
    parts.append(mj[:length]);raw=raw[1+to:]
   if raw!=qj:
    ok=False
   jo=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=qj:
    ok=False;fr=lines
   else:
    fr=lines[:-1]
   if len(fr)!=nz:
    ok=False
   parts=[]
   for line in fr:
    if container_mode=="length_excluded":
     mj=dT(line,alphabet_mode)
     if mj is None:
      ok=False;mj=b""
     parts.append(mj)
    else:
     if not line:
      ok=False
      continue
     if alphabet_mode=="uue":
      length=line[0]-32
     elif line[0]in hS:
      length=hS.index(line[0])
     else:
      length= -1
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     mj=dT(line[1:],alphabet_mode)
     if mj is None:
      ok=False;mj=b""
     parts.append(mj[:length])
   jo=b"".join(parts)
   if container_mode=="length_excluded":
    jo=jo[:data_bytes]
  if jo!=payload:
   ok=False
  fork=jo
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gF=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gF-wlit*(t+1)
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
 elements=[];element_bases=[];mv=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mv+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mv))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kR/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kR\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pH=((0,n,"xxe",data_mode,n,8*len(kS),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kT,member_name,int(perm),alphabet_mode,chunk_size,
  data_bytes,nz,len(kS),encoded_chars,oX,byte_pad
  ,len(text),nz,nz,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(kS),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(kT.encode()),tuple(qj),tuple(b"end"))
 fields=(("header",len(kS)),("data_bytes",data_bytes),("chunks",
  nz),("encoded_chars",encoded_chars),("length_chars",nz)
  ,("text_bytes",len(text)))
 return{"total":total,"header":kR,"preamble":kR,
  "payload":jp,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":pH,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oX,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kR,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oX,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oX,"archive_pad_bytes":oX,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nz,encoded_chars,oX,
  zero_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode())
  ),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(kS),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kS),"main_block":len
  (kS),"file_block":len(kS),"crc32":0,
  "archive_block_bytes":len(kS)+len(zero_line)+len(end_line),
  "dir_offset":len(kS),"dir_length":nz,"offsets":(len(
  kS),),"header_bytes":kS,"xxe_text":text,"xxe_data":
  payload,"xxe_encoded":tp,"xxe_alphabet":hS}
def it(payload,line_size,kB,container_mode):
 q7={0,10,13,61}
 if kB=="tab":
  q7=q7|{9}
 emitted=bytearray();qb=0;tt=0;line_start_escapes=0
 for byte in payload:
  c=(byte+42)%256;qV=len(emitted)%line_size==0
  nd=(qV and c in(32,46)and kB!="no_line_start")
  if container_mode=="escapes_excluded":
   emitted.append(c);qb+=1
  elif c in q7 or nd:
   emitted.append(61);emitted.append((c+64)%256);tt+=1
   if nd and c not in q7:
    line_start_escapes+=1
  else:
   emitted.append(c);qb+=1
 return(bytes(emitted),qb,tt,line_start_escapes)
def cQ(emitted,container_mode):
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
def qh(seq,line_size=128,pA="primary",line_mode="crlf",
 kB="primary",header_mode="primary",container_mode="primary",
 data_mode="wlit"):
 import binascii;seq=list(seq);n=len(seq);distinct=ih(set(seq))
 v=len(distinct);index={x:i for i,x in enumerate(distinct)}
 wlit=max(1,os(v))if v else 0
 if pA=="short":
  member_name="X.DAT"
 elif pA=="lower":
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
  p3=(data_bits+7)//8;data_bytes=dict_bytes+p3
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(p3*8-data_bits)).to_bytes(p3,"big")if p3 else b""
  else:
   sym=bytes(p3)
  payload=dictionary+sym;byte_pad=p3*8-data_bits
 else:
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
  kT=(f"=ybegin part=1 total=1 "f"line={line_size} size={
   data_bytes} "f"name={member_name}")
 else:
  kT=(f"=ybegin line={line_size} "f"size={data_bytes} "f"name={
   member_name}")
 kM=(f"=yend size={data_bytes} "f"crc32={crc32:08x}")
 if header_mode=="pcrc32":
  kM+=f" pcrc32={crc32:08x}"
 kS=kT.encode()+eol;kL=kM.encode()+eol
 emitted,qb,tt,line_start_escapes=it(payload,
  line_size,kB,container_mode)
 lines=[emitted[i:i+line_size]for i in range(0,len(emitted),line_size)]
 pC=len(lines)
 r1=container_mode in("no_header_footer","header_footer_excluded")
 mT=b""if r1 else kS
 mU=b""if r1 else kL;body=b"".join(line+eol for line in lines)
 text=mT+body+mU
 split={"header":0 if r1 else 8*len(kT),"header_crlf":0 if
  r1 else 8*len(eol),"unescaped_bytes":8*qb,
  "escape_introducers":8*(tt-line_start_escapes),"escaped_bytes":8*(
  tt-line_start_escapes),"line_start_escapes":16*line_start_escapes,
  "encoded_line_crlfs":8*len(eol)*pC,"footer":0 if r1 else 8
  *len(kM),"footer_crlf":0 if r1 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jp=data_bits;kR=total-jp;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not r1:
   if not raw.startswith(kS):
    ok=False
   if f"size={data_bytes}"not in kT:
    ok=False
   raw=raw[len(kS):]
   if not raw.endswith(kL):
    ok=False
   if f"crc32={crc32:08x}"not in kM:
    ok=False
   raw=raw[:len(raw)-len(kL)]if kL else raw
  if container_mode=="escapes_excluded":
   parts=[];pos=0;pP=len(emitted)
   while pP>0:
    take=min(line_size,pP);parts.append(raw[pos:pos+take]);pos+=take
    if raw[pos:pos+len(eol)]!=eol:
     ok=False
    pos+=len(eol);pP-=take
   if pos!=len(raw):
    ok=False
   iY=b"".join(parts)
  elif not eol:
   iY=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pC:
    ok=False
   iY=b"".join(rows)
  if iY!=emitted:
   ok=False
  jo=cQ(iY,container_mode)
  if jo is None:
   ok=False;jo=b""
  if jo!=payload:
   ok=False
  if binascii.crc32(jo)&0xFFFFFFFF!=crc32:
   ok=False
  fork=jo
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gF=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gF-wlit*(t+1)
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
 elements=[];element_bases=[];mv=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mv+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mv))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kR/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kR\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pH=((0,n,"yenc",data_mode,n,8*len(kS),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kT,member_name,line_size,kB,line_size,
  data_bytes,pC,len(kS),len(emitted),tt,byte_pad,len
  (text),qb,pC,len(emitted),len(kL),len(
  kL),len(text),line_size,data_mode,len(kS),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"=ybegin"),tuple(str(
  line_size).encode()),tuple(kT.encode()),tuple(kM.
  encode()),tuple(b"=yend"))
 fields=(("header",len(kS)),("data_bytes",data_bytes),("lines",
  pC),("emitted_bytes",len(emitted)),("escape_count",tt),(
  "text_bytes",len(text)))
 return{"total":total,"header":kR,"preamble":kR,
  "payload":jp,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pH,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*tt,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,
  "archive_blocks":2,"fixed":kR,"covering_counts":Counter(seq),
  "covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+tt,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+tt,"archive_pad_bytes":tt,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pC,len(emitted),tt,
  line_start_escapes),"trailer_hex":(tuple(kL),tuple(member_name
  .encode())),"magic":("=ybegin",),"namesize":len(member_name),"mode":
  line_size,"header_name_padded":len(kS),"trailer_padded":0,
  "member_name":member_name,"end_magic":(0,len(member_name),0),"fields":
  fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":
  total if ok else 0,"trailing":0,"header_block":len(kS),
  "main_block":len(kS),"file_block":len(kS),"crc32":
  crc32,"archive_block_bytes":len(kS)+len(kL),
  "dir_offset":len(kS),"dir_length":pC,"offsets":(len(
  kS),),"header_bytes":kS,"yenc_text":text,"yenc_data":
  payload,"yenc_emitted":emitted,"yenc_crc32":crc32}
qw=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789+/")
qx=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789-_")
def f1(payload,alphabet_mode,jn,container_mode):
 alphabet=qx if alphabet_mode=="urlsafe"else qw;chars=[]
 for i in range(0,len(payload),3):
  group=payload[i:i+3];value=int.from_bytes(group.ljust(3,b"\x00"),"big")
  take=len(group)+1
  for shift in(18,12,6,0)[:take]:
   chars.append(alphabet[(value>>shift)&63])
 mw=len(chars);nE=(-mw)%4
 if jn=="none"or container_mode=="padding_excluded":
  pE=0
 else:
  pE=nE
 tp=("".join(chars)+"="*pE).encode()
 return tp,mw,pE
def b9(tp,alphabet_mode):
 alphabet=qx if alphabet_mode=="urlsafe"else qw
 try:
  text=tp.decode("ascii")
 except Exception:
  return None
 sF=text.rstrip("=");pE=len(text)-len(sF)
 if pE>2 or"="in sF:
  return None
 if pE and len(text)%4:
  return None
 if len(sF)%4==1:
  return None
 if any(c not in alphabet for c in sF):
  return None
 padded=sF+"="*((-len(sF))%4);out=bytearray()
 for i in range(0,len(padded),4):
  group=padded[i:i+4];value=0
  for c in group:
   value=(value<<6)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(3,"big");take=3-group.count("=");out+=raw[:take]
 return bytes(out)
def kc(seq,line_size=64,alphabet_mode="primary",jn=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ih(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,os(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  p3=(data_bits+7)//8;data_bytes=dict_bytes+p3
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(p3*8-data_bits)).to_bytes(p3,"big")if p3 else b""
  else:
   sym=bytes(p3)
  payload=dictionary+sym;byte_pad=p3*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kT=(f"-----begin {member_name}-----")
  kM=(f"-----end {member_name}-----")
 else:
  kT=(f"-----BEGIN {member_name}-----")
  kM=(f"-----END {member_name}-----")
 kS=kT.encode()+eol;kL=kM.encode()+eol
 tp,mw,pE=f1(payload,alphabet_mode,
  jn,container_mode)
 if line_size:
  lines=[tp[i:i+line_size]for i in range(0,len(tp),line_size)]
 else:
  lines=[tp]if tp else[]
 pC=len(lines)
 r1=container_mode in("no_header_footer","header_footer_excluded")
 mT=b""if r1 else kS
 mU=b""if r1 else kL;body=b"".join(line+eol for line in lines)
 text=mT+body+mU
 split={"header":0 if r1 else 8*len(kT),"header_crlf":0 if
  r1 else 8*len(eol),"encoded_data_chars":8*mw,
  "padding_chars":8*pE,"encoded_line_crlfs":8*len(eol)*pC,
  "footer":0 if r1 else 8*len(kM),"footer_crlf":0 if
  r1 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jp=data_bits;kR=total-jp;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not r1:
   if not raw.startswith(kS):
    ok=False
   raw=raw[len(kS):]
   if not raw.endswith(kL):
    ok=False
   raw=raw[:len(raw)-len(kL)]if kL else raw
  if not eol:
   iZ=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pC:
    ok=False
   iZ=b"".join(rows)
  if iZ!=tp:
   ok=False
  jo=b9(iZ,alphabet_mode)
  if jo is None:
   ok=False;jo=b""
  if jo!=payload:
   ok=False
  if len(jo)!=data_bytes:
   ok=False
  fork=jo
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gF=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gF-wlit*(t+1)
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
 elements=[];element_bases=[];mv=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mv+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mv))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kR/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kR\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pH=((0,n,"base64",data_mode,n,8*len(kS),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kT,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pC,len(kS),len(tp),pE,byte_pad,
  len(text),mw,pC,len(tp),len(kL),len(
  kL),len(text),line_size,data_mode,len(kS),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kT.encode()),tuple(kM.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kS)),("data_bytes",data_bytes),("lines",
  pC),("encoded_chars",len(tp)),("padding_count",pE),(
  "text_bytes",len(text)))
 return{"total":total,"header":kR,"preamble":kR,
  "payload":jp,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pH,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pE,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kR,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pE,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pE,"archive_pad_bytes":pE,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pC,len(tp),pE,mw)
  ,"trailer_hex":(tuple(kL),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kS),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kS),"main_block":len
  (kS),"file_block":len(kS),"archive_block_bytes":len(
  kS)+len(kL),"dir_offset":len(kS),
  "dir_length":pC,"offsets":(len(kS),),"header_bytes":
  kS,"base64_text":text,"base64_data":payload,"base64_encoded":
  tp}
qu=("ABCDEFGHIJKLMNOPQRSTUVWXYZ234567")
qr=("0123456789ABCDEFGHIJKLMNOPQRSTUV")
n7={0:0,1:2,2:4,3:5,4:7,5:8}
qt={0:0,2:6,4:4,5:3,7:1}
def fX(payload,alphabet_mode,jn,container_mode):
 alphabet=qr if alphabet_mode=="hex"else qu;chars=[]
 for i in range(0,len(payload),5):
  group=payload[i:i+5];value=int.from_bytes(group.ljust(5,b"\x00"),"big")
  take=n7[len(group)]
  for shift in(35,30,25,20,15,10,5,0)[:take]:
   chars.append(alphabet[(value>>shift)&31])
 mw=len(chars);nE=(-mw)%8
 if jn=="none"or container_mode=="padding_excluded":
  pE=0
 else:
  pE=nE
 tp=("".join(chars)+"="*pE).encode()
 return tp,mw,pE
def b5(tp,alphabet_mode):
 alphabet=qr if alphabet_mode=="hex"else qu
 try:
  text=tp.decode("ascii").upper()
 except Exception:
  return None
 sF=text.rstrip("=");pE=len(text)-len(sF)
 if"="in sF:
  return None
 rem=len(sF)%8
 if rem not in qt:
  return None
 if pE and(len(text)%8 or pE!=qt[rem]):
  return None
 if any(c not in alphabet for c in sF):
  return None
 padded=sF+"="*((-len(sF))%8);out=bytearray()
 for i in range(0,len(padded),8):
  group=padded[i:i+8];value=0
  for c in group:
   value=(value<<5)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(5,"big");take=(8-group.count("="))*5//8;out+=raw[:take]
 return bytes(out)
def j8(seq,line_size=64,alphabet_mode="primary",jn=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ih(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,os(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  p3=(data_bits+7)//8;data_bytes=dict_bytes+p3
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(p3*8-data_bits)).to_bytes(p3,"big")if p3 else b""
  else:
   sym=bytes(p3)
  payload=dictionary+sym;byte_pad=p3*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kT=(f"-----begin {member_name}-----")
  kM=(f"-----end {member_name}-----")
 else:
  kT=(f"-----BEGIN {member_name}-----")
  kM=(f"-----END {member_name}-----")
 kS=kT.encode()+eol;kL=kM.encode()+eol
 tp,mw,pE=fX(payload,alphabet_mode,
  jn,container_mode)
 if label_mode=="lower_encoded":
  tp=tp.lower()
 if line_size:
  lines=[tp[i:i+line_size]for i in range(0,len(tp),line_size)]
 else:
  lines=[tp]if tp else[]
 pC=len(lines)
 r1=container_mode in("no_header_footer","header_footer_excluded")
 mT=b""if r1 else kS
 mU=b""if r1 else kL;body=b"".join(line+eol for line in lines)
 text=mT+body+mU
 split={"header":0 if r1 else 8*len(kT),"header_crlf":0 if
  r1 else 8*len(eol),"encoded_data_chars":8*mw,
  "padding_chars":8*pE,"encoded_line_crlfs":8*len(eol)*pC,
  "footer":0 if r1 else 8*len(kM),"footer_crlf":0 if
  r1 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jp=data_bits;kR=total-jp;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not r1:
   if not raw.startswith(kS):
    ok=False
   raw=raw[len(kS):]
   if not raw.endswith(kL):
    ok=False
   raw=raw[:len(raw)-len(kL)]if kL else raw
  if not eol:
   iZ=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pC:
    ok=False
   iZ=b"".join(rows)
  if iZ!=tp:
   ok=False
  jo=b5(iZ,alphabet_mode)
  if jo is None:
   ok=False;jo=b""
  if jo!=payload:
   ok=False
  if len(jo)!=data_bytes:
   ok=False
  fork=jo
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gF=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gF-wlit*(t+1)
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
 elements=[];element_bases=[];mv=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mv+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mv))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kR/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kR\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pH=((0,n,"base32",data_mode,n,8*len(kS),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kT,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pC,len(kS),len(tp),pE,byte_pad,
  len(text),mw,pC,len(tp),len(kL),len(
  kL),len(text),line_size,data_mode,len(kS),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kT.encode()),tuple(kM.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kS)),("data_bytes",data_bytes),("lines",
  pC),("encoded_chars",len(tp)),("padding_count",pE),(
  "text_bytes",len(text)))
 return{"total":total,"header":kR,"preamble":kR,
  "payload":jp,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pH,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pE,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kR,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pE,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pE,"archive_pad_bytes":pE,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pC,len(tp),pE,mw)
  ,"trailer_hex":(tuple(kL),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kS),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kS),"main_block":len
  (kS),"file_block":len(kS),"archive_block_bytes":len(
  kS)+len(kL),"dir_offset":len(kS),
  "dir_length":pC,"offsets":(len(kS),),"header_bytes":
  kS,"base32_text":text,"base32_data":payload,"base32_encoded":
  tp}
_B16="0123456789ABCDEF"
lE="0123456789abcdef"
def fW(payload,alphabet_mode,jn,container_mode):
 pairs=[_B16[b>>4]+_B16[b&15]for b in payload]
 if alphabet_mode=="lower":
  tp="".join(p.lower()for p in pairs)
 elif alphabet_mode=="space":
  tp=" ".join(pairs)
 elif alphabet_mode=="colon":
  tp=":".join(pairs)
 elif alphabet_mode=="0x":
  tp="".join("0x"+p for p in pairs)
 else:
  tp="".join(pairs)
 raw=tp.encode()
 return raw,len(raw),0
def b4(tp,alphabet_mode):
 try:
  text=tp.decode("ascii")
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
 alphabet=lE if alphabet_mode=="lower"else _B16
 if len(text)%2:
  return None
 if any(c not in alphabet for c in text):
  return None
 return bytes(int(text[i:i+2],16)for i in range(0,len(text),2))
def j7(seq,line_size=64,alphabet_mode="primary",jn=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ih(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,os(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  p3=(data_bits+7)//8;data_bytes=dict_bytes+p3
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(p3*8-data_bits)).to_bytes(p3,"big")if p3 else b""
  else:
   sym=bytes(p3)
  payload=dictionary+sym;byte_pad=p3*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kT=(f"-----begin {member_name}-----")
  kM=(f"-----end {member_name}-----")
 else:
  kT=(f"-----BEGIN {member_name}-----")
  kM=(f"-----END {member_name}-----")
 kS=kT.encode()+eol;kL=kM.encode()+eol
 tp,mw,pE=fW(payload,alphabet_mode,
  jn,container_mode)
 if line_size:
  lines=[tp[i:i+line_size]for i in range(0,len(tp),line_size)]
 else:
  lines=[tp]if tp else[]
 pC=len(lines)
 r1=container_mode in("no_header_footer","header_footer_excluded")
 mT=b""if r1 else kS
 mU=b""if r1 else kL;body=b"".join(line+eol for line in lines)
 text=mT+body+mU
 split={"header":0 if r1 else 8*len(kT),"header_crlf":0 if
  r1 else 8*len(eol),"encoded_data_chars":8*mw,
  "padding_chars":8*pE,"encoded_line_crlfs":8*len(eol)*pC,
  "footer":0 if r1 else 8*len(kM),"footer_crlf":0 if
  r1 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jp=data_bits;kR=total-jp;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not r1:
   if not raw.startswith(kS):
    ok=False
   raw=raw[len(kS):]
   if not raw.endswith(kL):
    ok=False
   raw=raw[:len(raw)-len(kL)]if kL else raw
  if not eol:
   iZ=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pC:
    ok=False
   iZ=b"".join(rows)
  if iZ!=tp:
   ok=False
  jo=b4(iZ,alphabet_mode)
  if jo is None:
   ok=False;jo=b""
  if jo!=payload:
   ok=False
  if len(jo)!=data_bytes:
   ok=False
  fork=jo
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gF=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gF-wlit*(t+1)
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
 elements=[];element_bases=[];mv=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mv+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mv))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kR/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kR\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pH=((0,n,"base16",data_mode,n,8*len(kS),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kT,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pC,len(kS),len(tp),pE,byte_pad,
  len(text),mw,pC,len(tp),len(kL),len(
  kL),len(text),line_size,data_mode,len(kS),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kT.encode()),tuple(kM.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kS)),("data_bytes",data_bytes),("lines",
  pC),("encoded_chars",len(tp)),("padding_count",pE),(
  "text_bytes",len(text)))
 return{"total":total,"header":kR,"preamble":kR,
  "payload":jp,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pH,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pE,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kR,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pE,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pE,"archive_pad_bytes":pE,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pC,len(tp),pE,mw)
  ,"trailer_hex":(tuple(kL),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kS),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kS),"main_block":len
  (kS),"file_block":len(kS),"archive_block_bytes":len(
  kS)+len(kL),"dir_offset":len(kS),
  "dir_length":pC,"offsets":(len(kS),),"header_bytes":
  kS,"base16_text":text,"base16_data":payload,"base16_encoded":
  tp}
def f3(payload,alphabet_mode):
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
def f2(payload,alphabet_mode,jn,container_mode):
 groups=f3(payload,alphabet_mode)
 if alphabet_mode=="space":
  tp=b" ".join(groups)
 else:
  tp=b"".join(groups)
 return tp,len(tp),0
def ca(tp,alphabet_mode):
 try:
  text=tp.decode("ascii")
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
   if f3(raw,"primary")[0].decode()!=group:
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
def kd(seq,line_size=64,alphabet_mode="primary",jn=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ih(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,os(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  p3=(data_bits+7)//8;data_bytes=dict_bytes+p3
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(p3*8-data_bits)).to_bytes(p3,"big")if p3 else b""
  else:
   sym=bytes(p3)
  payload=dictionary+sym;byte_pad=p3*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kT=(f"-----begin {member_name}-----")
  kM=(f"-----end {member_name}-----")
 else:
  kT=(f"-----BEGIN {member_name}-----")
  kM=(f"-----END {member_name}-----")
 if alphabet_mode=="adobe":
  kT="<~";kM="~>"
 kS=kT.encode()+eol;kL=kM.encode()+eol
 tp,mw,pE=f2(payload,alphabet_mode,
  jn,container_mode)
 if line_size:
  lines=[tp[i:i+line_size]for i in range(0,len(tp),line_size)]
 else:
  lines=[tp]if tp else[]
 pC=len(lines)
 r1=container_mode in("no_header_footer","header_footer_excluded")
 mT=b""if r1 else kS
 mU=b""if r1 else kL;body=b"".join(line+eol for line in lines)
 text=mT+body+mU
 split={"header":0 if r1 else 8*len(kT),"header_crlf":0 if
  r1 else 8*len(eol),"encoded_data_chars":8*mw,
  "padding_chars":8*pE,"encoded_line_crlfs":8*len(eol)*pC,
  "footer":0 if r1 else 8*len(kM),"footer_crlf":0 if
  r1 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jp=data_bits;kR=total-jp;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not r1:
   if not raw.startswith(kS):
    ok=False
   raw=raw[len(kS):]
   if not raw.endswith(kL):
    ok=False
   raw=raw[:len(raw)-len(kL)]if kL else raw
  if not eol:
   iZ=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pC:
    ok=False
   iZ=b"".join(rows)
  if iZ!=tp:
   ok=False
  jo=ca(iZ,alphabet_mode)
  if jo is None:
   ok=False;jo=b""
  if jo!=payload:
   ok=False
  if len(jo)!=data_bytes:
   ok=False
  fork=jo
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gF=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gF-wlit*(t+1)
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
 elements=[];element_bases=[];mv=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mv+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mv))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kR/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kR\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pH=((0,n,"base85",data_mode,n,8*len(kS),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kT,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pC,len(kS),len(tp),pE,byte_pad,
  len(text),mw,pC,len(tp),len(kL),len(
  kL),len(text),line_size,data_mode,len(kS),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kT.encode()),tuple(kM.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kS)),("data_bytes",data_bytes),("lines",
  pC),("encoded_chars",len(tp)),("padding_count",pE),(
  "text_bytes",len(text)))
 return{"total":total,"header":kR,"preamble":kR,
  "payload":jp,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pH,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pE,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kR,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pE,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pE,"archive_pad_bytes":pE,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pC,len(tp),pE,mw)
  ,"trailer_hex":(tuple(kL),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kS),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kS),"main_block":len
  (kS),"file_block":len(kS),"archive_block_bytes":len(
  kS)+len(kL),"dir_offset":len(kS),
  "dir_length":pC,"offsets":(len(kS),),"header_bytes":
  kS,"base85_text":text,"base85_data":payload,"base85_encoded":
  tp}
qv=("123456789ABCDEFGHJKLMNPQRSTUVWXYZ""abcdefghijkmnopqrstuvwxyz")
jK=("123456789abcdefghijkmnopqrstuvwxyz"
 "ABCDEFGHJKLMNPQRSTUVWXYZ")
jL=("rpshnaf39wBUDNEGHJKLM4PQRST7VWXYZ2bcde"
 "Cg65jkm8oFqi1tuvAxyz")
def eo(alphabet_mode):
 if alphabet_mode=="flickr":
  return jK
 if alphabet_mode=="ripple":
  return jL
 return qv
def fZ(payload,alphabet_mode,jn,container_mode):
 alpha=eo(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,58);digits.append(alpha[rem])
 lu="".join(reversed(digits));tp=alpha[0]*zeros+lu
 if alphabet_mode=="space":
  groups=[tp[i:i+8]for i in range(0,len(tp),8)];tp=" ".join(groups)
 raw=tp.encode()
 return raw,len(raw)-zeros,zeros
def b7(tp,alphabet_mode):
 try:
  text=tp.decode("ascii")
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
 alpha=eo(alphabet_mode)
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
def ka(seq,line_size=64,alphabet_mode="primary",jn=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ih(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,os(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  p3=(data_bits+7)//8;data_bytes=dict_bytes+p3
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(p3*8-data_bits)).to_bytes(p3,"big")if p3 else b""
  else:
   sym=bytes(p3)
  payload=dictionary+sym;byte_pad=p3*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kT=(f"-----begin {member_name}-----")
  kM=(f"-----end {member_name}-----")
 else:
  kT=(f"-----BEGIN {member_name}-----")
  kM=(f"-----END {member_name}-----")
 kS=kT.encode()+eol;kL=kM.encode()+eol
 tp,mw,pE=fZ(payload,alphabet_mode,
  jn,container_mode)
 if line_size:
  lines=[tp[i:i+line_size]for i in range(0,len(tp),line_size)]
 else:
  lines=[tp]if tp else[]
 pC=len(lines)
 r1=container_mode in("no_header_footer","header_footer_excluded")
 mT=b""if r1 else kS
 mU=b""if r1 else kL;body=b"".join(line+eol for line in lines)
 text=mT+body+mU
 split={"header":0 if r1 else 8*len(kT),"header_crlf":0 if
  r1 else 8*len(eol),"encoded_data_chars":8*mw,
  "padding_chars":8*pE,"encoded_line_crlfs":8*len(eol)*pC,
  "footer":0 if r1 else 8*len(kM),"footer_crlf":0 if
  r1 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jp=data_bits;kR=total-jp;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not r1:
   if not raw.startswith(kS):
    ok=False
   raw=raw[len(kS):]
   if not raw.endswith(kL):
    ok=False
   raw=raw[:len(raw)-len(kL)]if kL else raw
  if not eol:
   iZ=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pC:
    ok=False
   iZ=b"".join(rows)
  if iZ!=tp:
   ok=False
  jo=b7(iZ,alphabet_mode)
  if jo is None:
   ok=False;jo=b""
  if jo!=payload:
   ok=False
  if len(jo)!=data_bytes:
   ok=False
  fork=jo
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gF=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gF-wlit*(t+1)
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
 elements=[];element_bases=[];mv=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mv+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mv))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kR/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kR\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pH=((0,n,"base58",data_mode,n,8*len(kS),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kT,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pC,len(kS),len(tp),pE,byte_pad,
  len(text),mw,pC,len(tp),len(kL),len(
  kL),len(text),line_size,data_mode,len(kS),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kT.encode()),tuple(kM.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kS)),("data_bytes",data_bytes),("lines",
  pC),("encoded_chars",len(tp)),("padding_count",pE),(
  "text_bytes",len(text)))
 return{"total":total,"header":kR,"preamble":kR,
  "payload":jp,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pH,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pE,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kR,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pE,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pE,"archive_pad_bytes":pE,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pC,len(tp),pE,mw)
  ,"trailer_hex":(tuple(kL),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kS),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kS),"main_block":len
  (kS),"file_block":len(kS),"archive_block_bytes":len(
  kS)+len(kL),"dir_offset":len(kS),
  "dir_length":pC,"offsets":(len(kS),),"header_bytes":
  kS,"base58_text":text,"base58_data":payload,"base58_encoded":
  tp}
hU=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz")
lH=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789")
lG=("abcdefghijklmnopqrstuvwxyz"
 "ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789")
def ep(alphabet_mode):
 if alphabet_mode=="upper":
  return lH
 if alphabet_mode=="lower":
  return lG
 return hU
def f0(payload,alphabet_mode,jn,container_mode):
 alpha=ep(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,62);digits.append(alpha[rem])
 lu="".join(reversed(digits));tp=alpha[0]*zeros+lu
 if alphabet_mode=="space":
  groups=[tp[i:i+8]for i in range(0,len(tp),8)];tp=" ".join(groups)
 raw=tp.encode()
 return raw,len(raw)-zeros,zeros
def b8(tp,alphabet_mode):
 try:
  text=tp.decode("ascii")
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
 alpha=ep(alphabet_mode)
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
def kb(seq,line_size=64,alphabet_mode="primary",jn=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ih(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,os(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  p3=(data_bits+7)//8;data_bytes=dict_bytes+p3
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(p3*8-data_bits)).to_bytes(p3,"big")if p3 else b""
  else:
   sym=bytes(p3)
  payload=dictionary+sym;byte_pad=p3*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kT=(f"-----begin {member_name}-----")
  kM=(f"-----end {member_name}-----")
 else:
  kT=(f"-----BEGIN {member_name}-----")
  kM=(f"-----END {member_name}-----")
 kS=kT.encode()+eol;kL=kM.encode()+eol
 tp,mw,pE=f0(payload,alphabet_mode,
  jn,container_mode)
 if line_size:
  lines=[tp[i:i+line_size]for i in range(0,len(tp),line_size)]
 else:
  lines=[tp]if tp else[]
 pC=len(lines)
 r1=container_mode in("no_header_footer","header_footer_excluded")
 mT=b""if r1 else kS
 mU=b""if r1 else kL;body=b"".join(line+eol for line in lines)
 text=mT+body+mU
 split={"header":0 if r1 else 8*len(kT),"header_crlf":0 if
  r1 else 8*len(eol),"encoded_data_chars":8*mw,
  "padding_chars":8*pE,"encoded_line_crlfs":8*len(eol)*pC,
  "footer":0 if r1 else 8*len(kM),"footer_crlf":0 if
  r1 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jp=data_bits;kR=total-jp;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not r1:
   if not raw.startswith(kS):
    ok=False
   raw=raw[len(kS):]
   if not raw.endswith(kL):
    ok=False
   raw=raw[:len(raw)-len(kL)]if kL else raw
  if not eol:
   iZ=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pC:
    ok=False
   iZ=b"".join(rows)
  if iZ!=tp:
   ok=False
  jo=b8(iZ,alphabet_mode)
  if jo is None:
   ok=False;jo=b""
  if jo!=payload:
   ok=False
  if len(jo)!=data_bytes:
   ok=False
  fork=jo
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gF=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gF-wlit*(t+1)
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
 elements=[];element_bases=[];mv=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mv+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mv))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kR/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kR\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pH=((0,n,"base62",data_mode,n,8*len(kS),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kT,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pC,len(kS),len(tp),pE,byte_pad,
  len(text),mw,pC,len(tp),len(kL),len(
  kL),len(text),line_size,data_mode,len(kS),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kT.encode()),tuple(kM.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kS)),("data_bytes",data_bytes),("lines",
  pC),("encoded_chars",len(tp)),("padding_count",pE),(
  "text_bytes",len(text)))
 return{"total":total,"header":kR,"preamble":kR,
  "payload":jp,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pH,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pE,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kR,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pE,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pE,"archive_pad_bytes":pE,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pC,len(tp),pE,mw)
  ,"trailer_hex":(tuple(kL),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kS),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kS),"main_block":len
  (kS),"file_block":len(kS),"archive_block_bytes":len(
  kS)+len(kL),"dir_offset":len(kS),
  "dir_length":pC,"offsets":(len(kS),),"header_bytes":
  kS,"base62_text":text,"base62_data":payload,"base62_encoded":
  tp}
lF=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"" $%*+-./:")
def fY(payload,alphabet_mode,jn,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 chars=[];i=0
 while i+1<len(data):
  value=data[i]*256+data[i+1];digits=[value%45,(value//45)%45,value//2025]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(lF[d]for d in digits);i+=2
 mV=len(chars);jy=0
 if i<len(data):
  digits=[data[i]%45,data[i]//45]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(lF[d]for d in digits);jy=2
 tp="".join(chars)
 if alphabet_mode=="space":
  groups=[tp[j:j+8]for j in range(0,len(tp),8)];tp=" ".join(groups)
  if groups:
   mV+=len(groups)-1
 raw=tp.encode()
 return raw,mV,jy
def b6(tp,alphabet_mode):
 try:
  text=tp.decode("ascii")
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
 if any(c not in lF for c in text):
  return None
 if len(text)%3==1:
  return None
 idx=[lF.index(c)for c in text];raw=bytearray()
 rt=len(idx)-(2 if len(idx)%3==2 else 0)
 for j in range(0,rt,3):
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
def j9(seq,line_size=64,alphabet_mode="primary",jn=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ih(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,os(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  p3=(data_bits+7)//8;data_bytes=dict_bytes+p3
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(p3*8-data_bits)).to_bytes(p3,"big")if p3 else b""
  else:
   sym=bytes(p3)
  payload=dictionary+sym;byte_pad=p3*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kT=(f"-----begin {member_name}-----")
  kM=(f"-----end {member_name}-----")
 else:
  kT=(f"-----BEGIN {member_name}-----")
  kM=(f"-----END {member_name}-----")
 kS=kT.encode()+eol;kL=kM.encode()+eol
 tp,mw,pE=fY(payload,alphabet_mode,
  jn,container_mode)
 if line_size:
  lines=[tp[i:i+line_size]for i in range(0,len(tp),line_size)]
 else:
  lines=[tp]if tp else[]
 pC=len(lines)
 r1=container_mode in("no_header_footer","header_footer_excluded")
 mT=b""if r1 else kS
 mU=b""if r1 else kL;body=b"".join(line+eol for line in lines)
 text=mT+body+mU
 split={"header":0 if r1 else 8*len(kT),"header_crlf":0 if
  r1 else 8*len(eol),"full_pair_chars":8*mw,
  "final_single_byte_chars":8*pE,"encoded_line_crlfs":8*len(eol)*
  pC,"footer":0 if r1 else 8*len(kM),"footer_crlf":
  0 if r1 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jp=data_bits;kR=total-jp;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not r1:
   if not raw.startswith(kS):
    ok=False
   raw=raw[len(kS):]
   if not raw.endswith(kL):
    ok=False
   raw=raw[:len(raw)-len(kL)]if kL else raw
  if not eol:
   iZ=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pC:
    ok=False
   iZ=b"".join(rows)
  if iZ!=tp:
   ok=False
  jo=b6(iZ,alphabet_mode)
  if jo is None:
   ok=False;jo=b""
  if jo!=payload:
   ok=False
  if len(jo)!=data_bytes:
   ok=False
  fork=jo
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gF=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gF-wlit*(t+1)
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
 elements=[];element_bases=[];mv=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mv+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mv))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kR/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kR\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pH=((0,n,"base45",data_mode,n,8*len(kS),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kT,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pC,len(kS),len(tp),pE,byte_pad,
  len(text),mw,pC,tp.count(b" "),len(kL),len
  (kL),len(text),line_size,data_mode,len(kS),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kT.encode()),tuple(kM.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kS)),("data_bytes",data_bytes),("lines",
  pC),("encoded_chars",len(tp)),("final_single_byte_chars",
  pE),("space_chars",tp.count(b" ")),("text_bytes",len(text))
  )
 return{"total":total,"header":kR,"preamble":kR,
  "payload":jp,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pH,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pE,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kR,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pE,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pE,"archive_pad_bytes":pE,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pC,len(tp),pE,mw)
  ,"trailer_hex":(tuple(kL),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kS),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kS),"main_block":len
  (kS),"file_block":len(kS),"archive_block_bytes":len(
  kS)+len(kL),"dir_offset":len(kS),
  "dir_length":pC,"offsets":(len(kS),),"header_bytes":
  kS,"base45_text":text,"space_chars":tp.count(b" "),
  "base45_data":payload,"base45_encoded":tp}
lL=("0123456789abcdefghijklmnopqrstu"
 "vwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ"".-:+=^!/*?&<>()[]{}@%$#")
def j1(payload,alphabet_mode,jn,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 pE=(-len(data))%4;padded=data+bytes(pE);chars=[]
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
  chars.extend(lL[d]for d in digits)
 tp="".join(chars)
 if alphabet_mode=="space":
  groups=[tp[j:j+8]for j in range(0,len(tp),8)];tp=" ".join(groups)
 raw=tp.encode()
 return raw,len(raw),pE
def da(tp,alphabet_mode):
 try:
  text=tp.decode("ascii")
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
 if any(c not in lL for c in text):
  return None
 if len(text)%5!=0:
  return None
 idx=[lL.index(c)for c in text];raw=bytearray()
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
def sU(seq,line_size=64,alphabet_mode="primary",jn=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ih(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,os(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  p3=(data_bits+7)//8;data_bytes=dict_bytes+p3
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(p3*8-data_bits)).to_bytes(p3,"big")if p3 else b""
  else:
   sym=bytes(p3)
  payload=dictionary+sym;byte_pad=p3*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kT=(f"-----begin {member_name}-----")
  kM=(f"-----end {member_name}-----")
 else:
  kT=(f"-----BEGIN {member_name}-----")
  kM=(f"-----END {member_name}-----")
 kS=kT.encode()+eol;kL=kM.encode()+eol
 tp,mw,pE=j1(payload,alphabet_mode,
  jn,container_mode)
 if line_size:
  lines=[tp[i:i+line_size]for i in range(0,len(tp),line_size)]
 else:
  lines=[tp]if tp else[]
 pC=len(lines)
 r1=container_mode in("no_header_footer","header_footer_excluded")
 mT=b""if r1 else kS
 mU=b""if r1 else kL;body=b"".join(line+eol for line in lines)
 text=mT+body+mU
 split={"header":0 if r1 else 8*len(kT),"header_crlf":0 if
  r1 else 8*len(eol),"encoded_chars":8*mw,
  "encoded_line_crlfs":8*len(eol)*pC,"footer":0 if r1 else 8
  *len(kM),"footer_crlf":0 if r1 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jp=data_bits;kR=total-jp;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not r1:
   if not raw.startswith(kS):
    ok=False
   raw=raw[len(kS):]
   if not raw.endswith(kL):
    ok=False
   raw=raw[:len(raw)-len(kL)]if kL else raw
  if not eol:
   iZ=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pC:
    ok=False
   iZ=b"".join(rows)
  if iZ!=tp:
   ok=False
  jo=da(iZ,alphabet_mode)
  if jo is None:
   ok=False;jo=b""
  mH=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jo)<mH:
   ok=False
  if any(jo[mH:]):
   ok=False
  jo=jo[:mH]
  if alphabet_mode=="check":
   if len(jo)<4:
    ok=False;jo=b""
   else:
    body,chk=(jo[:-4],jo[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jo=body
  if jo!=payload:
   ok=False
  if len(jo)!=data_bytes:
   ok=False
  fork=jo
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gF=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gF-wlit*(t+1)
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
 elements=[];element_bases=[];mv=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mv+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mv))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kR/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kR\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pH=((0,n,"z85",data_mode,n,8*len(kS),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kT,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pC,len(kS),len(tp),pE,byte_pad,
  len(text),mw,pC,tp.count(b" "),len(kL),len
  (kL),len(text),line_size,data_mode,len(kS),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kT.encode()),tuple(kM.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kS)),("data_bytes",data_bytes),("lines",
  pC),("encoded_chars",len(tp)),("zero_pad_bytes",pE),
  ("space_chars",tp.count(b" ")),("text_bytes",len(text)))
 return{"total":total,"header":kR,"preamble":kR,
  "payload":jp,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pH,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pE,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kR,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pE,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pE,"archive_pad_bytes":pE,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pC,len(tp),pE,mw)
  ,"trailer_hex":(tuple(kL),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kS),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kS),"main_block":len
  (kS),"file_block":len(kS),"archive_block_bytes":len(
  kS)+len(kL),"dir_offset":len(kS),
  "dir_length":pC,"offsets":(len(kS),),"header_bytes":
  kS,"z85_text":text,"space_chars":tp.count(b" "),
  "z85_data":payload,"z85_encoded":tp}
gL=("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789!#$%&()*+,./:;<=>?""@[]^_`{|}~\"")
def gO(mode):
 if mode=="rev_alpha":
  return gL[::-1]
 return gL
def dj(data,mode):
 alpha=gO(mode);b=0;n=0;c13=0;c14=0;pairs=0;chars=[]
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
def f4(payload,alphabet_mode,jn,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 tp,stats=dj(data,alphabet_mode)
 if alphabet_mode=="space":
  groups=[tp[j:j+8]for j in range(0,len(tp),8)];tp=" ".join(groups)
 raw=tp.encode()
 return raw,len(raw),stats
def cb(tp,alphabet_mode):
 try:
  text=tp.decode("ascii")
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
 alpha=gO(alphabet_mode)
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
 back=bytes(raw);again,_stats=dj(back,alphabet_mode)
 if again!=text:
  return None
 return back
def ke(seq,line_size=64,alphabet_mode="primary",jn=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ih(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,os(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  p3=(data_bits+7)//8;data_bytes=dict_bytes+p3
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(p3*8-data_bits)).to_bytes(p3,"big")if p3 else b""
  else:
   sym=bytes(p3)
  payload=dictionary+sym;byte_pad=p3*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kT=(f"-----begin {member_name}-----")
  kM=(f"-----end {member_name}-----")
 else:
  kT=(f"-----BEGIN {member_name}-----")
  kM=(f"-----END {member_name}-----")
 kS=kT.encode()+eol;kL=kM.encode()+eol
 tp,mw,stats=f4(payload,alphabet_mode,
  jn,container_mode)
 (s8,s9,pair_count,final_n,final_b,pE)=stats
 if line_size:
  lines=[tp[i:i+line_size]for i in range(0,len(tp),line_size)]
 else:
  lines=[tp]if tp else[]
 pC=len(lines)
 r1=container_mode in("no_header_footer","header_footer_excluded")
 mT=b""if r1 else kS
 mU=b""if r1 else kL;body=b"".join(line+eol for line in lines)
 text=mT+body+mU
 split={"header":0 if r1 else 8*len(kT),"header_crlf":0 if
  r1 else 8*len(eol),"encoded_chars":8*mw,
  "encoded_line_crlfs":8*len(eol)*pC,"footer":0 if r1 else 8
  *len(kM),"footer_crlf":0 if r1 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jp=data_bits;kR=total-jp;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not r1:
   if not raw.startswith(kS):
    ok=False
   raw=raw[len(kS):]
   if not raw.endswith(kL):
    ok=False
   raw=raw[:len(raw)-len(kL)]if kL else raw
  if not eol:
   iZ=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pC:
    ok=False
   iZ=b"".join(rows)
  if iZ!=tp:
   ok=False
  jo=cb(iZ,alphabet_mode)
  if jo is None:
   ok=False;jo=b""
  mH=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jo)!=mH:
   ok=False
  if alphabet_mode=="check":
   if len(jo)<4:
    ok=False;jo=b""
   else:
    body,chk=(jo[:-4],jo[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jo=body
  if jo!=payload:
   ok=False
  if len(jo)!=data_bytes:
   ok=False
  fork=jo
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gF=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gF-wlit*(t+1)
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
 elements=[];element_bases=[];mv=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mv+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mv))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kR/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kR\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pH=((0,n,"base91",data_mode,n,8*len(kS),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kT,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pC,len(kS),len(tp),pE,byte_pad,
  len(text),mw,pC,tp.count(b" "),len(kL),len
  (kL),len(text),line_size,data_mode,len(kS),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kT.encode()),tuple(kM.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kS)),("data_bytes",data_bytes),("lines",
  pC),("encoded_chars",len(tp)),("final_flush_chars",
  pE),("space_chars",tp.count(b" ")),("text_bytes",len(text))
  ,("chunk13_count",s8),("chunk14_count",s9),("pair_count",
  pair_count),("final_n",final_n),("final_b",final_b))
 return{"total":total,"header":kR,"preamble":kR,
  "payload":jp,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pH,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pE,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kR,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pE,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pE,"archive_pad_bytes":pE,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pC,len(tp),pE,mw)
  ,"trailer_hex":(tuple(kL),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kS),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kS),"main_block":len
  (kS),"file_block":len(kS),"archive_block_bytes":len(
  kS)+len(kL),"dir_offset":len(kS),
  "dir_length":pC,"offsets":(len(kS),),"header_bytes":
  kS,"base91_text":text,"space_chars":tp.count(b" "),
  "base91_data":payload,"base91_encoded":tp}
def jX(data,i,cur,limit,mode):
 b=data[i]
 if b in(32,9):
  if mode=="escape_ws"or i==len(data)-1:
   return 3
  nxt=jX(data,i+1,cur+1,limit,mode)
  return 3 if cur+1+nxt>limit else 1
 if(33<=b<=60 or 62<=b<=126)and not(mode=="escape_dot_dash"and b in(46,45
  )):
  return 1
 return 3
def od(data,i,cur,limit,mode):
 b=data[i];ln=jX(data,i,cur,limit,mode)
 if ln==1:
  kind="litws"if b in(32,9)else"literal"
  return bytes([b]),kind
 fmt="=%02x"if mode=="lower_hex"else"=%02X";kind="escws"if b in(32,9)else"escaped"
 return(fmt%b).encode(),kind
def gd(data,mode,line_size,eol):
 limit=line_size-1 if line_size else 10**9;lines=[];cur=bytearray()
 counts={"literal":0,"escaped":0,"litws":0,"escws":0}
 for i in range(len(data)):
  while True:
   tok,kind=od(data,i,len(cur),limit,mode)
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
def l0(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return gd(data,alphabet_mode,line_size,eol)
def fb(body,mode,line_size,eol,pb):
 if not body:
  return b""if not pb else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(pb):
   return None
  q4=[]
  for j,row in enumerate(rows):
   if line_size and len(row)>line_size:
    return None
   if j<len(rows)-1:
    if not row.endswith(b"="):
     return None
    td=row[:-1]
   else:
    td=row
   if td[-1:]in(b" ",b"\t"):
    return None
   q4.append(td)
 else:
  q4=[];pos=0
  for j,ln in enumerate(pb):
   td=body[pos:pos+ln]
   if len(td)!=ln:
    return None
   pos+=ln
   if j<len(pb)-1:
    if body[pos:pos+1]!=b"=":
     return None
    pos+=1
   if td[-1:]in(b" ",b"\t"):
    return None
   q4.append(td)
  if pos!=len(body):
   return None
 if[len(c)for c in q4]!=pb:
  return None
 text=b"".join(q4)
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
 back=bytes(out);again,_c,_s,_l=gd(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def t6(seq,line_size=76,alphabet_mode="primary",jn=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ih(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,os(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  p3=(data_bits+7)//8;data_bytes=dict_bytes+p3
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(p3*8-data_bits)).to_bytes(p3,"big")if p3 else b""
  else:
   sym=bytes(p3)
  payload=dictionary+sym;byte_pad=p3*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kT=(f"-----begin {member_name}-----")
  kM=(f"-----end {member_name}-----")
 else:
  kT=(f"-----BEGIN {member_name}-----")
  kM=(f"-----END {member_name}-----")
 kS=kT.encode()+eol;kL=kM.encode()+eol
 tp,mw,stats,lines=l0(payload,alphabet_mode,
  line_size,eol)
 (pe,oR,kZ,kC,pE,lQ,
  max_line_len,mean_line_len)=stats
 pC=len(lines)
 r1=container_mode in("no_header_footer","header_footer_excluded")
 mT=b""if r1 else kS
 mU=b""if r1 else kL;body=tp+(eol if lines else b"")
 text=mT+body+mU
 split={"header":0 if r1 else 8*len(kT),"header_crlf":0 if
  r1 else 8*len(eol),"literal_chars":8*pe,"escaped_triplets"
  :24*oR,"literal_space_tab":8*kZ,"escaped_space_tab":24*
  kC,"soft_breaks":8*pE,"soft_break_crlfs":8*len(eol)*
  pE,"final_crlf":8*len(eol)if lines else 0,"footer":0 if r1
  else 8*len(kM),"footer_crlf":0 if r1 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jp=data_bits;kR=total-jp;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not r1:
   if not raw.startswith(kS):
    ok=False
   raw=raw[len(kS):]
   if not raw.endswith(kL):
    ok=False
   raw=raw[:len(raw)-len(kL)]if kL else raw
  iZ=raw
  if iZ!=body:
   ok=False
  jo=fb(iZ,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if jo is None:
   ok=False;jo=b""
  mH=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jo)!=mH:
   ok=False
  if alphabet_mode=="check":
   if len(jo)<4:
    ok=False;jo=b""
   else:
    body,chk=(jo[:-4],jo[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jo=body
  if jo!=payload:
   ok=False
  if len(jo)!=data_bytes:
   ok=False
  fork=jo
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gF=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gF-wlit*(t+1)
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
 elements=[];element_bases=[];mv=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mv+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mv))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kR/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kR\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pH=((0,n,"qp",data_mode,n,8*len(kS),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kT,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pC,len(kS),mw,pE,byte_pad,len
  (text),mw,pC,kZ,len(kL),len(
  kL),len(text),line_size,data_mode,len(kS),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kT.encode()),tuple(kM.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kS)),("data_bytes",data_bytes),("lines",
  pC),("encoded_chars",mw),("soft_breaks",pE),(
  "literal_space_tab",kZ),("text_bytes",len(text)),(
  "literal_count",pe),("escaped_count",oR),(
  "escaped_space_tab",kC),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":kR,"preamble":kR,
  "payload":jp,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pH,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pE,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kR,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pE,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pE,"archive_pad_bytes":pE,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pC,mw,pE,mw),
  "trailer_hex":(tuple(kL),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kS),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kS),"main_block":len
  (kS),"file_block":len(kS),"archive_block_bytes":len(
  kS)+len(kL),"dir_offset":len(kS),
  "dir_length":pC,"offsets":(len(kS),),"header_bytes":
  kS,"qp_text":text,"space_chars":kZ,"qp_data":payload,
  "qp_encoded":tp}
lJ=set(b"ABCDEFGHIJKLMNOPQRSTUVWXYZ"b"abcdefghijklmnopqrstuvwxyz"
 b"0123456789-._~")
qy=set(b"!$&'()*+,;=")
def ia(byte,mode):
 if mode=="escape_tilde"and byte==126:
  return False
 if byte in lJ:
  return True
 if mode=="subdelims"and byte in qy:
  return True
 if mode=="path"and byte in(47,58):
  return True
 return False
def lZ(byte,mode):
 if mode=="form_plus"and byte==32:
  return b"+","plus"
 if ia(byte,mode):
  return bytes([byte]),"literal"
 fmt="%%%02x"if mode=="lower_hex"else"%%%02X"
 return(fmt%byte).encode(),"escaped"
def fa(data,mode,line_size,eol):
 lines=[];cur=bytearray();counts={"literal":0,"escaped":0,"space":0,"plus":0}
 for byte in data:
  tok,kind=lZ(byte,mode)
  if line_size and cur and len(cur)+len(tok)>line_size:
   lines.append(bytes(cur));cur=bytearray()
  cur+=tok;counts[kind]+=1
  if kind=="plus":
   counts["literal"]+=1
  if byte==32:
   counts["space"]+=1
 if cur:
  lines.append(bytes(cur))
 pE=len(lines)-1 if lines else 0;body=eol.join(lines)
 encoded_chars=sum(len(r)for r in lines);phys=[len(r)for r in lines]
 stats=(counts["literal"],counts["escaped"],counts["space"],counts["plus"
  ],pE,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def jW(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return fa(data,alphabet_mode,line_size,eol)
def ew(body,mode,line_size,eol,pb):
 if not body:
  return b""if not pb else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(pb):
   return None
  q4=rows
 else:
  q4=[];pos=0
  for ln in pb:
   td=body[pos:pos+ln]
   if len(td)!=ln:
    return None
   pos+=ln;q4.append(td)
  if pos!=len(body):
   return None
 if[len(c)for c in q4]!=pb:
  return None
 for row in q4:
  if line_size and len(row)>line_size:
   return None
  if row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(q4)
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
  elif ia(c,mode):
   out.append(c);i+=1
  else:
   return None
 back=bytes(out);again,_c,_s,_l=fa(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def sf(seq,line_size=64,alphabet_mode="primary",jn=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ih(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,os(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  p3=(data_bits+7)//8;data_bytes=dict_bytes+p3
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(p3*8-data_bits)).to_bytes(p3,"big")if p3 else b""
  else:
   sym=bytes(p3)
  payload=dictionary+sym;byte_pad=p3*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kT=(f"-----begin {member_name}-----")
  kM=(f"-----end {member_name}-----")
 else:
  kT=(f"-----BEGIN {member_name}-----")
  kM=(f"-----END {member_name}-----")
 kS=kT.encode()+eol;kL=kM.encode()+eol
 tp,mw,stats,lines=jW(payload,alphabet_mode,
  line_size,eol)
 (pe,oR,kZ,kC,pE,lQ,
  max_line_len,mean_line_len)=stats
 pC=len(lines)
 r1=container_mode in("no_header_footer","header_footer_excluded")
 mT=b""if r1 else kS
 mU=b""if r1 else kL;body=tp+(eol if lines else b"")
 text=mT+body+mU
 split={"header":0 if r1 else 8*len(kT),"header_crlf":0 if
  r1 else 8*len(eol),"literal_chars":8*pe,"percent_triplets"
  :24*oR,"line_crlfs":8*len(eol)*pE,"final_crlf":8*len(eol)
  if lines else 0,"footer":0 if r1 else 8*len(kM),
  "footer_crlf":0 if r1 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jp=data_bits;kR=total-jp;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not r1:
   if not raw.startswith(kS):
    ok=False
   raw=raw[len(kS):]
   if not raw.endswith(kL):
    ok=False
   raw=raw[:len(raw)-len(kL)]if kL else raw
  iZ=raw
  if iZ!=body:
   ok=False
  jo=ew(iZ,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if jo is None:
   ok=False;jo=b""
  mH=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jo)!=mH:
   ok=False
  if alphabet_mode=="check":
   if len(jo)<4:
    ok=False;jo=b""
   else:
    body,chk=(jo[:-4],jo[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jo=body
  if jo!=payload:
   ok=False
  if len(jo)!=data_bytes:
   ok=False
  fork=jo
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gF=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gF-wlit*(t+1)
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
 elements=[];element_bases=[];mv=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mv+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mv))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kR/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kR\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pH=((0,n,"pct",data_mode,n,8*len(kS),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kT,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pC,len(kS),mw,pE,byte_pad,len
  (text),mw,pC,kZ,len(kL),len(
  kL),len(text),line_size,data_mode,len(kS),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kT.encode()),tuple(kM.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kS)),("data_bytes",data_bytes),("lines",
  pC),("encoded_chars",mw),("line_breaks",pE),(
  "space_count",kZ),("text_bytes",len(text)),("literal_count",
  pe),("escaped_count",oR),("plus_count",kC),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len))
 return{"total":total,"header":kR,"preamble":kR,
  "payload":jp,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pH,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pE,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kR,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pE,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pE,"archive_pad_bytes":pE,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pC,mw,pE,mw),
  "trailer_hex":(tuple(kL),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kS),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kS),"main_block":len
  (kS),"file_block":len(kS),"archive_block_bytes":len(
  kS)+len(kL),"dir_offset":len(kS),
  "dir_length":pC,"offsets":(len(kS),),"header_bytes":
  kS,"pct_text":text,"space_chars":kZ,"pct_data":
  payload,"pct_encoded":tp}
def ie(mode):
 if mode=="offset0200":
  return 0x200
 if mode=="basic":
  return 0
 return 0x100
def ic(data,mode):
 offset=ie(mode)
 return"".join(chr(offset+byte)for byte in data)
def gc(data,mode):
 mapped=ic(data,mode)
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
def ex(data,mode,line_size,eol):
 raw=gc(data,mode);mapped=ic(data,mode)
 basic=sum(1 for ch in mapped if ord(ch)<128);r4=len(mapped)-basic
 tA=raw.count(b"-");i1=raw.find(b"-")
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pE=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(basic,r4,tA,i1,pE,encoded_chars,max(
  phys)if phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def ib(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return ex(data,alphabet_mode,line_size,eol)
def dK(body,mode,line_size,eol,pb):
 if not body:
  return b""if not pb else None
 q4=[];pos=0
 for idx,ln in enumerate(pb):
  td=body[pos:pos+ln]
  if len(td)!=ln:
   return None
  pos+=ln;q4.append(td)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in q4:
  if line_size and len(row)>line_size:
   return None
  if mode!="basic"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(q4)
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
 offset=ie(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=ex(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def pK(seq,line_size=64,alphabet_mode="primary",jn=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ih(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,os(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  p3=(data_bits+7)//8;data_bytes=dict_bytes+p3
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(p3*8-data_bits)).to_bytes(p3,"big")if p3 else b""
  else:
   sym=bytes(p3)
  payload=dictionary+sym;byte_pad=p3*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kT=(f"-----begin {member_name}-----")
  kM=(f"-----end {member_name}-----")
 else:
  kT=(f"-----BEGIN {member_name}-----")
  kM=(f"-----END {member_name}-----")
 kS=kT.encode()+eol;kL=kM.encode()+eol
 tp,mw,stats,lines=ib(payload,alphabet_mode,
  line_size,eol)
 (pe,oR,kZ,kC,pE,lQ,
  max_line_len,mean_line_len)=stats
 pC=len(lines)
 r1=container_mode in("no_header_footer","header_footer_excluded")
 mT=b""if r1 else kS
 mU=b""if r1 else kL;body=tp+(eol if lines else b"")
 text=mT+body+mU
 split={"header":0 if r1 else 8*len(kT),"header_crlf":0 if
  r1 else 8*len(eol),"punycode_body_chars":8*(mw-
  kZ),"delimiter_hyphens":8*kZ,"line_crlfs":8*len(eol)*
  pE,"final_crlf":8*len(eol)if lines else 0,"footer":0 if r1
  else 8*len(kM),"footer_crlf":0 if r1 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jp=data_bits;kR=total-jp;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not r1:
   if not raw.startswith(kS):
    ok=False
   raw=raw[len(kS):]
   if not raw.endswith(kL):
    ok=False
   raw=raw[:len(raw)-len(kL)]if kL else raw
  iZ=raw
  if iZ!=body:
   ok=False
  jo=dK(iZ,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if jo is None:
   ok=False;jo=b""
  mH=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jo)!=mH:
   ok=False
  if alphabet_mode=="check":
   if len(jo)<4:
    ok=False;jo=b""
   else:
    body,chk=(jo[:-4],jo[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jo=body
  if jo!=payload:
   ok=False
  if len(jo)!=data_bytes:
   ok=False
  fork=jo
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gF=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gF-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mv=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mv+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mv))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kR/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kR\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pH=((0,n,"puny",data_mode,n,8*len(kS),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kT,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pC,len(kS),mw,pE,byte_pad,len
  (text),mw,pC,kZ,len(kL),len(
  kL),len(text),line_size,data_mode,len(kS),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kT.encode()),tuple(kM.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kS)),("data_bytes",data_bytes),("lines",
  pC),("encoded_chars",mw),("line_breaks",pE),(
  "delimiter_hyphens",kZ),("text_bytes",len(text)),(
  "basic_count",pe),("nonbasic_count",oR),(
  "first_hyphen_pos",kC),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":kR,"preamble":kR,
  "payload":jp,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pH,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pE,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kR,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pE,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pE,"archive_pad_bytes":pE,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pC,mw,pE,mw),
  "trailer_hex":(tuple(kL),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kS),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kS),"main_block":len
  (kS),"file_block":len(kS),"archive_block_bytes":len(
  kS)+len(kL),"dir_offset":len(kS),
  "dir_length":pC,"offsets":(len(kS),),"header_bytes":
  kS,"puny_text":text,"hyphen_chars":kZ,"puny_data":
  payload,"puny_encoded":tp}
def ir(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("basic","optional"):
  return 0
 return 0x100
def iq(data,mode):
 offset=ir(mode)
 return"".join(chr(offset+byte)for byte in data)
sZ=set("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789'(),-./:? \t\r\n")
def im(ch,mode):
 if mode=="optional":
  return ch in sZ
 return ch.encode("utf-7")==ch.encode("ascii","ignore")and ord(ch)<128
def ip(mapped):
 import base64 as _b64;out=bytearray();i=0
 while i<len(mapped):
  ch=mapped[i]
  if ch=="+":
   out+=b"+-";i+=1
  elif ch in sZ:
   out+=ch.encode();i+=1
  else:
   j=i
   while j<len(mapped)and mapped[j]not in sZ and mapped[j]!="+":
    j+=1
   raw=mapped[i:j].encode("utf-16-be")
   out+=b"+"+_b64.b64encode(raw).rstrip(b"=")+b"-";i=j
 return bytes(out)
def gi(data,mode):
 mapped=iq(data,mode)
 if mode=="optional":
  return ip(mapped)
 raw=mapped.encode("utf-7")
 if mode=="imap":
  raw=raw.replace(b"/",b",")
 return raw
def l6(raw,mode):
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
def eE(data,mode,line_size,eol):
 raw=gi(data,mode);mapped=iq(data,mode)
 direct=sum(1 for ch in mapped if im(ch,mode));ul=len(mapped)-direct
 starts,terms=l6(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pE=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(direct,ul,len(starts),starts[0]if starts else-1,pE,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,len(terms),tuple(starts),tuple(terms))
 return body,encoded_chars,stats,lines
def io(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return eE(data,alphabet_mode,line_size,eol)
def dQ(body,mode,line_size,eol,pb):
 if not body:
  return b""if not pb else None
 q4=[];pos=0
 for idx,ln in enumerate(pb):
  td=body[pos:pos+ln]
  if len(td)!=ln:
   return None
  pos+=ln;q4.append(td)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in q4:
  if line_size and len(row)>line_size:
   return None
  if mode not in("basic","optional")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(q4)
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
 offset=ir(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=eE(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def qc(seq,line_size=64,alphabet_mode="primary",jn=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ih(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,os(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  p3=(data_bits+7)//8;data_bytes=dict_bytes+p3
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(p3*8-data_bits)).to_bytes(p3,"big")if p3 else b""
  else:
   sym=bytes(p3)
  payload=dictionary+sym;byte_pad=p3*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kT=(f"-----begin {member_name}-----")
  kM=(f"-----end {member_name}-----")
 else:
  kT=(f"-----BEGIN {member_name}-----")
  kM=(f"-----END {member_name}-----")
 kS=kT.encode()+eol;kL=kM.encode()+eol
 tp,mw,stats,lines=io(payload,alphabet_mode,
  line_size,eol)
 (pe,oR,kZ,kC,pE,lQ,
  max_line_len,mean_line_len,nS,pZ,sK)=stats
 pC=len(lines)
 r1=container_mode in("no_header_footer","header_footer_excluded")
 mT=b""if r1 else kS
 mU=b""if r1 else kL;body=tp+(eol if lines else b"")
 text=mT+body+mU
 split={"header":0 if r1 else 8*len(kT),"header_crlf":0 if
  r1 else 8*len(eol),"utf7_body_chars":8*(mw-kZ-
  nS),"shift_starts":8*kZ,"shift_terminators":8*
  nS,"line_crlfs":8*len(eol)*pE,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if r1 else 8*len(kM),
  "footer_crlf":0 if r1 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jp=data_bits;kR=total-jp;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not r1:
   if not raw.startswith(kS):
    ok=False
   raw=raw[len(kS):]
   if not raw.endswith(kL):
    ok=False
   raw=raw[:len(raw)-len(kL)]if kL else raw
  iZ=raw
  if iZ!=body:
   ok=False
  jo=dQ(iZ,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if jo is None:
   ok=False;jo=b""
  mH=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jo)!=mH:
   ok=False
  if alphabet_mode=="check":
   if len(jo)<4:
    ok=False;jo=b""
   else:
    body,chk=(jo[:-4],jo[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jo=body
  if jo!=payload:
   ok=False
  if len(jo)!=data_bytes:
   ok=False
  fork=jo
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gF=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gF-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mv=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mv+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mv))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kR/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kR\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pH=((0,n,"utf7",data_mode,n,8*len(kS),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kT,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pC,len(kS),mw,pE,byte_pad,len
  (text),mw,pC,kZ,len(kL),len(
  kL),len(text),line_size,data_mode,len(kS),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kT.encode()),tuple(kM.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kS)),("data_bytes",data_bytes),("lines",
  pC),("encoded_chars",mw),("line_breaks",pE),(
  "shift_starts",kZ),("text_bytes",len(text)),("direct_count",
  pe),("shifted_count",oR),("first_shift_pos",kC),
  ("max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "shift_terminators",nS),("shift_start_positions",pZ),(
  "shift_terminator_positions",sK))
 return{"total":total,"header":kR,"preamble":kR,
  "payload":jp,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pH,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pE,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kR,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pE,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pE,"archive_pad_bytes":pE,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pC,mw,pE,mw),
  "trailer_hex":(tuple(kL),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kS),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kS),"main_block":len
  (kS),"file_block":len(kS),"archive_block_bytes":len(
  kS)+len(kL),"dir_offset":len(kS),
  "dir_length":pC,"offsets":(len(kS),),"header_bytes":
  kS,"utf7_text":text,"shift_chars":kZ,"utf7_data":
  payload,"utf7_encoded":tp}
def il(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("xesc","chrprint"):
  return 0
 return 0x100
def ik(byte,mode):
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
def gh(data,mode):
 return"".join(ik(byte,mode)for byte in data).encode("ascii")
def l5(raw,mode):
 hexset=set(b"0123456789ABCDEFabcdef");dist=[0]*16;esc=0;first= -1;o1=0;i=0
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
    o1+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 ol=raw.count(92);u_count=raw.count(117)+raw.count(85)
 if mode=="chrprint":
  u_count=esc
 elif mode in("xesc","html"):
  u_count=0
 other=len(raw)-ol-u_count-o1
 return(ol,u_count,esc,first,o1,tuple(dist),other)
def eD(data,mode,line_size,eol):
 raw=gh(data,mode)
 (ol,u_count,esc,first,o1,dist,other)=l5(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pE=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(ol,u_count,esc,first,pE,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,o1,
  dist,other)
 return body,encoded_chars,stats,lines
def ij(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return eD(data,alphabet_mode,line_size,eol)
def dP(body,mode,line_size,eol,pb):
 if not body:
  return b""if not pb else None
 q4=[];pos=0
 for idx,ln in enumerate(pb):
  td=body[pos:pos+ln]
  if len(td)!=ln:
   return None
  pos+=ln;q4.append(td)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in q4:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(q4)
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
 back=bytes(out);again,_c,_s,_l=eD(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def qa(seq,line_size=64,alphabet_mode="primary",jn=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ih(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,os(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  p3=(data_bits+7)//8;data_bytes=dict_bytes+p3
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(p3*8-data_bits)).to_bytes(p3,"big")if p3 else b""
  else:
   sym=bytes(p3)
  payload=dictionary+sym;byte_pad=p3*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kT=(f"-----begin {member_name}-----")
  kM=(f"-----end {member_name}-----")
 else:
  kT=(f"-----BEGIN {member_name}-----")
  kM=(f"-----END {member_name}-----")
 kS=kT.encode()+eol;kL=kM.encode()+eol
 tp,mw,stats,lines=ij(payload,alphabet_mode,
  line_size,eol)
 (pe,oR,kZ,kC,pE,lQ,
  max_line_len,mean_line_len,nS,pZ,sK)=stats
 pC=len(lines)
 r1=container_mode in("no_header_footer","header_footer_excluded")
 mT=b""if r1 else kS
 mU=b""if r1 else kL;body=tp+(eol if lines else b"")
 text=mT+body+mU
 split={"header":0 if r1 else 8*len(kT),"header_crlf":0 if
  r1 else 8*len(eol),"backslash_chars":8*pe,"u_chars":8*
  oR,"hex_digit_chars":8*nS,"other_body_chars":8*sK,
  "line_crlfs":8*len(eol)*pE,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if r1 else 8*len(kM),"footer_crlf":0 if
  r1 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jp=data_bits;kR=total-jp;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not r1:
   if not raw.startswith(kS):
    ok=False
   raw=raw[len(kS):]
   if not raw.endswith(kL):
    ok=False
   raw=raw[:len(raw)-len(kL)]if kL else raw
  iZ=raw
  if iZ!=body:
   ok=False
  jo=dP(iZ,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if jo is None:
   ok=False;jo=b""
  mH=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jo)!=mH:
   ok=False
  if alphabet_mode=="check":
   if len(jo)<4:
    ok=False;jo=b""
   else:
    body,chk=(jo[:-4],jo[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jo=body
  if jo!=payload:
   ok=False
  if len(jo)!=data_bytes:
   ok=False
  fork=jo
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gF=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gF-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mv=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mv+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mv))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kR/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kR\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pH=((0,n,"uesc",data_mode,n,8*len(kS),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kT,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pC,len(kS),mw,pE,byte_pad,len
  (text),mw,pC,kZ,len(kL),len(
  kL),len(text),line_size,data_mode,len(kS),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kT.encode()),tuple(kM.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kS)),("data_bytes",data_bytes),("lines",
  pC),("encoded_chars",mw),("line_breaks",pE),(
  "escape_count",kZ),("text_bytes",len(text)),("backslash_count"
  ,pe),("u_count",oR),("first_escape_pos",kC),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",nS),("hex_digit_distribution",pZ),(
  "other_body_chars",sK))
 return{"total":total,"header":kR,"preamble":kR,
  "payload":jp,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pH,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pE,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kR,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pE,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pE,"archive_pad_bytes":pE,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pC,mw,pE,mw),
  "trailer_hex":(tuple(kL),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kS),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kS),"main_block":len
  (kS),"file_block":len(kS),"archive_block_bytes":len(
  kS)+len(kL),"dir_offset":len(kS),
  "dir_length":pC,"offsets":(len(kS),),"header_bytes":
  kS,"uesc_text":text,"escape_chars":kZ,"uesc_data":
  payload,"uesc_encoded":tp}
def h4(byte,mode):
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
def f9(data,mode):
 return"".join(h4(byte,mode)for byte in data).encode("ascii")
def gU(mode):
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
def lS(raw,mode):
 dist=[0]*16;ent=0;first= -1;o1=0;amp=0;hash_count=0;x_count=0;semi=0
 pat=gU(mode);i=0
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
     o1+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-amp-hash_count-x_count-o1-semi
 return(amp,hash_count,ent,first,o1,tuple(dist),other,x_count,semi
  )
def eu(data,mode,line_size,eol):
 raw=f9(data,mode)
 (amp,hash_count,ent,first,o1,dist,other,x_count,semi)=lS(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pE=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(amp,hash_count,ent,first,pE,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,o1,dist,
  other,x_count,semi)
 return body,encoded_chars,stats,lines
def h3(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return eu(data,alphabet_mode,line_size,eol)
def dI(body,mode,line_size,eol,pb):
 if not body:
  return b""if not pb else None
 q4=[];pos=0
 for idx,ln in enumerate(pb):
  td=body[pos:pos+ln]
  if len(td)!=ln:
   return None
  pos+=ln;q4.append(td)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in q4:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","css")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(q4)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=gU(mode)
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
 back=bytes(out);again,_c,_s,_l=eu(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def o0(seq,line_size=64,alphabet_mode="primary",jn=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ih(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,os(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  p3=(data_bits+7)//8;data_bytes=dict_bytes+p3
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(p3*8-data_bits)).to_bytes(p3,"big")if p3 else b""
  else:
   sym=bytes(p3)
  payload=dictionary+sym;byte_pad=p3*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kT=(f"-----begin {member_name}-----")
  kM=(f"-----end {member_name}-----")
 else:
  kT=(f"-----BEGIN {member_name}-----")
  kM=(f"-----END {member_name}-----")
 kS=kT.encode()+eol;kL=kM.encode()+eol
 tp,mw,stats,lines=h3(payload,alphabet_mode,
  line_size,eol)
 (pe,oR,kZ,kC,pE,lQ,
  max_line_len,mean_line_len,nS,pZ,sK,x_count,
  nL)=stats
 pC=len(lines)
 r1=container_mode in("no_header_footer","header_footer_excluded")
 mT=b""if r1 else kS
 mU=b""if r1 else kL;body=tp+(eol if lines else b"")
 text=mT+body+mU
 split={"header":0 if r1 else 8*len(kT),"header_crlf":0 if
  r1 else 8*len(eol),"ampersand_chars":8*pe,"hash_chars":8*
  oR,"x_chars":8*x_count,"hex_digit_chars":8*nS,
  "semicolon_chars":8*nL,"other_body_chars":8*sK,
  "line_crlfs":8*len(eol)*pE,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if r1 else 8*len(kM),"footer_crlf":0 if
  r1 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jp=data_bits;kR=total-jp;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not r1:
   if not raw.startswith(kS):
    ok=False
   raw=raw[len(kS):]
   if not raw.endswith(kL):
    ok=False
   raw=raw[:len(raw)-len(kL)]if kL else raw
  iZ=raw
  if iZ!=body:
   ok=False
  jo=dI(iZ,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if jo is None:
   ok=False;jo=b""
  mH=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jo)!=mH:
   ok=False
  if alphabet_mode=="check":
   if len(jo)<4:
    ok=False;jo=b""
   else:
    body,chk=(jo[:-4],jo[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jo=body
  if jo!=payload:
   ok=False
  if len(jo)!=data_bytes:
   ok=False
  fork=jo
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gF=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gF-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mv=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mv+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mv))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kR/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kR\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pH=((0,n,"hent",data_mode,n,8*len(kS),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kT,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pC,len(kS),mw,pE,byte_pad,len
  (text),mw,pC,kZ,len(kL),len(
  kL),len(text),line_size,data_mode,len(kS),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kT.encode()),tuple(kM.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kS)),("data_bytes",data_bytes),("lines",
  pC),("encoded_chars",mw),("line_breaks",pE),(
  "entity_count",kZ),("text_bytes",len(text)),("ampersand_count"
  ,pe),("hash_count",oR),("first_entity_pos",kC),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",nS),("hex_digit_distribution",pZ),(
  "other_body_chars",sK),("x_count",x_count),("semicolon_count",
  nL),("body_chars",mw))
 return{"total":total,"header":kR,"preamble":kR,
  "payload":jp,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pH,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pE,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kR,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pE,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pE,"archive_pad_bytes":pE,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pC,mw,pE,mw),
  "trailer_hex":(tuple(kL),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kS),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kS),"main_block":len
  (kS),"file_block":len(kS),"archive_block_bytes":len(
  kS)+len(kL),"dir_offset":len(kS),
  "dir_length":pC,"offsets":(len(kS),),"header_bytes":
  kS,"hent_text":text,"entity_chars":kZ,"hent_data":
  payload,"hent_encoded":tp}
def jR(byte,mode):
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
def gP(data,mode):
 return"".join(jR(byte,mode)for byte in data).encode("ascii")
def h0(mode):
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
def n9(raw,mode):
 dist=[0]*16;ent=0;first= -1;o1=0;ol=0;tF=0;space=0
 pat=h0(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);ol+=token.count(92);space+=token.count(32)
   digits=m.group(1);lead=len(digits)-len(digits.lstrip(b"0"));tF+=lead
   for c in digits:
    o1+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-ol-o1-space
 return(ol,tF,ent,first,o1,tuple(dist),other,space,
  o1-tF)
def e2(data,mode,line_size,eol):
 raw=gP(data,mode)
 (ol,tF,ent,first,o1,dist,other,space,sq)=n9(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pE=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(ol,tF,ent,first,pE,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,o1,
  dist,other,space,sq)
 return body,encoded_chars,stats,lines
def jQ(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return e2(data,alphabet_mode,line_size,eol)
def er(body,mode,line_size,eol,pb):
 if not body:
  return b""if not pb else None
 q4=[];pos=0
 for idx,ln in enumerate(pb):
  td=body[pos:pos+ln]
  if len(td)!=ln:
   return None
  pos+=ln;q4.append(td)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in q4:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","minimal","hex4","hex5","hex6space")and row[-
   1:]in(b" ",b"\t"):
   return None
 text=b"".join(q4)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=h0(mode)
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
 back=bytes(out);again,_c,_s,_l=e2(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def q8(seq,line_size=64,alphabet_mode="primary",jn=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ih(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,os(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  p3=(data_bits+7)//8;data_bytes=dict_bytes+p3
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(p3*8-data_bits)).to_bytes(p3,"big")if p3 else b""
  else:
   sym=bytes(p3)
  payload=dictionary+sym;byte_pad=p3*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kT=(f"-----begin {member_name}-----")
  kM=(f"-----end {member_name}-----")
 else:
  kT=(f"-----BEGIN {member_name}-----")
  kM=(f"-----END {member_name}-----")
 kS=kT.encode()+eol;kL=kM.encode()+eol
 tp,mw,stats,lines=jQ(payload,alphabet_mode,
  line_size,eol)
 (pe,oR,kZ,kC,pE,lQ,
  max_line_len,mean_line_len,nS,pZ,sK,x_count,
  nL)=stats
 pC=len(lines)
 r1=container_mode in("no_header_footer","header_footer_excluded")
 mT=b""if r1 else kS
 mU=b""if r1 else kL;body=tp+(eol if lines else b"")
 text=mT+body+mU
 split={"header":0 if r1 else 8*len(kT),"header_crlf":0 if
  r1 else 8*len(eol),"backslash_chars":8*pe,
  "leading_zero_hex_digit_chars":8*oR,"other_hex_digit_chars":8*
  nL,"space_chars":8*x_count,"other_body_chars":8*sK,
  "line_crlfs":8*len(eol)*pE,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if r1 else 8*len(kM),"footer_crlf":0 if
  r1 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jp=data_bits;kR=total-jp;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not r1:
   if not raw.startswith(kS):
    ok=False
   raw=raw[len(kS):]
   if not raw.endswith(kL):
    ok=False
   raw=raw[:len(raw)-len(kL)]if kL else raw
  iZ=raw
  if iZ!=body:
   ok=False
  jo=er(iZ,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if jo is None:
   ok=False;jo=b""
  mH=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jo)!=mH:
   ok=False
  if alphabet_mode=="check":
   if len(jo)<4:
    ok=False;jo=b""
   else:
    body,chk=(jo[:-4],jo[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jo=body
  if jo!=payload:
   ok=False
  if len(jo)!=data_bytes:
   ok=False
  fork=jo
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gF=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gF-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mv=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mv+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mv))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kR/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kR\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pH=((0,n,"css",data_mode,n,8*len(kS),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kT,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pC,len(kS),mw,pE,byte_pad,len
  (text),mw,pC,kZ,len(kL),len(
  kL),len(text),line_size,data_mode,len(kS),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kT.encode()),tuple(kM.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kS)),("data_bytes",data_bytes),("lines",
  pC),("encoded_chars",mw),("line_breaks",pE),(
  "escape_count",kZ),("text_bytes",len(text)),("backslash_count"
  ,pe),("leading_zero_hex_digit_count",oR),(
  "first_escape_pos",kC),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",nS),(
  "hex_digit_distribution",pZ),("other_body_chars",sK),(
  "space_count",x_count),("other_hex_digit_count",nL),(
  "body_chars",mw))
 return{"total":total,"header":kR,"preamble":kR,
  "payload":jp,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pH,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pE,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kR,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pE,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pE,"archive_pad_bytes":pE,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pC,mw,pE,mw),
  "trailer_hex":(tuple(kL),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kS),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kS),"main_block":len
  (kS),"file_block":len(kS),"archive_block_bytes":len(
  kS)+len(kL),"dir_offset":len(kS),
  "dir_length":pC,"offsets":(len(kS),),"header_bytes":
  kS,"css_text":text,"escape_chars":kZ,"css_data":
  payload,"css_encoded":tp}
def lW(byte,mode):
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
def h7(data,mode):
 return"".join(lW(byte,mode)for byte in data).encode("ascii")
def jU(mode):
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
def qL(raw,mode):
 dist=[0]*16;ent=0;first= -1;o1=0;ol=0;u_count=0;brace=0;oT=0
 pat=jU(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);ol+=token.count(92);u_count+=token.count(117)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    oT+=1
   for c in digits:
    o1+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-ol-u_count-brace-o1
 return(ol,u_count,ent,first,o1,tuple(dist),other,brace,
  oT)
def ga(data,mode,line_size,eol):
 raw=h7(data,mode)
 (ol,u_count,ent,first,o1,dist,other,brace,oT)=qL(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pE=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(ol,u_count,ent,first,pE,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,o1,
  dist,other,brace,oT)
 return body,encoded_chars,stats,lines
def lV(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return ga(data,alphabet_mode,line_size,eol)
def e8(body,mode,line_size,eol,pb):
 if not body:
  return b""if not pb else None
 q4=[];pos=0
 for idx,ln in enumerate(pb):
  td=body[pos:pos+ln]
  if len(td)!=ln:
   return None
  pos+=ln;q4.append(td)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in q4:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(q4)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=jU(mode)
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
 back=bytes(out);again,_c,_s,_l=ga(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def tD(seq,line_size=64,alphabet_mode="primary",jn=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ih(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,os(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  p3=(data_bits+7)//8;data_bytes=dict_bytes+p3
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(p3*8-data_bits)).to_bytes(p3,"big")if p3 else b""
  else:
   sym=bytes(p3)
  payload=dictionary+sym;byte_pad=p3*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kT=(f"-----begin {member_name}-----")
  kM=(f"-----end {member_name}-----")
 else:
  kT=(f"-----BEGIN {member_name}-----")
  kM=(f"-----END {member_name}-----")
 kS=kT.encode()+eol;kL=kM.encode()+eol
 tp,mw,stats,lines=lV(payload,alphabet_mode,
  line_size,eol)
 (pe,oR,kZ,kC,pE,lQ,
  max_line_len,mean_line_len,nS,pZ,sK,x_count,
  nL)=stats
 pC=len(lines)
 r1=container_mode in("no_header_footer","header_footer_excluded")
 mT=b""if r1 else kS
 mU=b""if r1 else kL;body=tp+(eol if lines else b"")
 text=mT+body+mU
 split={"header":0 if r1 else 8*len(kT),"header_crlf":0 if
  r1 else 8*len(eol),"backslash_chars":8*pe,"u_chars":8*
  oR,"brace_chars":8*x_count,"hex_digit_chars":8*nS,
  "other_body_chars":8*sK,"line_crlfs":8*len(eol)*pE,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if r1 else 8*
  len(kM),"footer_crlf":0 if r1 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jp=data_bits;kR=total-jp;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not r1:
   if not raw.startswith(kS):
    ok=False
   raw=raw[len(kS):]
   if not raw.endswith(kL):
    ok=False
   raw=raw[:len(raw)-len(kL)]if kL else raw
  iZ=raw
  if iZ!=body:
   ok=False
  jo=e8(iZ,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if jo is None:
   ok=False;jo=b""
  mH=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jo)!=mH:
   ok=False
  if alphabet_mode=="check":
   if len(jo)<4:
    ok=False;jo=b""
   else:
    body,chk=(jo[:-4],jo[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jo=body
  if jo!=payload:
   ok=False
  if len(jo)!=data_bytes:
   ok=False
  fork=jo
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gF=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gF-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mv=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mv+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mv))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kR/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kR\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pH=((0,n,"js",data_mode,n,8*len(kS),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kT,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pC,len(kS),mw,pE,byte_pad,len
  (text),mw,pC,kZ,len(kL),len(
  kL),len(text),line_size,data_mode,len(kS),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kT.encode()),tuple(kM.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kS)),("data_bytes",data_bytes),("lines",
  pC),("encoded_chars",mw),("line_breaks",pE),(
  "escape_count",kZ),("text_bytes",len(text)),("backslash_count"
  ,pe),("u_count",oR),("first_escape_pos",kC),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",nS),("hex_digit_distribution",pZ),(
  "other_body_chars",sK),("brace_count",x_count),(
  "first_hex_digit_one_count",nL),("body_chars",mw))
 return{"total":total,"header":kR,"preamble":kR,
  "payload":jp,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pH,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pE,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kR,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pE,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pE,"archive_pad_bytes":pE,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pC,mw,pE,mw),
  "trailer_hex":(tuple(kL),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kS),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kS),"main_block":len
  (kS),"file_block":len(kS),"archive_block_bytes":len(
  kS)+len(kL),"dir_offset":len(kS),
  "dir_length":pC,"offsets":(len(kS),),"header_bytes":
  kS,"js_text":text,"escape_chars":kZ,"js_data":payload
  ,"js_encoded":tp}
def g1(byte,mode):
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
def fh(data,mode):
 return"".join(g1(byte,mode)for byte in data).encode("ascii")
def gf(mode):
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
def jY(raw,mode):
 dist=[0]*16;ent=0;first= -1;o1=0;ol=0;x_count=0;brace=0;oT=0
 pat=gf(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);ol+=token.count(92);x_count+=token.count(120)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    oT+=1
   for c in digits:
    o1+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-ol-x_count-brace-o1
 return(ol,x_count,ent,first,o1,tuple(dist),other,brace,
  oT)
def dM(data,mode,line_size,eol):
 raw=fh(data,mode)
 (ol,x_count,ent,first,o1,dist,other,brace,oT)=jY(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pE=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(ol,x_count,ent,first,pE,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,o1,
  dist,other,brace,oT)
 return body,encoded_chars,stats,lines
def g0(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dM(data,alphabet_mode,line_size,eol)
def dt(body,mode,line_size,eol,pb):
 if not body:
  return b""if not pb else None
 q4=[];pos=0
 for idx,ln in enumerate(pb):
  td=body[pos:pos+ln]
  if len(td)!=ln:
   return None
  pos+=ln;q4.append(td)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in q4:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(q4)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=gf(mode)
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
 back=bytes(out);again,_c,_s,_l=dM(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def nI(seq,line_size=64,alphabet_mode="primary",jn=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ih(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,os(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  p3=(data_bits+7)//8;data_bytes=dict_bytes+p3
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(p3*8-data_bits)).to_bytes(p3,"big")if p3 else b""
  else:
   sym=bytes(p3)
  payload=dictionary+sym;byte_pad=p3*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kT=(f"-----begin {member_name}-----")
  kM=(f"-----end {member_name}-----")
 else:
  kT=(f"-----BEGIN {member_name}-----")
  kM=(f"-----END {member_name}-----")
 kS=kT.encode()+eol;kL=kM.encode()+eol
 tp,mw,stats,lines=g0(payload,alphabet_mode,
  line_size,eol)
 (pe,oR,kZ,kC,pE,lQ,
  max_line_len,mean_line_len,nS,pZ,sK,x_count,
  nL)=stats
 pC=len(lines)
 r1=container_mode in("no_header_footer","header_footer_excluded")
 mT=b""if r1 else kS
 mU=b""if r1 else kL;body=tp+(eol if lines else b"")
 text=mT+body+mU
 split={"header":0 if r1 else 8*len(kT),"header_crlf":0 if
  r1 else 8*len(eol),"backslash_chars":8*pe,"x_chars":8*
  oR,"brace_chars":8*x_count,"hex_digit_chars":8*nS,
  "other_body_chars":8*sK,"line_crlfs":8*len(eol)*pE,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if r1 else 8*
  len(kM),"footer_crlf":0 if r1 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jp=data_bits;kR=total-jp;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not r1:
   if not raw.startswith(kS):
    ok=False
   raw=raw[len(kS):]
   if not raw.endswith(kL):
    ok=False
   raw=raw[:len(raw)-len(kL)]if kL else raw
  iZ=raw
  if iZ!=body:
   ok=False
  jo=dt(iZ,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if jo is None:
   ok=False;jo=b""
  mH=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jo)!=mH:
   ok=False
  if alphabet_mode=="check":
   if len(jo)<4:
    ok=False;jo=b""
   else:
    body,chk=(jo[:-4],jo[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jo=body
  if jo!=payload:
   ok=False
  if len(jo)!=data_bytes:
   ok=False
  fork=jo
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gF=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gF-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mv=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mv+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mv))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kR/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kR\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pH=((0,n,"regex",data_mode,n,8*len(kS),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kT,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pC,len(kS),mw,pE,byte_pad,len
  (text),mw,pC,kZ,len(kL),len(
  kL),len(text),line_size,data_mode,len(kS),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kT.encode()),tuple(kM.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kS)),("data_bytes",data_bytes),("lines",
  pC),("encoded_chars",mw),("line_breaks",pE),(
  "escape_count",kZ),("text_bytes",len(text)),("backslash_count"
  ,pe),("x_count",oR),("first_escape_pos",kC),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",nS),("hex_digit_distribution",pZ),(
  "other_body_chars",sK),("brace_count",x_count),(
  "first_hex_digit_one_count",nL),("body_chars",mw))
 return{"total":total,"header":kR,"preamble":kR,
  "payload":jp,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pH,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pE,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kR,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pE,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pE,"archive_pad_bytes":pE,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pC,mw,pE,mw),
  "trailer_hex":(tuple(kL),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kS),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kS),"main_block":len
  (kS),"file_block":len(kS),"archive_block_bytes":len(
  kS)+len(kL),"dir_offset":len(kS),
  "dir_length":pC,"offsets":(len(kS),),"header_bytes":
  kS,"regex_text":text,"escape_chars":kZ,"regex_data":
  payload,"regex_encoded":tp}
fS={}
def sX(n):
 if n<0x80:
  return 1
 if n<0x4000:
  return 2
 if n<0x200000:
  return 3
 if n<0x10000000:
  return 4
 return min(9,5+(max(0,n.bit_length()-28)+7)//8)
def hT(packed_bytes,n,coder="lzma2",pA="identifiers",bcj
 =False,kE=False,files=1,folders=None,hn=None,
 i2=None):
 if folders is None:
  folders=1;hn=[packed_bytes];i2=[n]
 pack=(1+sX(0)+sX(folders)+1+sum(sX(x)for x in
  hn)+1+1+4*folders+1)
 if coder=="lzma1":
  iN=1+3+sX(5)+5
 elif coder=="copy":
  iN=1+1
 else:
  iN=1+1+sX(1)+1
 if bcj:
  iN+=1+4
 unpack=(1+1+sX(folders)+1+folders*(sX(2 if bcj else 1)+
  iN)+1+sum(sX(x)for x in i2)+(sX(n)if bcj
  else 0)+1+1+4*folders+1)
 if pA=="none":
  name_prop=0;name_bytes=0
 elif pA=="x":
  name_bytes=4;name_prop=1+sX(1+4*files)+1+4*files
 else:
  name_bytes=24;name_prop=1+sX(1+24*files)+1+24*files
 mO=(1+sX(files)+name_prop+(32 if kE else 0)+1)
 total=1+1+pack+unpack+1+mO+1
 return{"bytes":total,"pack":pack,"unpack":unpack,"files":mO,
  "name_bytes":name_bytes,"name_prop":name_prop}
def lq(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,ly=False,sn=4,coder="lzma2",
 container_mode="primary",pA="identifiers",solid=None,bcj=False,
 kE=False):
 seq=list(seq);n=len(seq);distinct=ih(set(seq));v=len(distinct)
 wlit=max(1,os(v))if v else 0
 oK=chunk_size if coder=="lzma2"else max(1,n)
 mn=[seq[i:i+oK]for i in range(0,n,oK)]if n else[];elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;eV=0
 lit_bits=rep_bits=exp_bits=0;uncomp_bits=0;fA=0;jm=0
 packed_bits=0;mv=0;decoded=[];ok=True;hn=[]
 for ci,chunk in enumerate(mn):
  base=ci*oK;m=len(chunk)
  if coder=="copy":
   payload=m*wlit;pad=(-payload)%8;kR=0;counts["uncompressed_chunk"]+=1
   mv+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    mv))
   element_bases.append(payload)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   uncomp_bits+=payload;jm+=pad;packed_bits+=payload+pad
   hn.append((payload+pad)//8)
   per_chunk.append((ci,m,"copy","copy",0,kR,payload,pad,0))
   decoded.extend(chunk)
   continue
  raw=[];i=0
  while i<m:
   ell,d=lY(chunk,i,window,max_len,overlap,ly)
   iX=ell<min_match
   if lazy and not iX and i+1<m:
    rk,_dn=lY(chunk,i+1,window,max_len,overlap,ly)
    if rk>=ell+1:
     iX=True
   if iX:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[1,1,1,1]if sn>0 else[];tokens=[];nT=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=2+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    rF=os(ell)
    if sn>0 and arg in ring:
     slot=ring.index(arg);charge=4+rF;tkind="rep_match"
    else:
     slot= -1;charge=20+rF;tkind="explicit_match"
    if sn>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[sn:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   nT+=charge
  if coder=="lzma1":
   choice="lzma";kR=0;payload=nT+32;pad=(-payload)%8;ui=0
   reset="lzma1"
  else:
   je=nT+32;rR=(-je)%8;gJ=m*wlit
   nW=(-gJ)%8
   if 48+je+rR<=24+gJ+nW:
    choice="lzma"
   else:
    choice="uncompressed"
   ui=(24+gJ+nW-(48+je+rR))
   if choice=="lzma":
    kR=48;payload=je;pad=rR;reset="dict+state+props"
   else:
    kR=24;payload=gJ;pad=nW;reset="uncompressed"
    ui= -ui
  chunk_headers+=kR;jm+=pad;packed_bits+=kR+payload+pad
  hn.append((kR+payload+pad+8)//8 if solid==
   "nonsolid"else 0)
  counts[choice+"_chunk"]+=1
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   kR,payload,pad,ui))
  if choice=="lzma":
   eV+=nT;fA+=32
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1
    if tkind=="literal":
     lit_bits+=charge
    elif tkind=="rep_match":
     rep_bits+=charge
    else:
     exp_bits+=charge
    mv+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,mv))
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
   uncomp_bits+=payload;mv+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    mv))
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
 if solid=="nonsolid"and len(mn)>1:
  end_control=8*len(mn)
 packed_bits+=end_control;packed_bytes=packed_bits//8;files=1
 if solid in("solid","nonsolid"):
  files=max(1,-(-n//4096))if n else 1
 if solid=="nonsolid":
  meta=hT(packed_bytes,n,coder=coder,pA=pA,bcj=
   bcj,kE=kE,files=files,folders=len(mn)or 1,
   hn=hn or[0],i2=[len(c)for c in
   mn]or[0])
 else:
  meta=hT(packed_bytes,n,coder=coder,pA=pA,bcj=
   bcj,kE=kE,files=files)
 signature=256;hy=8*meta["bytes"]
 if container_mode=="encoded_header":
  tx=meta["bytes"];hr=24+8*tx+8
  enc=hT(hr//8,tx);oN=1+enc["pack"]+enc["unpack"]+1
  hy=8*oN+hr
  meta=dict(meta,bytes=oN,encoded_header_packed=hr)
 elif container_mode=="no_signature":
  signature=0
 elif container_mode=="no_metadata":
  hy=0
 elif container_mode=="no_container":
  signature=0;hy=0
 hM=eV+uncomp_bits
 split={"signature":signature,"metadata":hy,"chunk_headers":
  chunk_headers,"tokens":hM,"end_marker":fA,
  "padding":jm,"end_control":end_control}
 total=sum(split.values());payload=hM+fA;header=total-payload
 fixed=total-hM
 if n:
  per=fixed/n
  for t in range(n):
   allocated[t]+=per
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(mn),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"packed_bits":packed_bits,"packed_bytes":
  packed_bytes,"metadata":meta,"lit_bits":lit_bits,"rep_bits":rep_bits,
  "exp_bits":exp_bits,"uncomp_bits":uncomp_bits,"files":files,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
fS={}
def g3(byte,mode):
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
def fi(data,mode):
 return"".join(g3(byte,mode)for byte in data).encode("ascii")
def gg(mode):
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
def jZ(raw,mode):
 dist=[0]*16;ent=0;first= -1;o1=0;dollar=0;quote=0;ol=0;u_count=0
 zero=0;one=0;pat=gg(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);ol+=token.count(92);u_count+=token.count(117)
   rest=token.replace(digits,b"",1);zero+=rest.count(48);one+=rest.count(49)
   for c in digits:
    o1+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-ol-u_count-zero-one-o1
 return(dollar,quote,ol,u_count,zero,one,ent,first,o1,tuple
  (dist),other)
def dN(data,mode,line_size,eol):
 raw=fi(data,mode)
 (dollar,quote,ol,u_count,zero,one,ent,first,o1,dist,other)\
  =jZ(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pE=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,ol,u_count,zero,one,ent,first,pE,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,o1,dist,other)
 return body,encoded_chars,stats,lines
def g2(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dN(data,alphabet_mode,line_size,eol)
def du(body,mode,line_size,eol,pb):
 if not body:
  return b""if not pb else None
 q4=[];pos=0
 for idx,ln in enumerate(pb):
  td=body[pos:pos+ln]
  if len(td)!=ln:
   return None
  pos+=ln;q4.append(td)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in q4:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(q4)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=gg(mode)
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
 back=bytes(out);again,_c,_s,_l=dN(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def nN(seq,line_size=64,alphabet_mode="primary",jn=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ih(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,os(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  p3=(data_bits+7)//8;data_bytes=dict_bytes+p3
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(p3*8-data_bits)).to_bytes(p3,"big")if p3 else b""
  else:
   sym=bytes(p3)
  payload=dictionary+sym;byte_pad=p3*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kT=(f"-----begin {member_name}-----")
  kM=(f"-----end {member_name}-----")
 else:
  kT=(f"-----BEGIN {member_name}-----")
  kM=(f"-----END {member_name}-----")
 kS=kT.encode()+eol;kL=kM.encode()+eol
 tp,mw,stats,lines=g2(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,pe,u_count,zero_count,one_count,
  kZ,kC,pE,lQ,max_line_len,mean_line_len
  ,nS,pZ,sK)=stats
 pC=len(lines)
 r1=container_mode in("no_header_footer","header_footer_excluded")
 mT=b""if r1 else kS
 mU=b""if r1 else kL;body=tp+(eol if lines else b"")
 text=mT+body+mU
 split={"header":0 if r1 else 8*len(kT),"header_crlf":0 if
  r1 else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*pe,"u_chars":8*u_count,
  "zero_chars":8*zero_count,"one_chars":8*one_count,"hex_digit_chars":8*
  nS,"other_body_chars":8*sK,"line_crlfs":8*len(eol)*
  pE,"final_crlf":8*len(eol)if lines else 0,"footer":0 if r1
  else 8*len(kM),"footer_crlf":0 if r1 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jp=data_bits;kR=total-jp;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not r1:
   if not raw.startswith(kS):
    ok=False
   raw=raw[len(kS):]
   if not raw.endswith(kL):
    ok=False
   raw=raw[:len(raw)-len(kL)]if kL else raw
  iZ=raw
  if iZ!=body:
   ok=False
  jo=du(iZ,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if jo is None:
   ok=False;jo=b""
  mH=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jo)!=mH:
   ok=False
  if alphabet_mode=="check":
   if len(jo)<4:
    ok=False;jo=b""
   else:
    body,chk=(jo[:-4],jo[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jo=body
  if jo!=payload:
   ok=False
  if len(jo)!=data_bytes:
   ok=False
  fork=jo
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gF=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gF-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mv=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mv+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mv))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kR/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kR\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pH=((0,n,"shell",data_mode,n,8*len(kS),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kT,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pC,len(kS),mw,pE,byte_pad,len
  (text),mw,pC,kZ,len(kL),len(
  kL),len(text),line_size,data_mode,len(kS),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kT.encode()),tuple(kM.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kS)),("data_bytes",data_bytes),("lines",
  pC),("encoded_chars",mw),("line_breaks",pE),(
  "escape_count",kZ),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",pe)
  ,("u_count",u_count),("zero_count",zero_count),("one_count",one_count),
  ("first_escape_pos",kC),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",nS),(
  "hex_digit_distribution",pZ),("other_body_chars",sK),(
  "body_chars",mw))
 return{"total":total,"header":kR,"preamble":kR,
  "payload":jp,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pH,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pE,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kR,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pE,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pE,"archive_pad_bytes":pE,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pC,mw,pE,mw),
  "trailer_hex":(tuple(kL),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kS),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kS),"main_block":len
  (kS),"file_block":len(kS),"archive_block_bytes":len(
  kS)+len(kL),"dir_offset":len(kS),
  "dir_length":pC,"offsets":(len(kS),),"header_bytes":
  kS,"shell_text":text,"escape_chars":kZ,"shell_data":
  payload,"shell_encoded":tp}
hW=("primary","boundary","check","minimal","twodigit",
 "chrprint")
def gY(byte,mode):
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
def e9(data,mode):
 return"".join(gY(byte,mode)for byte in data).encode("ascii")
def gb(mode):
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
def jV(raw,mode):
 nC=mode in hW;dist=[0]*(8 if nC else 16);ent=0;first= -1
 dollar=0;quote=0;ol=0;u_count=0;x_count=0;k4=0;o1=0
 pat=gb(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);ol+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if nC:
    k4+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    o1+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-ol-u_count-x_count-k4-o1
 return(dollar,quote,ol,u_count,x_count,k4,ent,first,
  o1,tuple(dist),other)
def dJ(data,mode,line_size,eol):
 raw=e9(data,mode)
 (dollar,quote,ol,u_count,x_count,k4,ent,first,o1,
  dist,other)=jV(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=gY(byte,mode).encode("ascii")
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
 pE=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,ol,u_count,x_count,k4,ent,first,
  pE,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,o1,dist,other)
 return body,encoded_chars,stats,lines
def gX(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dJ(data,alphabet_mode,line_size,eol)
def dn(body,mode,line_size,eol,pb):
 if not body:
  return b""if not pb else None
 q4=[];pos=0
 for idx,ln in enumerate(pb):
  td=body[pos:pos+ln]
  if len(td)!=ln:
   return None
  pos+=ln;q4.append(td)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in q4:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(q4)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=gb(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in hW:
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
 back=bytes(out);again,_c,_s,_l=dJ(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def nB(seq,line_size=64,alphabet_mode="primary",jn=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ih(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,os(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  p3=(data_bits+7)//8;data_bytes=dict_bytes+p3
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(p3*8-data_bits)).to_bytes(p3,"big")if p3 else b""
  else:
   sym=bytes(p3)
  payload=dictionary+sym;byte_pad=p3*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kT=(f"-----begin {member_name}-----")
  kM=(f"-----end {member_name}-----")
 else:
  kT=(f"-----BEGIN {member_name}-----")
  kM=(f"-----END {member_name}-----")
 kS=kT.encode()+eol;kL=kM.encode()+eol
 tp,mw,stats,lines=gX(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,pe,u_count,x_count,octal_digit_count,
  kZ,kC,pE,lQ,max_line_len,mean_line_len
  ,nS,pZ,sK)=stats
 pC=len(lines)
 r1=container_mode in("no_header_footer","header_footer_excluded")
 mT=b""if r1 else kS
 mU=b""if r1 else kL;body=tp+(eol if lines else b"")
 text=mT+body+mU
 split={"header":0 if r1 else 8*len(kT),"header_crlf":0 if
  r1 else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*pe,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  nS,"other_body_chars":8*sK,"line_crlfs":8*len(eol)*
  pE,"final_crlf":8*len(eol)if lines else 0,"footer":0 if r1
  else 8*len(kM),"footer_crlf":0 if r1 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jp=data_bits;kR=total-jp;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not r1:
   if not raw.startswith(kS):
    ok=False
   raw=raw[len(kS):]
   if not raw.endswith(kL):
    ok=False
   raw=raw[:len(raw)-len(kL)]if kL else raw
  iZ=raw
  if iZ!=body:
   ok=False
  jo=dn(iZ,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if jo is None:
   ok=False;jo=b""
  mH=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jo)!=mH:
   ok=False
  if alphabet_mode=="check":
   if len(jo)<4:
    ok=False;jo=b""
   else:
    body,chk=(jo[:-4],jo[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jo=body
  if jo!=payload:
   ok=False
  if len(jo)!=data_bytes:
   ok=False
  fork=jo
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gF=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gF-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mv=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mv+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mv))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kR/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kR\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pH=((0,n,"octal",data_mode,n,8*len(kS),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kT,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pC,len(kS),mw,pE,byte_pad,len
  (text),mw,pC,kZ,len(kL),len(
  kL),len(text),line_size,data_mode,len(kS),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kT.encode()),tuple(kM.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kS)),("data_bytes",data_bytes),("lines",
  pC),("encoded_chars",mw),("line_breaks",pE),(
  "escape_count",kZ),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",pe)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",kC),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  nS),("digit_distribution",pZ),("other_body_chars",
  sK),("body_chars",mw))
 return{"total":total,"header":kR,"preamble":kR,
  "payload":jp,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pH,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pE,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kR,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pE,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pE,"archive_pad_bytes":pE,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pC,mw,pE,mw),
  "trailer_hex":(tuple(kL),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kS),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kS),"main_block":len
  (kS),"file_block":len(kS),"archive_block_bytes":len(
  kS)+len(kL),"dir_offset":len(kS),
  "dir_length":pC,"offsets":(len(kS),),"header_bytes":
  kS,"octal_text":text,"escape_chars":kZ,"octal_data":
  payload,"octal_encoded":tp}
en=("octalesc",)
def jT(byte,mode):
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
def gV(data,mode):
 return"".join(jT(byte,mode)for byte in data).encode("ascii")
def h5(mode):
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
def ob(raw,mode):
 nC=mode in en;dist=[0]*(8 if nC else 16);ent=0
 first= -1;dollar=0;quote=0;ol=0;u_count=0;x_count=0;k4=0;o1=0
 pat=h5(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);ol+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if nC:
    k4+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    o1+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-ol-u_count-x_count-k4-o1
 return(dollar,quote,ol,u_count,x_count,k4,ent,first,
  o1,tuple(dist),other)
def e6(data,mode,line_size,eol):
 raw=gV(data,mode)
 (dollar,quote,ol,u_count,x_count,k4,ent,first,o1,
  dist,other)=ob(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=jT(byte,mode).encode("ascii")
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
 pE=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,ol,u_count,x_count,k4,ent,first,
  pE,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,o1,dist,other)
 return body,encoded_chars,stats,lines
def jS(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return e6(data,alphabet_mode,line_size,eol)
def ev(body,mode,line_size,eol,pb):
 if not body:
  return b""if not pb else None
 q4=[];pos=0
 for idx,ln in enumerate(pb):
  td=body[pos:pos+ln]
  if len(td)!=ln:
   return None
  pos+=ln;q4.append(td)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in q4:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(q4)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=h5(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in en:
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
 back=bytes(out);again,_c,_s,_l=e6(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def rw(seq,line_size=64,alphabet_mode="primary",jn=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ih(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,os(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  p3=(data_bits+7)//8;data_bytes=dict_bytes+p3
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(p3*8-data_bits)).to_bytes(p3,"big")if p3 else b""
  else:
   sym=bytes(p3)
  payload=dictionary+sym;byte_pad=p3*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kT=(f"-----begin {member_name}-----")
  kM=(f"-----end {member_name}-----")
 else:
  kT=(f"-----BEGIN {member_name}-----")
  kM=(f"-----END {member_name}-----")
 kS=kT.encode()+eol;kL=kM.encode()+eol
 tp,mw,stats,lines=jS(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,pe,u_count,x_count,octal_digit_count,
  kZ,kC,pE,lQ,max_line_len,mean_line_len
  ,nS,pZ,sK)=stats
 pC=len(lines)
 r1=container_mode in("no_header_footer","header_footer_excluded")
 mT=b""if r1 else kS
 mU=b""if r1 else kL;body=tp+(eol if lines else b"")
 text=mT+body+mU
 split={"header":0 if r1 else 8*len(kT),"header_crlf":0 if
  r1 else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*pe,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  nS,"other_body_chars":8*sK,"line_crlfs":8*len(eol)*
  pE,"final_crlf":8*len(eol)if lines else 0,"footer":0 if r1
  else 8*len(kM),"footer_crlf":0 if r1 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jp=data_bits;kR=total-jp;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not r1:
   if not raw.startswith(kS):
    ok=False
   raw=raw[len(kS):]
   if not raw.endswith(kL):
    ok=False
   raw=raw[:len(raw)-len(kL)]if kL else raw
  iZ=raw
  if iZ!=body:
   ok=False
  jo=ev(iZ,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if jo is None:
   ok=False;jo=b""
  mH=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jo)!=mH:
   ok=False
  if alphabet_mode=="check":
   if len(jo)<4:
    ok=False;jo=b""
   else:
    body,chk=(jo[:-4],jo[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jo=body
  if jo!=payload:
   ok=False
  if len(jo)!=data_bytes:
   ok=False
  fork=jo
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gF=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gF-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mv=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mv+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mv))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kR/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kR\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pH=((0,n,"hex",data_mode,n,8*len(kS),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kT,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pC,len(kS),mw,pE,byte_pad,len
  (text),mw,pC,kZ,len(kL),len(
  kL),len(text),line_size,data_mode,len(kS),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kT.encode()),tuple(kM.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kS)),("data_bytes",data_bytes),("lines",
  pC),("encoded_chars",mw),("line_breaks",pE),(
  "escape_count",kZ),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",pe)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",kC),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  nS),("digit_distribution",pZ),("other_body_chars",
  sK),("body_chars",mw))
 return{"total":total,"header":kR,"preamble":kR,
  "payload":jp,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pH,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pE,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kR,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pE,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pE,"archive_pad_bytes":pE,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pC,mw,pE,mw),
  "trailer_hex":(tuple(kL),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kS),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kS),"main_block":len
  (kS),"file_block":len(kS),"archive_block_bytes":len(
  kS)+len(kL),"dir_offset":len(kS),
  "dir_length":pC,"offsets":(len(kS),),"header_bytes":
  kS,"hex_text":text,"escape_chars":kZ,"hex_data":
  payload,"hex_encoded":tp}
gM=("primary","boundary","check","minimal","prefix0b",
 "grouped","chrprint")
cY=("octalesc",)
def f7(byte,mode):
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
def eq(data,mode):
 return"".join(f7(byte,mode)for byte in data).encode("ascii")
def e0(mode):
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
def f5(m,mode):
 if mode=="grouped":
  return m.group(1)+m.group(2)
 return m.group(1)
def hY(raw,mode):
 ki=mode in gM;nC=mode in cY
 if ki:
  dist=[0]*2
 elif nC:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;b_count=0;one_count=0;ol=0;zero_count=0;x_count=0
 k4=0;o1=0;iG=0;pat=e0(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=f5(m,mode);b_count+=token.count(98)
   ol+=token.count(92);x_count+=token.count(120)
   if ki:
    iG+=len(digits);zero_count+=digits.count(48)
    one_count+=digits.count(49);dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif nC:
    k4+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    o1+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-b_count-one_count-ol-zero_count-x_count-k4\
  -o1
 return(b_count,one_count,ol,zero_count,x_count,k4,ent,
  first,o1,tuple(dist),other,iG)
def dk(data,mode,line_size,eol):
 raw=eq(data,mode)
 (b_count,one_count,ol,zero_count,x_count,k4,ent,first,
  o1,dist,other,iG)=hY(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=f7(byte,mode).encode("ascii")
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
 pE=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(b_count,one_count,ol,zero_count,x_count,k4,ent,
  first,pE,encoded_chars,max(phys)if phys else 0,round(sum(phys)/
  len(phys),12)if phys else 0.0,o1,dist,other,iG)
 return body,encoded_chars,stats,lines
def f6(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dk(data,alphabet_mode,line_size,eol)
def cZ(body,mode,line_size,eol,pb):
 if not body:
  return b""if not pb else None
 q4=[];pos=0
 for idx,ln in enumerate(pb):
  td=body[pos:pos+ln]
  if len(td)!=ln:
   return None
  pos+=ln;q4.append(td)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in q4:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(q4)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=e0(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=f5(m,mode)
   if mode in gM:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in cY:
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
 back=bytes(out);again,_c,_s,_l=dk(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def kh(seq,line_size=64,alphabet_mode="primary",jn=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ih(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,os(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  p3=(data_bits+7)//8;data_bytes=dict_bytes+p3
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(p3*8-data_bits)).to_bytes(p3,"big")if p3 else b""
  else:
   sym=bytes(p3)
  payload=dictionary+sym;byte_pad=p3*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kT=(f"-----begin {member_name}-----")
  kM=(f"-----end {member_name}-----")
 else:
  kT=(f"-----BEGIN {member_name}-----")
  kM=(f"-----END {member_name}-----")
 kS=kT.encode()+eol;kL=kM.encode()+eol
 tp,mw,stats,lines=f6(payload,alphabet_mode,
  line_size,eol)
 (b_count,one_count,pe,zero_count,x_count,octal_digit_count,
  kZ,kC,pE,lQ,max_line_len,mean_line_len
  ,nS,pZ,sK,binary_digit_count)=stats
 pC=len(lines)
 r1=container_mode in("no_header_footer","header_footer_excluded")
 mT=b""if r1 else kS
 mU=b""if r1 else kL;body=tp+(eol if lines else b"")
 text=mT+body+mU
 split={"header":0 if r1 else 8*len(kT),"header_crlf":0 if
  r1 else 8*len(eol),"b_chars":8*b_count,"one_bit_chars":8*
  one_count,"backslash_chars":8*pe,"zero_bit_chars":8*zero_count,
  "x_chars":8*x_count,"octal_digit_chars":8*octal_digit_count,
  "hex_digit_chars":8*nS,"other_body_chars":8*sK,
  "line_crlfs":8*len(eol)*pE,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if r1 else 8*len(kM),"footer_crlf":0 if
  r1 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jp=data_bits;kR=total-jp;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not r1:
   if not raw.startswith(kS):
    ok=False
   raw=raw[len(kS):]
   if not raw.endswith(kL):
    ok=False
   raw=raw[:len(raw)-len(kL)]if kL else raw
  iZ=raw
  if iZ!=body:
   ok=False
  jo=cZ(iZ,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if jo is None:
   ok=False;jo=b""
  mH=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jo)!=mH:
   ok=False
  if alphabet_mode=="check":
   if len(jo)<4:
    ok=False;jo=b""
   else:
    body,chk=(jo[:-4],jo[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jo=body
  if jo!=payload:
   ok=False
  if len(jo)!=data_bytes:
   ok=False
  fork=jo
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gF=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gF-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mv=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mv+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mv))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kR/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kR\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pH=((0,n,"binary",data_mode,n,8*len(kS),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kT,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pC,len(kS),mw,pE,byte_pad,len
  (text),mw,pC,kZ,len(kL),len(
  kL),len(text),line_size,data_mode,len(kS),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kT.encode()),tuple(kM.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kS)),("data_bytes",data_bytes),("lines",
  pC),("encoded_chars",mw),("line_breaks",pE),(
  "escape_count",kZ),("text_bytes",len(text)),("b_count",b_count
  ),("one_count",one_count),("backslash_count",pe),("zero_count",
  zero_count),("x_count",x_count),("octal_digit_count",octal_digit_count)
  ,("first_escape_pos",kC),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",nS),(
  "digit_distribution",pZ),("other_body_chars",sK),(
  "body_chars",mw),("binary_digit_count",binary_digit_count))
 return{"total":total,"header":kR,"preamble":kR,
  "payload":jp,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pH,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pE,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kR,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pE,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pE,"archive_pad_bytes":pE,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pC,mw,pE,mw),
  "trailer_hex":(tuple(kL),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kS),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kS),"main_block":len
  (kS),"file_block":len(kS),"archive_block_bytes":len(
  kS)+len(kL),"dir_offset":len(kS),
  "dir_length":pC,"offsets":(len(kS),),"header_bytes":
  kS,"binary_text":text,"escape_chars":kZ,"binary_data"
  :payload,"binary_encoded":tp}
fO=("primary","boundary","check","minimal","chrprint")
cG=("primary","boundary","check","minimal","chrprint",
 "dent")
cq=("binesc",)
cH=("octalesc",)
def e5(byte,mode):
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
def dG(data,mode):
 return"".join(e5(byte,mode)for byte in data).encode("ascii"
  )
def es(mode):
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
def e3(m,mode):
 return m.group(1)
def gQ(raw,mode):
 iT=mode in cG;ki=mode in cq
 nC=mode in cH
 if iT:
  dist=[0]*10
 elif ki:
  dist=[0]*2
 elif nC:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;d_count=0;decimal_digit_count=0;ol=0;binary_digit_count=0
 x_count=0;k4=0;o1=0;pat=es(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=e3(m,mode);d_count+=token.count(100)
   ol+=token.count(92);x_count+=token.count(120)
   if iT:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif ki:
    binary_digit_count+=len(digits);dist[0]+=digits.count(48)
    dist[1]+=digits.count(49)
   elif nC:
    k4+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    o1+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-d_count-decimal_digit_count-ol-binary_digit_count-x_count\
  -k4-o1
 total_digit_count=decimal_digit_count+binary_digit_count+k4+o1
 return(d_count,decimal_digit_count,ol,binary_digit_count,x_count,
  k4,ent,first,o1,tuple(dist),other,total_digit_count)
def c4(data,mode,line_size,eol):
 raw=dG(data,mode)
 (d_count,decimal_digit_count,ol,binary_digit_count,x_count,
  k4,ent,first,o1,dist,other,total_digit_count)=gQ(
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
 pE=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(d_count,decimal_digit_count,ol,binary_digit_count,x_count,
  k4,ent,first,pE,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,o1,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def e4(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return c4(data,alphabet_mode,line_size,eol)
def cM(body,mode,line_size,eol,pb):
 if not body:
  return b""if not pb else None
 q4=[];pos=0
 for idx,ln in enumerate(pb):
  td=body[pos:pos+ln]
  if len(td)!=ln:
   return None
  pos+=ln;q4.append(td)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in q4:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(q4)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=es(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=e3(m,mode)
   if mode in fO:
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
 back=bytes(out);again,_c,_s,_l=c4(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def iS(seq,line_size=64,alphabet_mode="primary",jn=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ih(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,os(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  p3=(data_bits+7)//8;data_bytes=dict_bytes+p3
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(p3*8-data_bits)).to_bytes(p3,"big")if p3 else b""
  else:
   sym=bytes(p3)
  payload=dictionary+sym;byte_pad=p3*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kT=(f"-----begin {member_name}-----")
  kM=(f"-----end {member_name}-----")
 else:
  kT=(f"-----BEGIN {member_name}-----")
  kM=(f"-----END {member_name}-----")
 kS=kT.encode()+eol;kL=kM.encode()+eol
 tp,mw,stats,lines=e4(payload,alphabet_mode,
  line_size,eol)
 (d_count,decimal_digit_count,pe,binary_digit_count,x_count,
  octal_digit_count,kZ,kC,pE,lQ,
  max_line_len,mean_line_len,nS,pZ,sK,
  total_digit_count)=stats
 pC=len(lines)
 r1=container_mode in("no_header_footer","header_footer_excluded")
 mT=b""if r1 else kS
 mU=b""if r1 else kL;body=tp+(eol if lines else b"")
 text=mT+body+mU
 split={"header":0 if r1 else 8*len(kT),"header_crlf":0 if
  r1 else 8*len(eol),"d_chars":8*d_count,"decimal_digit_chars":8*
  decimal_digit_count,"backslash_chars":8*pe,"binary_digit_chars":
  8*binary_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*nS,"other_body_chars":8*
  sK,"line_crlfs":8*len(eol)*pE,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if r1 else 8*len(kM),
  "footer_crlf":0 if r1 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jp=data_bits;kR=total-jp;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not r1:
   if not raw.startswith(kS):
    ok=False
   raw=raw[len(kS):]
   if not raw.endswith(kL):
    ok=False
   raw=raw[:len(raw)-len(kL)]if kL else raw
  iZ=raw
  if iZ!=body:
   ok=False
  jo=cM(iZ,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if jo is None:
   ok=False;jo=b""
  mH=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jo)!=mH:
   ok=False
  if alphabet_mode=="check":
   if len(jo)<4:
    ok=False;jo=b""
   else:
    body,chk=(jo[:-4],jo[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jo=body
  if jo!=payload:
   ok=False
  if len(jo)!=data_bytes:
   ok=False
  fork=jo
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gF=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gF-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mv=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mv+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mv))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kR/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kR\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pH=((0,n,"decimal",data_mode,n,8*len(kS),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kT,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pC,len(kS),mw,pE,byte_pad,len
  (text),mw,pC,kZ,len(kL),len(
  kL),len(text),line_size,data_mode,len(kS),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kT.encode()),tuple(kM.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kS)),("data_bytes",data_bytes),("lines",
  pC),("encoded_chars",mw),("line_breaks",pE),(
  "escape_count",kZ),("text_bytes",len(text)),("d_count",d_count
  ),("decimal_digit_count",decimal_digit_count),("backslash_count",
  pe),("binary_digit_count",binary_digit_count),("x_count",x_count
  ),("octal_digit_count",octal_digit_count),("first_escape_pos",
  kC),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",nS),("digit_distribution",
  pZ),("other_body_chars",sK),("body_chars",mw),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":kR,"preamble":kR,
  "payload":jp,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pH,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pE,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kR,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pE,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pE,"archive_pad_bytes":pE,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pC,mw,pE,mw),
  "trailer_hex":(tuple(kL),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kS),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kS),"main_block":len
  (kS),"file_block":len(kS),"archive_block_bytes":len(
  kS)+len(kL),"dir_offset":len(kS),
  "dir_length":pC,"offsets":(len(kS),),"header_bytes":
  kS,"decimal_text":text,"escape_chars":kZ,
  "decimal_data":payload,"decimal_encoded":tp}
fV=("primary","boundary","check","minimal","chrprint")
cK=("primary","boundary","check","minimal","chrprint")
b3=("descesc","dent")
ct=("binesc",)
cL=("octalesc",)
def fj(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def eB(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def fm(byte,mode):
 if mode=="minimal":
  return"\\t"+eB(byte)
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
  return"\\t"+fj(byte)
 return"\\t"+fj(byte)
def dO(data,mode):
 return"".join(fm(byte,mode)for byte in data).encode("ascii"
  )
def eC(mode):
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
def dv(m,mode):
 return m.group(1)
def g5(raw,mode):
 jE=mode in cK
 iT=mode in b3
 ki=mode in ct;nC=mode in cL
 if jE:
  dist=[0]*3
 elif iT:
  dist=[0]*10
 elif ki:
  dist=[0]*2
 elif nC:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;t_count=0;ternary_digit_count=0;ol=0;decimal_digit_count=0
 x_count=0;k4=0;o1=0;pat=eC(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=dv(m,mode)
   t_count+=token.count(116);ol+=token.count(92);x_count+=token.count(120)
   if jE:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif iT:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif ki:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif nC:
    k4+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    o1+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-t_count-ternary_digit_count-ol-decimal_digit_count\
  -x_count-k4-o1
 total_digit_count=ternary_digit_count+decimal_digit_count+k4+o1
 return(t_count,ternary_digit_count,ol,decimal_digit_count,x_count
  ,k4,ent,first,o1,tuple(dist),other,total_digit_count)
def c9(data,mode,line_size,eol):
 raw=dO(data,mode)
 (t_count,ternary_digit_count,ol,decimal_digit_count,x_count,
  k4,ent,first,o1,dist,other,total_digit_count)=g5(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=fm(byte,mode).encode("ascii")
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
 pE=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(t_count,ternary_digit_count,ol,decimal_digit_count,x_count
  ,k4,ent,first,pE,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,o1,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def fk(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return c9(data,alphabet_mode,line_size,eol)
def cP(body,mode,line_size,eol,pb):
 if not body:
  return b""if not pb else None
 q4=[];pos=0
 for idx,ln in enumerate(pb):
  td=body[pos:pos+ln]
  if len(td)!=ln:
   return None
  pos+=ln;q4.append(td)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in q4:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(q4)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=eC(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=dv(m,mode)
   if mode in fV:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in ct:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in cL:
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
 back=bytes(out);again,_c,_s,_l=c9(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def jD(seq,line_size=64,alphabet_mode="primary",jn=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ih(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,os(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  p3=(data_bits+7)//8;data_bytes=dict_bytes+p3
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(p3*8-data_bits)).to_bytes(p3,"big")if p3 else b""
  else:
   sym=bytes(p3)
  payload=dictionary+sym;byte_pad=p3*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kT=(f"-----begin {member_name}-----")
  kM=(f"-----end {member_name}-----")
 else:
  kT=(f"-----BEGIN {member_name}-----")
  kM=(f"-----END {member_name}-----")
 kS=kT.encode()+eol;kL=kM.encode()+eol
 tp,mw,stats,lines=fk(payload,alphabet_mode,
  line_size,eol)
 (t_count,ternary_digit_count,pe,decimal_digit_count,x_count,
  octal_digit_count,kZ,kC,pE,lQ,
  max_line_len,mean_line_len,nS,pZ,sK,
  total_digit_count)=stats
 pC=len(lines)
 r1=container_mode in("no_header_footer","header_footer_excluded")
 mT=b""if r1 else kS
 mU=b""if r1 else kL;body=tp+(eol if lines else b"")
 text=mT+body+mU
 split={"header":0 if r1 else 8*len(kT),"header_crlf":0 if
  r1 else 8*len(eol),"t_chars":8*t_count,"ternary_digit_chars":8*
  ternary_digit_count,"backslash_chars":8*pe,"decimal_digit_chars"
  :8*decimal_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*nS,"other_body_chars":8*
  sK,"line_crlfs":8*len(eol)*pE,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if r1 else 8*len(kM),
  "footer_crlf":0 if r1 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jp=data_bits;kR=total-jp;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not r1:
   if not raw.startswith(kS):
    ok=False
   raw=raw[len(kS):]
   if not raw.endswith(kL):
    ok=False
   raw=raw[:len(raw)-len(kL)]if kL else raw
  iZ=raw
  if iZ!=body:
   ok=False
  jo=cP(iZ,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if jo is None:
   ok=False;jo=b""
  mH=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jo)!=mH:
   ok=False
  if alphabet_mode=="check":
   if len(jo)<4:
    ok=False;jo=b""
   else:
    body,chk=(jo[:-4],jo[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jo=body
  if jo!=payload:
   ok=False
  if len(jo)!=data_bytes:
   ok=False
  fork=jo
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gF=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gF-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mv=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mv+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mv))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kR/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kR\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pH=((0,n,"ternary",data_mode,n,8*len(kS),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kT,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pC,len(kS),mw,pE,byte_pad,len
  (text),mw,pC,kZ,len(kL),len(
  kL),len(text),line_size,data_mode,len(kS),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kT.encode()),tuple(kM.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kS)),("data_bytes",data_bytes),("lines",
  pC),("encoded_chars",mw),("line_breaks",pE),(
  "escape_count",kZ),("text_bytes",len(text)),("t_count",t_count
  ),("ternary_digit_count",ternary_digit_count),("backslash_count",
  pe),("decimal_digit_count",decimal_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  kC),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",nS),("digit_distribution",
  pZ),("other_body_chars",sK),("body_chars",mw),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":kR,"preamble":kR,
  "payload":jp,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pH,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pE,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kR,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pE,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pE,"archive_pad_bytes":pE,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pC,mw,pE,mw),
  "trailer_hex":(tuple(kL),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kS),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kS),"main_block":len
  (kS),"file_block":len(kS),"archive_block_bytes":len(
  kS)+len(kL),"dir_offset":len(kS),
  "dir_length":pC,"offsets":(len(kS),),"header_bytes":
  kS,"ternary_text":text,"escape_chars":kZ,
  "ternary_data":payload,"ternary_encoded":tp}
dF=("primary","boundary","check","minimal","chrprint")
bV=("primary","boundary","check","minimal",
 "chrprint")
bL=("ternesc",)
bK=("descesc","dent")
bP=("binesc",)
bW=("octalesc",)
def do(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def c6(byte):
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
def dq(byte,mode):
 if mode=="minimal":
  return"\\q"+c6(byte)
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
  return"\\q"+do(byte)
 return"\\q"+do(byte)
def cN(data,mode):
 return"".join(dq(byte,mode)for byte in data).encode(
  "ascii")
def c7(mode):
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
def cu(m,mode):
 return m.group(1)
def ey(raw,mode):
 fI=mode in bV
 jE=mode in bL
 iT=mode in bK
 ki=mode in bP
 nC=mode in bW
 if fI:
  dist=[0]*4
 elif jE:
  dist=[0]*3
 elif iT:
  dist=[0]*10
 elif ki:
  dist=[0]*2
 elif nC:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;q_count=0;quaternary_digit_count=0;ol=0;ternary_digit_count=0
 x_count=0;k4=0;o1=0;pat=c7(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=cu(m,mode)
   q_count+=token.count(113);ol+=token.count(92);x_count+=token.count(120)
   if fI:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif jE:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif iT:
    for c in digits:
     dist[c-48]+=1
   elif ki:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif nC:
    k4+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    o1+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-q_count-quaternary_digit_count-ol-ternary_digit_count\
  -x_count-k4-o1
 total_digit_count=quaternary_digit_count+ternary_digit_count+k4\
  +o1
 return(q_count,quaternary_digit_count,ol,ternary_digit_count,
  x_count,k4,ent,first,o1,tuple(dist),other,
  total_digit_count)
def ce(data,mode,line_size,eol):
 raw=cN(data,mode)
 (q_count,quaternary_digit_count,ol,ternary_digit_count,x_count,
  k4,ent,first,o1,dist,other,total_digit_count)=ey(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=dq(byte,mode).encode("ascii")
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
 pE=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(q_count,quaternary_digit_count,ol,ternary_digit_count,
  x_count,k4,ent,first,pE,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,o1,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def dp(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return ce(data,alphabet_mode,line_size,eol)
def bX(body,mode,line_size,eol,pb):
 if not body:
  return b""if not pb else None
 q4=[];pos=0
 for idx,ln in enumerate(pb):
  td=body[pos:pos+ln]
  if len(td)!=ln:
   return None
  pos+=ln;q4.append(td)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in q4:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(q4)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=c7(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=cu(m,mode)
   if mode in dF:
    value=int(digits,4)
   elif mode in bL:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in bP:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in bW:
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
 back=bytes(out);again,_c,_s,_l=ce(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def fH(seq,line_size=64,alphabet_mode="primary",jn
 ="primary",line_mode="crlf",label_mode="primary",container_mode=
 "primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ih(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,os(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  p3=(data_bits+7)//8;data_bytes=dict_bytes+p3
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(p3*8-data_bits)).to_bytes(p3,"big")if p3 else b""
  else:
   sym=bytes(p3)
  payload=dictionary+sym;byte_pad=p3*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kT=(f"-----begin {member_name}-----")
  kM=(f"-----end {member_name}-----")
 else:
  kT=(f"-----BEGIN {member_name}-----")
  kM=(f"-----END {member_name}-----")
 kS=kT.encode()+eol;kL=kM.encode()+eol
 tp,mw,stats,lines=dp(payload,alphabet_mode,
  line_size,eol)
 (q_count,quaternary_digit_count,pe,ternary_digit_count,x_count,
  octal_digit_count,kZ,kC,pE,lQ,
  max_line_len,mean_line_len,nS,pZ,sK,
  total_digit_count)=stats
 pC=len(lines)
 r1=container_mode in("no_header_footer","header_footer_excluded")
 mT=b""if r1 else kS
 mU=b""if r1 else kL;body=tp+(eol if lines else b"")
 text=mT+body+mU
 split={"header":0 if r1 else 8*len(kT),"header_crlf":0 if
  r1 else 8*len(eol),"q_chars":8*q_count,"quaternary_digit_chars":8
  *quaternary_digit_count,"backslash_chars":8*pe,
  "ternary_digit_chars":8*ternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*nS,
  "other_body_chars":8*sK,"line_crlfs":8*len(eol)*pE,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if r1 else 8*
  len(kM),"footer_crlf":0 if r1 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jp=data_bits;kR=total-jp;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not r1:
   if not raw.startswith(kS):
    ok=False
   raw=raw[len(kS):]
   if not raw.endswith(kL):
    ok=False
   raw=raw[:len(raw)-len(kL)]if kL else raw
  iZ=raw
  if iZ!=body:
   ok=False
  jo=bX(iZ,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if jo is None:
   ok=False;jo=b""
  mH=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jo)!=mH:
   ok=False
  if alphabet_mode=="check":
   if len(jo)<4:
    ok=False;jo=b""
   else:
    body,chk=(jo[:-4],jo[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jo=body
  if jo!=payload:
   ok=False
  if len(jo)!=data_bytes:
   ok=False
  fork=jo
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gF=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gF-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mv=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mv+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mv))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kR/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kR\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pH=((0,n,"quaternary",data_mode,n,8*len(kS),8*data_bytes
  ,byte_pad,data_bytes),)
 header_vals=(kT,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pC,len(kS),mw,pE,byte_pad,len
  (text),mw,pC,kZ,len(kL),len(
  kL),len(text),line_size,data_mode,len(kS),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kT.encode()),tuple(kM.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kS)),("data_bytes",data_bytes),("lines",
  pC),("encoded_chars",mw),("line_breaks",pE),(
  "escape_count",kZ),("text_bytes",len(text)),("q_count",q_count
  ),("quaternary_digit_count",quaternary_digit_count),("backslash_count",
  pe),("ternary_digit_count",ternary_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  kC),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",nS),("digit_distribution",
  pZ),("other_body_chars",sK),("body_chars",mw),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":kR,"preamble":kR,
  "payload":jp,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pH,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pE,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kR,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pE,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pE,"archive_pad_bytes":pE,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pC,mw,pE,mw),
  "trailer_hex":(tuple(kL),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kS),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kS),"main_block":len
  (kS),"file_block":len(kS),"archive_block_bytes":len(
  kS)+len(kL),"dir_offset":len(kS),
  "dir_length":pC,"offsets":(len(kS),),"header_bytes":
  kS,"quaternary_text":text,"escape_chars":kZ,
  "quaternary_data":payload,"quaternary_encoded":tp}
fT=("primary","boundary","check","minimal","chrprint")
cI=("primary","boundary","check","minimal","chrprint")
bM=("quatesc",)
b2=("ternesc",)
b1=("descesc","dent")
cr=("binesc",)
cJ=("octalesc",)
def fc(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def ez(byte):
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
def bY(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def fe(byte,mode):
 if mode=="minimal":
  return"\\5"+ez(byte)
 if mode=="quatesc":
  return"\\q"+bJ(byte)
 if mode=="ternesc":
  return"\\t"+bY(byte)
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
  return"\\5"+fc(byte)
 return"\\5"+fc(byte)
def dL(data,mode):
 return"".join(fe(byte,mode)for byte in data).encode("ascii"
  )
def eA(mode):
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
def dr(m,mode):
 return m.group(1)
def gZ(raw,mode):
 jt=mode in cI
 fI=mode in bM
 jE=mode in b2
 iT=mode in b1
 ki=mode in cr;nC=mode in cJ
 if jt:
  dist=[0]*5
 elif fI:
  dist=[0]*4
 elif jE:
  dist=[0]*3
 elif iT:
  dist=[0]*10
 elif ki:
  dist=[0]*2
 elif nC:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;five_count=0;senary_digit_count=0;ol=0
 quaternary_digit_count=0;x_count=0;k4=0;o1=0
 pat=eA(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=dr(m,mode)
   if jt:
    five_count+=token.count(53)
   ol+=token.count(92);x_count+=token.count(120)
   if jt:
    senary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif fI:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif jE:
    for c in digits:
     dist[c-48]+=1
   elif iT:
    for c in digits:
     dist[c-48]+=1
   elif ki:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif nC:
    k4+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    o1+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-five_count-senary_digit_count-ol-quaternary_digit_count\
  -x_count-k4-o1
 total_digit_count=senary_digit_count+quaternary_digit_count+k4+o1
 return(five_count,senary_digit_count,ol,quaternary_digit_count,
  x_count,k4,ent,first,o1,tuple(dist),other,
  total_digit_count)
def c8(data,mode,line_size,eol):
 raw=dL(data,mode)
 (five_count,senary_digit_count,ol,quaternary_digit_count,x_count,
  k4,ent,first,o1,dist,other,total_digit_count)=gZ(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=fe(byte,mode).encode("ascii")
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
 pE=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(five_count,senary_digit_count,ol,quaternary_digit_count,
  x_count,k4,ent,first,pE,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,o1,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def fd(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return c8(data,alphabet_mode,line_size,eol)
def cO(body,mode,line_size,eol,pb):
 if not body:
  return b""if not pb else None
 q4=[];pos=0
 for idx,ln in enumerate(pb):
  td=body[pos:pos+ln]
  if len(td)!=ln:
   return None
  pos+=ln;q4.append(td)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in q4:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(q4)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=eA(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=dr(m,mode)
   if mode in fT:
    value=int(digits,5)
   elif mode in bM:
    value=int(digits,4)
   elif mode in b2:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in cr:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in cJ:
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
def jr(seq,line_size=64,alphabet_mode="primary",jn=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ih(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,os(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  p3=(data_bits+7)//8;data_bytes=dict_bytes+p3
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(p3*8-data_bits)).to_bytes(p3,"big")if p3 else b""
  else:
   sym=bytes(p3)
  payload=dictionary+sym;byte_pad=p3*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kT=(f"-----begin {member_name}-----")
  kM=(f"-----end {member_name}-----")
 else:
  kT=(f"-----BEGIN {member_name}-----")
  kM=(f"-----END {member_name}-----")
 kS=kT.encode()+eol;kL=kM.encode()+eol
 tp,mw,stats,lines=fd(payload,alphabet_mode,
  line_size,eol)
 (five_count,senary_digit_count,pe,quaternary_digit_count,x_count,
  octal_digit_count,kZ,kC,pE,lQ,
  max_line_len,mean_line_len,nS,pZ,sK,
  total_digit_count)=stats
 pC=len(lines)
 r1=container_mode in("no_header_footer","header_footer_excluded")
 mT=b""if r1 else kS
 mU=b""if r1 else kL;body=tp+(eol if lines else b"")
 text=mT+body+mU
 split={"header":0 if r1 else 8*len(kT),"header_crlf":0 if
  r1 else 8*len(eol),"five_chars":8*five_count,"senary_digit_chars"
  :8*senary_digit_count,"backslash_chars":8*pe,
  "quaternary_digit_chars":8*quaternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*nS,
  "other_body_chars":8*sK,"line_crlfs":8*len(eol)*pE,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if r1 else 8*
  len(kM),"footer_crlf":0 if r1 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jp=data_bits;kR=total-jp;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not r1:
   if not raw.startswith(kS):
    ok=False
   raw=raw[len(kS):]
   if not raw.endswith(kL):
    ok=False
   raw=raw[:len(raw)-len(kL)]if kL else raw
  iZ=raw
  if iZ!=body:
   ok=False
  jo=cO(iZ,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if jo is None:
   ok=False;jo=b""
  mH=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jo)!=mH:
   ok=False
  if alphabet_mode=="check":
   if len(jo)<4:
    ok=False;jo=b""
   else:
    body,chk=(jo[:-4],jo[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jo=body
  if jo!=payload:
   ok=False
  if len(jo)!=data_bytes:
   ok=False
  fork=jo
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gF=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gF-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mv=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mv+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mv))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kR/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kR\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pH=((0,n,"quinary",data_mode,n,8*len(kS),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kT,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pC,len(kS),mw,pE,byte_pad,len
  (text),mw,pC,kZ,len(kL),len(
  kL),len(text),line_size,data_mode,len(kS),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kT.encode()),tuple(kM.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kS)),("data_bytes",data_bytes),("lines",
  pC),("encoded_chars",mw),("line_breaks",pE),(
  "escape_count",kZ),("text_bytes",len(text)),("five_count",
  five_count),("senary_digit_count",senary_digit_count),(
  "backslash_count",pe),("quaternary_digit_count",
  quaternary_digit_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",kC),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  nS),("digit_distribution",pZ),("other_body_chars",
  sK),("body_chars",mw),("total_digit_count",
  total_digit_count))
 return{"total":total,"header":kR,"preamble":kR,
  "payload":jp,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pH,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pE,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kR,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pE,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pE,"archive_pad_bytes":pE,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pC,mw,pE,mw),
  "trailer_hex":(tuple(kL),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kS),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kS),"main_block":len
  (kS),"file_block":len(kS),"archive_block_bytes":len(
  kS)+len(kL),"dir_offset":len(kS),
  "dir_length":pC,"offsets":(len(kS),),"header_bytes":
  kS,"quinary_text":text,"escape_chars":kZ,
  "quinary_data":payload,"quinary_encoded":tp}
def cz(seq,line_size=64,alphabet_mode="primary",
 jn="primary",line_mode="crlf",label_mode="primary",
 container_mode="primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=ih(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,os(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  p3=(data_bits+7)//8;data_bytes=dict_bytes+p3
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(p3*8-data_bits)).to_bytes(p3,"big")if p3 else b""
  else:
   sym=bytes(p3)
  payload=dictionary+sym;byte_pad=p3*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kT=(f"-----begin {member_name}-----")
  kM=(f"-----end {member_name}-----")
 else:
  kT=(f"-----BEGIN {member_name}-----")
  kM=(f"-----END {member_name}-----")
 kS=kT.encode()+eol;kL=kM.encode()+eol
 tp,mw,stats,lines=bR(payload,
  alphabet_mode,line_size,eol)
 (x_marker_count,hexaquadragesary_digit_count,pe,
  pentaquadragesary_digit_count,x_count,octal_digit_count,kZ,
  kC,pE,lQ,max_line_len,mean_line_len,nS,
  pZ,sK,total_digit_count)=stats
 pC=len(lines)
 r1=container_mode in("no_header_footer","header_footer_excluded")
 mT=b""if r1 else kS
 mU=b""if r1 else kL;body=tp+(eol if lines else b"")
 text=mT+body+mU
 split={"header":0 if r1 else 8*len(kT),"header_crlf":0 if
  r1 else 8*len(eol),"x_marker_chars":8*x_marker_count,
  "hexaquadragesary_digit_chars":8*hexaquadragesary_digit_count,
  "backslash_chars":8*pe,"pentaquadragesary_digit_chars":8*
  pentaquadragesary_digit_count,"x_chars":8*x_count,"octal_digit_chars":8
  *octal_digit_count,"hex_digit_chars":8*nS,"other_body_chars":8*
  sK,"line_crlfs":8*len(eol)*pE,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if r1 else 8*len(kM),
  "footer_crlf":0 if r1 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 jp=data_bits;kR=total-jp;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not r1:
   if not raw.startswith(kS):
    ok=False
   raw=raw[len(kS):]
   if not raw.endswith(kL):
    ok=False
   raw=raw[:len(raw)-len(kL)]if kL else raw
  iZ=raw
  if iZ!=body:
   ok=False
  jo=bE(iZ,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if jo is None:
   ok=False;jo=b""
  mH=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jo)!=mH:
   ok=False
  if alphabet_mode=="check":
   if len(jo)<4:
    ok=False;jo=b""
   else:
    body,chk=(jo[:-4],jo[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jo=body
  if jo!=payload:
   ok=False
  if len(jo)!=data_bytes:
   ok=False
  fork=jo
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gF=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gF-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mv=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mv+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mv))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kR/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kR\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pH=((0,n,"icosididary",data_mode,n,8*len(kS),8*
  data_bytes,byte_pad,data_bytes),)
 header_vals=(kT,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pC,len(kS),mw,pE,byte_pad,len
  (text),mw,pC,kZ,len(kL),len(
  kL),len(text),line_size,data_mode,len(kS),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kT.encode()),tuple(kM.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kS)),("data_bytes",data_bytes),("lines",
  pC),("encoded_chars",mw),("line_breaks",pE),(
  "escape_count",kZ),("text_bytes",len(text)),("x_marker_count",
  x_marker_count),("hexaquadragesary_digit_count",
  hexaquadragesary_digit_count),("backslase_count",pe),(
  "pentaquadragesary_digit_count",pentaquadragesary_digit_count),(
  "x_count",x_count),("octal_digit_count",octal_digit_count),(
  "first_escape_pos",kC),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",nS),(
  "digit_distribution",pZ),("other_body_chars",sK),(
  "body_chars",mw),("total_digit_count",total_digit_count))
 return{"total":total,"header":kR,"preamble":kR,
  "payload":jp,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pH,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pE,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kR,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pE,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pE,"archive_pad_bytes":pE,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pC,mw,pE,mw),
  "trailer_hex":(tuple(kL),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kS),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kS),"main_block":len
  (kS),"file_block":len(kS),"archive_block_bytes":len(
  kS)+len(kL),"dir_offset":len(kS),
  "dir_length":pC,"offsets":(len(kS),),"header_bytes":
  kS,"hexaquadragesary_text":text,"escape_chars":kZ,
  "hexaquadragesary_data":payload,"hexaquadragesary_encoded":tp}
def bT(ids):
 key=tuple(ids)
 if key in fS:
  return fS[key]
 result=bf(list(ids));fS[key]=result
 return result
def bf(ids):
 freq=kN(ids);n,v=len(ids),len(freq);vk=vk_of(freq)
 freqs=list(freq.values());v1,v2=vk.get(1,0),vk.get(2,0)
 h=eS(freq)if n else 0.0;h_bits=h/math.log(2)
 ln_v=math.log(v)if v>1 else 0.0;even=ratio(h,ln_v)
 plugin=(r12(h),r12(h_bits),r12(h/math.log(10)),r12(math.exp(h))if n else
  0.0,r12(even),r12(1-even)if ln_v>0 else 0.0,r12(ln_v-h)if v else 0.0)
 core=cz(ids)
 bZ=float(cz(ids,alphabet_mode=
  "pentaquadragesc")["total"])
 b0=float(cz(ids,alphabet_mode=
  "tetraquadragesc")["total"])
 cF=float(cz(ids,alphabet_mode=
  "triquadragesc")["total"])
 cv=float(cz(ids,alphabet_mode=
  "duoquadragesc")["total"])
 cg=float(cz(ids,alphabet_mode=
  "henaquadragesc")["total"])
 dE=float(cz(ids,alphabet_mode=
  "quadragesc")["total"])
 cf=float(cz(ids,alphabet_mode=
  "enneatriacontesc")["total"])
 cC=float(cz(ids,alphabet_mode=
  "octatriacontesc")["total"])
 cj=float(cz(ids,alphabet_mode=
  "heptatriacontesc")["total"])
 cB=float(cz(ids,alphabet_mode=
  "hexatriacontesc")["total"])
 cm=float(cz(ids,alphabet_mode=
  "pentatriacontesc")["total"])
 co=float(cz(ids,alphabet_mode=
  "tetratriacontesc")["total"])
 cX=float(cz(ids,alphabet_mode=
  "tritriacontesc")["total"])
 dd=float(cz(ids,alphabet_mode=
  "dotriacontesc")["total"])
 cS=float(cz(ids,alphabet_mode=
  "hentriacontesc")["total"])
 el=float(cz(ids,alphabet_mode=
  "triacontesc")["total"])
 dz=float(cz(ids,alphabet_mode=
  "enneaicosesc")["total"])
 ee=float(cz(ids,alphabet_mode=
  "octaicosesc")["total"])
 dB=float(cz(ids,alphabet_mode=
  "heptaicosesc")["total"])
 d9=float(cz(ids,alphabet_mode=
  "hexaicosesc")["total"])
 dD=float(cz(ids,alphabet_mode=
  "pentaicosesc")["total"])
 cU=float(cz(ids,alphabet_mode=
  "icositetresc")["total"])
 dC=float(cz(ids,alphabet_mode=
  "icositriesc")["total"])
 ea=float(cz(ids,alphabet_mode=
  "icosididesc")["total"])
 eb=float(cz(ids,alphabet_mode=
  "icosihenesc")["total"])
 hs=float(cz(ids,alphabet_mode="icosaesc")[
  "total"])
 dW=float(cz(ids,alphabet_mode=
  "enneaesc")["total"])
 eQ=float(cz(ids,alphabet_mode="octaesc"
  )["total"])
 d7=float(cz(ids,alphabet_mode=
  "heptaesc")["total"])
 eJ=float(cz(ids,alphabet_mode="hexaesc"
  )["total"])
 ef=float(cz(ids,alphabet_mode=
  "pentaesc")["total"])
 ek=float(cz(ids,alphabet_mode=
  "tetraesc")["total"])
 fK=float(cz(ids,alphabet_mode="triesc")[
  "total"])
 fw=float(cz(ids,alphabet_mode="duoesc")[
  "total"])
 gK=float(cz(ids,alphabet_mode="unesc")[
  "total"])
 jj=float(cz(ids,alphabet_mode="nonesc")[
  "total"])
 gx=float(cz(ids,alphabet_mode="octesc")[
  "total"])
 fJ=float(cz(ids,alphabet_mode="septesc")
  ["total"])
 jv=float(cz(ids,alphabet_mode="senesc")[
  "total"])
 hD=float(jr(ids)["total"])
 eT=float(fH(ids)["total"])
 hL=float(jD(ids)["total"])
 ha=float(iS(ids)["total"])
 iH=float(kh(ids)["total"])
 o2=float(rw(ids)["total"]);k5=float(nB(ids)["total"])
 lt=float(nN(ids)["total"])
 k9=float(nI(ids)["total"]);rB=float(tD(ids)["total"])
 oC=float(q8(ids)["total"]);m4=float(o0(ids)["total"])
 nV=float(qa(ids)["total"]);nZ=float(qc(ids)["total"])
 nG=float(pK(ids)["total"]);pG=float(sf(ids)["total"])
 sj=float(t6(ids)["total"]);iE=float(ke(ids)["total"])
 qi=float(sU(ids)["total"])
 iz=float(j9(ids)["total"])
 iB=float(kb(ids)["total"])
 iA=float(ka(ids)["total"])
 iD=float(kd(ids)["total"])
 ix=float(j7(ids)["total"])
 iy=float(j8(ids)["total"])
 iC=float(kc(ids)["total"])
 n3=float(qh(ids)["total"]);qg=float(sS(ids)["total"])
 qd=float(sP(ids)["total"]);o4=float(ry(ids)["total"])
 o3=float(rx(ids)["total"]);oY=float(ru(ids)["total"])
 qe=float(sQ(ids)["total"]);pF=float(se(ids)["total"])
 qn=float(sW(ids)["total"]);oi=float(qT(ids)["total"])
 pa=float(rH(ids)["total"]);oj=float(qU(ids)["total"])
 oq=float(q0(ids)["total"]);pO=float(sk(ids)["total"])
 qS=float(s5(ids)["total"]);mt=float(oB(ids)["total"])
 p6=float(sJ(ids)["total"])
 jw=float(lq(ids)["total"])
 ql=float(sV(ids)["total"]);n4=float(qm(ids)["total"])
 mW=float(oZ(ids)["total"]);sT=float(uC(ids)["total"])
 ko=float(me(ids)["total"]);pt=float(rU(ids)["total"])
 gj=float(g6(ids,0.5)[0])if n else 0.0
 k1=float(nk(ids)["total"])
 nl=float(pq(ids)["total"]);ni=float(pn(ids)["total"])
 pm=float(rQ(ids)["total"]);nj=float(po(ids)["total"])
 pp=float(rS(ids)["total"])
 jz=float(lw(ids)["total"])
 pl=float(rN(ids)["total"]);n5=float(qo(ids)["total"])
 iJ=float(kn(ids)["total"])
 hc=float(iU(ids)["total"]);b_lz=float(core["total"])
 per_token=ratio(b_lz,n);occ_lengths=core["allocated"];tn=mB(ids)
 pm_c=t1(ids);gol=kP(ids);rans_c=pN(ids);tans_c=p5(ids)
 o9,_,_=i5(freq)
 m5=float(sum(f*o9[x]for x,f in freq.items()))
 hI=float(sum(f*(0 if f==n else math.ceil(-math.log2(f/n)))for
  f in freq.values()))if n else 0.0
 tE=n*h_bits;_,rP=tI(ids);bwt=qZ(ids);ppm=sh(ids)
 ctw=q9(ids);rep=gB(ids);dmc=rh(ids)
 nm=float(pr(ids)["total"])
 jl=[("hexaquadragesary",b_lz),("pentaquadragesary",
  bZ),("tetraquadragesary",b0),
  ("triquadragesary",cF),("duoquadragesary",
  cv),("henaquadragesary",cg),(
  "quadragesary",dE),("enneatriacontary",
  cf),("octatriacontary",cC),(
  "heptatriacontary",cj),("hexatriacontary",
  cB),("pentatriacontary",cm),(
  "tetratriacontary",co),("tritriacontary",
  cX),("dotriacontary",dd),(
  "hentriacontary",cS),("triacontary",el
  ),("enneaicosary",dz),("octaicosary",ee)
  ,("heptaicosary",dB),("hexaicosary",d9),
  ("pentaicosary",dD),("icositetradary",
  cU),("icositridary",dC),(
  "icosididary",ea),("icosihenary",eb),(
  "icosary",hs),("enneadecary",dW),(
  "octodecary",eQ),("heptadecary",d7),(
  "hexadecary",eJ),("pentadecary",ef),(
  "tetradecary",ek),("tridecary",fK),(
  "duodecary",fw),("undecary",gK),("nonary",
  jj),("octonary",gx),("septenary",fJ)
  ,("senary",jv),("quinary",hD),("quaternary",
  eT),("ternary",hL),("decimal",ha),(
  "binary",iH),("hex",o2),("octal",k5),("shell"
  ,lt),("regex",k9),("js",rB),("css",oC),(
  "hent",m4),("uesc",nV),("utf7",nZ),("puny",
  nG),("pct",pG),("qp",sj),("base91",iE),(
  "z85",qi),("base45",iz),("base62",iB),(
  "base58",iA),("base85",iD),("base16",ix),
  ("base32",iy),("base64",iC),("yenc",n3),(
  "xxe",qg),("uue",qd),("hqx",o4),("hog",o3),
  ("grp",oY),("wad",qe),("pak",pF),("zoo",qn)
  ,("arc",oi),("lha",pa),("arj",oj),("cab",oq
  ),("rar",pO),("ar",qS),("cpio",mt),("tar",
  p6),("7z",jw),("zip",ql),("zlib",n4),(
  "gzip",mW),("xz",sT),("bzip2",ko),("lzx",
  pt),("lznt1",k1),("lzrw",nl),("lzjb",ni
  ),("lzf",pm),("lzma",nj),("lzo",pp),("snappy",
  jz),("lz4",pl),("zstd",n5),("brotli",
  iJ),("deflate",hc),("lzss",nm),("lzw",
  float(rT(ids)["total"])),("lz77",nm),("adaptive_huffman",
  float(g7(ids))),("elias_delta",float(tn["totals"][
  "delta"])),("elias_gamma",float(tn["totals"]["gamma"])),(
  "elias_omega",float(tn["totals"]["omega"])),("package_merge",float
  (pm_c["total"])),("golomb",float(gol["total"])),("huffman",m5),
  ("shannon_length",hI),("fixed_length",float(n*os(v))
  if v>1 else 0.0),("byte_8n",float(8*n)),("arithmetic_ideal",tE),(
  "arithmetic_terminated",tE+2 if n else 0.0),("adaptive_arithmetic"
  ,gj),("tans",tans_c["total_bits"]),("rans",rans_c[
  "total_bits"]),("dmc",dmc["total_bits"]),("repair",rep["b_fixed"]),(
  "ctw",ctw["total_bits"]),("ppm",ppm["total_bits"]),("bwt_mtf",bwt[
  "b_mtf"]),("lz78",rP)]
 kr=tuple((label,r12(other),r12(b_lz-other),r12(ratio(b_lz,other
  )),r12(other-b_lz),r12(ratio(other,b_lz)))for label,other in
  jl)
 elems=core["elements"];counts=core["counts"];pg=counts.get("literal",0)
 rep_n=0;mI=0;up=pg;jd=core["archive_blocks"]
 gI=core["extra_n"];ta=core["chunks"]
 def p2(vals):
  return(r12(tQ(vals)),r12(py(vals)),min(vals)if vals else 0,
   max(vals)if vals else 0,r12(t2(vals)))
 def oG(vals):
  cnts=Counter(vals)
  return tuple((x,cnts[x],r12(ratio(cnts[x],len(vals))))for x in sorted(
   cnts))
 def mo(pairs):
  tot=sum(c for _lab,c in pairs)
  return tuple((lab,c,r12(ratio(c,tot)))for lab,c in pairs)
 lit_freq=core["lit_freq"];rJ=[(x,lit_freq.get(x,0))for x in core["distinct"]]
 tG=sorted(rJ,key=lambda r:(-r[1],repr(r[0])))[:10]
 ne=sorted(rJ,key=lambda r:(r[1],repr(r[0])))[:10]
 width_v=os(v)if v>1 else 0;header=core["header"];payload=core["payload"]
 split=core["split"]
 nP=tuple((label,bits,r12(ratio(bits,b_lz)))for label,bits in((
  "header",split["header"]),("header_crlf",split["header_crlf"]),(
  "x_marker_chars",split["x_marker_chars"]),(
  "hexaquadragesary_digit_chars",split["hexaquadragesary_digit_chars"]),(
  "backslash_chars",split["backslash_chars"]),(
  "pentaquadragesary_digit_chars",split["pentaquadragesary_digit_chars"])
  ,("x_chars",split["x_chars"]),("octal_digit_chars",split[
  "octal_digit_chars"]),("hex_digit_chars",split["hex_digit_chars"]),(
  "other_body_chars",split["other_body_chars"]),("line_crlfs",split[
  "line_crlfs"]),("final_crlf",split["final_crlf"]),("footer",split[
  "footer"]),("footer_crlf",split["footer_crlf"]),))
 ui=tuple((label,r12(other),r12(other-b_lz),r12(ratio(other,b_lz)))
  for label,other in(("fixed_length",float(n*width_v)),("stored",float(8+
  8*n)),("byte_8n",float(8*n))))
 ml_vals=core["ml_vals"];of_vals=core["of_vals"];kp=[e[6]for e in elems]
 hC=(core["total"],r12(per_token),r12(ratio(payload,n)),r12(
  per_token-h_bits),r12(ratio(per_token,h_bits)),r12(ratio(h_bits,
  per_token)),r12(b_lz-tE),header,payload,r12(ratio(header,b_lz)),
  r12(ratio(payload,b_lz)),up,pg,rep_n,mI,ta,
  jd,gI,n,r12(ratio(up,n)),r12(ratio(n,n)),r12
  (ratio(rep_n+mI,up)),p2(ml_vals),p2(of_vals)
  ,p2(kp),oG(ml_vals),oG(of_vals),oG
  (core["rep_slots"]),oG([e[2]for e in elems]),nP,(core[
  "wlit"],core["chunk_size"],core["window"]),(ta,jd,
  gI),(up,ta,n),tuple(tG),tuple(ne),(
  core["decode_ok"],core["covered"],core["consumed"],core["trailing"]),
  ui,mo((("ml_2",sum(1 for x in ml_vals if x==2)),("ml_3",
  sum(1 for x in ml_vals if x==3)),("ml_4_6",sum(1 for x in ml_vals if 4
  <=x<=6)),("ml_7_12",sum(1 for x in ml_vals if 7<=x<=12)),("ml_13_32",
  sum(1 for x in ml_vals if 13<=x<=32)),("ml_33_plus",sum(1 for x in
  ml_vals if x>=33)))),mo((("of_1",sum(1 for x in of_vals if x==1
  )),("of_2",sum(1 for x in of_vals if x==2)),("of_3_4",sum(1 for x in
  of_vals if 3<=x<=4)),("of_5_8",sum(1 for x in of_vals if 5<=x<=8)),(
  "of_9_32",sum(1 for x in of_vals if 9<=x<=32)),("of_33_plus",sum(1 for
  x in of_vals if x>=33)))),tuple((lab,c,r12(ratio(c,tot)))for lab,c,tot
  in(("entry",ta,ta),("header_block",jd,ta),(
  "extra_block",gI,ta),("token",up,up),(
  "literal",pg,up),("rep_match",rep_n,up),(
  "explicit_match",mI,up),("match",rep_n+mI,up)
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
 lz=(list(elems[:10]),list(elems[max(0,len(elems)-10):]))
 ks=sorted({k for k in(1,2,4,8,16,32,64,128,256)if k<=n}|({n}if n else
  set()))
 k7,prev=[],None
 for k in ks:
  pc=cz(ids[:k]);pay_k=pc["total"];elem_k=len(pc["elements"])
  vals=(float(pay_k),ratio(pay_k,k),ratio(pay_k,k))
  if prev is None:
   tj=(0.0,)*6
  else:
   tj=(r12(vals[0]-prev[0]),r12(ratio(vals[0],prev[0])),r12(vals[1]-
    prev[1]),r12(ratio(vals[1],prev[1])),r12(vals[2]-prev[2]),r12(ratio(
    vals[2],prev[2])))
  k7.append((k,elem_k,pay_k,r12(vals[1]),r12(vals[2]))+tj);prev=vals
 ck=(hC,kr,lz,tuple(
  k7))
 primary=per_token
 def lA(label,seq=None,**kw):
  if seq is None:
   seq=ids
  seq=list(seq);c=cz(seq,**kw);bpt=ratio(c["total"],len(seq))
  return(label,c["total"],r12(bpt),c["header"],c["payload"],len(c[
   "elements"]),c["counts"].get("rep_match",0)+c["counts"].get(
   "explicit_match",0),c["counts"].get("uncompressed_chunk",0),r12(bpt-
   per_token),r12(ratio(bpt,per_token)),c["decode_ok"])
 hapax={x for x,f in freq.items()if f==1};dis={x for x,f in freq.items()if f<2}
 def mf(cap_k):
  seen=Counter();out=[]
  for x in ids:
   seen[x]+=1;out.append(x if seen[x]<=cap_k else"__overflow__")
  return out
 jF=[lA("line_76",line_size=76),lA("line_72",
  line_size=72),lA("no_wrapping",line_size=0),lA(
  "escape_boundary_60",alphabet_mode="boundary",line_size=60),lA
  ("minimal_hexaquadragesary",alphabet_mode="minimal"),lA(
  "pentaquadragesary_escape",alphabet_mode="pentaquadragesc"),lA
  ("tetraquadragesary_escape",alphabet_mode="tetraquadragesc"),
  lA("triquadragesary_escape",alphabet_mode="triquadragesc"),
  lA("duoquadragesary_escape",alphabet_mode="duoquadragesc"),
  lA("henaquadragesary_escape",alphabet_mode="henaquadragesc"),
  lA("quadragesary_escape",alphabet_mode="quadragesc"),
  lA("enneatriacontary_escape",alphabet_mode="enneatriacontesc")
  ,lA("octatriacontary_escape",alphabet_mode="octatriacontesc"),
  lA("heptatriacontary_escape",alphabet_mode="heptatriacontesc")
  ,lA("hexatriacontary_escape",alphabet_mode="hexatriacontesc"),
  lA("pentatriacontary_escape",alphabet_mode="pentatriacontesc")
  ,lA("tetratriacontary_escape",alphabet_mode="tetratriacontesc"
  ),lA("tritriacontary_escape",alphabet_mode="tritriacontesc"),
  lA("dotriacontary_escape",alphabet_mode="dotriacontesc"),
  lA("hentriacontary_escape",alphabet_mode="hentriacontesc"),
  lA("triacontary_escape",alphabet_mode="triacontesc"),
  lA("enneaicosary_escape",alphabet_mode="enneaicosesc"),
  lA("octaicosary_escape",alphabet_mode="octaicosesc"),
  lA("heptaicosary_escape",alphabet_mode="heptaicosesc"),
  lA("hexaicosary_escape",alphabet_mode="hexaicosesc"),
  lA("pentaicosary_escape",alphabet_mode="pentaicosesc"),
  lA("icositetradary_escape",alphabet_mode="icositetresc"),
  lA("icositridary_escape",alphabet_mode="icositriesc"),
  lA("icosididary_escape",alphabet_mode="icosididesc"),
  lA("icosihenary_escape",alphabet_mode="icosihenesc"),
  lA("icosary_escape",alphabet_mode="icosaesc"),lA(
  "enneadecary_escape",alphabet_mode="enneaesc"),lA(
  "octodecary_escape",alphabet_mode="octaesc"),lA(
  "heptadecary_escape",alphabet_mode="heptaesc"),lA(
  "hexadecary_escape",alphabet_mode="hexaesc"),lA(
  "pentadecary_escape",alphabet_mode="pentaesc"),lA(
  "tetradecary_escape",alphabet_mode="tetraesc"),lA(
  "tridecary_escape",alphabet_mode="triesc"),lA(
  "duodecary_escape",alphabet_mode="duoesc"),lA(
  "undecary_escape",alphabet_mode="unesc"),lA("nonary_escape",
  alphabet_mode="nonesc"),lA("octonary_escape",alphabet_mode=
  "octesc"),lA("septenary_escape",alphabet_mode="septesc"),
  lA("senary_escape",alphabet_mode="senesc"),lA(
  "quinary_escape",alphabet_mode="quinesc"),lA(
  "quaternary_escape",alphabet_mode="quatesc"),lA(
  "ternary_escape",alphabet_mode="ternesc"),lA("decimal_escape",
  alphabet_mode="descesc"),lA("decimal_entity",alphabet_mode=
  "dent"),lA("binary_escape",alphabet_mode="binesc"),lA
  ("hex_escape",alphabet_mode="hexesc"),lA("octal_escape",
  alphabet_mode="octalesc"),lA("shell_escape",alphabet_mode=
  "shellesc"),lA("regex_escape",alphabet_mode="regexesc"),
  lA("js_escape",alphabet_mode="jsesc"),lA("css_escape"
  ,alphabet_mode="cssesc"),lA("html_entity",alphabet_mode="hent"
  ),lA("chr_printable",alphabet_mode="chrprint"),lA(
  "checksum_double_sha256",alphabet_mode="check"),lA("lf",
  line_mode="lf"),lA("longer_label",label_mode="longer"),
  lA("no_header_footer",container_mode="no_header_footer"),
  lA("header_footer_excluded",container_mode=
  "header_footer_excluded"),lA("crlfs_excluded",container_mode=
  "crlfs_excluded"),lA("container_excluded",container_mode=
  "data_only"),lA("data_8bit",data_mode="byte8"),lA(
  "data_utf8_newline",data_mode="utf8"),lA("data_dictionary",
  data_mode="dictionary"),lA("reversed",list(reversed(ids))),
  lA("hapax_merged",["__hapax__"if x in hapax else x for x in
  ids]),lA("hapax_removed",[x for x in ids if x not in hapax]),
  lA("dis_merged",["__dis__"if x in dis else x for x in ids])]
 for cap_k in(2,3,5):
  jF.append(lA(f"cap_{cap_k}_overflow",mf(
   cap_k)))
 half=n//2
 tX=[lA("first_half",ids[:half]),lA("second_half",
  ids[half:]),lA("even_positions",ids[1::2]),lA(
  "odd_positions",ids[0::2])]
 if hapax:
  oJ=ih(hapax)[0];ri=[x for x in ids if x!=oJ]
 else:
  ri=list(ids)
 tl=[]
 for x in ids:
  tl.append(x)
  if x in hapax:
   tl.append(x)
 lk=[lA("drop_one_hapax_type",ri),lA(
  "duplicate_hapax",tl)]
 variants=(tuple(jF),tuple(tX),tuple(lk))
 sgt=uk(freq)if n else{"h":0.0,"p0":0.0}
 sC=(sgt["h"]-sgt["p0"]*math.log(sgt["p0"]/v1)if sgt["p0"]>0 and v1
  >0 else sgt["h"])
 sb_h=nK(freq)[0];katz_h=i7(freq)[0];jm_h=mE(jm_qs(freqs))
 kn_h,mkn_h,_=na(freq);wb_h,qf,_=n1(freq)
 tr,ss,sd_b=fq(ids);huff_l=ratio(m5,n)
 pW=ratio(hI,n);tu=float(os(v))if v>1 else 0.0
 j2=(g6(ids,0.5)[0]/n if n else 0.0);lz_pt=ratio(rP,n)
 lz_c=len(nh(ids)["phrases"]);tK=lz_c*math.log2(n)/n if n>1 else 0.0
 ln2=math.log(2);ppm_pt=ratio(ppm["total_bits"],n)
 t3=ratio(sum(ppm["escape_counts"].values()),n)
 tr=[("hexaquadragesary",ratio(b_lz,n)*ln2),("pentaquadragesary",
  ratio(bZ,n)*ln2),("tetraquadragesary",ratio(
  b0,n)*ln2),("triquadragesary",ratio(
  cF,n)*ln2),("duoquadragesary",ratio(
  cv,n)*ln2),("henaquadragesary",ratio(
  cg,n)*ln2),("quadragesary",ratio(dE
  ,n)*ln2),("enneatriacontary",ratio(cf,n)*ln2),(
  "octatriacontary",ratio(cC,n)*ln2),(
  "heptatriacontary",ratio(cj,n)*ln2),(
  "hexatriacontary",ratio(cB,n)*ln2),(
  "pentatriacontary",ratio(cm,n)*ln2),(
  "tetratriacontary",ratio(co,n)*ln2),(
  "tritriacontary",ratio(cX,n)*ln2),("dotriacontary",
  ratio(dd,n)*ln2),("hentriacontary",ratio(
  cS,n)*ln2),("triacontary",ratio(el,n)*
  ln2),("enneaicosary",ratio(dz,n)*ln2),("octaicosary",
  ratio(ee,n)*ln2),("heptaicosary",ratio(
  dB,n)*ln2),("hexaicosary",ratio(d9,n)*
  ln2),("pentaicosary",ratio(dD,n)*ln2),("icositetradary"
  ,ratio(cU,n)*ln2),("icositridary",ratio(
  dC,n)*ln2),("icosididary",ratio(ea,n)*
  ln2),("icosihenary",ratio(eb,n)*ln2),("icosary",ratio(
  hs,n)*ln2),("enneadecary",ratio(dW,n)*ln2),(
  "octodecary",ratio(eQ,n)*ln2),("heptadecary",ratio(
  d7,n)*ln2),("hexadecary",ratio(eJ,n)*ln2),
  ("pentadecary",ratio(ef,n)*ln2),("tetradecary",ratio(
  ek,n)*ln2),("tridecary",ratio(fK,n)*ln2),(
  "duodecary",ratio(fw,n)*ln2),("undecary",ratio(
  gK,n)*ln2),("nonary",ratio(jj,n)*ln2),("octonary"
  ,ratio(gx,n)*ln2),("septenary",ratio(fJ,n)*ln2
  ),("senary",ratio(jv,n)*ln2),("quinary",ratio(hD,n
  )*ln2),("quaternary",ratio(eT,n)*ln2),("ternary",ratio(
  hL,n)*ln2),("decimal",ratio(ha,n)*ln2),("binary",
  ratio(iH,n)*ln2),("hex",ratio(o2,n)*ln2),("octal",
  ratio(k5,n)*ln2),("shell",ratio(lt,n)*ln2),("regex",
  ratio(k9,n)*ln2),("js",ratio(rB,n)*ln2),("css",ratio(
  oC,n)*ln2),("hent",ratio(m4,n)*ln2),("uesc",ratio(
  nV,n)*ln2),("utf7",ratio(nZ,n)*ln2),("puny",ratio(
  nG,n)*ln2),("pct",ratio(pG,n)*ln2),("qp",ratio(sj,
  n)*ln2),("base91",ratio(iE,n)*ln2),("z85",ratio(qi,n)*
  ln2),("base45",ratio(iz,n)*ln2),("base62",ratio(iB,
  n)*ln2),("base58",ratio(iA,n)*ln2),("base85",ratio(
  iD,n)*ln2),("base16",ratio(ix,n)*ln2),("base32",
  ratio(iy,n)*ln2),("base64",ratio(iC,n)*ln2),("yenc"
  ,ratio(n3,n)*ln2),("xxe",ratio(qg,n)*ln2),("uue",ratio(
  qd,n)*ln2),("hqx",ratio(o4,n)*ln2),("hog",ratio(o3
  ,n)*ln2),("grp",ratio(oY,n)*ln2),("wad",ratio(qe,n)*ln2),
  ("pak",ratio(pF,n)*ln2),("zoo",ratio(qn,n)*ln2),("arc",
  ratio(oi,n)*ln2),("lha",ratio(pa,n)*ln2),("arj",ratio(
  oj,n)*ln2),("cab",ratio(oq,n)*ln2),("rar",ratio(pO
  ,n)*ln2),("ar",ratio(qS,n)*ln2),("cpio",ratio(mt,n)*ln2),
  ("tar",ratio(p6,n)*ln2),("7z",ratio(jw,n)*ln2),("zip",
  ratio(ql,n)*ln2),("zlib",ratio(n4,n)*ln2),("gzip",ratio(
  mW,n)*ln2),("xz",ratio(sT,n)*ln2),("bzip2",ratio(
  ko,n)*ln2),("lzx",ratio(pt,n)*ln2),("lznt1",ratio(
  k1,n)*ln2),("lzrw",ratio(nl,n)*ln2),("lzjb",ratio(
  ni,n)*ln2),("lzf",ratio(pm,n)*ln2),("lzma",ratio(
  nj,n)*ln2),("lzo",ratio(pp,n)*ln2),("snappy",ratio(
  jz,n)*ln2),("lz4",ratio(pl,n)*ln2),("zstd",ratio(
  n5,n)*ln2),("brotli",ratio(iJ,n)*ln2),("deflate",
  ratio(hc,n)*ln2),("lzss",ratio(nm,n)*ln2),("lzw",
  ratio(rT(ids)["total"],n)*ln2),("lz77",ratio(nm,n)*ln2),(
  "adaptive_huffman",ratio(g7(ids),n)*ln2),("elias_delta",
  ratio(tn["totals"]["delta"],n)*ln2),("elias_gamma",ratio(tn[
  "totals"]["gamma"],n)*ln2),("elias_omega",ratio(tn["totals"][
  "omega"],n)*ln2),("package_merge",ratio(pm_c["total"],n)*ln2),(
  "package_merge_l",10.0 if n else 0.0),("golomb",ratio(gol["total"],n)*
  ln2),("golomb_m",float(gol["m"])if n else 0.0),("tans",ratio(tans_c[
  "total_bits"],n)*ln2),("tans_e",float(tans_c["e"])if n else 0.0),(
  "rans",ratio(rans_c["total_bits"],n)*ln2),("rans_e",float(rans_c["e"])
  if n else 0.0),("dmc",ratio(dmc["total_bits"],n)*ln2),("dmc_states",
  float(len(dmc["states"]))if n else 0.0),("repair",rep["per_token"]*ln2)
  ,("repair_g_over_n",rep["g_over_n"]),("ctw",ratio(ctw["total_bits"],n)*
  ln2),("ppm",ppm_pt*ln2),("ppm_escapes_per_token",t3),("bwt_mtf",
  bwt["per_token"]*ln2),("bwt_run_count_share",ratio(bwt["run_count"],bwt
  ["m"])),("lz78",lz_pt*ln2),("lz78_normalized_complexity",tK),(
  "huffman",huff_l*ln2),("shannon_length",pW*ln2),("fixed_length",
  tu*ln2),("arithmetic_ideal",h_bits*ln2),("arithmetic_terminated",
  ratio(tE+2,n)*ln2 if n else 0.0),("adaptive_arithmetic_alpha_0p5",
  j2*ln2),("simple_good_turing",sgt["h"]),(
  "simple_good_turing_full",sC),("stupid_backoff",sb_h),(
  "katz_backoff",katz_h),("jelinek_mercer",jm_h),("kneser_ney",kn_h),(
  "modified_kneser_ney",mkn_h),("witten_bell",wb_h),("witten_bell_full",
  qf),("perks",iV(freqs,ratio(1,v))[0]),("laplace",
  iV(freqs,1.0)[0]),("jeffreys",iV(freqs,0.5)[0]),(
  "wolpert_wolf",iV(freqs,1/math.sqrt(n)if n else 0.0)[0]),(
  "nsb",tV(freqs)["primary"])]+tr
 nH={"package_merge_l","golomb_m","tans_e","rans_e","simpson",
  "gini_simpson","berger_parker","lz78_normalized_complexity",
  "bwt_run_count_share","ppm_escapes_per_token","repair_g_over_n",
  "dmc_states"}
 uj=sd_b/ln2;entropy_comp=[]
 for label,val in tr:
  val_b=val if label in nH else val/ln2
  entropy_comp.append((label,r12(val_b),r12(val_b-h_bits),r12(ratio(val_b
   ,h_bits)),r12(val_b-per_token),r12(ratio(val_b,per_token)),r12(ratio(
   val_b-h_bits,uj)),r12(ratio(val_b-per_token,uj))))
 exp_h=math.exp(h)if n else 0.0;two_lz=2.0**min(per_token,1000.0)if n else 0.0
 richness_comp=[(label,r12(val),r12(val-exp_h),r12(ratio(val,exp_h)),r12(
  val-two_lz),r12(ratio(val,two_lz)))for label,val in ss]
 shares=(r12(ratio(v1,v)),r12(ratio(v2,v)),r12(ratio(v-v1,v)),r12(ratio(
  v1,n)),r12(ratio(2*v2,n)))
 first_pos={}
 for _i,_x in enumerate(ids,1):
  first_pos.setdefault(_x,_i)
 spectrum=[];ra=oD=tg=cum_lz=0.0
 for k in range(1,11):
  group=[x for x in freq if freq[x]==k];count=len(group);ra+=ratio(count,v)
  oD+=ratio(k*count,n)
  oW=(count*(k/n)*(-math.log(k/n))/h if n and h>0 else 0.0);tg+=oW
  idx=[i for i,x in enumerate(ids)if freq[x]==k]
  rO=ratio(sum(occ_lengths[i]for i in idx),b_lz);cum_lz+=rO
  spectrum.append((k,count,r12(ratio(count,v)),r12(ratio(k*count,n)),r12(
   ra),r12(oD),r12(oW),r12(tg),r12(rO),r12
   (cum_lz),r12(tQ([occ_lengths[i]for i in idx])),r12(tQ([
   first_pos[x]for x in group]))))
 gt=[x for x in freq if freq[x]>10]
 gt_ent=sum((freq[x]/n)*(-math.log(freq[x]/n))/h for x in gt)if n and h>0 else 0.0
 gt_idx=[i for i,x in enumerate(ids)if freq[x]>10]
 gt_lz=ratio(sum(occ_lengths[i]for i in gt_idx),b_lz)
 spectrum.append(("gt10",len(gt),r12(ratio(len(gt),v)),r12(ratio(sum(freq
  [x]for x in gt),n)),r12(ratio(v,v)),r12(ratio(n,n)),r12(gt_ent),r12(
  tg+gt_ent),r12(gt_lz),r12(cum_lz+gt_lz),r12(tQ([occ_lengths[i
  ]for i in gt_idx])),r12(tQ([first_pos[x]for x in gt]))))
 oA=(h_bits,per_token)
 iW=ih(x for x,f in freq.items()if f>=3);per_id=[]
 t8,t7={},{}
 for ident in iW:
  f=freq[ident];p=ratio(f,n);pU= -math.log2(p)if p>0 else 0.0
  term= -p*math.log(p)if p>0 else 0.0;tY=list(ids);tY.remove(ident)
  sN=[x for x in ids if x!=ident]
  def leave(seq):
   sA=kN(seq)
   hb=(eS(sA)/math.log(2)if seq else 0.0)
   vals=(hb,ratio(cz(seq)["total"],len(seq)))
   out=[r12(x)for x in vals]
   for val,base in zip(vals,oA):
    out.append(r12(val-base));out.append(r12(ratio(val,base)))
   return tuple(out),vals
  occ,r7=leave(tY);typ,sM=leave(sN)
  t8[ident]=sM[1]-oA[1];t7[ident]=r7[1]-oA[1]
  l9=sum(occ_lengths[i]for i,x in enumerate(ids)if x==ident)
  per_id.append((ident,f,r12(p),r12(pU),r12(term),r12(ratio(term,h
   )),core["covering_counts"].get(ident,0),core["covered_counts"].get(
   ident,0),r12(l9),r12(ratio(l9,b_lz)))+occ+typ)
 if iW:
  om=[lambda d:d< -0.1,lambda d:-0.1<=d< -0.01,lambda d:-0.01<=d<0
   ,lambda d:0<=d<0.01,lambda d:0.01<=d<0.1,lambda d:d>=0.1]
  s6=[ih(x for x in iW if test(t8[x]))for
   test in om]
  oM=sorted(iW,key=lambda x:(-freq[x],repr(x)))
  rj=sorted(iW,key=lambda x:(freq[x],repr(x)))
  def entry(x):
   p=ratio(freq[x],n)
   return(x,freq[x],r12(-math.log2(p))if p>0 else 0.0,r12(sum(occ_lengths
    [i]for i,y in enumerate(ids)if y==x)),r12(t8[x]),r12(t7[x])
    )
  eligible=(len(iW),stats4([t8[x]for x in iW]),
   stats4([t7[x]for x in iW]),[(len(bd),bd)for bd in
   s6],[entry(x)for x in oM[:10]],[entry(x)for x in rj[
   :10]],per_id)
 else:
  eligible=(0,(0.0,)*4,(0.0,)*4,[(0,[])]*6,[],[],[])
 if n and v:
  vals=list(freq.values())
  summary=[r12(v/n),r12(n/v),r12(py(vals)),r12(t2(vals))]
  bands={"above_mean":ih(x for x,f in freq.items()if f*v>n),
   "at_mean":ih(x for x,f in freq.items()if f*v==n),
   "below_mean":ih(x for x,f in freq.items()if f*v<n)}
 else:
  summary=[0.0,0.0,0.0,0.0];bands={"above_mean":[],"at_mean":[],"below_mean":[]}
 return{"plugin":plugin,"hexaquadragesary":ck,
  "primary":r12(primary),"variants":variants,"entropy_comp":entropy_comp,
  "richness_comp":richness_comp,"shares":shares,"spectrum":spectrum,
  "eligible":eligible,"summary":summary,"bands":bands}
def nU(ids):
 freq=kN(ids);n=len(ids)
 if not n:
  return[0.0,0.0,0.0]
 desc=sorted(freq.values(),reverse=True)
 return[r12(sum(desc[:min(k,len(desc))])/n)for k in(1,5,10)]
def oH():
 return[p.read_text(errors="replace")for p in sorted(REPO.rglob("*.md"))]
def ky():
 out=[]
 for text in oH():
  out+=re.findall(r"analyze_results identifier-hexaquadragesary-escape",
   text,flags=re.IGNORECASE)
 return out
def fv():
 return sum(len(re.findall(r"identifier-hexaquadragesary-escape",t,flags=
  re.IGNORECASE))for t in oH())
def test_analyze_results_identifier_hexaquadragesary_escape_total():
 ids=ed();assert len(ids)==EXPECTED_TOTAL
 assert len(set(ids))==EXPECTED_DISTINCT
def test_analyze_results_identifier_hexaquadragesary_escape_maximum():
 ids=ed()
 assert max(kN(ids).values())==EXPECTED_MAX_FREQUENCY
 assert iw(ids,EXPECTED_MAX_FREQUENCY)==EXPECTED_MAX_SORTED
def test_analyze_results_identifier_hexaquadragesary_escape_minimum():
 ids=ed()
 assert min(kN(ids).values())==EXPECTED_MIN_FREQUENCY
 assert iw(ids,EXPECTED_MIN_FREQUENCY)==EXPECTED_MIN_SORTED
def test_analyze_results_identifier_hexaquadragesary_escape_plugin():
 t5=bT(ed())
 assert t5["plugin"]==EXPECTED_PLUGIN;h=EXPECTED_PLUGIN[0]
 assert abs(EXPECTED_PLUGIN[1]-h/math.log(2))<1e-9
 assert abs(EXPECTED_PLUGIN[3]-math.exp(h))<1e-9
def test_analyze_results_identifier_hexaquadragesary_escape_primary():
 t5=bT(ed())
 assert t5["hexaquadragesary"]==EXPECTED_HEXAQUADRAGESARY
 assert t5["primary"]==EXPECTED_PRIMARY;prim=EXPECTED_HEXAQUADRAGESARY[0]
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
  "hexaquadragesary_digit_chars","backslash_chars",
  "pentaquadragesary_digit_chars","x_chars","octal_digit_chars",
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
 assert sum(prim[42][22][17][1])==2*prim[42][23];assert len(prim[42][22][17][1])==46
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
 assert prim[42][39]==(0,11,0);assert len(EXPECTED_HEXAQUADRAGESARY[1])==125
 assert EXPECTED_HEXAQUADRAGESARY[1][0][0]=="hexaquadragesary"
 assert EXPECTED_HEXAQUADRAGESARY[1][1][0]=="pentaquadragesary"
 assert EXPECTED_HEXAQUADRAGESARY[1][2][0]=="tetraquadragesary"
 assert EXPECTED_HEXAQUADRAGESARY[1][3][0]=="triquadragesary"
 assert EXPECTED_HEXAQUADRAGESARY[1][4][0]=="duoquadragesary"
 assert EXPECTED_HEXAQUADRAGESARY[1][5][0]=="henaquadragesary"
 assert EXPECTED_HEXAQUADRAGESARY[1][6][0]=="quadragesary"
 assert EXPECTED_HEXAQUADRAGESARY[1][7][0]=="enneatriacontary"
 assert EXPECTED_HEXAQUADRAGESARY[1][8][0]=="octatriacontary"
 assert EXPECTED_HEXAQUADRAGESARY[1][9][0]=="heptatriacontary"
 assert EXPECTED_HEXAQUADRAGESARY[1][10][0]=="hexatriacontary"
 assert EXPECTED_HEXAQUADRAGESARY[1][11][0]=="pentatriacontary"
 assert EXPECTED_HEXAQUADRAGESARY[1][12][0]=="tetratriacontary"
 assert EXPECTED_HEXAQUADRAGESARY[1][13][0]=="tritriacontary"
 assert EXPECTED_HEXAQUADRAGESARY[1][14][0]=="dotriacontary"
 assert EXPECTED_HEXAQUADRAGESARY[1][15][0]=="hentriacontary"
 assert EXPECTED_HEXAQUADRAGESARY[1][16][0]=="triacontary"
 assert EXPECTED_HEXAQUADRAGESARY[1][17][0]=="enneaicosary"
 assert EXPECTED_HEXAQUADRAGESARY[1][18][0]=="octaicosary"
 assert EXPECTED_HEXAQUADRAGESARY[1][19][0]=="heptaicosary"
 assert EXPECTED_HEXAQUADRAGESARY[1][20][0]=="hexaicosary"
 assert EXPECTED_HEXAQUADRAGESARY[1][21][0]=="pentaicosary"
 assert EXPECTED_HEXAQUADRAGESARY[1][22][0]=="icositetradary"
 assert EXPECTED_HEXAQUADRAGESARY[1][23][0]=="icositridary"
 assert EXPECTED_HEXAQUADRAGESARY[1][24][0]=="icosididary"
 assert EXPECTED_HEXAQUADRAGESARY[1][25][0]=="icosihenary"
 assert EXPECTED_HEXAQUADRAGESARY[1][26][0]=="icosary"
 assert EXPECTED_HEXAQUADRAGESARY[1][27][0]=="enneadecary"
 assert EXPECTED_HEXAQUADRAGESARY[1][28][0]=="octodecary"
 assert EXPECTED_HEXAQUADRAGESARY[1][29][0]=="heptadecary"
 assert EXPECTED_HEXAQUADRAGESARY[1][30][0]=="hexadecary"
 assert EXPECTED_HEXAQUADRAGESARY[1][31][0]=="pentadecary"
 assert EXPECTED_HEXAQUADRAGESARY[1][32][0]=="tetradecary"
 assert EXPECTED_HEXAQUADRAGESARY[1][33][0]=="tridecary"
 assert EXPECTED_HEXAQUADRAGESARY[1][34][0]=="duodecary"
 assert EXPECTED_HEXAQUADRAGESARY[1][35][0]=="undecary"
 assert EXPECTED_HEXAQUADRAGESARY[1][36][0]=="nonary"
 assert EXPECTED_HEXAQUADRAGESARY[1][37][0]=="octonary"
 assert EXPECTED_HEXAQUADRAGESARY[1][38][0]=="septenary"
 assert EXPECTED_HEXAQUADRAGESARY[1][39][0]=="senary"
 assert EXPECTED_HEXAQUADRAGESARY[1][40][0]=="quinary"
 assert EXPECTED_HEXAQUADRAGESARY[1][41][0]=="quaternary"
 assert EXPECTED_HEXAQUADRAGESARY[1][42][0]=="ternary"
 assert EXPECTED_HEXAQUADRAGESARY[1][43][0]=="decimal"
 assert EXPECTED_HEXAQUADRAGESARY[1][44][0]=="binary"
 assert EXPECTED_HEXAQUADRAGESARY[1][45][0]=="hex"
 assert EXPECTED_HEXAQUADRAGESARY[1][46][0]=="octal"
 assert EXPECTED_HEXAQUADRAGESARY[1][47][0]=="shell"
 assert EXPECTED_HEXAQUADRAGESARY[1][48][0]=="regex"
 assert EXPECTED_HEXAQUADRAGESARY[1][49][0]=="js"
 assert EXPECTED_HEXAQUADRAGESARY[1][50][0]=="css"
 assert EXPECTED_HEXAQUADRAGESARY[1][51][0]=="hent"
 assert EXPECTED_HEXAQUADRAGESARY[1][52][0]=="uesc"
 assert EXPECTED_HEXAQUADRAGESARY[1][53][0]=="utf7"
 assert EXPECTED_HEXAQUADRAGESARY[1][54][0]=="puny"
 assert EXPECTED_HEXAQUADRAGESARY[1][55][0]=="pct"
 assert EXPECTED_HEXAQUADRAGESARY[1][56][0]=="qp"
 assert EXPECTED_HEXAQUADRAGESARY[1][57][0]=="base91"
 assert EXPECTED_HEXAQUADRAGESARY[1][58][0]=="z85"
 assert EXPECTED_HEXAQUADRAGESARY[1][59][0]=="base45"
 assert EXPECTED_HEXAQUADRAGESARY[1][60][0]=="base62"
 assert EXPECTED_HEXAQUADRAGESARY[1][61][0]=="base58"
 assert EXPECTED_HEXAQUADRAGESARY[1][62][0]=="base85"
 assert EXPECTED_HEXAQUADRAGESARY[1][63][0]=="base16"
 assert EXPECTED_HEXAQUADRAGESARY[1][64][0]=="base32"
 assert EXPECTED_HEXAQUADRAGESARY[1][65][0]=="base64"
 assert EXPECTED_HEXAQUADRAGESARY[1][66][0]=="yenc"
 assert EXPECTED_HEXAQUADRAGESARY[1][67][0]=="xxe"
 assert EXPECTED_HEXAQUADRAGESARY[1][68][0]=="uue"
 assert EXPECTED_HEXAQUADRAGESARY[1][69][0]=="hqx"
 assert EXPECTED_HEXAQUADRAGESARY[1][70][0]=="hog"
 assert EXPECTED_HEXAQUADRAGESARY[1][71][0]=="grp"
 assert EXPECTED_HEXAQUADRAGESARY[1][72][0]=="wad"
 assert EXPECTED_HEXAQUADRAGESARY[1][73][0]=="pak"
 assert EXPECTED_HEXAQUADRAGESARY[1][74][0]=="zoo"
 assert EXPECTED_HEXAQUADRAGESARY[1][75][0]=="arc"
 assert EXPECTED_HEXAQUADRAGESARY[1][76][0]=="lha"
 assert EXPECTED_HEXAQUADRAGESARY[1][77][0]=="arj"
 assert EXPECTED_HEXAQUADRAGESARY[1][78][0]=="cab"
 assert EXPECTED_HEXAQUADRAGESARY[1][79][0]=="rar"
 assert EXPECTED_HEXAQUADRAGESARY[1][80][0]=="ar"
 assert EXPECTED_HEXAQUADRAGESARY[1][81][0]=="cpio"
 assert EXPECTED_HEXAQUADRAGESARY[1][82][0]=="tar"
 assert EXPECTED_HEXAQUADRAGESARY[1][83][0]=="7z"
 assert EXPECTED_HEXAQUADRAGESARY[1][84][0]=="zip"
 assert EXPECTED_HEXAQUADRAGESARY[1][85][0]=="zlib"
 assert EXPECTED_HEXAQUADRAGESARY[1][86][0]=="gzip"
 assert prim[42][22][7][0]=="x_marker_count"
 assert prim[42][22][8][0]=="hexaquadragesary_digit_count"
 assert prim[42][22][9][0]=="backslase_count"
 assert prim[42][22][10][0]=="pentaquadragesary_digit_count"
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
 assert EXPECTED_HEXAQUADRAGESARY[1][87][0]=="xz"
 for row in EXPECTED_HEXAQUADRAGESARY[1]:
  assert abs(row[2]-(prim[0]-row[1]))<1e-9;assert abs(row[4]-(row[1]-prim[0]))<1e-9
 token=EXPECTED_HEXAQUADRAGESARY[2];assert len(token[0])==min(10,prim[11]+prim[17])
 assert len(token[1])==min(10,prim[11]+prim[17])
 for elem in token[0]+token[1]:
  assert elem[2]in("literal","rep_match","explicit_match","uncompressed")
  assert elem[6]>0
  if elem[2]=="literal":
   assert elem[4]==1
  elif elem[2]in("rep_match","explicit_match"):
   assert elem[4]>=2;assert elem[5]>=1
def test_analyze_results_identifier_hexaquadragesary_escape_prefix():
 rows=EXPECTED_HEXAQUADRAGESARY[3];prim=EXPECTED_HEXAQUADRAGESARY[0]
 assert rows[-1][0]==EXPECTED_TOTAL;assert rows[-1][2]==prim[0]
 for row in rows:
  assert abs(row[3]-row[2]/row[0])<1e-9;assert abs(row[4]-row[2]/row[0])<1e-9
def test_analyze_results_identifier_hexaquadragesary_escape_variants():
 t5=bT(ed())
 assert t5["variants"]==EXPECTED_VARIANTS;rows=EXPECTED_VARIANTS[0]
 assert len(rows)==75
 for row in rows:
  assert row[3]+row[4]==row[1];assert row[5]>=row[7]
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
  assert row[10]is True or(row[0]=="data_8bit"and EXPECTED_DISTINCT>256),row[
   0]
def test_analyze_results_identifier_hexaquadragesary_escape_nv_sens():
 nv=EXPECTED_VARIANTS[1]
 assert[r[0]for r in nv]==["first_half","second_half","even_positions",
  "odd_positions"]
 for row in nv:
  assert row[3]+row[4]==row[1];assert row[10]is True
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
 sens=EXPECTED_VARIANTS[2];assert len(sens)==2
 for row in sens:
  assert row[10]is True;assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_hexaquadragesary_escape_comp():
 t5=bT(ed())
 assert t5["entropy_comp"]==EXPECTED_ENTROPY_COMP
 assert len(EXPECTED_ENTROPY_COMP)==158
 assert[r[0]for r in EXPECTED_ENTROPY_COMP[:6]]==["hexaquadragesary",
  "pentaquadragesary","tetraquadragesary","triquadragesary",
  "duoquadragesary","henaquadragesary"]
 for row in EXPECTED_ENTROPY_COMP:
  assert abs(row[2]-(row[1]-EXPECTED_PLUGIN[1]))<1e-9
  assert abs(row[4]-(row[1]-EXPECTED_PRIMARY))<1e-9
 assert t5["richness_comp"]==EXPECTED_RICHNESS_COMP
 assert len(EXPECTED_RICHNESS_COMP)==14;assert t5["shares"]==EXPECTED_SHARES
 assert abs(EXPECTED_RICHNESS_COMP[-1][1]-EXPECTED_DISTINCT/
  EXPECTED_TOTAL)<1e-9
def test_analyze_results_identifier_hexaquadragesary_escape_spectrum():
 t5=bT(ed())
 assert t5["spectrum"]==EXPECTED_SPECTRUM
 assert[r[0]for r in EXPECTED_SPECTRUM]==list(range(1,11))+["gt10"]
 assert sum(r[1]for r in EXPECTED_SPECTRUM)==EXPECTED_DISTINCT
 assert EXPECTED_SPECTRUM[-1][4]==1.0;assert EXPECTED_SPECTRUM[-1][5]==1.0
 assert EXPECTED_SPECTRUM[-1][9]==1.0
def test_analyze_results_identifier_hexaquadragesary_escape_eligible():
 t5=bT(ed())
 assert t5["eligible"]==EXPECTED_ELIGIBLE
def test_analyze_results_identifier_hexaquadragesary_escape_elig_ids():
 qW=[]
 for count,band in EXPECTED_ELIGIBLE[3]:
  assert count==len(band);assert band==sorted(band);qW+=band
 assert len(EXPECTED_ELIGIBLE[3])==6;assert len(qW)==EXPECTED_ELIGIBLE[0]
 assert len(set(qW))==len(qW);per_id=EXPECTED_ELIGIBLE[6]
 assert[e[0]for e in per_id]==sorted(qW);assert all(e[1]>=3 for e in per_id)
 for entry in per_id:
  assert len(entry)==22;assert abs(entry[2]-entry[1]/EXPECTED_TOTAL)<1e-9
  assert abs(entry[3]+math.log2(entry[2]))<1e-9;assert entry[6]>=1
  assert entry[7]<=entry[1];assert entry[8]>=0.0;assert 0.0<=entry[9]<=1.0
  assert abs(entry[14]-(entry[11]-EXPECTED_PRIMARY))<1e-9
  assert abs(entry[20]-(entry[17]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_hexaquadragesary_escape_elig_order():
 top_f=[e[1]for e in EXPECTED_ELIGIBLE[4]]
 qY=[e[1]for e in EXPECTED_ELIGIBLE[5]]
 assert top_f==sorted(top_f,reverse=True);assert qY==sorted(qY)
 for stats in EXPECTED_ELIGIBLE[1:3]:
  assert stats[2]<=stats[1]<=stats[3];assert stats[2]<=stats[0]<=stats[3]
def test_analyze_results_identifier_hexaquadragesary_escape_summary():
 t5=bT(ed())
 assert t5["summary"]==EXPECTED_SUMMARY
 assert abs(EXPECTED_SUMMARY[0]-EXPECTED_DISTINCT/EXPECTED_TOTAL)<1e-9
 assert abs(EXPECTED_SUMMARY[1]-EXPECTED_TOTAL/EXPECTED_DISTINCT)<1e-9
def test_analyze_results_identifier_hexaquadragesary_escape_bands():
 t5=bT(ed())
 assert t5["bands"]==EXPECTED_BANDS
 counts={k:len(v)for k,v in EXPECTED_BANDS.items()}
 assert counts==EXPECTED_BAND_COUNTS;assert sum(counts.values())==EXPECTED_DISTINCT
def test_analyze_results_identifier_hexaquadragesary_escape_top_shares():
 ids=ed();assert nU(ids)==EXPECTED_TOP_SHARES
 assert EXPECTED_TOP_SHARES[0]<=EXPECTED_TOP_SHARES[1]
 assert EXPECTED_TOP_SHARES[1]<=EXPECTED_TOP_SHARES[2]
def test_analyze_results_identifier_hexaquadragesary_escape_top10():
 freq=kN(ed())
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_TOP10
def test_analyze_results_identifier_hexaquadragesary_escape_bottom10():
 freq=kN(ed())
 ranked=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_BOTTOM10
def test_analyze_results_identifier_hexaquadragesary_escape_dist():
 freq=kN(ed())
 dist=dict(sorted(Counter(freq.values()).items()));assert dist==EXPECTED_FOF
 assert sum(dist.values())==EXPECTED_DISTINCT
 assert sum(f*c for f,c in dist.items())==EXPECTED_TOTAL
def test_analyze_results_identifier_hexaquadragesary_escape_probes():
 gamma=0.5772156649015328606;assert abs(tk(1)+gamma)<1e-9
 assert abs(sL(1)-math.pi**2/6)<1e-9;assert gu(5)=="00101"
 assert gp(5)=="01101";assert gy(4)=="101000"
 assert dm(1)==[0];assert dm(2)==[1]
 assert dm(3)==[0,0];assert dm(4)==[1,0]
 assert fn(0)==8
 assert bR(b"","primary",64,b"\r\n")==(b"",0,(0,0,0
  ,0,0,0,0,-1,0,0,0,0.0,0,(0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
  0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0),0,0),[])
 assert bR(b"\x00","primary",64,b"\r\n")[0]==b"\\x00"
 assert bR(b"Hello","primary",64,b"\r\n")[0]==b"\\x1Q\\x29\\x2G"b"\\x2G\\x2J"
 assert bR(b"\x00\xff","primary",64,b"\r\n")[0]==b"\\x00\\x5P"
 assert bR(b"\x00\x01\x0a\xff","minimal",64,b"\r\n"
  )[0]==b"\\x0\\x1\\xA\\x5P"
 assert bR(b"\x00\xff","heptaicosesc",64,b"\r\n")[0
  ]==b"\\a00\\a9C"
 assert bE(b"\\a00\\a9C\r\n","heptaicosesc",64
  ,b"\r\n",[8])==b"\x00\xff"
 assert bE(b"\\a9D\r\n","heptaicosesc",64,
  b"\r\n",[4])is None
 assert bR(b"\x00\xff","pentaquadragesc",64,b"\r\n"
  )[0]==b"\\x00\\x5U"
 assert bE(b"\\x00\\x5U\r\n","pentaquadragesc"
  ,64,b"\r\n",[8])==b"\x00\xff"
 assert bE(b"\\x5V\r\n","pentaquadragesc",64,
  b"\r\n",[4])is None
 assert bR(b"\x00\xff","tetraquadragesc",64,b"\r\n"
  )[0]==b"\\x00\\x5Z"
 assert bE(b"\\x00\\x5Z\r\n","tetraquadragesc"
  ,64,b"\r\n",[8])==b"\x00\xff"
 assert bE(b"\\x5a\r\n","tetraquadragesc",64,
  b"\r\n",[4])is None
 assert bR(b"\x00\xff","triquadragesc",64,b"\r\n")[
  0]==b"\\x00\\x5e"
 assert bE(b"\\x00\\x5e\r\n","triquadragesc",
  64,b"\r\n",[8])==b"\x00\xff"
 assert bE(b"\\x5f\r\n","triquadragesc",64,
  b"\r\n",[4])is None
 assert bR(b"\x00\xff","duoquadragesc",64,b"\r\n")[
  0]==b"\\x00\\x63"
 assert bE(b"\\x00\\x63\r\n","duoquadragesc",
  64,b"\r\n",[8])==b"\x00\xff"
 assert bE(b"\\x64\r\n","duoquadragesc",64,
  b"\r\n",[4])is None
 assert bR(b"\x00\xff","henaquadragesc",64,b"\r\n")[
  0]==b"\\x00\\x69"
 assert bE(b"\\x00\\x69\r\n","henaquadragesc",
  64,b"\r\n",[8])==b"\x00\xff"
 assert bE(b"\\x6A\r\n","henaquadragesc",64,
  b"\r\n",[4])is None
 assert bR(b"\x00\xff","quadragesc",64,b"\r\n")[0]\
  ==b"\\x00\\x6F"
 assert bE(b"\\x00\\x6F\r\n","quadragesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bE(b"\\x6G\r\n","quadragesc",64,
  b"\r\n",[4])is None
 assert bR(b"\x00\xff","enneatriacontesc",64,
  b"\r\n")[0]==b"\\x00\\x6L"
 assert bE(b"\\x00\\x6L\r\n",
  "enneatriacontesc",64,b"\r\n",[8])==b"\x00\xff"
 assert bE(b"\\x6M\r\n","enneatriacontesc",64,
  b"\r\n",[4])is None
 assert bR(b"\x00\xff","octatriacontesc",64,b"\r\n"
  )[0]==b"\\x00\\x6R"
 assert bE(b"\\x00\\x6R\r\n","octatriacontesc"
  ,64,b"\r\n",[8])==b"\x00\xff"
 assert bE(b"\\x6S\r\n","octatriacontesc",64,
  b"\r\n",[4])is None
 assert bR(b"\x00\xff","heptatriacontesc",64,
  b"\r\n")[0]==b"\\x00\\x6X"
 assert bE(b"\\x00\\x6X\r\n",
  "heptatriacontesc",64,b"\r\n",[8])==b"\x00\xff"
 assert bE(b"\\x6Y\r\n","heptatriacontesc",64,
  b"\r\n",[4])is None
 assert bR(b"\x00\xff","hexatriacontesc",64,b"\r\n"
  )[0]==b"\\x00\\x73"
 assert bE(b"\\x00\\x73\r\n","hexatriacontesc"
  ,64,b"\r\n",[8])==b"\x00\xff"
 assert bE(b"\\x74\r\n","hexatriacontesc",64,
  b"\r\n",[4])is None
 assert bR(b"\x00\xff","pentatriacontesc",64,
  b"\r\n")[0]==b"\\x00\\x7A"
 assert bE(b"\\x00\\x7A\r\n",
  "pentatriacontesc",64,b"\r\n",[8])==b"\x00\xff"
 assert bE(b"\\x7B\r\n","pentatriacontesc",64,
  b"\r\n",[4])is None
 assert bR(b"\x00\xff","tetratriacontesc",64,
  b"\r\n")[0]==b"\\v00\\v7H"
 assert bE(b"\\v00\\v7H\r\n",
  "tetratriacontesc",64,b"\r\n",[8])==b"\x00\xff"
 assert bE(b"\\v7I\r\n","tetratriacontesc",64,
  b"\r\n",[4])is None
 assert bR(b"\x00\xff","tritriacontesc",64,b"\r\n")[
  0]==b"\\b00\\b7O"
 assert bE(b"\\b00\\b7O\r\n","tritriacontesc",
  64,b"\r\n",[8])==b"\x00\xff"
 assert bE(b"\\b7P\r\n","tritriacontesc",64,
  b"\r\n",[4])is None
 assert bR(b"\x00\xff","dotriacontesc",64,b"\r\n")[
  0]==b"\\r00\\r7V"
 assert bE(b"\\r00\\r7V\r\n","dotriacontesc",
  64,b"\r\n",[8])==b"\x00\xff"
 assert bE(b"\\r80\r\n","dotriacontesc",64,
  b"\r\n",[4])is None
 assert bR(b"\x00\xff","hentriacontesc",64,b"\r\n")[
  0]==b"\\f00\\f87"
 assert bE(b"\\f00\\f87\r\n","hentriacontesc",
  64,b"\r\n",[8])==b"\x00\xff"
 assert bE(b"\\f88\r\n","hentriacontesc",64,
  b"\r\n",[4])is None
 assert bR(b"\x00\xff","triacontesc",64,b"\r\n")[0]\
  ==b"\\m00\\m8F"
 assert bE(b"\\m00\\m8F\r\n","triacontesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bE(b"\\m8G\r\n","triacontesc",64,
  b"\r\n",[4])is None
 assert bR(b"\x00\xff","enneaicosesc",64,b"\r\n")[0
  ]==b"\\l00\\l8N"
 assert bE(b"\\l00\\l8N\r\n","enneaicosesc",64
  ,b"\r\n",[8])==b"\x00\xff"
 assert bE(b"\\l8O\r\n","enneaicosesc",64,
  b"\r\n",[4])is None
 assert bR(b"\x00\xff","octaicosesc",64,b"\r\n")[0]\
  ==b"\\j00\\j93"
 assert bE(b"\\j00\\j93\r\n","octaicosesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bE(b"\\j94\r\n","octaicosesc",64,
  b"\r\n",[4])is None
 assert bR(b"\x00\xff","hexaicosesc",64,b"\r\n")[0]\
  ==b"\\z00\\z9L"
 assert bE(b"\\z00\\z9L\r\n","hexaicosesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bE(b"\\z9M\r\n","hexaicosesc",64,
  b"\r\n",[4])is None
 assert bR(b"\x00\xff","pentaicosesc",64,b"\r\n")[0
  ]==b"\\y00\\yA5"
 assert bE(b"\\y00\\yA5\r\n","pentaicosesc",64
  ,b"\r\n",[8])==b"\x00\xff"
 assert bE(b"\\yA6\r\n","pentaicosesc",64,
  b"\r\n",[4])is None
 assert bR(b"\x00\xff","icositetresc",64,b"\r\n")[0
  ]==b"\\k00\\kAF"
 assert bE(b"\\k00\\kAF\r\n","icositetresc",64
  ,b"\r\n",[8])==b"\x00\xff"
 assert bE(b"\\kB0\r\n","icositetresc",64,
  b"\r\n",[4])is None
 assert bR(b"\x00\xff","icositriesc",64,b"\r\n")[0]\
  ==b"\\g00\\gB2"
 assert bE(b"\\g00\\gB2\r\n","icositriesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bE(b"\\gB3\r\n","icositriesc",64,
  b"\r\n",[4])is None
 assert bR(b"\x00\xff","icosididesc",64,b"\r\n")[0]\
  ==b"\\v00\\vBD"
 assert bE(b"\\v00\\vBD\r\n","icosididesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bE(b"\\vBE\r\n","icosididesc",64,
  b"\r\n",[4])is None
 assert bR(b"\x00\xff","icosihenesc",64,b"\r\n")[0]\
  ==b"\\w00\\wC3"
 assert bE(b"\\w00\\wC3\r\n","icosihenesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bE(b"\\wC4\r\n","icosihenesc",64,
  b"\r\n",[4])is None
 assert bR(b"\x00\xff","icosaesc",64,b"\r\n")[0]==b"\\i00\\iCF"
 assert bE(b"\\i00\\iCF\r\n","icosaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bE(b"\\iCG\r\n","icosaesc",64,b"\r\n",
  [4])is None
 assert bR(b"\x00\xff","enneaesc",64,b"\r\n")[0]==b"\\n00\\nD8"
 assert bE(b"\\n00\\nD8\r\n","enneaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bE(b"\\nD9\r\n","enneaesc",64,b"\r\n",
  [4])is None
 assert bR(b"\x00\xff","octaesc",64,b"\r\n")[0]==b"\\o00\\oE3"
 assert bE(b"\\o00\\oE3\r\n","octaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bE(b"\\oE4\r\n","octaesc",64,b"\r\n",[
  4])is None
 assert bR(b"\x00\xff","heptaesc",64,b"\r\n")[0]==b"\\e00\\eF0"
 assert bE(b"\\e00\\eF0\r\n","heptaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bE(b"\\eF1\r\n","heptaesc",64,b"\r\n",
  [4])is None
 assert bR(b"\x00\xff","hexaesc",64,b"\r\n")[0]==b"\\h00\\hFF"
 assert bE(b"\\h00\\hFF\r\n","hexaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bE(b"\\hff\r\n","hexaesc",64,b"\r\n",[
  4])is None
 assert bR(b"\x00\xff","pentaesc",64,b"\r\n")[0]==b"\\p000\\p120"
 assert bE(b"\\p000\\p120\r\n","pentaesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bE(b"\\p121\r\n","pentaesc",64,b"\r\n"
  ,[5])is None
 assert bR(b"\x00\xff","tetraesc",64,b"\r\n")[0]==b"\\q000\\q143"
 assert bE(b"\\q000\\q143\r\n","tetraesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bE(b"\\q144\r\n","tetraesc",64,b"\r\n"
  ,[5])is None
 assert bR(b"\x00\xff","triesc",64,b"\r\n")[0]==b"\\t000\\t168"
 assert bE(b"\\t000\\t168\r\n","triesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bE(b"\\t169\r\n","triesc",64,b"\r\n",[
  5])is None
 assert bR(b"\x00\xff","duoesc",64,b"\r\n")[0]==b"\\d000\\d193"
 assert bR(b"\x00\xff","unesc",64,b"\r\n")[0]==b"\\u000\\u212"
 assert bR(b"\x00\xff","nonesc",64,b"\r\n")[0]==b"\\9000\\9313"
 assert bR(b"\x00\xff","octesc",64,b"\r\n")[0]==b"\\8000\\8377"
 assert bR(b"\x00\xff","septesc",64,b"\r\n")[0]==b"\\7000\\7513"
 assert bR(b"\x00\xff","ternesc",64,b"\r\n")[0]==b"\\t000000\\t100110"
 assert bR(b"Hi&<>$'\\\x00","chrprint",64,b"\r\n")[
  0]==b"Hi&<>$'\\x20\\x00"
 assert bE(b"\\x00\r\n","primary",64,b"\r\n",[
  4])==b"\x00"
 assert bE(b"\\x1Q\\x29\r\n","primary",64,
  b"\r\n",[8])==b"He"
 assert bE(b"\\x5P\r\n","primary",64,b"\r\n",[
  4])==b"\xff"
 assert bE(b"\\x0a\r\n","primary",64,b"\r\n",[
  4])==b"$"
 assert bE(b"\\x0b\r\n","primary",64,b"\r\n",[
  4])==b"%"
 assert bE(b"\\x0c\r\n","primary",64,b"\r\n",[
  4])==b"&"
 assert bE(b"\\x0d\r\n","primary",64,b"\r\n",[
  4])==b"'"
 assert bE(b"\\x0e\r\n","primary",64,b"\r\n",[
  4])==b"("
 assert bE(b"\\x0f\r\n","primary",64,b"\r\n",[
  4])==b")"
 assert bE(b"\\x0g\r\n","primary",64,b"\r\n",[
  4])==b"*"
 assert bE(b"\\x0h\r\n","primary",64,b"\r\n",[
  4])==b"+"
 assert bE(b"\\x0i\r\n","primary",64,b"\r\n",[
  4])==b","
 assert bE(b"\\x0j\r\n","primary",64,b"\r\n",[
  4])==b"-"
 assert bE(b"\\x0k\r\n","primary",64,b"\r\n",[
  4])is None
 assert bE(b"\\x0l\r\n","primary",64,b"\r\n",[
  4])is None
 assert bE(b"\\x0m\r\n","primary",64,b"\r\n",[
  4])is None
 assert bE(b"\\x0n\r\n","primary",64,b"\r\n",[
  4])is None
 assert bE(b"\\x0o\r\n","primary",64,b"\r\n",[
  4])is None
 assert bE(b"\\x0p\r\n","primary",64,b"\r\n",[
  4])is None
 assert bE(b"\\x0q\r\n","primary",64,b"\r\n",[
  4])is None
 assert bE(b"\\x0r\r\n","primary",64,b"\r\n",[
  4])is None
 assert bE(b"\\x0s\r\n","primary",64,b"\r\n",[
  4])is None
 assert bE(b"\\x0t\r\n","primary",64,b"\r\n",[
  4])is None
 assert bE(b"\\x0u\r\n","primary",64,b"\r\n",[
  4])is None
 assert bE(b"\\x0v\r\n","primary",64,b"\r\n",[
  4])is None
 assert bE(b"\\x0w\r\n","primary",64,b"\r\n",[
  4])is None
 assert bE(b"\\x0x\r\n","primary",64,b"\r\n",[
  4])is None
 assert bE(b"\\x0y\r\n","primary",64,b"\r\n",[
  4])is None
 assert bE(b"\\x0z\r\n","primary",64,b"\r\n",[
  4])is None
 assert bE(b"\\x5Q\r\n","primary",64,b"\r\n",[
  4])is None
 assert bE(b"\\xjj\r\n","primary",64,b"\r\n",[
  4])is None
 assert bE(b"\\x0Z\r\n","primary",64,b"\r\n",[
  4])==b"#"
 assert bE(b"\\v00\r\n","primary",64,b"\r\n",[
  4])is None
 assert bE(b"x00\r\n","primary",64,b"\r\n",[3]
  )is None
 assert bE(b"\\x0\r\n","primary",64,b"\r\n",[3
  ])is None
 assert bE(b"\\x0\\x1\\xA\\x5P\r\n","minimal",
  64,b"\r\n",[13])==b"\x00\x01\x0a\xff"
 assert bE(b"\\x00\r\n","minimal",64,b"\r\n",[
  4])is None
 assert bE(b"\\d000\\d193\r\n","duoesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bE(b"\\d194\r\n","duoesc",64,b"\r\n",[
  5])is None
 assert bE(b"\\u000\\u212\r\n","unesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bE(b"\\u213\r\n","unesc",64,b"\r\n",[5
  ])is None
 assert bE(b"\\9000\\9313\r\n","nonesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bE(b"\\9314\r\n","nonesc",64,b"\r\n",[
  5])is None
 assert bE(b"\\8000\\8377\r\n","octesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bE(b"\\8400\r\n","octesc",64,b"\r\n",[
  5])is None
 assert bE(b"\\7000\\7513\r\n","septesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bE(b"\\7514\r\n","septesc",64,b"\r\n",
  [5])is None
 assert bE(b"\\t000000\\t100110\r\n","ternesc"
  ,64,b"\r\n",[16])==b"\x00\xff"
 assert bE(b"\\t100111\r\n","ternesc",64,
  b"\r\n",[8])is None
 assert bR(b"\x00\xff","quinesc",64,b"\r\n")[0]==b"\\50000\\52010"
 assert bE(b"\\50000\\52010\r\n","quinesc",64,
  b"\r\n",[12])==b"\x00\xff"
 assert bR(b"\x00\xff","quatesc",64,b"\r\n")[0]==b"\\q0000\\q3333"
 assert bE(b"\\q0000\\q3333\r\n","quatesc",64,
  b"\r\n",[12])==b"\x00\xff"
 assert bE(b"Hi&<>$'\\x20\\x00\r\n","chrprint"
  ,64,b"\r\n",[15])==b"Hi&<>$'\\\x00"
 assert bE(b"\\x00 \r\n","primary",64,b"\r\n",
  [5])is None
 assert bE(b"\\x00\t\r\n","primary",64,b"\r\n"
  ,[5])is None
 assert bE(b"\xff\\n00\r\n","primary",64,
  b"\r\n",[5])is None
 ot=bR(b"foob","check",64,b"\r\n")
 sl=bE(ot[0]+b"\r\n","check",64,
  b"\r\n",[len(r)for r in ot[3]])
 assert sl[:4]==b"foob";assert len(sl)==8
 single=cz(["a","a","a","a","a"])
 assert single["decode_ok"]is True;assert single["chunks"]==1
 assert single["total"]==sum(single["split"].values())
 assert single["header"]+single["payload"]==single["total"]
 assert single["header_vals"][1]=="IDENTIFIERS";assert single["header_vals"][2]==64
 assert single["header_bytes"]==(b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["hexaquadragesary_text"].startswith(
  b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["hexaquadragesary_text"].endswith(
  b"-----END IDENTIFIERS-----\r\n")
 assert single["fields"][7]==("x_marker_count",single["data_bytes"])
 assert single["fields"][8]==("hexaquadragesary_digit_count",2*single[
  "data_bytes"])
 assert single["fields"][9]==("backslase_count",single["data_bytes"])
 assert single["fields"][10]==("pentaquadragesary_digit_count",0)
 assert single["fields"][11]==("x_count",0)
 assert single["fields"][12]==("octal_digit_count",0)
 assert single["fields"][16]==("hex_digit_count",0)
 assert single["fields"][20]==("total_digit_count",2*single["data_bytes"]
  )
 assert single["fields"][5][1]==single["data_bytes"]
 assert single["fields"][13][1]==0;assert single["fields"][14][1]<=64
 pair=cz(["a","b","a","b","a","b"])
 assert pair["decode_ok"]is True;assert pair["wlit"]==1
 seq=["_a"]*20+["B"]*5+["c","d","e"];core=cz(seq)
 assert core["decode_ok"]is True;assert core["covered"]==len(seq)
 assert core["trailing"]==0;assert core["header"]+core["payload"]==core["total"]
 rL=cz([f"x{i}"for i in range(70)])
 assert rL["chunks"]==1;assert rL["decode_ok"]is True
 for kw in({"line_size":76},{"line_size":72},{"line_size":0},{
  "alphabet_mode":"boundary","line_size":60},{"alphabet_mode":"minimal"},
  {"alphabet_mode":"pentaquadragesc"},{"alphabet_mode":"tetraquadragesc"}
  ,{"alphabet_mode":"triquadragesc"},{"alphabet_mode":"duoquadragesc"},{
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
  assert cz(seq,**kw)["decode_ok"]is True,kw
 assert jr(seq)["decode_ok"]is True
 assert fH(seq)["decode_ok"]is True
 assert jD(seq)["decode_ok"]is True
 assert nN(seq)["decode_ok"]is True
 assert nI(seq)["decode_ok"]is True;assert tD(seq)["decode_ok"]is True
 assert q8(seq)["decode_ok"]is True;assert o0(seq)["decode_ok"]is True
 assert pK(seq)["decode_ok"]is True;assert sf(seq)["decode_ok"]is True
 assert ke(seq)["decode_ok"]is True;assert sU(seq)["decode_ok"]is True
 assert j9(seq)["decode_ok"]is True
 assert j9(seq)["decode_ok"]is True
 assert kb(seq)["decode_ok"]is True;assert sQ(seq)["decode_ok"]is True
 assert se(seq)["decode_ok"]is True;assert qT(seq)["decode_ok"]is True
 assert qU(seq)["decode_ok"]is True;assert q0(seq)["decode_ok"]is True
 assert sk(seq)["decode_ok"]is True;assert s5(seq)["decode_ok"]is True
 assert oB(seq)["decode_ok"]is True
 assert lq(seq)["decode_ok"]is True;assert sV(seq)["decode_ok"]is True
 assert qm(seq)["decode_ok"]is True;assert oZ(seq)["decode_ok"]is True
 assert uC(seq)["decode_ok"]is True;assert me(seq)["decode_ok"]is True
 assert rU(seq)["decode_ok"]is True;assert nk(seq)["decode_ok"]is True
 assert pn(seq)["decode_ok"]is True;assert rQ(seq)["decode_ok"]is True
 assert po(seq)["decode_ok"]is True;assert rS(seq)["decode_ok"]is True
 assert lw(seq)["decode_ok"]is True;assert rN(seq)["decode_ok"]is True
 assert qo(seq)["decode_ok"]is True
 assert kn(seq)["decode_ok"]is True
 assert iU(seq)["decode_ok"]is True
 assert pr(seq)["decode_ok"]is True;assert s4(seq)["decode_ok"]is True
 assert g7(seq)==s4(seq)["total"];empty=bT([])
 assert empty["primary"]==0.0;assert empty["eligible"][0]==0
 assert empty["summary"]==[0.0,0.0,0.0,0.0];assert empty["hexaquadragesary"][3]==()
 so=bT(["a"]*20);assert so["eligible"][0]==1
 assert so["plugin"][0]==0.0;assert so["primary"]>0.0
 pz=["a","b","a","c","a","b"];mixed=bT(pz)
 assert mixed["primary"]>0.0
 h_bits= -(0.5*math.log2(0.5)+(1/3)*math.log2(1/3)+(1/6)*math.log2(1/6))
 assert abs(mixed["plugin"][1]-h_bits)<1e-9;assert t1(seq)["decode_ok"]is True
 assert kP(seq)["decode_ok"]is True
 assert p5(seq)["decode_ok"]is True;assert pN(seq)["decode_ok"]is True
 assert mB(seq)["decode_ok"]is True;assert rT(seq)["decode_ok"]is True
def test_analyze_results_identifier_hexaquadragesary_escape_first_last():
 ids=ed();assert ids[:10]==EXPECTED_FIRST10
 assert ids[-10:]==EXPECTED_LAST10
 digest=hashlib.sha256(repr(ids).encode()).hexdigest();assert digest==EXPECTED_SHA256
 assert ky()==EXPECTED_DOC_ANCHORS
 assert fv()==EXPECTED_DOC_OCCURRENCES
