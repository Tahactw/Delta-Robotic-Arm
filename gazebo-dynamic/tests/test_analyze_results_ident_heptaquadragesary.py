"""Static parity contract (#9944): scripts/analyze_results.py identifier-heptaquadragesary-escape
item-sequence codelength profile vs documented
anchors (none invented); assumptions in PR body.
EXPECTED tables and comparator core segment live in
analyze_results_ident_heptaquadragesary_expected.py (split to stay under the 1048576-byte
inventory threshold)."""
import ast
import hashlib
import heapq
import math
import re
from collections import Counter
from pathlib import Path
from analyze_results_ident_heptaquadragesary_expected import (
    EXPECTED_TOTAL,
    EXPECTED_DISTINCT,
    EXPECTED_MAX_FREQUENCY,
    EXPECTED_MAX_SORTED,
    EXPECTED_MIN_FREQUENCY,
    EXPECTED_MIN_SORTED,
    EXPECTED_PLUGIN,
    EXPECTED_HEPTAQUADRAGESARY,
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
    bE,
    aN,
    a5,
    aM,
    a8,
    aC,
    aG,
    aE,
    an,
    ac,
    ad,
    ay,
    av,
    al,
    aQ,
    ak,
    ax,
    am,
    aw,
    ao,
    ap,
    a2,
    aP,
    aD,
    aO,
    a3,
    a4,
    bw,
    a0,
    be,
    a1,
    bc,
    a6,
    a7,
    bn,
    bl,
    br,
    bC,
    bq,
    bm,
    bD,
    bx,
    bf,
    by,
    bv,
    bB,
    bF,
    bR,
    bK,
    ah,
    aa,
    ab,
    au,
    aq,
    af,
    aL,
    ae,
    at,
    ag,
    ar,
    ai,
    aI,
    aW,
    aH,
    aZ,
    az,
    aF,
    aB,
    aj,
    aT,
    aK,
    aA,
    aJ,
    aU,
    aV,
    bs,
    aR,
    ba,
    aS,
    a9,
    aX,
    aY,
    bk,
    bg,
    bp,
    bz,
    bo,
    bj,
    bA,
    bt,
    bb,
    bu,
    bT,
    bJ,
    bL,
    bI,
    bZ,
    bH,
    bS,
    bG,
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
def eh():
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
def kR(ids):
 return Counter(ids)
def iA(ids,target):
 return sorted(x for x,f in kR(ids).items()if f==target)
def pC(vals):
 if not vals:
  return 0.0
 vals=sorted(vals);h=(len(vals)-1)*0.5;lo,hi=math.floor(h),math.ceil(h)
 return vals[lo]+(h-lo)*(vals[hi]-vals[lo])
def tU(vals):
 return sum(vals)/len(vals)if vals else 0.0
def t6(vals):
 if not vals:
  return 0.0
 mu=tU(vals)
 return math.sqrt(sum((v-mu)**2 for v in vals)/len(vals))
def stats4(vals):
 if not vals:
  return(0.0,0.0,0.0,0.0)
 return(r12(tU(vals)),r12(pC(vals)),r12(min(vals)),r12(max(
  vals)))
def vk_of(freq):
 return Counter(f for f in freq.values()if f>0)
def eW(freq):
 freq={x:f for x,f in freq.items()if f>0};n=sum(freq.values())
 if not n:
  return 0.0
 return-sum((f/n)*math.log(f/n)for f in freq.values())
def to(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result-=1.0/x;x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(math.log(x)-0.5*inv-inv2/12.0+inv2**2/120.0-inv2**3/252.0)
 return result
def sP(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result+=1.0/(x*x);x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(inv+0.5*inv2+inv*inv2/6.0-inv2**2*inv/30.0+inv2**3*inv/42.0)
 return result
ALPHAS=[10**(-3+0.25*j)for j in range(17)]
def tZ(freqs,n=None,v=None,js=None,pn=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 if js is None:
  js=list(range(17))
 if pn is None:
  pn=[0.0]*len(js)
 rows=[]
 for j,lp in zip(js,pn):
  a=ALPHAS[j];big_a=n+v*a
  if big_a>0 and v>0:
   e_val=to(big_a+1)-sum(((f+a)/big_a)*to(f+a+1)for f in freqs)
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
 primary=sum(r["w"]*r["e"]for r in rows);tQ=rows[0]if rows else None
 for r in rows:
  if tQ is None or r["w"]>tQ["w"]:
   tQ=r
 return{"rows":rows,"primary":primary,"map":tQ,"n":n,"v":v}
jL=0.5772156649015328606
def eL(k):
 rz=sum(1/j for j in range(1,k));psi_k= -jL+rz
 alt=sum(((-1)**(j-1))/j for j in range(1,k))
 rE=(math.log(2)-((-1)**(k-1))*(math.log(2)-alt))
 return-psi_k+((-1)**k)*rE
def eP(freq):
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
def fv(ids):
 freq=kR(ids);n,v=len(ids),len(freq)
 mH=("miller_madow","panzeri_treves","grassberger",
  "hausser_strimmer","chao_shen","basharin_sd","jackknife_entropy",
  "simpson","gini_simpson","renyi_2","berger_parker")
 lj=("chao1","chao1_bc","zelterman","chao_bunge10","chao_lee",
  "efron_thisted10","good_toulmin10","jackknife1","jackknife2",
  "bootstrap","good_turing_v_over_c","margalef","menhinick","ttr")
 if not n or not v:
  return([(label,0.0)for label in mH],[(label,0.0)for label in
   lj],0.0)
 vk=vk_of(freq);v1,v2=vk.get(1,0),vk.get(2,0);h=eW(freq)
 corr=(v-1)/(2*n);s_val=sum(n/f for f in freq.values())
 t3=h+corr+(s_val-1)/(12*n*n)
 grassberger=sum((f/n)*(math.log(n)+eL(f))for f in freq.
  values())
 ra=1-v1/n;h_cs=0.0
 for f in freq.values():
  ph=ra*f/n;denom=1-(1-ph)**n
  if ph>0 and denom>0:
   h_cs-=ph*math.log(ph)/denom
 m2=sum((f/n)*math.log(f/n)**2 for f in freq.values());q_var=max(m2-h*h,0.0)
 sd_b=math.sqrt(q_var/n+(v-1)/(2*n*n))
 if n>=2:
  rQ=0.0
  for ident,f in freq.items():
   ue=dict(freq);ue[ident]-=1;rQ+=(f/n)*eW(ue)
  pb=n*h-(n-1)*rQ
 else:
  pb=h
 ps=[f/n for f in freq.values()];simpson=sum(p*p for p in ps)
 tw=[("miller_madow",h+corr),("panzeri_treves",t3),(
  "grassberger",grassberger),("hausser_strimmer",eP(freq)),
  ("chao_shen",h_cs),("basharin_sd",sd_b),("jackknife_entropy",pb)
  ,("simpson",simpson),("gini_simpson",1-simpson),("renyi_2",-math.log(
  simpson)if simpson>0 else 0.0),("berger_parker",max(ps)),]
 chao1=(v+v1**2/(2*v2)if v2>0 else v+v1*(v1-1)/2);chao1_bc=v+v1*(v1-1)/(2*(v2+1))
 lam_z=2*v2/v1 if v1 else 0.0;q_z=1-math.exp(-lam_z)
 zelterman=v/q_z if q_z>0 else float(v);n_rare=sum(k*vk.get(k,0)for k in range(1,11))
 q_rare=sum(k*k*vk.get(k,0)for k in range(1,11))
 theta=(1-v1*q_rare/n_rare**2 if n_rare else 0.0)
 ul=sum(1 for f in freq.values()if f>10)
 tl=sum(1 for f in freq.values()if 2<=f<=10)
 mm=(ul+tl/theta if theta>0 else float(v))
 if ra>0 and n>1:
  kk=sum(f*(f-1)for f in freq.values());gamma2=max(v/ra*kk/(n*(n-1))-1.0,0.0)
  chao_lee=v/ra+v1/ra*gamma2
 else:
  chao_lee=float(v)
 s10=v+sum(((-1)**(k+1))*vk.get(k,0)for k in range(1,11));jack1=v+v1*(n-1)/n
 jack2=(v+v1*(2*n-3)/n-v2*(n-2)**2/(n*(n-1))if n>=2 else 0.0)
 bootstrap=v+sum((1-f/n)**n for f in freq.values())
 kU=(v/ra if ra>0 else float(v))
 sz=[("chao1",chao1),("chao1_bc",chao1_bc),("zelterman",zelterman),
  ("chao_bunge10",mm),("chao_lee",chao_lee),("efron_thisted10",
  float(s10)),("good_toulmin10",float(s10)),("jackknife1",jack1),(
  "jackknife2",jack2),("bootstrap",bootstrap),("good_turing_v_over_c",
  kU),("margalef",(v-1)/math.log(n)if n>1 else 0.0),("menhinick"
  ,v/math.sqrt(n)),("ttr",v/n),]
 return tw,sz,sd_b
def iZ(freqs,beta,n=None,v=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 big_a=n+v*beta
 if big_a<=0 or not freqs:
  return 0.0,0.0,big_a
 h_val=to(big_a+1)-sum(((f+beta)/big_a)*to(f+beta+1)for f in
  freqs)
 hq= -sum(((f+beta)/big_a)*math.log((f+beta)/big_a)for f in freqs if f+
  beta>0)
 return h_val,hq,big_a
def hV(freqs,uf):
 freqs=[f for f in freqs if f>0];n=sum(freqs)
 if not n or uf>=1:
  return 0.0
 return-sum((1-uf)*(f/n)*math.log((1-uf)*(f/n))for f in freqs)
def uE(freqs,uf,split):
 base=hV(freqs,uf)
 if uf>0 and split>0:
  return base+uf*math.log(split/uf)
 return base
def n5(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values());n=sum(freqs)
 if not n:
  return 0.0,0.0,0.0
 v1=sum(1 for f in freqs if f==1);uf=v1/(n+v1)if n+v1>0 else 0.0
 return(hV(freqs,uf),uE(freqs,uf,v1),uf)
def mI(qs):
 return-sum(q*math.log(q)for q in qs if q>0)
def kB(ps,qs):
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
def kn_qs(freqs,rj=0.75,lam=None,lower=None):
 freqs=[f for f in freqs if f>0];n,v=sum(freqs),len(freqs)
 if not n or not v:
  return[],0.0
 if lam is None:
  lam=rj*v/n
 if lower is None:
  lower=[1/v]*v
 qs=[max(f-rj,0.0)/n+lam*u for f,u in zip(freqs,lower)]
 return qs,lam
def hD(freq):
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
 _,_,_,_,c1,c2,c3=hD(freq)
 def disc(f):
  return c1 if f==1 else c2 if f==2 else c3
 lam=sum(disc(f)for f in freqs)/n;qs=[max(f-disc(f),0.0)/n+lam/v for f in freqs]
 return qs,lam
def nf(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0,0.0
 qs,lam=kn_qs(freqs);qms,_=mkn_qs(freq)
 return mI(qs),mI(qms),lam
def jc(freq):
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
def ne(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0
 return(mI(jm_qs(freqs)),jc(freq))
def rG(freq,qb=5,rj=0.75,lower=None,n_q=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"alpha":0.0,"r":0.0,"qs":[],"seen":[],"sum_seen":0.0}
 seen=[f>qb for f in freqs];tm=n if n_q is None else n_q
 qs=[(f-rj)/tm if s else 0.0 for f,s in zip(freqs,seen)]
 sum_seen=sum(q for q,s in zip(qs,seen)if s);uf=1.0-sum_seen
 if not any(not s for s in seen):
  alpha=0.0
  if sum_seen>0:
   qs=[q/sum_seen if s else 0.0 for q,s in zip(qs,seen)];sum_seen=sum(qs)
 else:
  if lower is None:
   u_val=1.0/(v if v_u is None else v_u)if(v if v_u is None else v_u)else 0.0
   lower=[u_val]*v
  uq=sum(u for u,s in zip(lower,seen)if not s)
  alpha=uf/uq if uq else 0.0
  qs=[q if s else alpha*u for q,s,u in zip(qs,seen,lower)]
 return{"h":mI(qs),"alpha":alpha,"r":uf,"qs":qs,"seen":seen,
  "sum_seen":sum_seen}
def jb(freq):
 raw=rG(freq)
 return raw["h"],raw["alpha"],raw["r"]
def sb_raw(freq,qb=5,alpha=0.4,lower=None,n_s=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"z":0.0,"qs":[],"rs":[],"seen":[]}
 seen=[f>qb for f in freqs];tm=n if n_s is None else n_s
 if lower is None:
  vv=v if v_u is None else v_u;u_val=1.0/vv if vv else 0.0;lower=[u_val]*v
 rs=[f/tm if s and tm else alpha*u if not s else 0.0 for f,s,u
  in zip(freqs,seen,lower)]
 z=sum(rs);qs=[r/z if z else 0.0 for r in rs]
 return{"h":mI(qs),"z":z,"qs":qs,"rs":rs,"seen":seen}
def nO(freq):
 raw=sb_raw(freq)
 return raw["h"],raw["z"]
def gI(freq,kmax=10,sV=False,use_z=True,lz=
 None):
 freq={x:f for x,f in freq.items()if f>0};vk=vk_of(freq)
 sb=sorted(k for k,c in vk.items()if c>0);z_of_k={}
 for idx,k in enumerate(sb):
  q=sb[idx-1]if idx else 0;t=(sb[idx+1]if idx+1<len(sb)else 2*k-q)
  z_of_k[k]=ratio(2*vk[k],t-q)
 ks=[k for k in sb if kmax is None or k<=kmax]
 if not ks:
  return ks,z_of_k,0.0,0.0,0.0,[]
 ys=[math.log(z_of_k[k])if use_z and z_of_k[k]>0 else math.log(vk[k])if
  not use_z else 0.0 for k in ks]
 xs=[math.log(k)for k in ks]
 if lz is not None:
  b=lz;a=tU([y-b*x for x,y in zip(xs,ys)])
 elif len(ks)<2:
  b,a=0.0,ys[0]
 else:
  ws=[vk[k]if sV else 1.0 for k in ks];sw=sum(ws)
  mx=sum(w*x for w,x in zip(ws,xs))/sw;my=sum(w*y for w,y in zip(ws,ys))/sw
  denom=sum(w*(x-mx)**2 for w,x in zip(ws,xs))
  b=(sum(w*(x-mx)*(y-my)for w,x,y in zip(ws,xs,ys))/denom if denom else
   0.0)
  a=my-b*mx
 residuals=[y-(a+b*x)for x,y in zip(xs,ys)];my=tU(ys)
 ss_tot=sum((y-my)**2 for y in ys);ss_res=sum(r*r for r in residuals)
 r2=1-ss_res/ss_tot if ss_tot>0 else 0.0
 return ks,z_of_k,a,b,r2,residuals
def pZ(k,b):
 if k<1:
  return 0.0
 return(k+1)*(1+1/k)**b
def uo(freq,kmax=10,sV=False,use_z=True,lz=None,
 uf=None,rj="smoothed"):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 ks,z_of_k,a,b,r2,residuals=gI(freq,kmax=kmax,sV=
  sV,use_z=use_z,lz=lz)
 if not n or not v:
  return{"h":0.0,"p0":0.0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":z_of_k,
   "residuals":residuals,"qs":[],"fstars":[],"sum_fstar":0.0}
 vk=vk_of(freq);v1=vk.get(1,0);p0=ratio(v1,n)if uf is None else uf
 def rw(k):
  if rj=="none":
   return float(k)
  if rj=="raw_turing"and vk.get(k+1,0)>0 and vk.get(k,0):
   return(k+1)*vk[k+1]/vk[k]
  return pZ(k,b)
 fstars=[rw(f)for f in freqs];sum_fstar=sum(fstars)
 qs=[(1-p0)*fs/sum_fstar if sum_fstar else 0.0 for fs in fstars]
 return{"h":mI(qs),"p0":p0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":
  z_of_k,"residuals":residuals,"qs":qs,"fstars":fstars,"sum_fstar":
  sum_fstar}
def lw(freq):
 raw=uo(freq)
 return raw["h"],raw["p0"],raw["a"],raw["b"]
def eS(ids):
 left={x:set()for x in set(ids)};right={x:set()for x in set(ids)}
 for prev,cur in zip(ids,ids[1:]):
  left[cur].add(prev);right[prev].add(cur)
 return({x:len(s)for x,s in left.items()},{x:len(s)for x,s in right.items
  ()})
def i9(uF):
 items=sorted(uF.items())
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
def dg(lengths):
 out={};code,prev=0,0
 for ident,length in sorted(lengths.items(),key=lambda kv:(kv[1],kv[0])):
  code<<=(length-prev);out[ident]=format(code,"b").zfill(length);code+=1;prev=length
 return out
def jB(freq):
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
def fH(freq):
 freq={x:f for x,f in freq.items()if f>0};n,v=sum(freq.values()),len(freq)
 if not n or not v:
  return(0.0,0.0,0.0,0)
 lengths,_,_=i9(freq);h_bits=eW(freq)/math.log(2)
 length=sum(f*lengths[x]for x,f in freq.items())/n
 return(length,h_bits,length-h_bits,max(lengths.values()))
def ha(ids,alpha,ks=()):
 v=len(set(ids));counts={};total=0.0;prefix={};wanted=set(ks)
 for t,ident in enumerate(ids,start=1):
  before=counts.get(ident,0.0)+alpha;denom=(t-1)+alpha*v
  if denom>0 and before>0:
   total-=math.log2(before/denom)
  counts[ident]=counts.get(ident,0.0)+1
  if t in wanted:
   prefix[t]=total
 return total,prefix
def ow(x):
 return math.ceil(math.log2(x))if x>1 else 0
def nl(seq):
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
def tM(seq,n4=None):
 parse=nl(seq);v=(len(set(seq))if n4 is None else n4)
 literal=ow(max(v,1))
 bits=sum(ow(max(b,1))+literal for b in parse["bounds"])
 if parse["incomplete"]is not None:
  bits+=ow(max(parse["dict_size"],1))
 return parse,float(bits)
def tN(seq):
 n=len(seq);freq=kR(seq)
 h_bits=(eW(freq)/math.log(2)if n else 0.0);parse,bits=tM(seq)
 c=len(parse["phrases"]);norm=(c*math.log2(n)/n if n>1 else 0.0)
 return(h_bits,c,bits,ratio(bits,n),norm)
def nU(x):
 return(1,x)if isinstance(x,str)else(0,x)
def lu(seq):
 sent="__sentinel__";t8=set(seq)
 while sent in t8:
  sent+="_"
 return sent
def jG(ranks):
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
def dA(ranks):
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
def nC(seq,alphabet):
 lst=list(alphabet);out=[]
 for x in seq:
  idx=lst.index(x);out.append(idx)
  if idx:
   lst.pop(idx);lst.insert(0,x)
 return out
def uk(seq):
 runs=[]
 for x in seq:
  if runs and runs[-1][0]==x:
   runs[-1]=(x,runs[-1][1]+1)
  else:
   runs.append((x,1))
 return runs
def di(counts,total):
 if not total:
  return 0.0
 return-sum((c/total)*math.log2(c/total)for c in counts if c)
def q3(seq,hL="first",r4=None):
 seq=list(seq);n=len(seq);alphabet=sorted(set(seq),key=nU)
 if hL=="none":
  sent=None;ext=seq;rank={x:i for i,x in enumerate(alphabet)}
  order=dA([rank[x]for x in ext])
  last=[ext[i-1]for i in order]if n else[];primary_index=order.index(0)if n else 0
 else:
  sent=lu(seq);ext=seq+[sent]
  if hL=="last":
   rank={x:i for i,x in enumerate(alphabet)};rank[sent]=len(alphabet)
  else:
   rank={sent:0};rank.update({x:i+1 for i,x in enumerate(alphabet)})
  order=jG([rank[x]for x in ext]);last=[ext[i-1]for i in order]
  primary_index=order.index(0)
 m=len(ext);runs=uk(last)
 if r4 is not None:
  jm=list(r4)
 elif sent is not None:
  jm=[sent]+alphabet
 else:
  jm=alphabet
 mtf=nC(last,jm)
 h_mtf_bits=di(Counter(mtf).values(),m);b_mtf=m*h_mtf_bits
 h_l_bits=di(Counter(last).values(),m);starts={}
 for pos,x in enumerate(sorted(last,key=lambda y:rank[y])):
  starts.setdefault(x,pos)
 seen=Counter();lf=[]
 for x in last:
  lf.append(starts[x]+seen[x]);seen[x]+=1
 oC=[];idx=primary_index
 for _ in range(m):
  oC.append(last[idx]);idx=lf[idx]
 ud=oC[::-1]
 return{"n":n,"m":m,"sentinel":sent,"primary_index":primary_index,"last":
  last,"runs":runs,"run_count":len(runs),"mtf":mtf,"zero_share":ratio(mtf
  .count(0),m),"h_mtf_bits":h_mtf_bits,"b_mtf":b_mtf,"per_token":ratio(
  b_mtf,n),"h_l_bits":h_l_bits,"b_bwt0":m*h_l_bits,"lf":lf,"inverse_ok":
  ud==ext,}
def sl(seq,pB=2,method="C",n1=True,r1=None):
 seq=list(seq);n=len(seq);uA=len(set(seq))
 uB=(uA if r1 is None else r1)
 contexts={o:{}for o in range(pB+1)};bits=[];probs=[];coded=[]
 escape_counts=Counter()
 for t,x in enumerate(seq):
  prob=1.0;la=None
  for order in range(pB,-1,-1):
   if order>t:
    escape_counts[order]+=1
    continue
   ctx=tuple(seq[t-order:t])if order else();ti=contexts[order].get(ctx)
   if not ti:
    escape_counts[order]+=1
    continue
   total=sum(ti.values());distinct=len(ti);c=ti.get(x,0)
   if c>0:
    if method=="A":
     factor=c/(total+1)
    elif method=="B":
     factor=(c-0.5)/total
    elif method=="D":
     factor=(2*c-1)/(2*total)
    else:
     factor=c/(total+distinct)
    prob*=factor;la=order
    break
   if method=="A":
    factor=1/(total+1)
   elif method in("B","D"):
    factor=distinct/(2*total)
   else:
    factor=distinct/(total+distinct)
   prob*=factor;escape_counts[order]+=1
  if la is None:
   la= -1;prob*=(1/uB if uB>0 else 1.0)
  probs.append(prob);bits.append(-math.log2(prob)if prob>0 else 0.0)
  coded.append(la)
  if n1 or la<0:
   top=pB
  else:
   top=la
  for order in range(min(top,t)+1):
   ctx=tuple(seq[t-order:t])if order else()
   ti=contexts[order].setdefault(ctx,Counter());ti[x]+=1
 return{"bits":bits,"probs":probs,"coded":coded,"escape_counts":
  escape_counts,"contexts":contexts,"total_bits":sum(bits)}
def po(a,b):
 m=max(a,b)
 return m+math.log(math.exp(a-m)+math.exp(b-m))
def rf(seq,pA=2,alpha=0.5,prior=0.5,me=None):
 seq=list(seq);n=len(seq);uA=len(set(seq))
 uz=(uA if me is None else me);nodes={};bits=[];probs=[]
 kt_bits=[[],[],[]]
 def tY(ctx):
  node=nodes.get(ctx)
  if node is None:
   node={"counts":Counter(),"total":0,"log_pe":0.0,"log_pw":0.0,
    "sum_child":0.0}
   nodes[ctx]=node
  return node
 for t,x in enumerate(seq):
  path=[tuple(seq[t-d:t])if d else()for d in range(min(pA,t)+1)]
  for ctx in path:
   tY(ctx)
  for d in range(3):
   ctx=(tuple(seq[t-d:t])if d and t>=d else());node=nodes.get(ctx)
   c=node["counts"].get(x,0)if node else 0;total=node["total"]if node else 0
   q=((c+alpha)/(total+alpha*uz)if uz>0 else 1.0)
   kt_bits[d].append(-math.log2(q)if q>0 else 0.0)
  lk=nodes[()]["log_pw"]
  for ctx in path:
   node=nodes[ctx]
   if uz>0:
    node["log_pe"]+=math.log((node["counts"].get(x,0)+alpha)/(node[
     "total"]+alpha*uz))
  oz=None;oy=None
  for depth in range(len(path)-1,-1,-1):
   node=nodes[path[depth]];old_pw=node["log_pw"]
   if depth==pA:
    new_pw=node["log_pe"]
   else:
    if oz is not None:
     node["sum_child"]+=(oy-oz)
    new_pw=po(math.log(prior)+node["log_pe"],math.log(1-prior)+
     node["sum_child"])
   node["log_pw"]=new_pw;oz,oy=old_pw,new_pw
  delta=nodes[()]["log_pw"]-lk;probs.append(math.exp(delta))
  bits.append(-delta/math.log(2))
  for ctx in path:
   node=nodes[ctx];node["counts"][x]+=1;node["total"]+=1
 return{"bits":bits,"probs":probs,"total_bits":sum(bits),"nodes":nodes,
  "kt_bits":kt_bits}
def r7(node,depth,pA=2,prior=0.5):
 if depth==pA:
  return 1.0
 return math.exp(math.log(prior)+node["log_pe"]-node["log_pw"])
def lg(seq,tie="min_repr",mz="overlap",qb=2,cap=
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
  if mz=="nonoverlap":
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
  if best<qb:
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
def hk(sym,rules):
 if sym[0]=="T":
  return[sym[1]]
 a,b=rules[sym[1]]
 return hk(a,rules)+hk(b,rules)
def gF(seq,**kw):
 seq=list(seq);n=len(seq);v=len(set(seq));core=lg(seq,**kw)
 r_count=len(core["rules"]);m=len(core["final"]);g=m+2*r_count;alphabet=v+r_count
 b_fixed=float(g*ow(alphabet))if alphabet>1 else 0.0
 return{"core":core,"n":n,"v":v,"r_count":r_count,"m":m,"g":g,"alphabet":
  alphabet,"b_fixed":b_fixed,"per_token":ratio(b_fixed,n),"g_over_n":
  ratio(g,n)}
def rl(seq,alpha0=0.5,qb=4,beta=0.5,guard=True,reset=True):
 seq=list(seq);v=len(set(seq))
 def pF(b,total):
  return{"b":b,"e":{},"C":total,"next":{},"default":0,"tc":{},"visits":0}
 states=[pF(alpha0,v*alpha0)];current=0;clones=0;bits=[];probs=[];coded_at=[]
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
  dB=states[dest]["visits"]-(1 if dest==current else 0);cloned=False
  if st["tc"][x]>=qb and(not guard or dB>st["tc"][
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
def pP(vals,q):
 if not vals:
  return 0.0
 s=sorted(vals)
 if len(s)==1:
  return float(s[0])
 pos=q*(len(s)-1);lo=math.floor(pos);hi=math.ceil(pos)
 if lo==hi:
  return float(s[int(pos)])
 return s[lo]+(s[hi]-s[lo])*(pos-lo)
def il(syms):
 try:
  return sorted(syms)
 except TypeError:
  return sorted(syms,key=repr)
def qF(freq,m,alloc="primary"):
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
def pR(seq,m=None,alloc="primary",go="asc",tA=
 False,lower=1<<23,flush=4):
 seq=list(seq);freq=kR(seq);n,v=len(seq),len(freq)
 if m is None:
  m=4096 if v<=4096 else 1
  while m<2*v:
   m<<=1
 elif m<v:
  m=1
  while m<2*v:
   m<<=1
 mbits=int(math.log2(m))if m>0 else 0
 if go=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=il(freq)
 q=qF(freq,m,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/m)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/m)*math.log2(q[x]/m)for x in alphabet)if v else 0.0)
 pH=(list(range(n))if tA else list(range(n-1,-1,-1)));state=lower
 emitted=[];rows=[]
 for pos in pH:
  x=seq[pos];before=state;qq,cc=q[x],cum[x];x_max=((lower>>mbits)<<8)*qq;cnt=0
  while state>=x_max:
   emitted.append(state&255);state>>=8;cnt+=1
  state=((state//qq)<<mbits)+(state%qq)+cc
  rows.append((pos+1,x,qq,cc,before,cnt,state))
 x_final=state;tq=len(emitted)
 if not n:
  total_bits=0.0
 elif flush is None:
  total_bits=8*tq+math.log2(x_final)
 else:
  total_bits=float(8*(tq+flush))
 stack=list(emitted);dstate=x_final;decoded=[];sI=[None]*m if v else[]
 for x in alphabet:
  for slot in range(cum[x],cum[x]+q[x]):
   sI[slot]=x
 ok=True
 for _ in range(n):
  slot=dstate&(m-1);x=sI[slot]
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
 rr=list(reversed(seq))if tA else list(seq)
 decode_ok=bool(ok and decoded==rr)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"m":m,"mbits":
  mbits,"lower":lower,"ideal":ideal,"cross":cross,"h_q":h_q,"x_final":
  x_final,"emitted":emitted,"e":tq,"total_bits":total_bits,"rows":
  rows,"decode_ok":decode_ok,"decode_final":dstate,"consumed":tq-len
  (stack),"decoded":decoded}
def im(slot,table_l,r_bits,spread):
 if spread=="bitrev":
  rank=0;x=slot
  for _ in range(r_bits):
   rank=(rank<<1)|(x&1);x>>=1
  return rank
 return(slot*spread)%table_l
def p9(seq,table_l=None,alloc="primary",go="asc",
 tA=False,end_state=None,jE=None,spread=2654435761):
 seq=list(seq);freq=kR(seq);n,v=len(seq),len(freq)
 if table_l is None:
  table_l=4096 if v<=4096 else 1
  while table_l<2*v:
   table_l<<=1
 elif table_l<v:
  table_l=1
  while table_l<2*v:
   table_l<<=1
 r_bits=int(math.log2(table_l))if table_l>0 else 0
 if go=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=il(freq)
 q=qF(freq,table_l,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/table_l)*math.log2(q[x]/table_l)for x in alphabet)if v
  else 0.0)
 ends=[cum[x]+q[x]for x in alphabet];slot_symbol=[];slot_rank=[]
 for slot in range(table_l):
  rank=im(slot,table_l,r_bits,spread);slot_rank.append(rank)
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
 pH=(list(range(n))if tA else list(range(n-1,-1,-1)));cur=end_state
 emitted=[];rows=[];nb_by_pos=[0]*n
 for pos in pH:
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
 initial=cur;tq=sum(nb_by_pos)
 if jE is None:
  jE=r_bits
 total_bits=float(jE+tq)if n else 0.0;stack=list(emitted)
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
 rr=list(reversed(seq))if tA else list(seq)
 decode_ok=bool(ok and decoded==rr and dstate==end_state and not
  stack)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"l":table_l,"r":
  r_bits,"ideal":ideal,"cross":cross,"h_q":h_q,"slot_symbol":slot_symbol,
  "slot_rank":slot_rank,"slots_of":slots_of,"slot_j":slot_j,"slot_t":
  slot_t,"slot_nb":slot_nb,"initial":initial,"end_state":end_state,
  "emitted":emitted,"e":tq,"total_bits":total_bits,"rows":rows,
  "nb_by_pos":nb_by_pos,"decode_ok":decode_ok,"decode_final":dstate,
  "consumed":tq if decode_ok else 0,"decoded":decoded,"visits":
  visits,"spread":spread}
def hu(m):
 b=0 if m==1 else(m-1).bit_length()
 return b,(1<<b)-m
def ht(n,m):
 q,rem=divmod(n,m)
 if m==1:
  return q+1
 b,cutoff=hu(m)
 return q+1+(b-1 if rem<cutoff else b)
def fF(n,m,unary="zeros_one"):
 q,rem=divmod(n,m)
 if unary=="ones_zero":
  prefix="1"*q+"0"
 else:
  prefix="0"*q+"1"
 if m==1:
  return prefix
 b,cutoff=hu(m)
 if rem<cutoff:
  return prefix+(format(rem,f"0{b-1}b")if b>1 else"")
 return prefix+format(rem+cutoff,f"0{b}b")
def hI(ids,freq,mode="freq_desc"):
 if mode=="id_asc":
  return il(freq)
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
def kT(ids,pQ="freq_desc",tz=None,unary="zeros_one"):
 ids=list(ids);freq=kR(ids);order=hI(ids,freq,pQ)
 ranks={x:i for i,x in enumerate(order)};occ_ranks=[ranks[x]for x in ids]
 if tz is not None:
  m_star=tz
 elif ids:
  m_star=min(range(1,65),key=lambda m:(sum(ht(r,m)for r in
   occ_ranks),m))
 else:
  m_star=1
 lengths=[ht(r,m_star)for r in occ_ranks]
 codewords={x:fF(ranks[x],m_star,unary)for x in order}
 bits="".join(codewords[x]for x in ids);decoded=[];pos=0
 b,cutoff=hu(m_star);ok=True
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
def fC(v):
 return 2*(v.bit_length()-1)+1
def fB(v):
 fl=v.bit_length()-1
 return fC(fl+1)+fl
def fD(v):
 total=1;k=v
 while k>1:
  bits=k.bit_length();total+=bits;k=bits-1
 return total
def ho(v):
 a,b=1,2;k=2
 while b<=v:
  a,b=b,a+b;k+=1
 return k
def gy(v):
 fl=v.bit_length()-1
 return"0"*fl+format(v,"b")
def gu(v):
 fl=v.bit_length()-1;suffix=(format(v-(1<<fl),f"0{fl}b")if fl else"")
 return gy(fl+1)+suffix
def gC(v):
 groups=[];k=v
 while k>1:
  groups.append(format(k,"b"));k=len(groups[-1])-1
 return"".join(reversed(groups))+"0"
def dE(v):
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
def gL(v):
 return"0"*(v-1)+"1"
jK=(("delta",gu,fB),("gamma",
 gy,fC),("omega",gC,fD)
 ,("fibonacci",dE,ho),("unary",gL,
 lambda v:v))
def gW(bits,pos):
 z=0
 while pos<len(bits)and bits[pos]=="0":
  z+=1;pos+=1
 if pos+z+1>len(bits):
  return None,pos
 return int(bits[pos:pos+z+1],2),pos+z+1
def gV(bits,pos):
 head,pos=gW(bits,pos)
 if head is None:
  return None,pos
 fl=head-1
 if pos+fl>len(bits):
  return None,pos
 suffix=int(bits[pos:pos+fl],2)if fl else 0
 return(1<<fl)+suffix,pos+fl
def gX(bits,pos):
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
fP={"delta":gV,"gamma":gW,"omega":
 gX}
def mF(ids,pQ="freq_desc",offset=0):
 ids=list(ids);freq=kR(ids);order=hI(ids,freq,pQ)
 ranks={x:i+1 for i,x in enumerate(order)};coded={x:ranks[x]+offset for x in order}
 totals,codewords,lengths={},{},{}
 for label,cw_fn,len_fn in jK:
  codewords[label]={x:cw_fn(coded[x])for x in order}
  lengths[label]={x:len_fn(coded[x])for x in order}
  totals[label]=sum(lengths[label][x]for x in ids)
 occ_lengths=[lengths["delta"][x]for x in ids];decode={}
 for label in("delta","gamma","omega"):
  bits="".join(codewords[label][x]for x in ids);inv={coded[x]:x for x in order}
  decoded,pos,ok=[],0,True
  for _ in ids:
   value,pos=fP[label](bits,pos)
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
def nJ(freq,limit=10,pd=False,sL=False,
 gz=False):
 freq={x:f for x,f in freq.items()if f>0};v=len(freq)
 if not v:
  return{},True,limit
 feasible=v<=(1<<limit);used=limit if feasible else ow(v)
 if v==1:
  return{next(iter(freq)):1},feasible,used
 asc=il(freq);rank={x:i for i,x in enumerate(asc)}
 def ur(x):
  return-rank[x]if sL else rank[x]
 us=[(freq[x],0,ur(x),x)for x in asc]
 us.sort(key=lambda t:(t[0],t[1],t[2]))
 if gz:
  queue=sorted(us,key=lambda t:(-t[0],repr(t[3])))
 else:
  queue=list(us)
 for _level in range(used,1,-1):
  sg=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];sg.append((a[0]+b[0],1,len(sg),(a,b)))
  merged=us+sg
  merged.sort(key=lambda t:(t[0],-t[1]if pd else t[1],t[2]));queue=merged
 lengths={x:0 for x in freq}
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*v-2]:
  count(item)
 return lengths,feasible,used
def t5(ids,limit=10,**kw):
 ids=list(ids);freq=kR(ids)
 lengths,feasible,used=nJ(freq,limit,**kw);codewords={}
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
qv="\uffffNYT"
def qE(counts,distinct,nE,kY,hy):
 rank={x:i for i,x in enumerate(distinct)};heap=[]
 for x in distinct:
  if x in counts or hy is not None:
   weight=counts.get(x,0)+(hy or 0.0)
   heap.append((weight,0,x,rank[x],("leaf",x)))
 if kY:
  heap.append((nE,0,qv,len(distinct),("leaf",qv)))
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
def lQ(seq,bitstring,distinct,width,nc,nE,
 nN,hy):
 counts={};pos=0;decoded=[];v=len(distinct)
 for _ in range(len(seq)):
  tF=(nN or hy is not None or len(counts)<v)
  root,_paths,s6=qE(counts,distinct,nE,tF,
   hy)
  if root is None:
   return False,pos,len(bitstring)-pos
  node=root
  while node[0]!="leaf":
   if pos>=len(bitstring):
    return False,pos,0
   bit=bitstring[pos];pos+=1;node=node[1]if bit=="0"else node[2]
  if node[1]==qv:
   if width:
    chunk=bitstring[pos:pos+width]
    if len(chunk)<width:
     return False,pos,0
    pos+=width;idx=int(chunk,2)
   else:
    idx=0
   if idx>=len(nc):
    return False,pos,len(bitstring)-pos
   symbol=nc[idx]
  else:
   symbol=node[1]
  decoded.append(symbol);counts[symbol]=counts.get(symbol,0)+1
 ok=decoded==list(seq)and pos==len(bitstring)
 return ok,pos,len(bitstring)-pos
def s8(seq,nE=1.0,nN=False,kZ="id_asc",
 lF=False,hU=False,hy=None):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct)
 if lF:
  width=ow(v+1)
 else:
  width=ow(v)
 if kZ=="first":
  nc=[]
  for x in seq:
   if x not in nc:
    nc.append(x)
 else:
  nc=list(distinct)
 rD={x:i for i,x in enumerate(nc)};counts={};rows=[];os=[]
 attributed={};first_pos={};first_bits={};split=[0,0,0];new_count=0;repeat_count=0
 cum=0
 for pos,x in enumerate(seq,1):
  lm=x in counts;iU=counts.get(x,0)
  if hU:
   counts[x]=iU+1
  tF=(nN or hy is not None or len(counts)<v)
  _root,paths,s6=qE(counts,distinct,nE,tF,
   hy)
  if lm:
   repeat_count+=1
  else:
   new_count+=1;first_pos[x]=pos
  if hy is not None or lm or hU:
   code=paths[x]
   if lm:
    split[2]+=len(code)
   else:
    split[0]+=len(code)
  else:
   r9=paths[qv];fixed=format(rD[x],"b").zfill(width)if width else""
   code=r9+fixed;split[0]+=len(r9);split[1]+=width
  if not lm:
   first_bits[x]=len(code)
  cum+=len(code);os.append(code);attributed[x]=attributed.get(x,0)+len(code)
  rows.append((pos,x,lm,iU,code,len(code),cum))
  if not hU:
   counts[x]=iU+1
 bitstring="".join(os)
 hx=(nN or hy is not None or len(counts)<v)
 _root,final_paths,final_depths=qE(counts,distinct,nE,
  hx,hy)
 if hU:
  decode_ok=False;consumed=0;trailing=len(bitstring)
 elif seq:
  decode_ok,consumed,trailing=lQ(seq,bitstring,distinct,width,
   nc,nE,nN,hy)
 else:
  decode_ok,consumed,trailing=True,0,0
 return{"total":cum,"rows":rows,"bitstring":bitstring,"occ_lengths":[r[5]
  for r in rows],"attributed":attributed,"first_pos":first_pos,
  "first_bits":first_bits,"split":tuple(split),"new_count":new_count,
  "repeat_count":repeat_count,"final_paths":final_paths,"final_depths":
  final_depths,"decode_ok":decode_ok,"consumed":consumed,"trailing":
  trailing,"width":width,"distinct":distinct}
def hc(seq):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct);width=ow(v)
 rank={x:i for i,x in enumerate(distinct)};counts={};total=0;pop=heapq.heappop
 push=heapq.heappush;tD=heapq.heapify
 for x in seq:
  nyt=x not in counts;leaves=[(c,0,s,rank[s],s==x)for s,c in counts.items()]
  if len(counts)<v:
   leaves.append((1.0,0,qv,v,nyt))
  tD(leaves);seqn=v+1;depth=0
  while len(leaves)>1:
   w1,h1,m1,_a,c1=pop(leaves);w2,h2,m2,_b,c2=pop(leaves);q7=c1 or c2
   if q7:
    depth+=1
   push(leaves,(w1+w2,1+(h1 if h1>h2 else h2),m1 if m1<m2 else m2,seqn,
    q7))
   seqn+=1
  total+=depth+(width if nyt else 0);counts[x]=counts.get(x,0)+1
 return total
def l4(seq,i,window,max_len,overlap,lC):
 n=len(seq);q1,best_d=0,0;tS=min(max_len,n-i)
 for d in range(1,min(window,i)+1):
  ell=0;limit=tS if overlap else min(tS,d)
  while ell<limit and seq[i+ell]==seq[i-d+ell]:
   ell+=1
  if ell>q1 or(lC and ell==q1 and ell>0):
   q1,best_d=ell,d
   if q1==tS and not lC:
    break
 return q1,best_d
def pw(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,lC=False,jd=True,nz=True,hB=
 "sorted",width_v=None):
 seq=list(seq);n=len(seq);v=len(set(seq))if width_v is None else width_v
 width=ow(v)if v>1 else 0;nj=(1 if jd else 0)+width
 oI=ow(window)if window>1 else 0
 rI=ow(max_len-min_match+1)if max_len>=min_match else 0;tokens=[]
 allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter();cum=0;i=0
 while i<n:
  ell,d=l4(seq,i,window,max_len,overlap,lC)
  i1=ell<min_match
  if lazy and not i1 and i+1<n:
   ro,s5=l4(seq,i+1,window,max_len,overlap,lC
    )
   if ro>=ell+1:
    i1=True
  if i1:
   charge=nj;cum+=charge
   tokens.append((i+1,"literal",seq[i],1,charge,cum,(seq[i],)));allocated[i]+=charge
   lit_counts[seq[i]]+=1;i+=1
  else:
   charge=((1 if nz else 0)+oI+rI);cum+=charge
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
def ie(seq,order):
 freq=kR(seq)
 if order=="freq_desc":
  return[x for x,_f in sorted(freq.items(),key=lambda kv:(-kv[1],repr(kv[
   0])))]
 if order=="first":
  seen=[]
  for x in seq:
   if x not in seen:
    seen.append(x)
  return seen
 return il(freq)
def nr(codes,initial,offset=0,cap=None,q5=None,nA=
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
  out.extend(cur);skip=(nA is not None and len(prev)>=nA)
  if not skip:
   if cap is not None and q5=="freeze"and next_code>=cap:
    pass
   else:
    dictionary[next_code]=prev+(cur[0],);next_code+=1
    if cap is not None and q5=="reset"and next_code>=cap and cap>len(
     initial):
     dictionary={offset+i:(x,)for i,x in enumerate(initial)}
     next_code=offset+len(initial)
  prev=cur
 return{"ok":ok,"out":out,"kwkwk":kwkwk,"final_size":len(dictionary),
  "next_code":next_code}
def rX(seq,order="sorted",offset=0,cap=None,q5=None,
 nA=None,n6="primary",width_v=None):
 seq=list(seq);n=len(seq);initial=ie(seq,order);v=len(initial)
 dictionary={(x,):offset+i for i,x in enumerate(initial)};next_code=offset+v;raw=[]
 additions=[]
 if n:
  w=(seq[0],);start=1
  for i in range(1,n):
   c=seq[i]
   if nA is not None and len(w)>=nA:
    raw.append((start,dictionary[w],w,next_code));w=(c,);start=i+1
   elif w+(c,)in dictionary:
    w=w+(c,)
   else:
    raw.append((start,dictionary[w],w,next_code))
    if cap is not None and q5=="freeze"and next_code>=cap:
     pass
    else:
     phrase=w+(c,);dictionary[phrase]=next_code
     additions.append((next_code,phrase,len(phrase),len(raw)));next_code+=1
     if cap is not None and q5=="reset"and next_code>=cap and cap>v:
      dictionary={(x,):offset+j for j,x in enumerate(initial)};next_code=offset+v
    w=(c,);start=i+1
  raw.append((start,dictionary[w],w,next_code))
 final_size=len(dictionary);widths=[]
 for _start,code,s7,tX in raw:
  if n6=="fixed_final":
   width=ow(max(2,final_size))
  elif n6=="fixed_initial":
   vv=v if width_v is None else width_v;width=max(1,ow(vv))
  elif n6=="code_value":
   width=max(1,code.bit_length())
  elif v<=1:
   width=1
  elif offset:
   width=max(1,ow(tX+1))
  else:
   width=max(1,ow(tX))
  widths.append(width)
 emissions=[];allocated=[0.0]*n;contain_counts=Counter();multi_counts=Counter();cum=0
 for idx,((start,code,phrase,tX),width)in enumerate(zip(raw,widths),
  1):
  cum+=width;emissions.append((idx,start,code,phrase,len(phrase),width,cum,tX))
  for j,x in enumerate(phrase):
   allocated[start-1+j]+=width/len(phrase)
   if len(phrase)>1:
    multi_counts[x]+=1
  for x in set(phrase):
   contain_counts[x]+=1
 dec=nr([e[2]for e in emissions],initial,offset=offset,cap=cap,
  q5=q5,nA=nA)
 return{"total":cum,"emissions":emissions,"additions":additions,
  "allocated":allocated,"contain_counts":contain_counts,"multi_counts":
  multi_counts,"final_size":final_size,"final_next_code":next_code,
  "decode_ok":dec["ok"]and dec["out"]==seq,"covered":len(dec["out"]),
  "trailing":0,"kwkwk":dec["kwkwk"],"decoder_final_size":dec["final_size"
  ]}
def c9(freq,alphabet,limit=15):
 used=[x for x in alphabet if freq.get(x,0)>0];lengths={x:0 for x in alphabet}
 m=len(used)
 if not m:
  return lengths
 if m==1:
  lengths[used[0]]=1
  return lengths
 feasible=m<=(1<<limit);n2=limit if feasible else ow(m)
 order={x:i for i,x in enumerate(alphabet)}
 us=sorted([(freq[x],0,order[x],x)for x in used],key=lambda t:(t[0],
  t[1],t[2]))
 queue=list(us)
 for _level in range(n2,1,-1):
  sg=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];sg.append((a[0]+b[0],1,len(sg),(a,b)))
  queue=sorted(us+sg,key=lambda t:(t[0],t[1],t[2]))
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*m-2]:
  count(item)
 return lengths
def lT(lengths,alphabet):
 codes={};code,prev=0,0
 for x in sorted((x for x in alphabet if lengths.get(x,0)>0),key=lambda x
  :(lengths[x],alphabet.index(x))):
  ln=lengths[x];code<<=(ln-prev);codes[x]=format(code,"b").zfill(ln);code+=1;prev=ln
 return codes
def iY(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,lC=False,header_mode="primary",kE=4,rZ=15,
 rv=False,mW=False,q6=False,jf=False,
 d9=None):
 seq=list(seq);n=len(seq);distinct=il(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if jf:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=l4(seq,i,window,max_len,overlap,lC)
  i1=ell<min_match
  if lazy and not i1 and i+1<n:
   ro,_dn=l4(seq,i+1,window,max_len,overlap,lC)
   if ro>=ell+1:
    i1=True
  if i1:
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
 if q6:
  alphabet=(distinct+len_syms+[("dist",d)for d in dist_alphabet]+[("eob",
   )])
  freq=Counter(ll_freq)
  for d,c in dist_freq.items():
   freq[("dist",d)]+=c
  lengths=c9(freq,alphabet,rZ)
  ll_lengths={x:lengths[x]for x in ll_alphabet}
  dist_lengths={d:lengths[("dist",d)]for d in dist_alphabet}
  codes=lT(lengths,alphabet)
  rO={x:codes[x]for x in ll_alphabet if x in codes}
  mE={d:codes[("dist",d)]for d in dist_alphabet if("dist",d)in
   codes}
 else:
  if rv:
   w_ll=ow(v+16)if v+16>1 else 1;ll_lengths={x:w_ll for x in ll_alphabet}
  else:
   ll_lengths=c9(ll_freq,ll_alphabet,rZ)
  if mW:
   dist_lengths={d:6 for d in dist_alphabet}
  else:
   dist_lengths=c9(dist_freq,dist_alphabet,rZ)
  rO=lT(ll_lengths,ll_alphabet)
  mE=lT(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 elif header_mode=="three_only":
  header=3
 elif q6:
  header=3+kE*len(alphabet)
 else:
  nk=(len(ll_alphabet)if d9 is None else
   d9)
  header=(3+kE*nk+kE*window)
 tokens=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;mf=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   ll_len=ll_lengths[arg];d_len=0;charge=ll_len;shown=arg
   mf.append(rO[arg]);lit_counts[arg]+=1;covering_counts[arg]+=1
  else:
   ll_len=ll_lengths[("len",ell)];d_len=dist_lengths[arg];charge=ll_len+d_len
   shown=(ell,arg);mf.append(rO[("len",ell)])
   mf.append(mE[arg])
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
 mf.append(rO[("eob",)]);bits="".join(mf)
 rev_ll={c:x for x,c in rO.items()}
 sx={c:x for x,c in mE.items()}
 max_ll=max((len(c)for c in rev_ll),default=0)
 max_d=max((len(c)for c in sx),default=0);decoded=[];pos=0;ok=True;trailing=0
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
    if bits[pos:end]in sx:
     hit_d=bits[pos:end]
     break
   if hit_d is None:
    ok=False
    break
   pos+=len(hit_d);d=sx[hit_d]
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
def e5(seq,pos,hp,mode):
 if mode=="single":
  return 0
 if hp:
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
  if hp:
   return 0
  return 1 if base in(1,2)else 2
 if mode=="eight":
  return 2*base+(pos%2)
 raise ValueError(mode)
def dp(mode):
 return{"primary":4,"single":1,"two":3,"eight":8}[mode]
def kr(seq,window=128,max_len=24,min_match=2,overlap=True,lazy=
 False,lC=False,iT="primary",pV=4,kE=4
 ,header_mode="primary",rZ=15,jf=False):
 seq=list(seq);n=len(seq);distinct=il(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if jf:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=l4(seq,i,window,max_len,overlap,lC)
  i1=ell<min_match
  if lazy and not i1 and i+1<n:
   ro,_dn=l4(seq,i+1,window,max_len,overlap,lC)
   if ro>=ell+1:
    i1=True
  if i1:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 iS=[];t4=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   t4.append((start,arg))
  else:
   p3=t4[0][0]if t4 else start
   iS.append((p3,list(t4),ell,arg));t4=[]
 if t4:
  iS.append((t4[0][0],list(t4),0,0))
 n_ctx=dp(iT);lit_freq=[Counter()for _ in range(n_ctx)]
 lit_contexts={};hp=True
 for _start,lits,_ell,_d in iS:
  for pos1,sym in lits:
   ctx=e5(seq,pos1-1,hp,iT);hp=False
   lit_contexts[pos1]=ctx;lit_freq[ctx][sym]+=1
 lit_lengths=[c9(lit_freq[c],distinct,64 if rZ is
  None else rZ)for c in range(n_ctx)]
 pj=[lT(lit_lengths[c],distinct)for c in range(n_ctx)]
 oB=sorted({(len(lits),ell)for _s,lits,ell,_d in iS})
 cmd_alphabet=oB+[("eob",)];cmd_freq=Counter()
 for _s,lits,ell,_d in iS:
  cmd_freq[(len(lits),ell)]+=1
 cmd_freq[("eob",)]+=1
 cmd_lengths=c9(cmd_freq,cmd_alphabet,64 if rZ is
  None else rZ)
 oA=lT(cmd_lengths,cmd_alphabet)
 dist_alphabet=([("short",k)for k in range(pV)]+[("dist",d)for d
  in range(1,window+1)])
 dist_freq=Counter();ring=[];ring_hits=[0]*pV;explicit=0;iQ=[]
 for _s,_lits,ell,d in iS:
  if not ell:
   iQ.append(None)
   continue
  if pV and d in ring:
   slot=ring.index(d);sym=("short",slot);ring_hits[slot]+=1
  else:
   sym=("dist",d);explicit+=1
  dist_freq[sym]+=1;iQ.append(sym)
  if pV:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:pV]
 dist_lengths=c9(dist_freq,dist_alphabet,64 if rZ
  is None else rZ)
 mE=lT(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 else:
  header=(6+2+kE*(n_ctx*v+len(cmd_alphabet)+len(dist_alphabet))+
   10*(len(cmd_alphabet)-1))
 commands=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;mf=[]
 for idx,(start,lits,ell,d)in enumerate(iS,1):
  pair=(len(lits),ell);tg=cmd_lengths[pair];mf.append(oA[pair])
  rM=[];contexts=[]
  for pos1,sym in lits:
   ctx=lit_contexts[pos1];contexts.append(ctx);ln=lit_lengths[ctx][sym]
   rM.append(ln);mf.append(pj[ctx][sym]);allocated[pos1-1]+=ln
   lit_counts[sym]+=1
  rk=0
  if ell:
   sym_d=iQ[idx-1];rk=dist_lengths[sym_d]
   mf.append(mE[sym_d]);mw=start+len(lits)
   for j in range(ell):
    allocated[mw-1+j]+=(tg+rk)/ell
    covered_counts[seq[mw-1+j]]+=1
  charge=tg+sum(rM)+rk;payload+=charge
  commands.append((idx,start,len(lits),ell,d,tuple(contexts),tg,
   rk,tuple(rM),sum(rM),charge,payload))
  iV=[sym for _p,sym in lits]
  if ell:
   cs=start+len(lits);iV+=seq[cs-1:cs-1+ell]
  for x in set(iV):
   covering_counts[x]+=1
 eob_len=cmd_lengths[("eob",)];payload+=eob_len
 mf.append(oA[("eob",)]);bits="".join(mf)
 ug={c:x for x,c in oA.items()}
 uh=[{c:x for x,c in codes.items()}for codes in pj]
 sx={c:x for x,c in mE.items()}
 tR=max((len(c)for c in ug),default=0)
 tT=[max((len(c)for c in rev),default=0)for rev in uh]
 r0=max((len(c)for c in sx),default=0)
 def sq(rev,pos,maxlen):
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];pos=0;ok=True;trailing=0;ri=[];dZ=True
 while True:
  sym,pos2=sq(ug,pos,tR)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   trailing=len(bits)-pos
   break
  ins,ell=sym
  for _ in range(ins):
   if iT=="single":
    ctx=0
   elif dZ:
    base=0;ctx=(2*base+(len(decoded)%2)if iT=="eight"else base)
   else:
    prev=decoded[-1]
    if isinstance(prev,str)and prev.startswith("_"):
     base=1
    elif isinstance(prev,str)and prev[:1].isupper():
     base=2
    else:
     base=3
    if iT=="primary":
     ctx=base
    elif iT=="two":
     ctx=1 if base in(1,2)else 2
    else:
     ctx=2*base+(len(decoded)%2)
   dZ=False;lit,pos2=sq(uh[ctx],pos,tT[ctx])
   if lit is None:
    ok=False
    break
   pos=pos2;decoded.append(lit)
  if not ok:
   break
  if ell:
   dsym,pos2=sq(sx,pos,r0)
   if dsym is None:
    ok=False
    break
   pos=pos2
   if dsym[0]=="short":
    if dsym[1]>=len(ri):
     ok=False
     break
    d=ri[dsym[1]]
   else:
    d=dsym[1]
   if d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
   if pV:
    ri=[d]+[x for x in ri if x!=d];ri=ri[:pV]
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
def lV(uF,alphabet,table_l):
 v=len(alphabet)
 if not v:
  return{}
 q={x:1 for x in alphabet};rest=table_l-v
 uv=sum(uF.get(x,0)for x in alphabet)
 if rest<=0 or uv<=0:
  return q
 raw={x:rest*uF.get(x,0)/uv for x in alphabet}
 base={x:math.floor(raw[x])for x in alphabet}
 for x in alphabet:
  q[x]+=base[x]
 rem=rest-sum(base.values())
 order=sorted(alphabet,key=lambda x:(-(raw[x]-base[x]),-uF.get(x,0),
  repr(x)))
 for x in order[:rem]:
  q[x]+=1
 return q
def qu(seq,window=128,max_len=24,min_match=3,overlap=True,lazy=
 False,lC=False,pV=3,fse_l=4096,je="fse",
 kE=4,header_mode="primary",rZ=15,jf=False):
 seq=list(seq);n=len(seq);distinct=il(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if jf:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=l4(seq,i,window,max_len,overlap,lC)
  i1=ell<min_match
  if lazy and not i1 and i+1<n:
   ro,_dn=l4(seq,i+1,window,max_len,overlap,lC)
   if ro>=ell+1:
    i1=True
  if i1:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 sF=[];t4=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   t4.append((start,arg))
  else:
   p5=t4[0][0]if t4 else start
   sF.append((p5,list(t4),ell,arg));t4=[]
 if t4:
  sF.append((t4[0][0],list(t4),0,0))
 hz=[];k2=[]
 for _s,lits,_ell,_d in sF:
  for pos1,sym in lits:
   hz.append(pos1);k2.append(sym)
 lit_n=len(k2);lit_freq=Counter(k2);table_l=fse_l
 while table_l<max(2,v):
  table_l<<=1
 r_bits=int(math.log2(table_l));q=lV(lit_freq,distinct,table_l);cum={};run=0
 for x in distinct:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in distinct};nb_by_pos={}
 if je=="huffman":
  lit_lengths=c9(lit_freq,distinct,64 if rZ is
   None else rZ)
  for pos1,sym in zip(hz,k2):
   nb_by_pos[pos1]=lit_lengths[sym]
  renorm_bits=sum(nb_by_pos.values());final_bits=0;lit_bits=renorm_bits
  kS=list(k2);fse_ok=True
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
   x=k2[idx];found=None
   for nb in range(r_bits+1):
    t=cur>>nb
    if q[x]<=t<2*q[x]and nb==r_bits-(t.bit_length()-1):
     found=(t-q[x],nb,t)
     break
   if found is None:
    raise ValueError("FSE encode state")
   j,nb,t=found;emitted.append(cur-(t<<nb));nb_by_pos[hz[idx]]=nb
   cur=table_l+slots_of[x][j]
  initial=cur;renorm_bits=sum(nb_by_pos.values());final_bits=r_bits if lit_n else 0
  lit_bits=renorm_bits+final_bits;stack=list(emitted);dstate=initial;kS=[]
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
   kS.append(x);t=slot_t[slot];nb=slot_nb[slot]
   value=stack.pop()if stack else 0;dstate=(t<<nb)+value
  fse_ok=bool(fse_ok and kS==k2 and dstate==table_l and
   not stack)
 ll_values=sorted({len(lits)for _s,lits,_e,_d in sF})
 ll_alphabet=ll_values+[("eob",)]
 ll_freq=Counter(len(lits)for _s,lits,_e,_d in sF);ll_freq[("eob",)]+=1
 ml_alphabet=sorted({ell for _s,_l,ell,_d in sF if ell})
 ml_freq=Counter(ell for _s,_l,ell,_d in sF if ell);ring=[]
 ring_hits=[0]*pV;explicit=0;repeat_n=0;nQ=[]
 for _s,_lits,ell,d in sF:
  if not ell:
   nQ.append(None)
   continue
  if pV and d in ring:
   slot=ring.index(d);sym=("R",slot+1);ring_hits[slot]+=1;repeat_n+=1
  else:
   sym=("OF",d);explicit+=1
  nQ.append(sym)
  if pV:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:pV]
 nH={s for s in nQ if s}
 of_alphabet=([("R",k+1)for k in range(pV)if("R",k+1)in nH
  ]+sorted((s for s in nH if s[0]=="OF"),key=lambda s:s[1]))
 of_freq=Counter(s for s in nQ if s)
 limit=64 if rZ is None else rZ
 ll_lengths=c9(ll_freq,ll_alphabet,limit)
 ml_lengths=c9(ml_freq,ml_alphabet,limit)
 of_lengths=c9(of_freq,of_alphabet,limit)
 rO=lT(ll_lengths,ll_alphabet)
 r3=lT(ml_lengths,ml_alphabet)
 sd=lT(of_lengths,of_alphabet)
 d6=sum(1 for s in of_alphabet if s[0]=="OF")
 if header_mode=="excluded":
  header=0
 else:
  header=(8+kE*(v+len(ll_alphabet)+len(ml_alphabet)+len(
   of_alphabet))+6*(len(ll_values)+len(ml_alphabet))+8*d6)
 sequences=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 sD=0;mB=0;mf=[];kK=ratio(final_bits,lit_n)
 for idx,(start,lits,ell,d)in enumerate(sF,1):
  ll=len(lits);ll_len=ll_lengths[ll];ml_len=ml_lengths[ell]if ell else 0
  of_sym=nQ[idx-1];of_len=of_lengths[of_sym]if ell else 0
  lit_nb=sum(nb_by_pos[pos1]for pos1,_sym in lits)
  for pos1,_sym in lits:
   allocated[pos1-1]+=nb_by_pos[pos1]+kK
  if ell:
   mw=start+ll
   for j in range(ell):
    allocated[mw-1+j]+=(ll_len+ml_len+of_len)/ell
    covered_counts[seq[mw-1+j]]+=1
  charge=lit_nb+ll_len+ml_len+of_len;mB+=charge
  sD+=ll_len+ml_len+of_len;mf.append(rO[ll])
  if ell:
   mf.append(r3[ell]);mf.append(sd[of_sym])
  mt=(of_sym[0]+str(of_sym[1])if of_sym and of_sym[0]=="R"else d)
  sequences.append((idx,start,ll,ell,d,mt,lit_nb,ll_len,ml_len,
   of_len,charge,mB))
  iV=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;iV+=seq[cs-1:cs-1+ell]
  for x in set(iV):
   covering_counts[x]+=1
 eob_len=ll_lengths[("eob",)];sD+=eob_len;mf.append(rO[("eob",)])
 bits="".join(mf);payload=lit_bits+sD
 rev_ll={c:x for x,c in rO.items()};rev_ml={c:x for x,c in r3.items()}
 rev_of={c:x for x,c in sd.items()}
 def sq(rev,pos):
  maxlen=max((len(c)for c in rev),default=0)
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];pl=list(kS);pos=0;ok=fse_ok;ri=[]
 while ok:
  sym,pos2=sq(rev_ll,pos)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   break
  ll=sym
  if ll>len(pl):
   ok=False
   break
  decoded.extend(pl[:ll]);pl=pl[ll:]
  if len(decoded)==n:
   continue
  if len(decoded)>n:
   ok=False
   break
  ml,pos2=sq(rev_ml,pos)
  if ml is None:
   ok=False
   break
  pos=pos2;of_sym,pos2=sq(rev_of,pos)
  if of_sym is None:
   ok=False
   break
  pos=pos2
  if of_sym[0]=="R":
   if of_sym[1]-1>=len(ri):
    ok=False
    break
   d=ri[of_sym[1]-1]
  else:
   d=of_sym[1]
  if d>len(decoded)or not d:
   ok=False
   break
  for _ in range(ml):
   decoded.append(decoded[-d])
  if pV:
   ri=[d]+[x for x in ri if x!=d];ri=ri[:pV]
 trailing=len(bits)-pos;consumed=lit_bits+pos
 ok=bool(ok and decoded==seq and not pl and pos==sD==len(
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
def rR(seq,window=256,max_len=64,min_match=4,overlap=True,lazy=
 False,lC=False,jo=16,je="fixed",nX=
 8,header_mode="primary",jf=False):
 seq=list(seq);n=len(seq);distinct=il(set(seq));v=len(distinct)
 width_v=max(1,ow(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if jf:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=l4(seq,i,window,max_len,overlap,lC)
  i1=ell<min_match
  if lazy and not i1 and i+1<n:
   ro,_dn=l4(seq,i+1,window,max_len,overlap,lC)
   if ro>=ell+1:
    i1=True
  if i1:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 sF=[];t4=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   t4.append((start,arg))
  else:
   p5=t4[0][0]if t4 else start
   sF.append((p5,list(t4),ell,arg));t4=[]
 if t4:
  sF.append((t4[0][0],list(t4),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in sF for _p,sym in lits)
 if je=="huffman":
  lit_lengths=c9(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def oW(x):
  return 0 if x<15 else(x-15)//255+1
 header=0 if header_mode=="excluded"else 64;sequences=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();mB=0
 split={"token":0,"ll_ext":0,"ml_ext":0,"offset":0,"literal":0}
 for idx,(start,lits,ell,d)in enumerate(sF,1):
  ll=len(lits);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
  ll_ext=8*oW(ll);ml_ext=8*oW(ell-4)if ell else 0
  se=jo if ell else 0
  charge=(nX+ll_ext+ml_ext+se+lit_bits);mB+=charge
  split["token"]+=nX;split["ll_ext"]+=ll_ext;split["ml_ext"]+=ml_ext
  split["offset"]+=se;split["literal"]+=lit_bits
  for pos1,sym in lits:
   allocated[pos1-1]+=lit_lengths[sym]
  if ell:
   mw=start+ll;per=(nX+ll_ext+ml_ext+se)/ell
   for j in range(ell):
    allocated[mw-1+j]+=per;covered_counts[seq[mw-1+j]]+=1
  sequences.append((idx,start,ll,ell,d,nX,lit_bits,ll_ext,ml_ext,
   se,charge,mB))
  iV=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;iV+=seq[cs-1:cs-1+ell]
  for x in set(iV):
   covering_counts[x]+=1
 payload=mB;decoded=[]
 pl=[sym for _s,lits,_e,_d in sF for _p,sym in lits];ok=True
 for _start,lits,ell,d in sF:
  ll=len(lits)
  if ll>len(pl):
   ok=False
   break
  decoded.extend(pl[:ll]);pl=pl[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=header+payload;ok=bool(ok and decoded==seq and not pl)
 return{"total":total,"header":header,"payload":payload,"sequences":
  sequences,"raw":raw,"allocated":allocated,"lit_freq":lit_freq,
  "lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def lA(seq,window=65536,max_len=64,min_match=4,overlap=True,lazy
 =False,lC=False,oD="cheapest",je="fixed",
 hF="primary",sM="primary",jf=False):
 seq=list(seq);n=len(seq);distinct=il(set(seq));v=len(distinct)
 width_v=max(1,ow(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if jf:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=l4(seq,i,window,max_len,overlap,lC)
  i1=ell<min_match
  if lazy and not i1 and i+1<n:
   ro,_dn=l4(seq,i+1,window,max_len,overlap,lC)
   if ro>=ell+1:
    i1=True
  if i1:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 oP=[];t4=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   t4.append((start,arg))
  else:
   if t4:
    oP.append((t4[0][0],list(t4),0,0));t4=[]
   oP.append((start,[],ell,arg))
 if t4:
  oP.append((t4[0][0],list(t4),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in oP for _p,sym in lits)
 if je=="huffman":
  lit_lengths=c9(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def p8(ll):
  if sM=="extended":
   return 2
  if ll-1<60:
   return 1
  return min(5,1+max(1,(ll-1).bit_length()//8+(1 if(ll-1).bit_length()%8
   else 0)))
 def kz(ell,d):
  if oD=="copy2":
   return 24,"copy_2"
  if oD=="copy4":
   return 40,"copy_4"
  if 4<=ell<=11 and d<2048:
   return 16,"copy_1"
  if d<65536:
   return 24,"copy_2"
  return 40,"copy_4"
 preamble=0
 if hF!="excluded":
  varint=max(1,(n.bit_length()+6)//7 if n else 1);preamble=8*varint
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 mB=0
 split={"preamble":preamble,"literal_tag":0,"literal_payload":0,"copy_1":
  0,"copy_2":0,"copy_4":0}
 for idx,(start,lits,ell,d)in enumerate(oP,1):
  if lits:
   ll=len(lits);tag=8*p8(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;mB+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    mB))
   iV=[sym for _p,sym in lits]
  else:
   charge,label=kz(ell,d);mB+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,mB))
   iV=seq[start-1:start-1+ell]
  for x in set(iV):
   covering_counts[x]+=1
 payload=mB;decoded=[]
 pl=[sym for _s,lits,_e,_d in oP for _p,sym in lits];ok=True
 for _start,lits,ell,d in oP:
  ll=len(lits)
  if ll>len(pl):
   ok=False
   break
  decoded.extend(pl[:ll]);pl=pl[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=preamble+payload;ok=bool(ok and decoded==seq and not pl)
 return{"total":total,"header":preamble,"preamble":preamble,"payload":
  payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq":
  lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def rW(seq,window=65536,max_len=64,min_match=3,overlap=True,lazy=
 False,lC=False,oD="cheapest",je="fixed",
 header_mode="primary",sM="primary",jf=False):
 seq=list(seq);n=len(seq);distinct=il(set(seq));v=len(distinct)
 width_v=max(1,ow(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if jf:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=l4(seq,i,window,max_len,overlap,lC)
  i1=ell<min_match
  if lazy and not i1 and i+1<n:
   ro,_dn=l4(seq,i+1,window,max_len,overlap,lC)
   if ro>=ell+1:
    i1=True
  if i1:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 oP=[];t4=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   t4.append((start,arg))
  else:
   if t4:
    oP.append((t4[0][0],list(t4),0,0));t4=[]
   oP.append((start,[],ell,arg))
 if t4:
  oP.append((t4[0][0],list(t4),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in oP for _p,sym in lits)
 if je=="huffman":
  lit_lengths=c9(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def p8(ll):
  if sM=="extended":
   return 2
  if ll<=18:
   return 1
  return 1+(ll-18+254)//255
 def kz(ell,d):
  if oD=="medium":
   return 24,"medium_copy"
  if oD=="long":
   extra=(max(0,ell-33)+254)//255
   return 24+8*extra,"long_copy"
  if ell<=8 and d<=16384:
   return 16,"short_copy"
  if ell<=33 and d<=49151:
   return 24,"medium_copy"
  extra=(max(0,ell-33)+254)//255
  return 24+8*extra,"long_copy"
 m5=0
 if header_mode!="excluded":
  m5=48
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 mB=0
 split={"header":m5//2,"literal_tag":0,"literal_payload":0,
  "short_copy":0,"medium_copy":0,"long_copy":0,"eos":m5//2}
 for idx,(start,lits,ell,d)in enumerate(oP,1):
  if lits:
   ll=len(lits);tag=8*p8(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;mB+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    mB))
   iV=[sym for _p,sym in lits]
  else:
   charge,label=kz(ell,d);mB+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,mB))
   iV=seq[start-1:start-1+ell]
  for x in set(iV):
   covering_counts[x]+=1
 payload=mB;decoded=[]
 pl=[sym for _s,lits,_e,_d in oP for _p,sym in lits];ok=True
 for _start,lits,ell,d in oP:
  ll=len(lits)
  if ll>len(pl):
   ok=False
   break
  decoded.extend(pl[:ll]);pl=pl[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=m5+payload;ok=bool(ok and decoded==seq and not pl)
 return{"total":total,"header":m5,"preamble":m5,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def pt(seq,window=4096,max_len=273,min_match=2,overlap=True,lazy=
 False,lC=False,sr=4,je="fixed",header_mode=
 "primary",jf=False):
 seq=list(seq);n=len(seq);distinct=il(set(seq));v=len(distinct)
 width_v=max(1,ow(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if jf:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=l4(seq,i,window,max_len,overlap,lC)
  i1=ell<min_match
  if lazy and not i1 and i+1<n:
   ro,_dn=l4(seq,i+1,window,max_len,overlap,lC)
   if ro>=ell+1:
    i1=True
  if i1:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 lit_freq=Counter(arg for _s,kind,arg,_e in raw if kind=="literal")
 if je=="huffman":
  lit_lengths=c9(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 104
 end_marker=0 if header_mode=="excluded"else 32;m4=header+end_marker
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 mB=0
 split={"header":header,"literal":0,"rep_match":0,"explicit_match":0,
  "end_marker":end_marker}
 ring=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   charge=2+lit_lengths[arg];pU= -1;d=0;split["literal"]+=charge
   allocated[start-1]+=charge;iV=[arg]
  else:
   d=arg;rJ=ow(ell)
   if sr>0 and d in ring:
    pU=ring.index(d);charge=4+rJ;split["rep_match"]+=charge
   else:
    pU= -1;charge=20+rJ;split["explicit_match"]+=charge
   if sr>0:
    if d in ring:
     ring.remove(d)
    ring.insert(0,d);del ring[sr:]
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   iV=seq[start-1:start-1+ell]
  mB+=charge
  elements.append((idx,kind,start,ell,d,pU,charge,mB))
  for x in set(iV):
   covering_counts[x]+=1
 payload=mB;decoded=[];ok=True
 for _s,kind,arg,ell in raw:
  if kind=="literal":
   decoded.append(arg)
  else:
   if not arg or arg>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-arg])
 total=m4+payload;ok=bool(ok and decoded==seq)
 return{"total":total,"header":m4,"preamble":m4,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "ring":list(ring),"covered_counts":covered_counts,"covering_counts":
  covering_counts,"distinct":distinct,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0}
def rU(seq,window=8192,max_len=262,min_match=3,overlap=True,lazy=
 False,lC=False,ui=32,je="fixed",header_mode=
 "primary",qb=8,jf=False):
 seq=list(seq);n=len(seq);distinct=il(set(seq));v=len(distinct)
 width_v=max(1,ow(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if jf:
   raw.append(("literal",i));i+=1
   continue
  ell,d=l4(seq,i,window,max_len,overlap,lC)
  i1=ell<min_match
  if lazy and not i1 and i+1<n:
   ro,_dn=l4(seq,i+1,window,max_len,overlap,lC)
   if ro>=ell+1:
    i1=True
  if i1:
   raw.append(("literal",i));i+=1
  else:
   raw.append(("match",i,d,ell));i+=ell
 grouped=[];j=0
 while j<len(raw):
  if raw[j][0]=="match":
   grouped.append(raw[j]);j+=1
   continue
  start=raw[j][1];run=0
  while(j<len(raw)and raw[j][0]=="literal"and run<ui):
   run+=1;j+=1
  grouped.append(("literal",start,run))
 lit_freq=Counter()
 for item in grouped:
  if item[0]=="literal":
   for x in seq[item[1]:item[1]+item[2]]:
    lit_freq[x]+=1
 if je=="huffman":
  lit_lengths=c9(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;elements=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();mB=0
 split={"control":0,"literal_payload":0,"short_match":0,"long_match":0}
 for idx,item in enumerate(grouped,1):
  if item[0]=="literal":
   _k,start,ll=item;ju=sum(lit_lengths[x]for x in seq[start:start+ll])
   charge=8+ju;split["control"]+=8;split["literal_payload"]+=ju
   per=charge/ll
   for t in range(ll):
    allocated[start+t]+=per
   iV=seq[start:start+ll]
   elements.append((idx,"literal",start+1,ll,0,charge,mB+charge))
  else:
   _k,start,d,ell=item
   if ell<=qb:
    charge=16;split["short_match"]+=charge
   else:
    charge=24;split["long_match"]+=charge
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   iV=seq[start:start+ell]
   elements.append((idx,"match",start+1,ell,d,charge,mB+charge))
  mB+=charge
  for x in set(iV):
   covering_counts[x]+=1
 payload=mB;decoded=[];ok=True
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
def pr(seq,window=1024,max_len=10,min_match=3,overlap=True,lazy=
 False,lC=False,block=8,je="fixed",header_mode=
 "primary",match_charge=16,jf=False):
 seq=list(seq);n=len(seq);distinct=il(set(seq));v=len(distinct)
 width_v=max(1,ow(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if jf:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=l4(seq,i,window,max_len,overlap,lC)
  i1=ell<min_match
  if lazy and not i1 and i+1<n:
   ro,_dn=l4(seq,i+1,window,max_len,overlap,lC)
   if ro>=ell+1:
    i1=True
  if i1:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if je=="huffman":
  lit_lengths=c9(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;tG=len(raw)
 blocks=(tG+block-1)//block if tG else 0;full_blocks=tG//block
 partial_items=tG%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();mB=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  kp=block if idx<=full_blocks*block else partial_items
  ny=8.0/kp if kp else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+ny
   allocated[start]+=charge;iV=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+ny;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   iV=seq[start:start+ell]
  mB+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),mB if mB!=int(mB)else int(
   mB)))
  for x in set(iV):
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
def pv(seq,window=4096,max_len=18,min_match=3,overlap=True,lazy=
 False,lC=False,block=8,je="fixed",header_mode=
 "primary",match_charge=16,jf=False):
 seq=list(seq);n=len(seq);distinct=il(set(seq));v=len(distinct)
 width_v=max(1,ow(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if jf:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=l4(seq,i,window,max_len,overlap,lC)
  i1=ell<min_match
  if lazy and not i1 and i+1<n:
   ro,_dn=l4(seq,i+1,window,max_len,overlap,lC)
   if ro>=ell+1:
    i1=True
  if i1:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if je=="huffman":
  lit_lengths=c9(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;tG=len(raw)
 blocks=(tG+block-1)//block if tG else 0;full_blocks=tG//block
 partial_items=tG%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();mB=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  kp=block if idx<=full_blocks*block else partial_items
  ny=8.0/kp if kp else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+ny
   allocated[start]+=charge;iV=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+ny;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   iV=seq[start:start+ell]
  mB+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),mB if mB!=int(mB)else int(
   mB)))
  for x in set(iV):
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
def ic(pos):
 for limit,bits in((16,12),(32,11),(64,10),(128,9),(256,8),(512,7),(1024,
  6),(2048,5)):
  if pos<limit:
   return bits
 return 4
def no(seq,window=4096,chunk_size=4096,min_match=3,overlap=True,
 lazy=False,lC=False,block=8,je="fixed",header_mode=
 "primary",match_charge=16,jf=False,d7=None):
 seq=list(seq);n=len(seq);distinct=il(set(seq));v=len(distinct)
 width_v=max(1,ow(v))if v>1 else 1
 chunks=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[];raw=[]
 for ci,chunk in enumerate(chunks):
  base=ci*chunk_size;i=0
  while i<len(chunk):
   if jf:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
    continue
   lb=d7 if d7 else ic(i);cap=(1<<lb)+2
   eff_w=min(window,i,1<<(16-lb))
   ell,d=l4(chunk,i,eff_w,cap,overlap,lC);i1=ell<min_match
   if lazy and not i1 and i+1<len(chunk):
    lb2=d7 if d7 else ic(i+1)
    ro,_dn=l4(chunk,i+1,min(window,i+1,1<<(16-lb2)),(1<<lb2
     )+2,overlap,lC)
    if ro>=ell+1:
     i1=True
   if i1:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
   else:
    raw.append((ci,"match",base+i,i,ell,d,lb));i+=ell
 lit_freq=Counter()
 for _ci,kind,start,_pos,_ell,_d,_lb in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if je=="huffman":
  lit_lengths=c9(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 16*len(chunks)
 fK=[0]*len(chunks)
 for item in raw:
  fK[item[0]]+=1
 blocks=sum((c+block-1)//block for c in fK)
 full_blocks=sum(c//block for c in fK)
 partial_blocks=sum(1 for c in fK if c%block)
 partial_items=fK[-1]%block if fK else 0;q9=Counter()
 kq=[];nd=[]
 for item in raw:
  ci=item[0];jv=q9[ci];q9[ci]+=1;bi=jv//block
  nd.append((ci,bi))
 ko=Counter(nd);block_starts=[];lq=set()
 for item,key in zip(raw,nd):
  if key not in lq:
   lq.add(key);block_starts.append(item[2]+1)
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 mB=0.0
 split={"chunk_header":header,"flag_mask":8*blocks,"literal":0,"match":0}
 gE=[0]*len(chunks)
 for idx,(ci,kind,start,pos,ell,d,lb)in enumerate(raw,1):
  ny=8.0/ko[nd[idx-1]]
  i8=(16.0/fK[ci]if header else 0.0)
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base
   charge=base+ny+i8;allocated[start]+=charge
   iV=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+ny+i8
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   iV=seq[start:start+ell]
  gE[ci]+=base;mB+=charge
  elements.append((idx,ci,kind,start+1,pos,ell,d,lb,charge if charge!=int
   (charge)else int(charge),mB if mB!=int(mB)else
   int(mB)))
  for x in set(iV):
   covering_counts[x]+=1
 for ci in range(len(chunks)):
  tb=(fK[ci]+block-1)//block
  gE[ci]+=8*tb+(16 if header else 0)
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
 per_chunk=tuple((ci,min(chunk_size,n-ci*chunk_size),fK[ci],
  sum(1 for r in raw if r[0]==ci and r[1]=="literal"),sum(1 for r in raw
  if r[0]==ci and r[1]=="match"),gE[ci])for ci in range(len(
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
def oh(of,ring,li):
 if li and of in ring:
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
 if li:
  ring[:]=[of,ring[0],ring[1]]
 return slot,extra,value
def rY(seq,window=32768,block_size=32768,min_match=2,max_len=257,
 overlap=True,lazy=False,lC=False,li=True,je=
 "huffman",header_mode="primary",mO=0,jf=False):
 seq=list(seq);n=len(seq);distinct=il(set(seq));v=len(distinct)
 rD={x:i for i,x in enumerate(distinct)}
 width_v=max(1,ow(v))if v>1 else 1
 mh=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 raw=[]
 for bi,block in enumerate(mh):
  base=bi*block_size;ring=[1,1,1];i=0
  while i<len(block):
   if jf:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,rD[block[i]],None
     ))
    i+=1
    continue
   ell,d=l4(block,i,window,max_len,overlap,lC)
   i1=ell<min_match
   if lazy and not i1 and i+1<len(block):
    ro,_dn=l4(block,i+1,window,max_len,overlap,lC)
    if ro>=ell+1:
     i1=True
   if i1:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,rD[block[i]],None
     ))
    i+=1
   else:
    slot,extra,value=oh(d,ring,li);lh=min(ell-2,7)
    ls=ell-10 if ell>=10 else None
    raw.append((bi,"match",base+i,ell,d,slot,lh,extra,value,v+slot*8+lh,
     ls))
    i+=ell
 lit_freq=Counter()
 for item in raw:
  if item[1]=="literal":
   lit_freq[seq[item[2]]]+=1
 fJ=[0]*len(mh)
 for item in raw:
  fJ[item[0]]+=1
 jj=[];gA=[];block_headers=[]
 for bi in range(len(mh)):
  items=[r for r in raw if r[0]==bi];pz=Counter(r[9]for r in items)
  rK=Counter(r[10]for r in items if r[10]is not None)
  ml,_,_=i9(pz);ll,_,_=i9(rK)
  jj.append(ml);gA.append(ll)
  block_headers.append(0 if header_mode=="excluded"else 24+4*len(
   pz)+4*len(rK))
 header=sum(block_headers);elements=[];element_bases=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();mB=0.0
 split={"block_header":header,"main_tree":0,"length_tree":0,
  "extra_offset":0}
 gD=list(block_headers)
 for idx,(bi,kind,start,ell,d,slot,lh,extra,_value,sym,ls)in enumerate(
  raw,1):
  if kind=="literal"and je=="fixed":
   py=width_v
  else:
   py=jj[bi][sym]
  k0=gA[bi][ls]if ls is not None else 0
  mN=extra+(mO if kind=="match"and slot>=3 else 0)
  split["main_tree"]+=py;split["length_tree"]+=k0
  split["extra_offset"]+=mN;kj=py+k0+mN
  element_bases.append(kj)
  i8=(block_headers[bi]/fJ[bi]if fJ[
   bi]else 0.0)
  charge=kj+i8
  if kind=="literal":
   allocated[start]+=charge;iV=seq[start:start+1]
  else:
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   iV=seq[start:start+ell]
  gD[bi]+=kj;mB+=charge
  elements.append((idx,bi,kind,start+1,ell,d,slot,lh,extra,charge if
   charge!=int(charge)else int(charge),mB if mB!=int(
   mB)else int(mB)))
  for x in set(iV):
   covering_counts[x]+=1
 payload=split["main_tree"]+split["length_tree"]+split["extra_offset"];decoded=[]
 ok=True
 for bi,block in enumerate(mh):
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
     if li:
      ring[:]=[of,ring[0],ring[1]]
    else:
     e=slot-3;of=(1<<e)+value
     if li:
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
 per_block=tuple((bi,min(block_size,n-bi*block_size),fJ[bi],
  sum(1 for r in raw if r[0]==bi and r[1]=="literal"),sum(1 for r in raw
  if r[0]==bi and r[1]=="match"),gD[bi])for bi in range(len(
  mh)))
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"raw":raw,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"width_v":width_v,"split":
  split,"blocks":len(mh),"block_size":block_size,"window":window,
  "min_match":min_match,"max_len":max_len,"block_headers":block_headers,
  "main_distinct":sum(len(x)for x in jj),"length_distinct":sum(
  len(x)for x in gA),"covered_counts":covered_counts,
  "covering_counts":covering_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "per_block":per_block}
def dq(uj):
 bits=bin(uj+1)[3:]
 return[int(ch)for ch in reversed(bits)]
def mj(seq,block_size=4096,uw=True,ux=True,uy=True
 ,gG=False,group_size=50,header_mode="primary",kN=
 False):
 seq=list(seq);n=len(seq);distinct=il(set(seq))
 mh=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 elements=[];element_bases=[];element_ends=[];allocated=[0.0]*n
 covering_counts=Counter();covered_counts=Counter()
 split={"block_header":0,"selector":0,"table_header":0,"coded":0};block_headers=[]
 block_overheads=[];per_block=[];tV=[];zero_runs=[];huff_lengths=[]
 counts=Counter();a_sizes=[];i7=0;mB=0.0;decoded=[];ok=True
 for bi,block in enumerate(mh):
  base=bi*block_size;gq=il(set(block));sent=lu(block)
  if gG:
   alphabet=[sent]+gq
  else:
   alphabet=gq+[sent]
  a_size=len(alphabet);a_sizes.append(a_size)
  rank={x:i for i,x in enumerate(alphabet)}
  if uw:
   ext=block+[sent];order=dA([rank[x]for x in ext])
   last=[ext[i-1]for i in order];primary_index=order.index(0)
   kA=[base+i-1 if i else None for i in order]
  else:
   ext=list(block);last=list(block);primary_index=0
   kA=[base+j for j in range(len(block))]
  if ux:
   mtf=nC(last,alphabet)
  else:
   mtf=[]
  tV.extend(mtf)
  fu=([ln for val,ln in uk(mtf)if val==0]if ux
   else[])
  zero_runs.extend(fu);coded=[]
  if ux:
   j=0
   while j<len(mtf):
    if mtf[j]==0 and uy:
     uj=1
     while j+uj<len(mtf)and mtf[j+uj]==0:
      uj+=1
     cover=tuple(range(j,j+uj))
     for sym in dq(uj):
      coded.append((sym,"runa"if sym==0 else"runb",cover))
     j+=uj
    elif mtf[j]==0:
     coded.append((0,"zero",(j,)));j+=1
    else:
     coded.append((mtf[j]+1,"nonzero",(j,)));j+=1
   eob=a_size+1;kx=a_size+2
  else:
   for j,x in enumerate(last):
    coded.append((rank[x],"bwt",(j,)))
   eob=a_size;kx=a_size+1
  coded.append((eob,"eob",()));freq=Counter(sym for sym,_k,_c in coded)
  if kN:
   width=max(1,ow(kx))if kx>1 else 1
   lengths={sym:(width if freq.get(sym)else 0)for sym in range(
    kx)}
   nV=0
  else:
   lengths=c9(freq,list(range(kx)),20);nV=5
   sm=lengths[0]
   for sym in range(kx):
    nV+=1+2*abs(lengths[sym]-sm);sm=lengths[sym]
  huff_lengths.extend(lengths[sym]for sym in range(kx))
  groups= -(-len(coded)//group_size);i7+=groups;hK=3+15+groups
  kV=0 if header_mode=="excluded"else 48+16+16*(-(-a_size//16))
  mv=sum(lengths[sym]for sym,_k,_c in coded)
  sf=(kV+hK+nV);block_headers.append(kV)
  block_overheads.append(sf);split["block_header"]+=kV
  split["selector"]+=hK;split["table_header"]+=nV
  split["coded"]+=mv
  per_block.append((bi,len(block),a_size,primary_index,len(
   fu),len(coded),groups,sf+mv))
  spread=(sf+lengths[eob])/len(block)
  for t in range(len(block)):
   allocated[base+t]+=spread
  for sym,kind,cover in coded:
   counts[kind]+=1;element_bases.append(lengths[sym])
   if kind=="eob":
    element_ends.append(len(block))
   else:
    element_ends.append(max(cover)+1)
   charge=lengths[sym]+sf/len(coded);mB+=charge
   elements.append((len(elements)+1,bi,sym,kind,charge if charge!=int(
    charge)else int(charge),mB if mB!=int(mB)else
    int(mB)))
   if kind=="eob":
    continue
   share=lengths[sym]/len(cover);pX=set()
   for j in cover:
    pos=kA[j]
    if pos is None:
     for t in range(len(block)):
      allocated[base+t]+=share/len(block)
    else:
     allocated[pos]+=share;pX.add(seq[pos])
   for x in pX:
    covering_counts[x]+=1
  if ux:
   for j,v in enumerate(mtf):
    if v==0 and kA[j]is not None:
     covered_counts[seq[kA[j]]]+=1
  us=[sym for sym,_k,_c in coded]
  if kN:
   bitstr="".join(format(sym,"b").zfill(width)for sym in us)
   got=[int(bitstr[i:i+width],2)for i in range(0,len(bitstr),width)]
   consumed=len(bitstr)
  else:
   codes=lT(lengths,list(range(kx)))
   bitstr="".join(codes[sym]for sym in us)
   rev={c:sym for sym,c in codes.items()};got=[];cur=""
   for ch in bitstr:
    cur+=ch
    if cur in rev:
     got.append(rev[cur]);cur=""
   consumed=len(bitstr)-len(cur)
   if cur:
    ok=False
  if got!=us or consumed!=mv:
   ok=False
  if ux:
   tW=[];t4=[]
   for sym in got:
    if sym==eob:
     break
    if uy and sym in(0,1):
     t4.append(sym)
     continue
    if t4:
     uj=sum((d+1)*(1<<k)for k,d in enumerate(t4))
     tW.extend([0]*uj);t4=[]
    tW.append(0 if sym==0 else sym-1)
   if t4:
    uj=sum((d+1)*(1<<k)for k,d in enumerate(t4))
    tW.extend([0]*uj)
   lst=list(alphabet);rH=[]
   for idx in tW:
    x=lst[idx];rH.append(x)
    if idx:
     lst.pop(idx);lst.insert(0,x)
  else:
   rH=[alphabet[sym]for sym in got if sym!=eob]
  if uw:
   starts={}
   for pos,x in enumerate(sorted(rH,key=lambda y:rank[y])):
    starts.setdefault(x,pos)
   seen=Counter();lf=[]
   for x in rH:
    lf.append(starts[x]+seen[x]);seen[x]+=1
   oC=[];idx=primary_index
   for _ in range(len(rH)):
    oC.append(rH[idx]);idx=lf[idx]
   ud=oC[::-1];ot=ud[:-1]
   if ud!=ext:
    ok=False
  else:
   ot=rH
  if ot!=block:
   ok=False
  decoded.extend(ot)
 header=split["block_header"];total=sum(split.values());payload=total-header
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"element_ends":
  element_ends,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"blocks":len(mh),"block_size":block_size,"group_size":
  group_size,"block_headers":block_headers,"block_overheads":
  block_overheads,"per_block":tuple(per_block),"mtf":tV,"zero_runs":
  zero_runs,"huff_lengths":huff_lengths,"counts":counts,"a_sizes":a_sizes
  ,"groups":i7,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def fr(value):
 return 8*(-(-max(1,value.bit_length())//7))
def uG(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,lC=False,sr=4,eJ=
 False,en=True,mp="choice",container_mode=
 "primary",hA=2):
 seq=list(seq);n=len(seq);distinct=il(set(seq));v=len(distinct)
 wlit=max(1,ow(v))if v else 0
 mr=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[
  ]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;chunk_payloads=0;mB=0;decoded=[]
 ok=True
 for ci,chunk in enumerate(mr):
  base=ci*chunk_size;m=len(chunk);raw=[];i=0
  while i<m:
   ell,d=l4(chunk,i,window,max_len,overlap,lC)
   i1=ell<min_match
   if lazy and not i1 and i+1<m:
    ro,_dn=l4(chunk,i+1,window,max_len,overlap,lC)
    if ro>=ell+1:
     i1=True
   if i1:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[];tokens=[];nX=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=hA+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    rJ=ow(ell)
    if sr>0 and arg in ring:
     slot=ring.index(arg);charge=4+rJ;tkind="rep_match"
    else:
     slot= -1;charge=20+rJ;tkind="explicit_match"
    if sr>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[sr:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   nX+=charge
  props=8 if(en or ci==0)else 0;k4=40+props
  ji=nX+32;hS=24;gN=m*wlit
  if mp=="uncompressed":
   choice="uncompressed"
  elif mp=="lzma":
   choice="lzma"
  else:
   choice=("lzma"if k4+ji<=hS+
    gN else"uncompressed")
  if eJ or ci==0:
   reset="dict+state+props"
  elif en:
   reset="state+props"
  else:
   reset="none"
  if choice=="lzma":
   kV=k4;ju=ji
  else:
   kV=hS;ju=gN;reset="uncompressed"
  chunk_headers+=kV;chunk_payloads+=ju
  um=(hS+gN-kV-ju)
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   kV,ju,um))
  counts[choice+"_chunk"]+=1;spread=kV/m
  for t in range(m):
   allocated[base+t]+=spread
  if choice=="lzma":
   mG=32/m
   for t in range(m):
    allocated[base+t]+=mG
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1;mB+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,mB))
    element_bases.append(charge);iV=chunk[start:start+ell];per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    for x in set(iV):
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
   mB+=ju
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,
    ju,mB))
   element_bases.append(ju)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   out=list(chunk)
  if out!=chunk:
   ok=False
  decoded.extend(out)
 end_control=8;block_padding=(-(64+chunk_headers+chunk_payloads+end_control))%32
 mn=64
 unpadded= -(-(64+chunk_headers+chunk_payloads+end_control+mn)//8
  )
 varints=(fr(1),fr(unpadded),fr(n)
  )
 pa=8+sum(varints);na=pa+(-pa)%32+32
 split={"stream_header":96,"block_header":64,"chunk_headers":
  chunk_headers,"chunk_payloads":chunk_payloads,"end_control":end_control
  ,"block_padding":block_padding,"check":mn,"index":na,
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
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(mr),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"unpadded":unpadded,"varints":varints,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
fU=(3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,
 83,99,115,131,163,195,227,258)
e2=(0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,
 0)
e1=(1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,
 769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577)
eq=(0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11
 ,12,12,13,13)
def ex(ml):
 if ml<=3:
  return 257,3,0
 if ml>=258:
  return 285,258,0
 for idx in range(len(fU)-1):
  if fU[idx]<=ml<fU[idx+1]:
   return(257+idx,fU[idx],e2[idx])
 return 285,258,0
def dL(of):
 of=min(max(of,1),32768)
 for idx in range(len(e1)-1):
  if e1[idx]<=of<e1[idx+1]:
   return(idx,e1[idx],eq[idx])
 return(29,e1[29],eq[29])
def oe(lengths):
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
def o3(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,lC=False,mg="dynamic",container_mode="primary",
 k6=None,d8=0):
 seq=list(seq);n=len(seq);distinct=il(set(seq));v=len(distinct)
 wlit=max(1,ow(v))if v else 0
 if k6:
  chunks=[seq[i:i+k6]for i in range(0,n,k6)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"gzip_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 mB=0;decoded=[];ok=True;ru=tuple(0 for _ in range(286))
 mT=tuple(0 for _ in range(30));rt=tuple(0 for _ in range(19))
 oY=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*k6 if k6 else 0);m=len(chunk)
  gs=il(set(chunk))
  sym_of={x:i for i,x in enumerate(gs)};raw=[]
  if mg=="stored":
   raw=[]
  elif mg=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=l4(chunk,i,window,max_len,overlap,lC);emit=ell<min_match
    if lazy and not emit and i+1<m:
     ro,_dn=l4(chunk,i+1,window,max_len,overlap,lC
      )
     if ro>=ell+1:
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
    ll_freq[ex(ell)[0]]+=1;dist_freq[dL(arg)[0]]+=1
  if mg!="stored":
   ll_freq[256]+=1
  if mg in("dynamic","static"):
   jg=c9(ll_freq,list(range(286)),15)
   gv=c9(dist_freq,list(range(30)),15)
  elif mg=="fixed":
   jg={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   gv={x:5 for x in range(30)}
  else:
   jg={x:0 for x in range(286)};gv={x:0 for x in range(30)}
  tL=[jg[x]for x in range(286)]
  oJ=[gv[x]for x in range(30)]
  if mg in("dynamic","static"):
   rle=oe(tL+oJ);tf=Counter(sym for sym,_t,_e in rle)
   iP=c9(tf,list(range(19)),7)
   table=sum(iP[sym]+extra for sym,_t,extra in rle);block_header=74
  elif mg=="fixed":
   rle=[];iP={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];iP={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   ru=tuple(tL);mT=tuple(oJ)
   rt=tuple(iP[x]for x in range(19));oY=list(rle)
  nX=0;nB=0;jk=0
  if mg=="stored":
   nX=m*wlit;mB+=nX
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,nX,
    mB))
   element_bases.append(nX)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=jg[sym_of[arg]];nB+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=ex(ell);dsym,_db,dextra=dL(arg)
     charge=(jg[lsym]+lextra+gv[dsym]+dextra);jk+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     iV=chunk[start:start+ell]
     for x in set(iV):
      covering_counts[x]+=1
     for x in iV:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    nX+=charge;mB+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     mB))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  rq=(0 if mg=="stored"else jg[256])
  if mg!="stored":
   mB+=rq
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,rq,
    mB))
   element_bases.append(rq);counts["eob"]+=1
  if mg=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+nX+rq))%8
  gzip_header=80+d8;trailer=64;hO=table
  if container_mode=="no_container":
   gzip_header=0;trailer=0
  elif container_mode=="no_header":
   gzip_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   hO=0
  jl=(gzip_header+block_header+hO+nX+
   rq+padding+trailer)
  split["gzip_header"]+=gzip_header;split["block_header"]+=block_header
  split["table"]+=hO;split["tokens"]+=nX;split["eob"]+=rq
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,nB+jk,nB,jk
   ,gzip_header,block_header,hO,nX,rq,padding,
   trailer,jl))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":ru
  ,"dist_lengths":mT,"cl_lengths":rt,"rle":oY,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def qr(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,lC=False,mg="dynamic",container_mode="primary",
 k6=None,d8=0,cinfo=7,flevel=2,fdict=False):
 seq=list(seq);n=len(seq);distinct=il(set(seq));v=len(distinct)
 wlit=max(1,ow(v))if v else 0
 if k6:
  chunks=[seq[i:i+k6]for i in range(0,n,k6)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"zlib_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 mB=0;decoded=[];ok=True;ru=tuple(0 for _ in range(286))
 mT=tuple(0 for _ in range(30));rt=tuple(0 for _ in range(19))
 oY=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*k6 if k6 else 0);m=len(chunk)
  gs=il(set(chunk))
  sym_of={x:i for i,x in enumerate(gs)};raw=[]
  if mg=="stored":
   raw=[]
  elif mg=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=l4(chunk,i,window,max_len,overlap,lC);emit=ell<min_match
    if lazy and not emit and i+1<m:
     ro,_dn=l4(chunk,i+1,window,max_len,overlap,lC
      )
     if ro>=ell+1:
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
    ll_freq[ex(ell)[0]]+=1;dist_freq[dL(arg)[0]]+=1
  if mg!="stored":
   ll_freq[256]+=1
  if mg in("dynamic","static"):
   jg=c9(ll_freq,list(range(286)),15)
   gv=c9(dist_freq,list(range(30)),15)
  elif mg=="fixed":
   jg={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   gv={x:5 for x in range(30)}
  else:
   jg={x:0 for x in range(286)};gv={x:0 for x in range(30)}
  tL=[jg[x]for x in range(286)]
  oJ=[gv[x]for x in range(30)]
  if mg in("dynamic","static"):
   rle=oe(tL+oJ);tf=Counter(sym for sym,_t,_e in rle)
   iP=c9(tf,list(range(19)),7)
   table=sum(iP[sym]+extra for sym,_t,extra in rle);block_header=74
  elif mg=="fixed":
   rle=[];iP={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];iP={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   ru=tuple(tL);mT=tuple(oJ)
   rt=tuple(iP[x]for x in range(19));oY=list(rle)
  nX=0;nB=0;jk=0
  if mg=="stored":
   nX=m*wlit;mB+=nX
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,nX,
    mB))
   element_bases.append(nX)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=jg[sym_of[arg]];nB+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=ex(ell);dsym,_db,dextra=dL(arg)
     charge=(jg[lsym]+lextra+gv[dsym]+dextra);jk+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     iV=chunk[start:start+ell]
     for x in set(iV):
      covering_counts[x]+=1
     for x in iV:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    nX+=charge;mB+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     mB))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  rq=(0 if mg=="stored"else jg[256])
  if mg!="stored":
   mB+=rq
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,rq,
    mB))
   element_bases.append(rq);counts["eob"]+=1
  if mg=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+nX+rq))%8
  zlib_header=16+d8;trailer=32;hO=table
  if container_mode=="no_container":
   zlib_header=0;trailer=0
  elif container_mode=="no_header":
   zlib_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   hO=0
  jl=(zlib_header+block_header+hO+nX+
   rq+padding+trailer)
  split["zlib_header"]+=zlib_header;split["block_header"]+=block_header
  split["table"]+=hO;split["tokens"]+=nX;split["eob"]+=rq
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,nB+jk,nB,jk
   ,zlib_header,block_header,hO,nX,rq,padding,
   trailer,jl))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":ru
  ,"dist_lengths":mT,"cl_lengths":rt,"rle":oY,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,"cmf"
  :(cinfo<<4)|8,"flg":((flevel<<6)|(32 if fdict else 0)|((-(((cinfo<<4)|8
  )*256+(flevel<<6)+(32 if fdict else 0)))%31))}
def sZ(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,lC=False,mg="dynamic",container_mode="primary",
 k6=None,d8=0):
 seq=list(seq);n=len(seq);distinct=il(set(seq));v=len(distinct)
 wlit=max(1,ow(v))if v else 0
 if k6:
  chunks=[seq[i:i+k6]for i in range(0,n,k6)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"local_header":0,"central_directory":0,"eocd":0,"extra":0,
  "block_header":0,"table":0,"tokens":0,"eob":0,"padding":0}
 mB=0;decoded=[];ok=True;ru=tuple(0 for _ in range(286))
 mT=tuple(0 for _ in range(30));rt=tuple(0 for _ in range(19))
 oY=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*k6 if k6 else 0);m=len(chunk)
  gs=il(set(chunk))
  sym_of={x:i for i,x in enumerate(gs)};raw=[]
  if mg=="stored":
   raw=[]
  elif mg=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=l4(chunk,i,window,max_len,overlap,lC);emit=ell<min_match
    if lazy and not emit and i+1<m:
     ro,_dn=l4(chunk,i+1,window,max_len,overlap,lC
      )
     if ro>=ell+1:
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
    ll_freq[ex(ell)[0]]+=1;dist_freq[dL(arg)[0]]+=1
  if mg!="stored":
   ll_freq[256]+=1
  if mg in("dynamic","static"):
   jg=c9(ll_freq,list(range(286)),15)
   gv=c9(dist_freq,list(range(30)),15)
  elif mg=="fixed":
   jg={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   gv={x:5 for x in range(30)}
  else:
   jg={x:0 for x in range(286)};gv={x:0 for x in range(30)}
  tL=[jg[x]for x in range(286)]
  oJ=[gv[x]for x in range(30)]
  if mg in("dynamic","static"):
   rle=oe(tL+oJ);tf=Counter(sym for sym,_t,_e in rle)
   iP=c9(tf,list(range(19)),7)
   table=sum(iP[sym]+extra for sym,_t,extra in rle);block_header=74
  elif mg=="fixed":
   rle=[];iP={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];iP={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   ru=tuple(tL);mT=tuple(oJ)
   rt=tuple(iP[x]for x in range(19));oY=list(rle)
  nX=0;nB=0;jk=0
  if mg=="stored":
   nX=m*wlit;mB+=nX
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,nX,
    mB))
   element_bases.append(nX)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=jg[sym_of[arg]];nB+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=ex(ell);dsym,_db,dextra=dL(arg)
     charge=(jg[lsym]+lextra+gv[dsym]+dextra);jk+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     iV=chunk[start:start+ell]
     for x in set(iV):
      covering_counts[x]+=1
     for x in iV:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    nX+=charge;mB+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     mB))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  rq=(0 if mg=="stored"else jg[256])
  if mg!="stored":
   mB+=rq
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,rq,
    mB))
   element_bases.append(rq);counts["eob"]+=1
  if mg=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+nX+rq))%8
  local_header=328;central_directory=456;eocd=176 if mi==0 else 0
  extra=d8 if mi==0 else 0;hO=table
  if container_mode=="no_container":
   local_header=0;central_directory=0;eocd=0;extra=0
  elif container_mode=="no_local":
   local_header=0
  elif container_mode=="no_cd":
   central_directory=0
  elif container_mode=="no_eocd":
   eocd=0
  elif container_mode=="no_table":
   hO=0
  jl=(local_header+central_directory+eocd+extra+block_header+
   hO+nX+rq+padding)
  split["local_header"]+=local_header;split["central_directory"]+=central_directory
  split["eocd"]+=eocd;split["extra"]+=extra;split["block_header"]+=block_header
  split["table"]+=hO;split["tokens"]+=nX;split["eob"]+=rq
  split["padding"]+=padding;counts["member"]+=1;counts["rle"]+=len(rle)
  per_member.append((mi,m,nB+jk,nB,jk
   ,local_header,block_header,hO,nX,rq,padding,
   central_directory,eocd,extra,jl))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":ru
  ,"dist_lengths":mT,"cl_lengths":rt,"rle":oY,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "container":(split["local_header"]+split["central_directory"]+split[
  "eocd"]+split["extra"]),"filename_len":11,"entries":len(chunks),
  "method":(0 if mg=="stored"else 8)}
jS=(("name",100),("mode",8),("uid",8),("gid",8),("size",12),(
 "mtime",12),("chksum",8),("typeflag",1),("linkname",100),("magic",6),(
 "version",2),("uname",32),("gname",32),("devmajor",8),("devminor",8),(
 "prefix",155),("padding",12))
def j4(name,size,fmt="ustar",typeflag=b"0",prefix=b""):
 magic=b"ustar "if fmt=="gnu"else b"ustar\x00"
 version=b" \x00"if fmt=="gnu"else b"00"
 parts=[name,b"0000644\x00",b"0000000\x00",b"0000000\x00",("%011o\x00"%
  size).encode(),b"00000000000\x00",b"        ",typeflag,b"",magic,
  version,b"",b"",b"0000000\x00",b"0000000\x00",prefix,b""]
 out=b""
 for(_label,width),val in zip(jS,parts):
  out+=val[:width].ljust(width,b"\x00")
 assert len(out)==512
 return out
def g8(header):
 return sum(header)
def sN(seq,blocking=20,end_blocks=2,record_padding=True,fmt="ustar"
 ,container_mode="primary",data_mode="wlit",mK=None):
 seq=list(seq);n=len(seq);distinct=il(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ow(v))if v else 0
 if mK:
  chunks=[seq[i:i+mK]for i in range(0,n,mK)]or[[]]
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
 hm=0;kH=0
 if fmt in("pax","longname"):
  hm=1;kH=1024
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pL=[]
 fx=0;he=0;gr=0;kV=0;fy=0
 mB=0;decoded=[];ok=True;i4=None;mU=0;sk=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m
  elif data_mode=="utf8":
   data_bytes=sum(len(str(x).encode())+1 for x in chunk);data_bits=8*data_bytes
  elif data_mode=="dictionary":
   sK=m*wlit;data_bytes=dict_bytes+(sK+7)//8;data_bits=sK
  else:
   data_bits=m*wlit;data_bytes=(data_bits+7)//8
  byte_pad=data_bytes*8-data_bits if data_mode in("wlit","dictionary")else 0
  if data_mode=="dictionary":
   byte_pad=(data_bytes-dict_bytes)*8-data_bits
  iM=((data_bytes+511)//512)*512 if data_bytes else 0
  ou=iM-data_bytes
  hdr=j4(name if fmt!="longname"else b"identifiers",data_bytes,
   fmt="gnu"if fmt=="gnu"else"ustar",prefix=prefix)
  if ei==0:
   i4=hdr;mU=data_bytes
  kV+=4096;fy+=8*iM;fx+=data_bits
  he+=byte_pad;gr+=ou;counts["entry"]+=1
  counts["literal"]+=m;counts["data_block"]+=iM//512
  pL.append((ei,m,fmt,data_mode,m,4096,8*iM,8*ou+
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   mB+=wlit if data_mode in("wlit","dictionary")else 8
   charge=wlit if data_mode in("wlit","dictionary")else 8
   elements.append((len(elements)+1,ei,"literal",sk+t+1,1,(x,index[
    x]),charge,mB))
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
  sk+=m
 rp=8*512*end_blocks
 subtotal_bytes=512*hm+(512 if hm else 0)+sum(512+(
  (r[8]+511)//512)*512 if r[8]else 512 for r in pL)+512*end_blocks
 if record_padding and blocking:
  record_bytes=(-subtotal_bytes)%(512*blocking)
 else:
  record_bytes=0
 ld=8*record_bytes;mN=8*kH;oU=len(chunks)
 split={"header_name":800*oU,"header_rest":3296*oU,
  "extra_entry":mN,"data_bits":fx,"dictionary":8*
  dict_bytes*oU if data_mode=="dictionary"else 0,"byte_padding":
  he,"block_padding":8*(sum((((r[8]+511)//512)*512-r[8])if r[8
  ]else 0 for r in pL)),"end_blocks":rp,"record_padding":
  ld}
 if data_mode in("byte8","utf8"):
  pass
 total=sum(split.values());payload=fx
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
 checksum=g8(i4)if i4 else 0;total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":oU,
  "chunk_size":mK or 0,"window":blocking,"per_chunk":tuple(
  pL),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":fy,"packed_bytes":
  fy//8,"metadata":{"bytes":total_bytes,"pack":oU,
  "unpack":end_blocks,"files":oU+hm,"name_bytes":len(
  name)},"lit_bits":fx,"rep_bits":he,"exp_bits":
  split["block_padding"],"uncomp_bits":ld,"files":oU+
  hm,"fixed":fixed,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"checksum":checksum
  ,"checksum_octal":"%06o"%checksum,"data_bytes":mU,
  "data_blocks_bytes":((mU+511)//512)*512 if mU else 0,
  "total_bytes":total_bytes,"blocking":blocking,"end_blocks":end_blocks,
  "record_bytes":record_bytes,"subtotal_bytes":subtotal_bytes,
  "dict_bytes":dict_bytes,"decode_ok":ok,"covered":len(decoded),
  "consumed":total if ok else 0,"trailing":0}
hZ=(("magic",6),("ino",8),("mode",8),("uid",8),("gid",8),(
 "nlink",8),("mtime",8),("filesize",8),("devMajor",8),("devMinor",8),(
 "rdevMajor",8),("rdevMinor",8),("namesize",8),("check",8))
def h5(name,size,fmt="newc",ino=1,mode=0o100644,nlink=1,check=0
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
def oc(fmt,m6,r5):
 total=m6+r5+1
 if fmt in("newc","newc_crc"):
  return(-total)%4
 if fmt=="binary":
  return total%2
 return 0
def gc(fmt,data_bytes):
 if fmt in("newc","newc_crc"):
  return(-data_bytes)%4
 if fmt=="binary":
  return data_bytes%2
 return 0
def oF(seq,fmt="newc",trailer=True,archive_block=512,pE=
 "primary",extra_entry=None,container_mode="primary",data_mode="wlit",
 mK=None):
 seq=list(seq);n=len(seq);distinct=il(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ow(v))if v else 0
 if mK:
  chunks=[seq[i:i+mK]for i in range(0,n,mK)]or[[]]
 else:
  chunks=[seq]
 if pE=="short":
  name=b"x"
 elif pE=="long":
  name=b"a"*101
 else:
  name=b"identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pL=[]
 fx=0;he=0;mB=0;decoded=[];ok=True;sk=0
 split={"header_magic":0,"header_fields":0,"name":0,"name_padding":0,
  "extra_entry":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0,"trailer_header":0,"trailer_name":0,"trailer_padding":
  0,"archive_padding":0}
 mV=();mU=0;kL=0;gx=0;subtotal_bytes=0
 def kH(kind):
  if kind=="directory":
   return(b"d",0o040755,b"",2)
  if kind=="symlink":
   return(b"link",0o120777,b"identifiers",2)
  return(name,0o100644,b"",1)
 def ol(kind):
  nonlocal subtotal_bytes;ename,emode,edata,eino=kH(kind)
  hdr,_vals=h5(ename,len(edata),fmt=fmt,ino=eino,mode=emode)
  npad=oc(fmt,len(hdr),len(ename));dpad=gc(fmt,len(edata))
  uu=len(hdr)+len(ename)+1+npad+len(edata)+dpad;split["extra_entry"]+=8*uu
  subtotal_bytes+=uu;counts["extra_entry"]+=1
 if extra_entry in("directory","symlink"):
  ol(extra_entry)
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;p7=(data_bits+7)//8;data_bytes=dict_bytes+p7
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
  hdr,vals=h5(name,data_bytes,fmt=fmt,check=check)
  npad=oc(fmt,len(hdr),len(name));dpad=gc(fmt,data_bytes)
  if ei==0:
   mV=vals;mU=data_bytes;kL=check;gx=dpad
  tP=6 if fmt!="binary"else 2;split["header_magic"]+=8*tP
  split["header_fields"]+=8*(len(hdr)-tP);split["name"]+=8*(len(name)+1)
  split["name_padding"]+=8*npad;split["data_bits"]+=data_bits
  split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
  split["byte_padding"]+=byte_pad;split["data_padding"]+=8*dpad
  kD=len(hdr)+len(name)+1+npad+data_bytes+dpad;subtotal_bytes+=kD
  fx+=data_bits;he+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  pL.append((ei,m,fmt,data_mode,m,8*(len(hdr)+len(name)+1+npad),8*
   (data_bytes+dpad),byte_pad+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mB+=charge
   elements.append((len(elements)+1,ei,"literal",sk+t+1,1,(x,index[
    x]),charge,mB))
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
  sk+=m
 if extra_entry=="hardlink":
  ol("hardlink")
 trailer_vals=()
 if trailer:
  thdr,trailer_vals=h5(b"TRAILER!!!",0,fmt=fmt,ino=0,mode=0)
  tpad=oc(fmt,len(thdr),10);split["trailer_header"]=8*len(thdr)
  split["trailer_name"]=8*11;split["trailer_padding"]=8*tpad
  subtotal_bytes+=len(thdr)+11+tpad
 if archive_block:
  j7=(-subtotal_bytes)%archive_block
 else:
  j7=0
 split["archive_padding"]=8*j7;total=sum(split.values())
 ju=fx
 if container_mode=="data_only":
  total=ju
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
 header=total-ju
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);oU=len(chunks)
 extra_n=counts.get("extra_entry",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  ju,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  oU,"chunk_size":mK or 0,"window":archive_block,
  "per_chunk":tuple(pL),"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*(mU+gx),
  "packed_bytes":mU+gx,"metadata":{"bytes":
  total_bytes,"pack":oU,"unpack":1 if trailer else 0,"files":
  oU+extra_n+(1 if trailer else 0),"name_bytes":len(name)},
  "lit_bits":fx,"rep_bits":he,"exp_bits":split[
  "data_padding"],"uncomp_bits":split["archive_padding"],"files":
  oU+extra_n,"extra_n":extra_n,"archive_blocks":total_bytes//512
  if archive_block==512 else(total_bytes+511)//512,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":kL,"check_hex":"%08x"%kL,
  "data_bytes":mU,"data_padded_bytes":mU+gx,
  "total_bytes":total_bytes,"archive_block":archive_block,"trailer":1 if
  trailer else 0,"archive_pad_bytes":j7,"subtotal_bytes":
  subtotal_bytes,"dict_bytes":dict_bytes,"header_vals":mV,
  "header_hex":tuple("%08x"%x for x in mV),"trailer_vals":
  trailer_vals,"trailer_hex":tuple("%08x"%x for x in trailer_vals),
  "magic":"070702"if fmt=="newc_crc"else"070707"if fmt in("odc","binary")
  else"070701","namesize":len(name)+1,"mode":0o100644,
  "header_name_padded":pL[0][5]//8 if pL else 0,
  "trailer_padded":(split["trailer_header"]+split["trailer_name"]+split[
  "trailer_padding"])//8,"decode_ok":ok,"covered":len(decoded),"consumed"
  :total if ok else 0,"trailing":0}
lH=(("name",16),("mtime",12),("uid",6),("gid",6),("mode",8),(
 "size",10),("end_magic",2))
oa=b"!<arch>\n"
fQ=b"!<thin>\n"
def lR(name_field,size,mtime=0,uid=0,gid=0,mode="100644"):
 vals=(name_field,mtime,uid,gid,mode,size,"`\n")
 renders=(name_field.ljust(16),str(mtime).ljust(12),str(uid).ljust(6),str
  (gid).ljust(6),mode.ljust(8),str(size).ljust(10),"`\n")
 hdr="".join(renders).encode();assert len(hdr)==60,renders
 return hdr,vals,renders
def h3(data_bytes):
 return data_bytes%2
def s9(seq,fmt="primary",pE="primary",extra_member=None,
 container_mode="primary",data_mode="wlit",mK=None,nonzero=False):
 seq=list(seq);n=len(seq);distinct=il(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ow(v))if v else 0
 if mK:
  chunks=[seq[i:i+mK]for i in range(0,n,mK)]or[[]]
 else:
  chunks=[seq]
 if pE=="short":
  member_name="x/"
 elif pE=="no_slash":
  member_name="identifiers"
 elif pE=="long":
  member_name="a"*101
 else:
  member_name="identifiers/"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pL=[]
 fx=0;he=0;mB=0;decoded=[];ok=True;sk=0
 split={"global_magic":64,"header_name":0,"header_mtime":0,"header_uid":0
  ,"header_gid":0,"header_mode":0,"header_size":0,"header_end_magic":0,
  "extra_member":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0}
 mV=();hr=();mU=0;gx=0;mP=()
 hn=();mtime,uid,gid=(1,1000,1000)if nonzero else(0,0,0)
 def om(lB):
  nonlocal mP,hn
  hdr,vals,renders=lR("//",len(lB),mtime=mtime,uid=uid,
   gid=gid)
  dpad=h3(len(lB));uu=60+len(lB)+dpad
  split["extra_member"]+=8*uu;counts["extra_member"]+=1;mP=vals
  hn=renders
 if fmt=="gnu"or pE=="long":
  om((member_name+"\n").encode())
 if extra_member=="symbol_table":
  hdr,vals,renders=lR("/",4,mtime=mtime,uid=uid,gid=gid)
  split["extra_member"]+=8*(60+4);counts["extra_member"]+=1;mP=vals
  hn=renders
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;p7=(data_bits+7)//8;data_bytes=dict_bytes+p7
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
   name_field="#1/11";nS=data_bytes+11;split["extra_member"]+=88
   dpad=h3(nS)
  elif fmt=="gnu"or pE=="long":
   name_field="/0";nS=data_bytes;dpad=h3(data_bytes)
  else:
   name_field=member_name;nS=data_bytes;dpad=h3(data_bytes)
  if fmt=="thin":
   dpad=0
  hdr,vals,renders=lR(name_field,nS,mtime=mtime,uid=uid,
   gid=gid)
  if ei==0:
   mV=vals;hr=renders;mU=data_bytes;gx=dpad
  split["header_name"]+=128;split["header_mtime"]+=96;split["header_uid"]+=48
  split["header_gid"]+=48;split["header_mode"]+=64;split["header_size"]+=80
  split["header_end_magic"]+=16
  if fmt=="thin":
   split["data_bits"]+=0;split["byte_padding"]+=0
  else:
   split["data_bits"]+=data_bits
   split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
   split["byte_padding"]+=byte_pad
  split["data_padding"]+=8*dpad;fx+=data_bits
  he+=byte_pad if fmt!="thin"else 0;counts["entry"]+=1
  counts["literal"]+=m;stored=0 if fmt=="thin"else data_bytes
  pL.append((ei,m,fmt,data_mode,m,480,8*(stored+dpad),(byte_pad if
   fmt!="thin"else 0)+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mB+=charge
   elements.append((len(elements)+1,ei,"literal",sk+t+1,1,(x,index[
    x]),charge,mB))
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
  sk+=m
 total=sum(split.values());ju=0 if fmt=="thin"else fx
 if container_mode=="data_only":
  total=ju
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
 header=total-ju
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);oU=len(chunks)
 extra_n=counts.get("extra_member",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  ju,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  oU,"chunk_size":mK or 0,"window":68,"per_chunk":tuple(
  pL),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*((0 if fmt=="thin"else mU)+
  gx),"packed_bytes":(0 if fmt=="thin"else mU)+
  gx,"metadata":{"bytes":total_bytes,"pack":oU,
  "unpack":extra_n,"files":oU+extra_n,"name_bytes":len(member_name
  )},"lit_bits":fx,"rep_bits":he,"exp_bits":split
  ["data_padding"],"uncomp_bits":split["extra_member"],"files":oU+
  extra_n,"extra_n":extra_n,"archive_blocks":oU+extra_n,"fixed":
  header,"covering_counts":covering_counts,"covered_counts":
  covered_counts,"distinct":distinct,"check":mU,"check_hex":str(
  mU).ljust(10),"data_bytes":mU,"data_padded_bytes":
  mU+gx,"total_bytes":total_bytes,"archive_block":2,
  "trailer":0,"archive_pad_bytes":gx,"subtotal_bytes":
  total_bytes,"dict_bytes":dict_bytes,"header_vals":mV,
  "header_hex":hr,"trailer_vals":mP,"trailer_hex":
  hn,"magic":"!<thin>"if fmt=="thin"else"!<arch>","namesize":
  len(member_name),"mode":"100644","header_name_padded":60,
  "trailer_padded":8,"member_name":member_name,"end_magic":(0x60,0x0A),
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
fY=(0x52,0x61,0x72,0x21,0x1A,0x07,0x01,0x00)
e3=(0x52,0x61,0x72,0x21,0x1A,0x07,0x00)
def oj(value):
 out=[];value=int(value)
 while True:
  byte=value&0x7F;value>>=7
  if value:
   out.append(byte|0x80)
  else:
   out.append(byte)
   return bytes(out)
def ik(value):
 return len(oj(value))
def l8(data):
 crc=0xFFFFFFFF
 for byte in data:
  crc^=byte
  for _ in range(8):
   crc=(crc>>1)^(0xEDB88320 if crc&1 else 0)
 return crc^0xFFFFFFFF
def l7(fields):
 size=len(fields);body=oj(size)+fields;crc=l8(body)
 return crc.to_bytes(4,"little")+body,crc,size
def fk(solid=False):
 fields=(oj(1)+oj(0)+oj(1 if solid else 0))
 return l7(fields)
def gi():
 fields=(oj(5)+oj(0)+oj(0))
 return l7(fields)
def fj(name,data_bytes,sS=None):
 if sS is None:
  sS=data_bytes
 name_b=name.encode();vals=(2,2,data_bytes,0,sS,32,0,2,len(name_b))
 fields=b"".join(oj(x)for x in vals)+name_b;block,crc,size=l7(fields)
 renders=tuple(tuple(oj(x))for x in vals)+(tuple(name_b),)
 widths=(("crc32",4),("header_size",ik(size)),("type",1),(
  "header_flags",1),("data_size",ik(data_bytes)),("file_flags",
  1),("unpacked_size",ik(sS)),("attributes",1),(
  "compression_info",1),("host_os",1),("name_length",ik(len(
  name_b))),("name",len(name_b)))
 return block,crc,size,vals,renders,widths
def so(seq,rar4=False,solid=False,extra_block=None,pE=
 "primary",container_mode="primary",data_mode="wlit",mK=None,
 hN=False):
 seq=list(seq);n=len(seq);distinct=il(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ow(v))if v else 0
 if mK or hN:
  size=mK or 4096;chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pE=="short":
  member_name="x"
 elif pE=="long":
  member_name="a"*101
 elif pE=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pL=[]
 fx=0;he=0;mB=0;decoded=[];ok=True;sk=0
 split={"signature":0,"main_header":0,"file_crc":0,"file_header_size":0,
  "file_type":0,"file_header_flags":0,"file_data_size":0,"file_flags":0,
  "file_unpacked":0,"file_attributes":0,"file_compression":0,"file_host":
  0,"file_name_length":0,"file_name":0,"extra_block":0,"data_bits":0,
  "dictionary":0,"byte_padding":0,"end_header":0}
 kJ={"recovery":24,"encryption":32,"comment":16}
 extra_n=1 if extra_block else 0
 if extra_block:
  split["extra_block"]+=8*kJ[extra_block];counts["extra_member"]+=1
 first={};uD=len(chunks)if hN else 1;p2=7 if rar4 else 8
 nu=13 if rar4 else 8;split["signature"]+=8*p2*uD
 split["main_header"]+=8*nu*uD;split["end_header"]+=64*uD
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;p7=(data_bits+7)//8;data_bytes=dict_bytes+p7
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
  directory=pE=="directory";stored=0 if directory else data_bytes
  sS=0 if directory else data_bytes
  block,crc,hsize,vals,renders,widths=fj(member_name,stored,
   sS)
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
  fx+=data_bits;he+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  pL.append((ei,m,"rar4"if rar4 else"rar5",data_mode,m,8*len(block
   ),8*stored,byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mB+=charge
   elements.append((len(elements)+1,ei,"literal",sk+t+1,1,(x,index[
    x]),charge,mB))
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
  sk+=m
 total=sum(split.values())
 ju=0 if pE=="directory"else fx
 if container_mode=="data_only":
  total=ju
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_signature":
  total-=split["signature"];split["signature"]=0
 elif container_mode=="no_headers":
  oM=("main_header","file_crc","file_header_size","file_type",
   "file_header_flags","file_data_size","file_flags","file_unpacked",
   "file_attributes","file_compression","file_host","file_name_length",
   "file_name","extra_block","end_header")
  total-=sum(split[k]for k in oM)
  for k in oM:
   split[k]=0
 elif container_mode=="no_end":
  total-=split["end_header"];split["end_header"]=0
 header=total-ju
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);oU=len(chunks);total_bytes=total//8
 main_block,main_crc,nx=fk(solid)
 oS,tu,oT=gi()
 return{"total":total,"header":header,"preamble":header,"payload":
  ju,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  oU,"chunk_size":(mK or 4096)if(mK or
  hN)else 0,"window":51,"per_chunk":tuple(pL),"counts":
  counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*first["stored"],"packed_bytes":first["stored"],
  "metadata":{"bytes":total_bytes,"pack":oU,"unpack":extra_n,
  "files":oU+extra_n,"name_bytes":len(member_name)},"lit_bits":
  fx,"rep_bits":he,"exp_bits":split["extra_block"
  ],"uncomp_bits":split["dictionary"],"files":oU+extra_n,"extra_n"
  :extra_n,"archive_blocks":oU+extra_n,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":first["data_bytes"],"check_hex":tuple(
  oj(first["data_bytes"])),"data_bytes":first["data_bytes"],
  "data_padded_bytes":first["stored"],"total_bytes":total_bytes,
  "archive_block":2+oU+extra_n+(2*(uD-1)if hN else
  0),"trailer":8,"archive_pad_bytes":0,"subtotal_bytes":total_bytes,
  "dict_bytes":dict_bytes,"header_vals":first["vals"]+(first["hsize"],
  first["crc"],1 if solid else 0,main_crc,nx,tu,oT),
  "header_hex":first["renders"],"trailer_vals":(5,0,0,oT,tu),
  "trailer_hex":tuple(tuple(oj(x))for x in(5,0,0)),"magic":
  e3 if rar4 else fY,"namesize":len(member_name)
  ,"mode":32,"header_name_padded":first["block_bytes"],"trailer_padded":8
  ,"member_name":member_name,"end_magic":(5,0,0),"fields":first["widths"]
  ,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
fR=tuple(b"MSCF")
def qL(value):
 return int(value).to_bytes(2,"little")
def qM(value):
 return int(value).to_bytes(4,"little")
def q4(seq,hR=0,reserved_area=False,pN=False,
 set_id=0,o9=0,pE="primary",container_mode="primary",
 data_mode="wlit",mK=None,kO=None,block_size=32768):
 seq=list(seq);n=len(seq);distinct=il(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ow(v))if v else 0
 size=mK or kO
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pE=="short":
  member_name="x"
 elif pE=="long":
  member_name="a"*101
 elif pE=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 directory=pE=="directory";files=len(chunks)
 folders=files if kO else 1
 kH=12 if reserved_area else 24 if pN else 0
 extra_n=1 if reserved_area else 2 if pN else 0
 flags=0x0004 if reserved_area else 0x0003 if pN else 0
 coff_files=36+kH+8*folders;iO=16+len(member_name)+1
 data_start=coff_files+iO*files;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();pL=[];mq=[];fx=0
 he=0;mB=0;decoded=[];ok=True;sk=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;p7=(data_bits+7)//8;data_bytes=dict_bytes+p7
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
  mq.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"blocks":blocks,"byte_pad":byte_pad,"payload":payload}
   )
  fx+=data_bits;he+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  pL.append((ei,m,"cab",data_mode,m,8*iO,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mB+=charge
   elements.append((len(elements)+1,ei,"literal",sk+t+1,1,(x,index[
    x]),charge,mB))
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
  sk+=m
 total_blocks=sum(r["blocks"]for r in mq)
 jF=sum(r["stored"]for r in mq)
 total_bytes=data_start+jF+8*total_blocks;folder_starts=[]
 cursor=data_start
 if kO:
  for row in mq:
   folder_starts.append(cursor);cursor+=8*row["blocks"]+row["stored"]
 else:
  folder_starts=[data_start]
 dj=[r["blocks"]for r in mq]if kO else[
  total_blocks]
 split={"cfheader_signature":32,"cfheader_reserved1":32,
  "cfheader_cb_cabinet":32,"cfheader_reserved2":32,"cfheader_coff_files":
  32,"cfheader_reserved3":32,"cfheader_version_minor":8,
  "cfheader_version_major":8,"cfheader_c_folders":16,"cfheader_c_files":
  16,"cfheader_flags":16,"cfheader_set_id":16,"cfheader_i_cabinet":16,
  "reserved_area":8*12 if reserved_area else 0,"prev_next_strings":8*24
  if pN else 0,"cffolder_coff_cab_start":32*folders,
  "cffolder_c_cf_data":16*folders,"cffolder_type_compress":16*folders,
  "cffile_cb_file":32*files,"cffile_uoff_folder_start":32*files,
  "cffile_i_folder":16*files,"cffile_date":16*files,"cffile_time":16*
  files,"cffile_attribs":16*files,"cffile_name":8*len(member_name)*files,
  "cffile_nul":8*files,"extra_entry":0,"cfdata_headers":64*total_blocks,
  "data_bits":0 if directory else fx,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":he}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());ju=0 if directory else fx
 if container_mode=="data_only":
  total=ju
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
 header=total-ju
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=mq[0]
 kM=min(block_size,first["stored"])
 archive_blocks=1+folders+files+total_blocks
 header_vals=(0,total_bytes,0,coff_files,0,3,1,folders,files,flags,set_id
  ,o9,folder_starts[0],total_blocks,hR,first["stored"],
  0,0,0x0021,0,0x20)
 header_hex=(tuple(b"MSCF"),tuple(qM(total_bytes)),tuple(qM(
  coff_files)),tuple(qM(folder_starts[0])),tuple(qL(
  total_blocks)),tuple(qL(hR)),tuple(qM(first[
  "stored"])),tuple(member_name.encode()),(0,))
 fields=(("cfheader",36),("cffolder",8),("cffile_fixed",16),("name",len(
  member_name)),("nul",1),("cfdata_header",8))
 return{"total":total,"header":header,"preamble":header,"payload":
  ju,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":block_size,"per_chunk":tuple(pL)
  ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jF,"packed_bytes":jF,"metadata":{
  "bytes":total_bytes,"pack":folders,"unpack":total_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":fx,"rep_bits":
  he,"exp_bits":split["reserved_area"]+split[
  "prev_next_strings"],"uncomp_bits":split["dictionary"],"files":files,
  "extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(qM(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  jF,"total_bytes":total//8,"trailer":8,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0,kM,kM,first["blocks"]),
  "trailer_hex":(tuple(qM(0)),tuple(qL(kM)),tuple(
  qL(kM))),"magic":fR,"namesize":len(
  member_name),"mode":0x20,"header_name_padded":iO,
  "trailer_padded":8,"member_name":member_name,"end_magic":(hR
  ,flags,coff_files),"fields":fields,"decode_ok":ok,"covered":len(decoded
  ),"consumed":total if ok else 0,"trailing":0,"folders":folders,
  "folder_starts":tuple(folder_starts),"folder_blocks":tuple(
  dj),"data_start":data_start,"coff_files":coff_files,
  "total_blocks":total_blocks}
s3=(0x60,0xEA)
def qJ(value):
 return int(value).to_bytes(2,"little")
def qK(value):
 return int(value).to_bytes(4,"little")
def qI(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def qY(seq,method=0,oZ=None,extended=False,ft=0
 ,file_comment=0,pE="primary",container_mode="primary",data_mode=
 "wlit",mK=None):
 seq=list(seq);n=len(seq);distinct=il(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ow(v))if v else 0
 size=mK
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pE=="short":
  member_name="x"
 elif pE=="long":
  member_name="a"*101
 elif pE=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 iz="identifiers.arj";directory=pE=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);nw={"volume":0x04,"chapter":0x08}.get(oZ,0)
 file_flags=0x01 if oZ=="garble"else 0
 extra_n=((1 if extended else 0)+(1 if ft else 0)+(1 if
  file_comment else 0))
 main_block=(34+len(iz)+1+ft+1+4+2+(16 if extended
  else 0))
 file_block=(34+len(member_name)+1+file_comment+1+4+2);elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();pL=[];mq=[];fx=0
 he=0;mB=0;decoded=[];ok=True;sk=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;p7=(data_bits+7)//8;data_bytes=dict_bytes+p7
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
  mq.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  fx+=data_bits;he+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  pL.append((ei,m,"arj",data_mode,m,8*file_block,8*stored,byte_pad
   if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mB+=charge
   elements.append((len(elements)+1,ei,"literal",sk+t+1,1,(x,index[
    x]),charge,mB))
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
  sk+=m
 jF=sum(r["stored"]for r in mq)
 total_bytes=main_block+files*file_block+jF+4
 split={"main_header_id":16,"main_basic_size":16,"main_first_size":8,
  "main_archiver_version":8,"main_min_version":8,"main_host_os":8,
  "main_arj_flags":8,"main_security_version":8,"main_file_type":8,
  "main_reserved":8,"main_time_created":32,"main_time_modified":32,
  "main_archive_size":32,"main_security_offset":32,"main_filespec_pos":16
  ,"main_security_length":16,"main_encryption_version":8,
  "main_last_chapter":8,"main_name":8*len(iz),"main_name_nul":8
  ,"main_comment":8*ft,"main_comment_nul":8,"main_crc":32,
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
  directory else fx,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":he,
  "end_marker_id":16,"end_marker_size":16}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());ju=0 if directory else fx
 if container_mode=="data_only":
  total=ju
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
 header=total-ju
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=mq[0];archive_blocks=files+2
 nt=(qJ(0xEA60)+qJ(30)+bytes([30,11,1,2,nw,0,
  2,0])+qK(0)+qK(0)+qK(total_bytes)+qK(0)+
  qJ(0)+qJ(0)+bytes([0,0]))
 assert len(nt)==34
 main_crc=qI(nt+iz.encode()+b"\x00"+b"c"*
  ft+b"\x00")
 mR=(qJ(0xEA60)+qJ(30)+bytes([30,11,1,2,file_flags,
  method,1 if directory else 0,0])+qK(0)+qK(first["stored"])+
  qK(first["stored"])+qK(qI(first["payload"]))+qJ
  (0)+qJ(0x20)+qJ(0))
 assert len(mR)==34
 file_crc=qI(mR+member_name.encode()+b"\x00"+b"c"*
  file_comment+b"\x00")
 header_vals=(0xEA60,30,30,11,1,2,nw,0,2,0,0,0,total_bytes,0,0,0,
  0,0,main_crc,16 if extended else 0,0xEA60,30,30,11,1,2,file_flags,
  method,1 if directory else 0,0,0,first["stored"],first["stored"],
  qI(first["payload"]),0,0x20,0,file_crc,0)
 header_hex=(tuple(nt),tuple(iz.encode()),(0,),tuple(
  qK(main_crc)),tuple(mR),tuple(member_name.encode()),(0,),
  tuple(qK(file_crc)),tuple(qJ(0xEA60)+qJ(0)))
 fields=(("main_header",main_block),("file_header",file_block),(
  "end_marker",4))
 return{"total":total,"header":header,"preamble":header,"payload":
  ju,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":114,"per_chunk":tuple(pL),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jF,"packed_bytes":jF,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":fx,"rep_bits":
  he,"exp_bits":split["main_comment"]+split["file_comment"]+
  split["main_extended_data"],"uncomp_bits":split["dictionary"],"files":
  files,"extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(qK(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  jF,"total_bytes":total//8,"trailer":4,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0xEA60,0,method,nw,file_flags),"trailer_hex":(
  tuple(qJ(0xEA60)),tuple(qJ(0)),tuple(qK(main_crc))),
  "magic":s3,"namesize":len(member_name),"mode":0x20,
  "header_name_padded":file_block,"trailer_padded":4,"member_name":
  member_name,"end_magic":(method,nw,file_flags),"fields":fields,
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0,"main_block":main_block,"file_block":file_block,"main_crc"
  :main_crc,"file_crc":file_crc}
jR="-lh0-"
def qQ(value):
 return int(value).to_bytes(2,"little")
def qR(value):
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
def g0(mode):
 if mode=="extended16":
  return bytes(16)
 if mode=="directory":
  return b"\x02identifiers/\x00"
 if mode=="comment16":
  return b"\x3f"+b"c"*16+b"\x00"
 return b""
def rL(seq,method="-lh0-",level=1,hl=None,pE=
 "primary",container_mode="primary",data_mode="wlit",mK=None):
 seq=list(seq);n=len(seq);distinct=il(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ow(v))if v else 0
 size=mK
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pE=="short":
  member_name="x"
 elif pE=="long":
  member_name="a"*101
 elif pE=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 directory=pE=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extended_data=g0(hl)
 extra_n=1 if hl else 0
 if level==0:
  header_block=22+len(member_name)
 elif level==2:
  header_block=28+len(member_name)
 else:
  header_block=27+len(member_name)
 header_block+=len(extended_data)
 ea=(20+len(member_name)if level==0 else 25+len(
  member_name))
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pL=[]
 mq=[];fx=0;he=0;mB=0;decoded=[];ok=True
 sk=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;p7=(data_bits+7)//8;data_bytes=dict_bytes+p7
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
  mq.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  fx+=data_bits;he+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  pL.append((ei,m,"lha",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mB+=charge
   elements.append((len(elements)+1,ei,"literal",sk+t+1,1,(x,index[
    x]),charge,mB))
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
  sk+=m
 jF=sum(r["stored"]for r in mq)
 total_bytes=files*header_block+jF+1;tC=0 if level==0 else 1
 split={"header_size":(16 if level==2 else 8)*files,"header_checksum":8*
  files,"method_id":40*files,"compressed_size":32*files,"original_size":
  32*files,"timestamp":32*files,"file_attribute":8*files,"level":8*files,
  "filename_length":8*files,"filename":8*len(member_name)*files,"crc16":
  16*tC*files,"os_id":8*tC*files,"extended_size":16*tC*
  files,"extended_data":8*len(extended_data)*files,"extra_entry":0,
  "data_bits":0 if directory else fx,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":he,"end_marker":8}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());ju=0 if directory else fx
 if container_mode=="data_only":
  total=ju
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
 header=total-ju
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=mq[0];archive_blocks=files+1
 crc16=l3(first["payload"])
 body=(method.encode()+qR(first["stored"])+qR(first["stored"]
  )+qR(0)+bytes([0x20,level,len(member_name)])+member_name.encode()
  )
 if level:
  body+=(qQ(crc16)+b"U"+qQ(len(extended_data)))
 assert len(body)==ea;checksum=sum(body)%256
 nS=(qQ(ea)if level==2 else bytes([
  ea]))
 header_bytes=(nS+bytes([checksum])+body+extended_data)
 assert len(header_bytes)==header_block
 header_vals=(ea,checksum,method,first["stored"],first[
  "stored"],0,0x20,level,len(member_name),crc16 if level else 0,0x55 if
  level else 0,len(extended_data)if level else 0,total_bytes,files,
  header_block,1)
 header_hex=(tuple(nS),(checksum,),tuple(method.encode()),tuple(
  qR(first["stored"])),tuple(member_name.encode()),tuple(qQ(
  crc16)),(0x55,)if level else(),tuple(qQ(len(extended_data))),(0,)
  )
 fields=(("header",header_block),("end_marker",1))
 return{"total":total,"header":header,"preamble":header,"payload":
  ju,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":39,"per_chunk":tuple(pL),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jF,"packed_bytes":jF,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":fx,"rep_bits":
  he,"exp_bits":split["extended_data"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(method.encode()),"data_bytes":first["data_bytes"],
  "data_padded_bytes":jF,"total_bytes":total//8,"trailer":1,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,level,len(
  extended_data),files),"trailer_hex":((0,),tuple(method.encode()),tuple(
  qQ(crc16))),"magic":tuple(method.encode()),"namesize":len(
  member_name),"mode":0x20,"header_name_padded":header_block,
  "trailer_padded":1,"member_name":member_name,"end_magic":(method,level,
  len(extended_data)),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "header_checksum":checksum,"crc16":crc16,"header_bytes":header_bytes}
jN=2
jM=0x1A
def qG(value):
 return int(value).to_bytes(2,"little")
def qH(value):
 return int(value).to_bytes(4,"little")
def lS(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def qX(seq,method=2,pE="primary",container_mode="primary",
 data_mode="wlit",mK=None):
 seq=list(seq);n=len(seq);distinct=il(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ow(v))if v else 0
 size=mK
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pE=="short":
  member_name="x"
 elif pE=="long13":
  member_name="a"*13
 elif pE=="truncated":
  member_name=("a"*101)[:13]
 elif pE=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 mQ=member_name[:13];t0=13-len(mQ)
 directory=pE=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=29;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();pL=[];mq=[];fx=0
 he=0;mB=0;decoded=[];ok=True;sk=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;p7=(data_bits+7)//8;data_bytes=dict_bytes+p7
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
  mq.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  fx+=data_bits;he+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  pL.append((ei,m,"arc",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mB+=charge
   elements.append((len(elements)+1,ei,"literal",sk+t+1,1,(x,index[
    x]),charge,mB))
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
  sk+=m
 jF=sum(r["stored"]for r in mq)
 total_bytes=files*header_block+jF+2
 split={"marker":8*files,"method":8*files,"filename":8*len(mQ)*
  files,"nul_padding":8*t0*files,"compressed_size":32*files,
  "dos_date":16*files,"dos_time":16*files,"crc16":16*files,
  "original_size":32*files,"extra_entry":0,"data_bits":0 if directory
  else fx,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":he,
  "end_marker":16}
 total=sum(split.values());ju=0 if directory else fx
 if container_mode=="data_only":
  total=ju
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
 header=total-ju
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=mq[0];archive_blocks=files+1
 crc16=lS(first["payload"]);field=mQ.encode()+bytes(t0)
 assert len(field)==13
 header_bytes=(bytes([0x1A,method])+field+qH(first["stored"])+
  qG(0x0021)+qG(0)+qG(crc16)+qH(first["stored"]))
 assert len(header_bytes)==header_block;checksum=crc16
 header_vals=(0x1A,method,mQ,first["stored"],0x0021,0,crc16,first
  ["stored"],total_bytes,files,header_block,2,len(mQ),t0,13,
  method)
 header_hex=((0x1A,),(method,),tuple(field),tuple(qH(first["stored"
  ])),tuple(qG(0x0021)),tuple(qG(crc16)),tuple(qH(first
  ["stored"])),(0x1A,0),(13,))
 fields=(("header",header_block),("end_marker",2))
 return{"total":total,"header":header,"preamble":header,"payload":
  ju,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":31,"per_chunk":tuple(pL),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jF,"packed_bytes":jF,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":fx,"rep_bits":
  he,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":jF,"total_bytes":total//8,"trailer":2,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0x1A,0,method,t0,files),
  "trailer_hex":((0x1A,0),tuple(field),tuple(qG(crc16))),"magic":(
  0x1A,method),"namesize":len(mQ),"mode":method,
  "header_name_padded":header_block,"trailer_padded":2,"member_name":
  member_name,"end_magic":(method,len(mQ),t0),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc16":
  crc16,"header_bytes":header_bytes}
jT=0
qD=0xFDC4A7DC
def qU(value):
 return int(value).to_bytes(2,"little")
def qV(value):
 return int(value).to_bytes(4,"little")
def mb(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def mc(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def s0(seq,method=0,pE="primary",container_mode="primary",
 data_mode="wlit",mK=None,ft=0,hj=0,
 uC=0,deleted=0):
 seq=list(seq);n=len(seq);distinct=il(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ow(v))if v else 0
 size=mK
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pE=="short":
  member_name="x"
 elif pE=="long13":
  member_name="a"*13
 elif pE=="truncated":
  member_name=("a"*101)[:13]
 else:
  member_name="identifiers"
 mQ=member_name[:13];t0=13-len(mQ);directory=False;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks)
 extra_n=((1 if ft else 0)+(1 if hj else 0)+(1 if
  uC else 0))
 header_block=56;archive_block_bytes=34;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();pL=[];mq=[];fx=0
 he=0;mB=0;decoded=[];ok=True;sk=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;p7=(data_bits+7)//8;data_bytes=dict_bytes+p7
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
  mq.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  fx+=data_bits;he+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  pL.append((ei,m,"zoo",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mB+=charge
   elements.append((len(elements)+1,ei,"literal",sk+t+1,1,(x,index[
    x]),charge,mB))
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
  sk+=m
 jF=sum(r["stored"]for r in mq)
 kH=ft+files*(hj+uC)
 total_bytes=archive_block_bytes+ft+files*header_block+kH\
  -ft+jF
 split={"archive_tag":32,"first_offset":32,"zero":32,"major_version":8,
  "minor_version":8,"archive_comment_offset":32,"archive_comment_length":
  16,"reserved":96,"archive_padding":16,"entry_tag":32*files,
  "next_offset":32*files,"entry_offset":32*files,"dos_date":16*files,
  "dos_time":16*files,"crc16":16*files,"original_size":32*files,
  "compressed_size":32*files,"entry_major":8*files,"entry_minor":8*files,
  "deleted":8*files,"structure":8*files,"entry_comment_offset":32*files,
  "entry_comment_length":16*files,"filename":8*len(mQ)*files,
  "nul_padding":8*t0*files,"variable_dir_length":8*files,"timezone":
  8*files,"crc32":32*files,"entry_padding":8*files,"extra_entry":8*
  kH,"data_bits":0 if directory else fx,
  "dictionary":8*dict_bytes if data_mode=="dictionary"and not directory
  else 0,"byte_padding":he}
 total=sum(split.values());ju=0 if directory else fx
 iy=tuple(k for k in split if k in("archive_tag","first_offset"
  ,"zero","major_version","minor_version","archive_comment_offset",
  "archive_comment_length","reserved","archive_padding"))
 mJ=tuple(k for k in split if k not in iy and k not in(
  "extra_entry","data_bits","dictionary","byte_padding"))
 if container_mode=="data_only":
  total=ju
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in iy)
  for k in iy:
   split[k]=0
 elif container_mode=="no_entry_header":
  total-=sum(split[k]for k in mJ)
  for k in mJ:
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
 header=total-ju
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=mq[0];archive_blocks=files+1
 crc16=mb(first["payload"]);field=mQ.encode()+bytes(t0)
 assert len(field)==13;first_offset=archive_block_bytes+ft;offsets=[]
 pos=first_offset
 for r in mq:
  offsets.append(pos);pos+=header_block+uC+hj+r["stored"]
 assert pos==total_bytes,(pos,total_bytes);crc16=mb(first["payload"])
 crc32=mc(first["payload"])
 df=archive_block_bytes if ft else 0
 d5=(offsets[0]+header_block+uC if hj else
  0)
 next_offset=offsets[1]if files>1 else 0
 hd=(qV(qD)+qV(first_offset)+qV(0)+
  bytes([2,10])+qV(df)+qU(ft)+
  bytes(12)+bytes(2))
 assert len(hd)==34
 kD=(qV(qD)+qV(next_offset)+qV(offsets[0
  ])+qU(0x0021)+qU(0)+qU(crc16)+qV(first["stored"
  ])+qV(first["stored"])+bytes([2,10,deleted,0])+qV(
  d5)+qU(hj)+field+bytes([uC,0])+
  qV(crc32)+bytes(1))
 assert len(kD)==header_block;header_bytes=hd+kD
 checksum=crc16
 header_vals=(qD,first_offset,0,2,10,df,
  ft,12,qD,next_offset,offsets[0],0x0021,0,crc16,first
  ["stored"],first["stored"],2,10,deleted,0,d5,
  hj,mQ,uC,0,crc32,total_bytes,files,
  archive_block_bytes,header_block,len(mQ),t0,13,method)
 header_hex=(tuple(qV(qD)),tuple(qV(first_offset)),
  tuple(qV(0)),(2,),(10,),tuple(qV(df)),
  tuple(qU(ft)),tuple(bytes(12)),tuple(bytes(2)),tuple
  (qV(qD)),tuple(qV(next_offset)),tuple(qV(
  offsets[0])),tuple(qU(0x0021)),tuple(qU(0)),tuple(qU(
  crc16)),tuple(qV(first["stored"])),tuple(qV(first["stored"]
  )),(2,),(10,),(deleted,),(0,),tuple(qV(d5)),tuple(
  qU(hj)),tuple(field),(uC,),(0,),tuple(qV(
  crc32)),tuple(bytes(1)))
 fields=(("archive_header",archive_block_bytes),("entry_header",
  header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  ju,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":90,"per_chunk":tuple(pL),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jF,"packed_bytes":jF,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":fx,"rep_bits":
  he,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":jF,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,deleted,t0,files)
  ,"trailer_hex":((0,),tuple(field),tuple(qU(crc16))),"magic":(
  qD,),"namesize":len(mQ),"mode":method,
  "header_name_padded":header_block,"trailer_padded":0,"member_name":
  member_name,"end_magic":(method,len(mQ),t0),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc32":
  crc32,"archive_block_bytes":archive_block_bytes,"first_offset":
  first_offset,"offsets":tuple(offsets),"crc16":crc16,"header_bytes":
  header_bytes}
lM=b"PACK"
def qS(value):
 return int(value).to_bytes(4,"little")
def si(seq,pE="primary",container_mode="primary",data_mode=
 "wlit",mK=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=il(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ow(v))if v else 0
 size=mK
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pE=="short":
  member_name="x"
 elif pE=="long56":
  member_name="a"*56
 elif pE=="truncated":
  member_name=("a"*101)[:56]
 else:
  member_name="identifiers"
 mQ=member_name[:56];t0=56-len(mQ);dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=64;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pL=[]
 mq=[];fx=0;he=0;mB=0;decoded=[];ok=True
 sk=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;p7=(data_bits+7)//8;data_bytes=dict_bytes+p7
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
  mq.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  fx+=data_bits;he+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  pL.append((ei,m,"pak",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mB+=charge
   elements.append((len(elements)+1,ei,"literal",sk+t+1,1,(x,index[
    x]),charge,mB))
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
  sk+=m
 jF=sum(r["stored"]for r in mq);kH=0
 total_bytes=archive_block_bytes+jF+files*header_block
 split={"magic":32,"directory_offset":32,"directory_length":32,"filename"
  :8*len(mQ)*files,"nul_padding":8*t0*files,"file_offset":32
  *files,"file_length":32*files,"extra_entry":0,"data_bits":
  fx,"dictionary":8*dict_bytes if data_mode=="dictionary"
  else 0,"byte_padding":he}
 total=sum(split.values());ju=fx
 iy=("magic","directory_offset","directory_length")
 mJ=("filename","nul_padding","file_offset","file_length")
 if container_mode=="data_only":
  total=ju
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in iy)
  for k in iy:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in mJ)
  for k in mJ:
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
 header=total-ju
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=mq[0];archive_blocks=files+1
 field=mQ.encode()+bytes(t0);assert len(field)==56
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in mq:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in mq:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 hd=(lM+qS(dir_offset)+qS(dir_length))
 assert len(hd)==12
 kD=(field+qS(offsets[0])+qS(first["stored"]))
 assert len(kD)==header_block;header_bytes=hd+kD
 header_vals=("PACK",dir_offset,dir_length,mQ,offsets[0],first[
  "stored"],total_bytes,files,archive_block_bytes,header_block,len(
  mQ),t0,56,0,layout,data_mode)
 header_hex=(tuple(lM),tuple(qS(dir_offset)),tuple(qS
  (dir_length)),tuple(field),tuple(qS(offsets[0])),tuple(qS(
  first["stored"])))
 fields=(("archive_header",archive_block_bytes),("directory",header_block
  ))
 return{"total":total,"header":header,"preamble":header,"payload":
  ju,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":76,"per_chunk":tuple(pL),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jF,"packed_bytes":jF,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":fx,"rep_bits":
  he,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":jF,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,t0,files),
  "trailer_hex":((0,),tuple(field)),"magic":("PACK",),"namesize":len(
  mQ),"mode":0,"header_name_padded":header_block,"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(mQ),t0),
  "fields":fields,"decode_ok":ok,"covered":len(decoded),"consumed":total
  if ok else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"crc32":0,"archive_block_bytes":
  archive_block_bytes,"dir_offset":dir_offset,"dir_length":dir_length,
  "offsets":tuple(offsets),"header_bytes":header_bytes}
lO=b"PWAD"
def qT(value):
 return int(value).to_bytes(4,"little")
def sU(seq,pE="primary",ns="primary",container_mode=
 "primary",data_mode="wlit",mK=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=il(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ow(v))if v else 0
 size=mK
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pE=="short":
  member_name="X"
 elif pE=="lower":
  member_name="identifi"
 elif pE=="truncated":
  member_name="identifiers".upper()[:8]
 else:
  member_name="IDENTIFI"
 mQ=member_name[:8];t0=8-len(mQ)
 magic=b"IWAD"if ns=="iwad"else lO;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pL=[]
 mq=[];fx=0;he=0;mB=0;decoded=[];ok=True
 sk=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;p7=(data_bits+7)//8;data_bytes=dict_bytes+p7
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
  mq.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  fx+=data_bits;he+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  pL.append((ei,m,"wad",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mB+=charge
   elements.append((len(elements)+1,ei,"literal",sk+t+1,1,(x,index[
    x]),charge,mB))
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
  sk+=m
 jF=sum(r["stored"]for r in mq);kH=0
 total_bytes=archive_block_bytes+jF+files*header_block
 split={"magic":32,"numlumps":32,"infotableofs":32,"filepos":32*files,
  "size":32*files,"name_field":8*len(mQ)*files,"nul_padding":8*
  t0*files,"extra_entry":0,"data_bits":fx,"dictionary":
  8*dict_bytes if data_mode=="dictionary"else 0,"byte_padding":
  he}
 total=sum(split.values());ju=fx
 iy=("magic","numlumps","infotableofs")
 mJ=("filepos","size","name_field","nul_padding")
 if container_mode=="data_only":
  total=ju
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in iy)
  for k in iy:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in mJ)
  for k in mJ:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_filepos_size":
  drop=("filepos","size");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-ju
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=mq[0];archive_blocks=files+1
 field=mQ.encode()+bytes(t0);assert len(field)==8
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in mq:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in mq:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 hd=(magic+qT(files)+qT(dir_offset))
 assert len(hd)==12
 kD=(qT(offsets[0])+qT(first["stored"])+field)
 assert len(kD)==header_block;header_bytes=hd+kD
 header_vals=(magic.decode(),files,dir_offset,mQ,offsets[0],first
  ["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  mQ),t0,8,0,layout,data_mode)
 header_hex=(tuple(magic),tuple(qT(files)),tuple(qT(
  dir_offset)),tuple(qT(offsets[0])),tuple(qT(first["stored"]
  )),tuple(field))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  ju,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":28,"per_chunk":tuple(pL),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jF,"packed_bytes":jF,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":fx,"rep_bits":
  he,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":jF,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,t0,files),
  "trailer_hex":((0,),tuple(field)),"magic":(magic.decode(),),"namesize":
  len(mQ),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  mQ),t0),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
fT=b"KenSilverman"
def qN(value):
 return int(value).to_bytes(4,"little")
def ry(seq,pE="primary",sH="primary",container_mode=
 "primary",data_mode="wlit",mK=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=il(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ow(v))if v else 0
 size=mK
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pE=="short":
  member_name="X.DAT"
 elif pE=="lower":
  member_name="identifi.dat"
 elif pE=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFI.DAT"
 mQ=member_name[:12];t0=12-len(mQ)
 signature=b"kensilverman"if sH=="lower_sig"else fT;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=16;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pL=[]
 mq=[];fx=0;he=0;mB=0;decoded=[];ok=True
 sk=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;p7=(data_bits+7)//8;data_bytes=dict_bytes+p7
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
  mq.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  fx+=data_bits;he+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  pL.append((ei,m,"grp",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mB+=charge
   elements.append((len(elements)+1,ei,"literal",sk+t+1,1,(x,index[
    x]),charge,mB))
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
  sk+=m
 jF=sum(r["stored"]for r in mq);kH=0
 total_bytes=archive_block_bytes+jF+files*header_block
 split={"signature":96,"numfiles":32,"name_field":8*len(mQ)*files
  ,"nul_padding":8*t0*files,"size":32*files,"extra_entry":0,
  "data_bits":fx,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":he}
 total=sum(split.values());ju=fx
 iy=("signature","numfiles");mJ=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=ju
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in iy)
  for k in iy:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in mJ)
  for k in mJ:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-ju
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=mq[0];archive_blocks=files+1
 field=mQ.encode()+bytes(t0);assert len(field)==12
 if layout=="dir_after":
  offsets=[];pos=16
  for r in mq:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=16;offsets=[];pos=16+files*header_block
  for r in mq:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 hd=(signature+qN(files));assert len(hd)==16
 kD=(field+qN(first["stored"]));assert len(kD)==header_block
 header_bytes=hd+kD
 header_vals=(signature.decode(),files,dir_offset,mQ,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  mQ),t0,12,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(qN(files)),tuple(qN(
  dir_offset)),tuple(field),tuple(qN(first["stored"])),tuple(
  qN(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  ju,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":32,"per_chunk":tuple(pL),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jF,"packed_bytes":jF,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":fx,"rep_bits":
  he,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":jF,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,t0,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(mQ),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  mQ),t0),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
fV=b"DHF"
def qO(value):
 return int(value).to_bytes(4,"little")
def rB(seq,pE="primary",sH="primary",container_mode=
 "primary",data_mode="wlit",mK=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=il(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ow(v))if v else 0
 size=mK
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if pE=="short":
  member_name="X.DAT"
 elif pE=="lower":
  member_name="identifiers.d"
 elif pE=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFIERS.D"
 mQ=member_name[:13];t0=13-len(mQ)
 signature=b"dhf"if sH=="lower_sig"else fV;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=17;archive_block_bytes=7;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();pL=[]
 mq=[];fx=0;he=0;mB=0;decoded=[];ok=True
 sk=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;p7=(data_bits+7)//8;data_bytes=dict_bytes+p7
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
  mq.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  fx+=data_bits;he+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  pL.append((ei,m,"hog",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;mB+=charge
   elements.append((len(elements)+1,ei,"literal",sk+t+1,1,(x,index[
    x]),charge,mB))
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
  sk+=m
 jF=sum(r["stored"]for r in mq);kH=0
 total_bytes=archive_block_bytes+jF+files*header_block
 split={"signature":24,"numfiles":32,"name_field":8*len(mQ)*files
  ,"nul_padding":8*t0*files,"size":32*files,"extra_entry":0,
  "data_bits":fx,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":he}
 total=sum(split.values());ju=fx
 iy=("signature","numfiles");mJ=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=ju
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in iy)
  for k in iy:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in mJ)
  for k in mJ:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-ju
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=mq[0];archive_blocks=files+1
 field=mQ.encode()+bytes(t0);assert len(field)==13
 if layout=="dir_after":
  offsets=[];pos=7
  for r in mq:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=7;offsets=[];pos=7+files*header_block
  for r in mq:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 hd=(signature+qO(files));assert len(hd)==7
 kD=(field+qO(first["stored"]));assert len(kD)==header_block
 header_bytes=hd+kD
 header_vals=(signature.decode(),files,dir_offset,mQ,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  mQ),t0,13,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(qO(files)),tuple(qO(
  dir_offset)),tuple(field),tuple(qO(first["stored"])),tuple(
  qO(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  ju,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":24,"per_chunk":tuple(pL),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*jF,"packed_bytes":jF,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":fx,"rep_bits":
  he,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":jF,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,t0,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(mQ),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  mQ),t0),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
jQ=b"(This file must be converted with BinHex 4.0)"
gR=("!\"#$%&'()*+,-012345689@ABCDEFGHIJKLMN"
 "PQRSTUVXYZ[`abcdefhijklmpqr")
assert len(gR)==64
assert len(jQ)==45
def lX(data):
 crc=0
 for byte in data:
  crc^=byte<<8
  for _ in range(8):
   crc=((crc<<1)^0x1021)&0xFFFF if crc&0x8000 else(crc<<1)&0xFFFF
 return crc
def fb(data):
 out=bytearray();escaped=0
 for byte in data:
  out.append(byte)
  if byte==0x90:
   out.append(0);escaped+=1
 return bytes(out),escaped
def ia(data):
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
def lY(data,sC):
 out=bytearray();i=0
 while i<len(data):
  byte=data[i]
  if byte==0x90:
   if i+1>=len(data):
    return None
   nxt=data[i+1]
   if nxt==0:
    out.append(0x90);i+=2
   elif sC and out:
    out.extend([out[-1]]*nxt);i+=2
   else:
    return None
  else:
   out.append(byte);i+=1
 return bytes(out)
def rC(seq,j9="primary",line_mode="lf",wrap=64,pE=
 "primary",qd="primary",hJ="empty",sB="escape",
 container_mode="primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=il(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ow(v))if v else 0
 if pE=="short":
  member_name="X.DAT"
 elif pE=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 qc="BINA"if qd=="bina_muse"else"TEXT"
 tj="MUSE"if qd=="bina_muse"else"????";dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  p7=(data_bits+7)//8;data_bytes=dict_bytes+p7
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(p7*8-data_bits)).to_bytes(p7,"big")if p7 else b""
  else:
   sym=bytes(p7)
  payload=dictionary+sym;byte_pad=p7*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 su=payload if hJ=="copy"else b"";name_bytes=member_name.encode()
 m7=(bytes([len(name_bytes)])+name_bytes+bytes([0])+qc.
  encode()+tj.encode()+(0).to_bytes(2,"big")+data_bytes.to_bytes(4,
  "big")+len(su).to_bytes(4,"big"))
 m3=lX(m7);rh=lX(payload)
 jy=lX(su);header=m7+m3.to_bytes(2,"big")
 assert len(header)==22+len(name_bytes)
 if container_mode=="no_header":
  binary=(payload+rh.to_bytes(2,"big")+su+jy.
   to_bytes(2,"big"))
 elif container_mode=="no_crcs":
  binary=m7+payload+su
 else:
  binary=(header+payload+rh.to_bytes(2,"big")+su+jy
   .to_bytes(2,"big"))
 iJ=len(binary)
 if sB=="run":
  rle,escaped=ia(binary)
 else:
  rle,escaped=fb(binary)
 pW=len(rle);encoded_chars=(8*pW+5)//6
 sh=encoded_chars*6-8*pW
 acc=int.from_bytes(rle,"big")<<sh if pW else 0;chars=[]
 for pos in range(encoded_chars):
  shift=6*(encoded_chars-1-pos);chars.append(gR[(acc>>shift)&63])
 tt="".join(chars).encode();assert len(tt)==encoded_chars
 width=wrap if wrap else max(1,encoded_chars)
 lines=[tt[i:i+width]for i in range(0,encoded_chars,width)]or[b""]
 ng=len(lines)if encoded_chars else 0
 if not encoded_chars:
  lines=[]
 eol=b"\r\n"if line_mode=="crlf"else b"\n";banner=jQ
 if j9 in("no_banner","banner_excluded"):
  ka=b"";j8=0;gp=0
 elif j9=="banner_no_lf":
  ka=banner;j8=8*len(banner);gp=0
 else:
  ka=banner+eol;j8=8*len(banner);gp=8*len(eol)
 if j9=="colons_lfs_excluded":
  text=banner+tt
  split={"banner":j8,"banner_lf":0,"opening_colon":0,
   "encoded_chars":8*encoded_chars,"line_lfs":0,"closing_colon":0,
   "final_lf":0}
 else:
  body=eol.join(lines)
  if lines:
   body+=eol
  text=(ka+b":"+body+b":"+eol)
  split={"banner":j8,"banner_lf":gp,"opening_colon":
   8,"encoded_chars":8*encoded_chars,"line_lfs":8*len(eol)*ng,
   "closing_colon":8,"final_lf":8*len(eol)}
 total=sum(split.values());assert total==8*len(text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split};split["encoded_chars"]=0
 ju=data_bits;kV=total-ju;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if j9 not in("no_banner","banner_excluded",
   "colons_lfs_excluded"):
   if j9=="banner_no_lf":
    assert raw.startswith(banner);raw=raw[len(banner):]
   else:
    assert raw.startswith(banner+eol);raw=raw[len(banner)+len(eol):]
  elif j9=="colons_lfs_excluded":
   assert raw.startswith(banner);raw=raw[len(banner):]
  if j9!="colons_lfs_excluded":
   assert raw.startswith(b":");assert raw.endswith(b":"+eol);raw=raw[1:-1-len(eol)]
   raw=raw.replace(eol,b"")
  if raw!=tt:
   ok=False
  rev={c:i for i,c in enumerate(gR)};value=0
  for byte in raw:
   value=(value<<6)|rev[chr(byte)]
  if sh and value&((1<<sh)-1):
   ok=False
  sA=(value>>sh).to_bytes(pW,"big")if pW else b""
  if sA!=rle:
   ok=False
  kl=lY(sA,sB=="run")
  if kl!=binary:
   ok=False
  if container_mode=="no_header":
   fork=kl[:data_bytes]if kl else b""
   rest=kl[data_bytes:]if kl else b""
   if len(rest)!=4+len(su):
    ok=False
   elif int.from_bytes(rest[:2],"big")!=rh:
    ok=False
   elif rest[2:2+len(su)]!=su:
    ok=False
   elif int.from_bytes(rest[2+len(su):],"big")!=jy:
    ok=False
  elif container_mode=="no_crcs":
   fork=kl[len(m7):len(m7)+data_bytes]if kl else b""
   if kl[:len(m7)]!=m7:
    ok=False
  else:
   if kl[:len(header)]!=header:
    ok=False
   fork=kl[len(header):len(header)+data_bytes]if kl else b""
   tail=kl[len(header)+data_bytes:]if kl else b""
   if len(tail)!=4+len(su):
    ok=False
   elif int.from_bytes(tail[:2],"big")!=rh:
    ok=False
   elif tail[2:2+len(su)]!=su:
    ok=False
   elif int.from_bytes(tail[2+len(su):],"big")!=jy:
    ok=False
   if lX(m7)!=m3:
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
    packed=int.from_bytes(sym,"big");gJ=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gJ-wlit*(t+1)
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
 elements=[];element_bases=[];mB=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mB+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mB))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kV/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kV\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pL=((0,n,"hqx",data_mode,n,8*len(header),8*data_bytes,byte_pad,
  data_bytes),)
 header_vals=(jQ.decode(),member_name,0,qc,tj,0,
  data_bytes,len(su),m3,rh,jy,iJ,
  pW,escaped,encoded_chars,ng,sh,len(text),wrap,
  data_mode,len(header),byte_pad)
 header_hex=(tuple(name_bytes),tuple(qc.encode()),tuple(tj.
  encode()),tuple(m3.to_bytes(2,"big")),tuple(rh.to_bytes(2
  ,"big")),tuple(jy.to_bytes(2,"big")))
 fields=(("banner",45),("header",len(header)),("data_fork",data_bytes),(
  "resource_fork",len(su)),("encoded_chars",encoded_chars),("lines"
  ,ng))
 return{"total":total,"header":kV,"preamble":kV,
  "payload":ju,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":0,"window":wrap,"per_chunk":pL,
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*pW,"packed_bytes":pW,"metadata":{"bytes":
  len(text),"pack":1,"unpack":2,"files":1,"name_bytes":len(member_name)},
  "lit_bits":data_bits,"rep_bits":byte_pad,"exp_bits":8*escaped,
  "uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,"archive_blocks":2,
  "fixed":kV,"covering_counts":Counter(seq),"covered_counts":
  Counter(),"distinct":distinct,"check":iJ,"check_hex":tuple(
  name_bytes),"data_bytes":data_bytes,"data_padded_bytes":data_bytes,
  "total_bytes":total//8 if container_mode!="data_only"else data_bytes,
  "trailer":0,"subtotal_bytes":iJ,"archive_pad_bytes":sh,
  "archive_block":2,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(m3,rh,
  jy,escaped),"trailer_hex":(tuple(m3.to_bytes(2,"big")
  ),tuple(name_bytes)),"magic":(jQ.decode(),),"namesize":len(
  member_name),"mode":0,"header_name_padded":len(header),"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(member_name),0),
  "fields":fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,
  "consumed":total if ok else 0,"trailing":0,"header_block":len(header),
  "main_block":len(header),"file_block":len(header),"crc32":0,
  "archive_block_bytes":41,"dir_offset":len(header),"dir_length":
  ng,"offsets":(len(header),),"header_bytes":header,"hqx_text":
  text,"hqx_binary":binary,"hqx_rle":rle,"hqx_encoded":tt}
def dW(data,qo):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];spaces=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    spaces+=1;out.append(96 if qo=="backtick"else 32)
   else:
    out.append(32+group)
 return bytes(out),pad,spaces
def dV(chars,qo):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if byte==32 or byte==96:
    group=0;want=96 if qo=="backtick"else 32
    if byte!=want:
     return None
   else:
    group=byte-32
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def sT(seq,pM="644",pE="primary",line_mode="lf",
 qo="space",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=il(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ow(v))if v else 0
 if pE=="short":
  member_name="X.DAT"
 elif pE=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=pM;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  p7=(data_bits+7)//8;data_bytes=dict_bytes+p7
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(p7*8-data_bits)).to_bytes(p7,"big")if p7 else b""
  else:
   sym=bytes(p7)
  payload=dictionary+sym;byte_pad=p7*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
 kX=f"begin {perm} {member_name}";kW=kX.encode()+eol
 qn=b"`"if qo=="backtick"else b" ";zero_line=qn+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 nD=len(chunks);hh=[];o1=0;space_count=0;mD=[]
 for chunk in chunks:
  enc,pad,spaces=dW(chunk,qo);o1+=pad
  space_count+=spaces;hh.append(enc)
  if container_mode=="length_excluded":
   mD.append(enc)
  else:
   mD.append(bytes([32+len(chunk)])+enc)
 tt=b"".join(hh);encoded_chars=len(tt)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 r6=container_mode in("no_header_end","header_end_excluded")
 mX=b""if r6 else kW;mY=b""if r6 else end_line
 body=b"".join(line+eol for line in mD)
 text=mX+body+zero_line+mY
 split={"header":0 if r6 else 8*len(kX),"header_lf":0 if
  r6 else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*nD,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*nD,"zero_line":8*len(zero_line),
  "end_line":0 if r6 else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ju=data_bits;kV=total-ju;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not r6:
   if not raw.startswith(kW):
    ok=False
   raw=raw[len(kW):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  jt=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=qn:
    length=raw[0]-32;ts=4*((length+2)//3)
    mo=dV(raw[1:1+ts],qo)
    if mo is None or length<1:
     ok=False
     break
    parts.append(mo[:length]);raw=raw[1+ts:]
   if raw!=qn:
    ok=False
   jt=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=qn:
    ok=False;fw=lines
   else:
    fw=lines[:-1]
   if len(fw)!=nD:
    ok=False
   parts=[]
   for line in fw:
    if container_mode=="length_excluded":
     mo=dV(line,qo)
     if mo is None:
      ok=False;mo=b""
     parts.append(mo)
    else:
     if not line:
      ok=False
      continue
     length=line[0]-32
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     mo=dV(line[1:],qo)
     if mo is None:
      ok=False;mo=b""
     parts.append(mo[:length])
   jt=b"".join(parts)
   if container_mode=="length_excluded":
    jt=jt[:data_bytes]
  if jt!=payload:
   ok=False
  fork=jt
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gJ=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gJ-wlit*(t+1)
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
 elements=[];element_bases=[];mB=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mB+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mB))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kV/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kV\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pL=((0,n,"uue",data_mode,n,8*len(kW),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kX,member_name,int(perm),qo,chunk_size,
  data_bytes,nD,len(kW),encoded_chars,o1,byte_pad
  ,len(text),nD,nD,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(kW),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(kX.encode()),tuple(qn),tuple(b"end"))
 fields=(("header",len(kW)),("data_bytes",data_bytes),("chunks",
  nD),("encoded_chars",encoded_chars),("length_chars",nD)
  ,("text_bytes",len(text)))
 return{"total":total,"header":kV,"preamble":kV,
  "payload":ju,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":pL,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o1,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kV,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o1,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o1,"archive_pad_bytes":o1,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nD,encoded_chars,o1,
  space_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode()
  )),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(kW),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kW),"main_block":len
  (kW),"file_block":len(kW),"crc32":0,
  "archive_block_bytes":len(kW)+len(zero_line)+len(end_line),
  "dir_offset":len(kW),"dir_length":nD,"offsets":(len(
  kW),),"header_bytes":kW,"uue_text":text,"uue_data":
  payload,"uue_encoded":tt}
hW=(b"+-0123456789ABCDEFGHIJKLMNOPQR"
 b"STUVWXYZabcdefghijklmnopqrstuv"b"wxyz")
def dY(data,alphabet_mode):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];lG=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    lG+=1
   if alphabet_mode=="uue":
    out.append(32+group)
   else:
    out.append(hW[group])
 return bytes(out),pad,lG
def dX(chars,alphabet_mode):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if alphabet_mode=="uue":
    group=byte-32
   elif byte in hW:
    group=hW.index(byte)
   else:
    return None
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def sW(seq,pM="644",pE="primary",line_mode="lf",
 alphabet_mode="xxe",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=il(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ow(v))if v else 0
 if pE=="short":
  member_name="X.DAT"
 elif pE=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=pM;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  p7=(data_bits+7)//8;data_bytes=dict_bytes+p7
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(p7*8-data_bits)).to_bytes(p7,"big")if p7 else b""
  else:
   sym=bytes(p7)
  payload=dictionary+sym;byte_pad=p7*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
 kX=f"begin {perm} {member_name}";kW=kX.encode()+eol
 qn=b" "if alphabet_mode=="uue"else b"+";zero_line=qn+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 nD=len(chunks);hh=[];o1=0;zero_count=0;mD=[]
 for chunk in chunks:
  enc,pad,zeros=dY(chunk,alphabet_mode);o1+=pad
  zero_count+=zeros;hh.append(enc)
  if container_mode=="length_excluded":
   mD.append(enc)
  else:
   if alphabet_mode=="uue":
    k1=bytes([32+len(chunk)])
   else:
    k1=hW[len(chunk):len(chunk)+1]
   mD.append(k1+enc)
 tt=b"".join(hh);encoded_chars=len(tt)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 r6=container_mode in("no_header_end","header_end_excluded")
 mX=b""if r6 else kW;mY=b""if r6 else end_line
 body=b"".join(line+eol for line in mD)
 text=mX+body+zero_line+mY
 split={"header":0 if r6 else 8*len(kX),"header_lf":0 if
  r6 else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*nD,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*nD,"zero_line":8*len(zero_line),
  "end_line":0 if r6 else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ju=data_bits;kV=total-ju;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not r6:
   if not raw.startswith(kW):
    ok=False
   raw=raw[len(kW):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  jt=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=qn:
    if alphabet_mode=="uue":
     length=raw[0]-32
    elif raw[0]in hW:
     length=hW.index(raw[0])
    else:
     length= -1
    ts=4*((length+2)//3)
    mo=dX(raw[1:1+ts],alphabet_mode)
    if mo is None or length<1:
     ok=False
     break
    parts.append(mo[:length]);raw=raw[1+ts:]
   if raw!=qn:
    ok=False
   jt=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=qn:
    ok=False;fw=lines
   else:
    fw=lines[:-1]
   if len(fw)!=nD:
    ok=False
   parts=[]
   for line in fw:
    if container_mode=="length_excluded":
     mo=dX(line,alphabet_mode)
     if mo is None:
      ok=False;mo=b""
     parts.append(mo)
    else:
     if not line:
      ok=False
      continue
     if alphabet_mode=="uue":
      length=line[0]-32
     elif line[0]in hW:
      length=hW.index(line[0])
     else:
      length= -1
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     mo=dX(line[1:],alphabet_mode)
     if mo is None:
      ok=False;mo=b""
     parts.append(mo[:length])
   jt=b"".join(parts)
   if container_mode=="length_excluded":
    jt=jt[:data_bytes]
  if jt!=payload:
   ok=False
  fork=jt
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gJ=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gJ-wlit*(t+1)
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
 elements=[];element_bases=[];mB=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mB+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mB))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kV/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kV\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pL=((0,n,"xxe",data_mode,n,8*len(kW),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kX,member_name,int(perm),alphabet_mode,chunk_size,
  data_bytes,nD,len(kW),encoded_chars,o1,byte_pad
  ,len(text),nD,nD,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(kW),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(kX.encode()),tuple(qn),tuple(b"end"))
 fields=(("header",len(kW)),("data_bytes",data_bytes),("chunks",
  nD),("encoded_chars",encoded_chars),("length_chars",nD)
  ,("text_bytes",len(text)))
 return{"total":total,"header":kV,"preamble":kV,
  "payload":ju,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":pL,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*o1,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kV,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+o1,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+o1,"archive_pad_bytes":o1,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nD,encoded_chars,o1,
  zero_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode())
  ),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(kW),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kW),"main_block":len
  (kW),"file_block":len(kW),"crc32":0,
  "archive_block_bytes":len(kW)+len(zero_line)+len(end_line),
  "dir_offset":len(kW),"dir_length":nD,"offsets":(len(
  kW),),"header_bytes":kW,"xxe_text":text,"xxe_data":
  payload,"xxe_encoded":tt,"xxe_alphabet":hW}
def ix(payload,line_size,kF,container_mode):
 rb={0,10,13,61}
 if kF=="tab":
  rb=rb|{9}
 emitted=bytearray();qf=0;tx=0;line_start_escapes=0
 for byte in payload:
  c=(byte+42)%256;qZ=len(emitted)%line_size==0
  nh=(qZ and c in(32,46)and kF!="no_line_start")
  if container_mode=="escapes_excluded":
   emitted.append(c);qf+=1
  elif c in rb or nh:
   emitted.append(61);emitted.append((c+64)%256);tx+=1
   if nh and c not in rb:
    line_start_escapes+=1
  else:
   emitted.append(c);qf+=1
 return(bytes(emitted),qf,tx,line_start_escapes)
def cU(emitted,container_mode):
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
def ql(seq,line_size=128,pE="primary",line_mode="crlf",
 kF="primary",header_mode="primary",container_mode="primary",
 data_mode="wlit"):
 import binascii;seq=list(seq);n=len(seq);distinct=il(set(seq))
 v=len(distinct);index={x:i for i,x in enumerate(distinct)}
 wlit=max(1,ow(v))if v else 0
 if pE=="short":
  member_name="X.DAT"
 elif pE=="lower":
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
  p7=(data_bits+7)//8;data_bytes=dict_bytes+p7
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(p7*8-data_bits)).to_bytes(p7,"big")if p7 else b""
  else:
   sym=bytes(p7)
  payload=dictionary+sym;byte_pad=p7*8-data_bits
 else:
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
  kX=(f"=ybegin part=1 total=1 "f"line={line_size} size={
   data_bytes} "f"name={member_name}")
 else:
  kX=(f"=ybegin line={line_size} "f"size={data_bytes} "f"name={
   member_name}")
 kQ=(f"=yend size={data_bytes} "f"crc32={crc32:08x}")
 if header_mode=="pcrc32":
  kQ+=f" pcrc32={crc32:08x}"
 kW=kX.encode()+eol;kP=kQ.encode()+eol
 emitted,qf,tx,line_start_escapes=ix(payload,
  line_size,kF,container_mode)
 lines=[emitted[i:i+line_size]for i in range(0,len(emitted),line_size)]
 pG=len(lines)
 r6=container_mode in("no_header_footer","header_footer_excluded")
 mX=b""if r6 else kW
 mY=b""if r6 else kP;body=b"".join(line+eol for line in lines)
 text=mX+body+mY
 split={"header":0 if r6 else 8*len(kX),"header_crlf":0 if
  r6 else 8*len(eol),"unescaped_bytes":8*qf,
  "escape_introducers":8*(tx-line_start_escapes),"escaped_bytes":8*(
  tx-line_start_escapes),"line_start_escapes":16*line_start_escapes,
  "encoded_line_crlfs":8*len(eol)*pG,"footer":0 if r6 else 8
  *len(kQ),"footer_crlf":0 if r6 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ju=data_bits;kV=total-ju;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not r6:
   if not raw.startswith(kW):
    ok=False
   if f"size={data_bytes}"not in kX:
    ok=False
   raw=raw[len(kW):]
   if not raw.endswith(kP):
    ok=False
   if f"crc32={crc32:08x}"not in kQ:
    ok=False
   raw=raw[:len(raw)-len(kP)]if kP else raw
  if container_mode=="escapes_excluded":
   parts=[];pos=0;pT=len(emitted)
   while pT>0:
    take=min(line_size,pT);parts.append(raw[pos:pos+take]);pos+=take
    if raw[pos:pos+len(eol)]!=eol:
     ok=False
    pos+=len(eol);pT-=take
   if pos!=len(raw):
    ok=False
   i2=b"".join(parts)
  elif not eol:
   i2=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pG:
    ok=False
   i2=b"".join(rows)
  if i2!=emitted:
   ok=False
  jt=cU(i2,container_mode)
  if jt is None:
   ok=False;jt=b""
  if jt!=payload:
   ok=False
  if binascii.crc32(jt)&0xFFFFFFFF!=crc32:
   ok=False
  fork=jt
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gJ=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gJ-wlit*(t+1)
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
 elements=[];element_bases=[];mB=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mB+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mB))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kV/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kV\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pL=((0,n,"yenc",data_mode,n,8*len(kW),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kX,member_name,line_size,kF,line_size,
  data_bytes,pG,len(kW),len(emitted),tx,byte_pad,len
  (text),qf,pG,len(emitted),len(kP),len(
  kP),len(text),line_size,data_mode,len(kW),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"=ybegin"),tuple(str(
  line_size).encode()),tuple(kX.encode()),tuple(kQ.
  encode()),tuple(b"=yend"))
 fields=(("header",len(kW)),("data_bytes",data_bytes),("lines",
  pG),("emitted_bytes",len(emitted)),("escape_count",tx),(
  "text_bytes",len(text)))
 return{"total":total,"header":kV,"preamble":kV,
  "payload":ju,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pL,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*tx,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,
  "archive_blocks":2,"fixed":kV,"covering_counts":Counter(seq),
  "covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+tx,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+tx,"archive_pad_bytes":tx,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pG,len(emitted),tx,
  line_start_escapes),"trailer_hex":(tuple(kP),tuple(member_name
  .encode())),"magic":("=ybegin",),"namesize":len(member_name),"mode":
  line_size,"header_name_padded":len(kW),"trailer_padded":0,
  "member_name":member_name,"end_magic":(0,len(member_name),0),"fields":
  fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":
  total if ok else 0,"trailing":0,"header_block":len(kW),
  "main_block":len(kW),"file_block":len(kW),"crc32":
  crc32,"archive_block_bytes":len(kW)+len(kP),
  "dir_offset":len(kW),"dir_length":pG,"offsets":(len(
  kW),),"header_bytes":kW,"yenc_text":text,"yenc_data":
  payload,"yenc_emitted":emitted,"yenc_crc32":crc32}
qA=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789+/")
qB=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789-_")
def f5(payload,alphabet_mode,jr,container_mode):
 alphabet=qB if alphabet_mode=="urlsafe"else qA;chars=[]
 for i in range(0,len(payload),3):
  group=payload[i:i+3];value=int.from_bytes(group.ljust(3,b"\x00"),"big")
  take=len(group)+1
  for shift in(18,12,6,0)[:take]:
   chars.append(alphabet[(value>>shift)&63])
 mC=len(chars);nI=(-mC)%4
 if jr=="none"or container_mode=="padding_excluded":
  pI=0
 else:
  pI=nI
 tt=("".join(chars)+"="*pI).encode()
 return tt,mC,pI
def ce(tt,alphabet_mode):
 alphabet=qB if alphabet_mode=="urlsafe"else qA
 try:
  text=tt.decode("ascii")
 except Exception:
  return None
 sJ=text.rstrip("=");pI=len(text)-len(sJ)
 if pI>2 or"="in sJ:
  return None
 if pI and len(text)%4:
  return None
 if len(sJ)%4==1:
  return None
 if any(c not in alphabet for c in sJ):
  return None
 padded=sJ+"="*((-len(sJ))%4);out=bytearray()
 for i in range(0,len(padded),4):
  group=padded[i:i+4];value=0
  for c in group:
   value=(value<<6)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(3,"big");take=3-group.count("=");out+=raw[:take]
 return bytes(out)
def kg(seq,line_size=64,alphabet_mode="primary",jr=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=il(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ow(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  p7=(data_bits+7)//8;data_bytes=dict_bytes+p7
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(p7*8-data_bits)).to_bytes(p7,"big")if p7 else b""
  else:
   sym=bytes(p7)
  payload=dictionary+sym;byte_pad=p7*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kX=(f"-----begin {member_name}-----")
  kQ=(f"-----end {member_name}-----")
 else:
  kX=(f"-----BEGIN {member_name}-----")
  kQ=(f"-----END {member_name}-----")
 kW=kX.encode()+eol;kP=kQ.encode()+eol
 tt,mC,pI=f5(payload,alphabet_mode,
  jr,container_mode)
 if line_size:
  lines=[tt[i:i+line_size]for i in range(0,len(tt),line_size)]
 else:
  lines=[tt]if tt else[]
 pG=len(lines)
 r6=container_mode in("no_header_footer","header_footer_excluded")
 mX=b""if r6 else kW
 mY=b""if r6 else kP;body=b"".join(line+eol for line in lines)
 text=mX+body+mY
 split={"header":0 if r6 else 8*len(kX),"header_crlf":0 if
  r6 else 8*len(eol),"encoded_data_chars":8*mC,
  "padding_chars":8*pI,"encoded_line_crlfs":8*len(eol)*pG,
  "footer":0 if r6 else 8*len(kQ),"footer_crlf":0 if
  r6 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ju=data_bits;kV=total-ju;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not r6:
   if not raw.startswith(kW):
    ok=False
   raw=raw[len(kW):]
   if not raw.endswith(kP):
    ok=False
   raw=raw[:len(raw)-len(kP)]if kP else raw
  if not eol:
   i3=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pG:
    ok=False
   i3=b"".join(rows)
  if i3!=tt:
   ok=False
  jt=ce(i3,alphabet_mode)
  if jt is None:
   ok=False;jt=b""
  if jt!=payload:
   ok=False
  if len(jt)!=data_bytes:
   ok=False
  fork=jt
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gJ=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gJ-wlit*(t+1)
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
 elements=[];element_bases=[];mB=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mB+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mB))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kV/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kV\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pL=((0,n,"base64",data_mode,n,8*len(kW),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kX,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pG,len(kW),len(tt),pI,byte_pad,
  len(text),mC,pG,len(tt),len(kP),len(
  kP),len(text),line_size,data_mode,len(kW),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kX.encode()),tuple(kQ.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kW)),("data_bytes",data_bytes),("lines",
  pG),("encoded_chars",len(tt)),("padding_count",pI),(
  "text_bytes",len(text)))
 return{"total":total,"header":kV,"preamble":kV,
  "payload":ju,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pL,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pI,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kV,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pI,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pI,"archive_pad_bytes":pI,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pG,len(tt),pI,mC)
  ,"trailer_hex":(tuple(kP),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kW),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kW),"main_block":len
  (kW),"file_block":len(kW),"archive_block_bytes":len(
  kW)+len(kP),"dir_offset":len(kW),
  "dir_length":pG,"offsets":(len(kW),),"header_bytes":
  kW,"base64_text":text,"base64_data":payload,"base64_encoded":
  tt}
qy=("ABCDEFGHIJKLMNOPQRSTUVWXYZ234567")
qw=("0123456789ABCDEFGHIJKLMNOPQRSTUV")
ob={0:0,1:2,2:4,3:5,4:7,5:8}
qx={0:0,2:6,4:4,5:3,7:1}
def f1(payload,alphabet_mode,jr,container_mode):
 alphabet=qw if alphabet_mode=="hex"else qy;chars=[]
 for i in range(0,len(payload),5):
  group=payload[i:i+5];value=int.from_bytes(group.ljust(5,b"\x00"),"big")
  take=ob[len(group)]
  for shift in(35,30,25,20,15,10,5,0)[:take]:
   chars.append(alphabet[(value>>shift)&31])
 mC=len(chars);nI=(-mC)%8
 if jr=="none"or container_mode=="padding_excluded":
  pI=0
 else:
  pI=nI
 tt=("".join(chars)+"="*pI).encode()
 return tt,mC,pI
def b9(tt,alphabet_mode):
 alphabet=qw if alphabet_mode=="hex"else qy
 try:
  text=tt.decode("ascii").upper()
 except Exception:
  return None
 sJ=text.rstrip("=");pI=len(text)-len(sJ)
 if"="in sJ:
  return None
 rem=len(sJ)%8
 if rem not in qx:
  return None
 if pI and(len(text)%8 or pI!=qx[rem]):
  return None
 if any(c not in alphabet for c in sJ):
  return None
 padded=sJ+"="*((-len(sJ))%8);out=bytearray()
 for i in range(0,len(padded),8):
  group=padded[i:i+8];value=0
  for c in group:
   value=(value<<5)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(5,"big");take=(8-group.count("="))*5//8;out+=raw[:take]
 return bytes(out)
def kc(seq,line_size=64,alphabet_mode="primary",jr=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=il(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ow(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  p7=(data_bits+7)//8;data_bytes=dict_bytes+p7
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(p7*8-data_bits)).to_bytes(p7,"big")if p7 else b""
  else:
   sym=bytes(p7)
  payload=dictionary+sym;byte_pad=p7*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kX=(f"-----begin {member_name}-----")
  kQ=(f"-----end {member_name}-----")
 else:
  kX=(f"-----BEGIN {member_name}-----")
  kQ=(f"-----END {member_name}-----")
 kW=kX.encode()+eol;kP=kQ.encode()+eol
 tt,mC,pI=f1(payload,alphabet_mode,
  jr,container_mode)
 if label_mode=="lower_encoded":
  tt=tt.lower()
 if line_size:
  lines=[tt[i:i+line_size]for i in range(0,len(tt),line_size)]
 else:
  lines=[tt]if tt else[]
 pG=len(lines)
 r6=container_mode in("no_header_footer","header_footer_excluded")
 mX=b""if r6 else kW
 mY=b""if r6 else kP;body=b"".join(line+eol for line in lines)
 text=mX+body+mY
 split={"header":0 if r6 else 8*len(kX),"header_crlf":0 if
  r6 else 8*len(eol),"encoded_data_chars":8*mC,
  "padding_chars":8*pI,"encoded_line_crlfs":8*len(eol)*pG,
  "footer":0 if r6 else 8*len(kQ),"footer_crlf":0 if
  r6 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ju=data_bits;kV=total-ju;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not r6:
   if not raw.startswith(kW):
    ok=False
   raw=raw[len(kW):]
   if not raw.endswith(kP):
    ok=False
   raw=raw[:len(raw)-len(kP)]if kP else raw
  if not eol:
   i3=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pG:
    ok=False
   i3=b"".join(rows)
  if i3!=tt:
   ok=False
  jt=b9(i3,alphabet_mode)
  if jt is None:
   ok=False;jt=b""
  if jt!=payload:
   ok=False
  if len(jt)!=data_bytes:
   ok=False
  fork=jt
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gJ=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gJ-wlit*(t+1)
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
 elements=[];element_bases=[];mB=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mB+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mB))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kV/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kV\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pL=((0,n,"base32",data_mode,n,8*len(kW),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kX,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pG,len(kW),len(tt),pI,byte_pad,
  len(text),mC,pG,len(tt),len(kP),len(
  kP),len(text),line_size,data_mode,len(kW),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kX.encode()),tuple(kQ.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kW)),("data_bytes",data_bytes),("lines",
  pG),("encoded_chars",len(tt)),("padding_count",pI),(
  "text_bytes",len(text)))
 return{"total":total,"header":kV,"preamble":kV,
  "payload":ju,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pL,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pI,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kV,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pI,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pI,"archive_pad_bytes":pI,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pG,len(tt),pI,mC)
  ,"trailer_hex":(tuple(kP),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kW),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kW),"main_block":len
  (kW),"file_block":len(kW),"archive_block_bytes":len(
  kW)+len(kP),"dir_offset":len(kW),
  "dir_length":pG,"offsets":(len(kW),),"header_bytes":
  kW,"base32_text":text,"base32_data":payload,"base32_encoded":
  tt}
_B16="0123456789ABCDEF"
lI="0123456789abcdef"
def f0(payload,alphabet_mode,jr,container_mode):
 pairs=[_B16[b>>4]+_B16[b&15]for b in payload]
 if alphabet_mode=="lower":
  tt="".join(p.lower()for p in pairs)
 elif alphabet_mode=="space":
  tt=" ".join(pairs)
 elif alphabet_mode=="colon":
  tt=":".join(pairs)
 elif alphabet_mode=="0x":
  tt="".join("0x"+p for p in pairs)
 else:
  tt="".join(pairs)
 raw=tt.encode()
 return raw,len(raw),0
def b8(tt,alphabet_mode):
 try:
  text=tt.decode("ascii")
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
 alphabet=lI if alphabet_mode=="lower"else _B16
 if len(text)%2:
  return None
 if any(c not in alphabet for c in text):
  return None
 return bytes(int(text[i:i+2],16)for i in range(0,len(text),2))
def kb(seq,line_size=64,alphabet_mode="primary",jr=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=il(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ow(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  p7=(data_bits+7)//8;data_bytes=dict_bytes+p7
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(p7*8-data_bits)).to_bytes(p7,"big")if p7 else b""
  else:
   sym=bytes(p7)
  payload=dictionary+sym;byte_pad=p7*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kX=(f"-----begin {member_name}-----")
  kQ=(f"-----end {member_name}-----")
 else:
  kX=(f"-----BEGIN {member_name}-----")
  kQ=(f"-----END {member_name}-----")
 kW=kX.encode()+eol;kP=kQ.encode()+eol
 tt,mC,pI=f0(payload,alphabet_mode,
  jr,container_mode)
 if line_size:
  lines=[tt[i:i+line_size]for i in range(0,len(tt),line_size)]
 else:
  lines=[tt]if tt else[]
 pG=len(lines)
 r6=container_mode in("no_header_footer","header_footer_excluded")
 mX=b""if r6 else kW
 mY=b""if r6 else kP;body=b"".join(line+eol for line in lines)
 text=mX+body+mY
 split={"header":0 if r6 else 8*len(kX),"header_crlf":0 if
  r6 else 8*len(eol),"encoded_data_chars":8*mC,
  "padding_chars":8*pI,"encoded_line_crlfs":8*len(eol)*pG,
  "footer":0 if r6 else 8*len(kQ),"footer_crlf":0 if
  r6 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ju=data_bits;kV=total-ju;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not r6:
   if not raw.startswith(kW):
    ok=False
   raw=raw[len(kW):]
   if not raw.endswith(kP):
    ok=False
   raw=raw[:len(raw)-len(kP)]if kP else raw
  if not eol:
   i3=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pG:
    ok=False
   i3=b"".join(rows)
  if i3!=tt:
   ok=False
  jt=b8(i3,alphabet_mode)
  if jt is None:
   ok=False;jt=b""
  if jt!=payload:
   ok=False
  if len(jt)!=data_bytes:
   ok=False
  fork=jt
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gJ=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gJ-wlit*(t+1)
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
 elements=[];element_bases=[];mB=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mB+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mB))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kV/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kV\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pL=((0,n,"base16",data_mode,n,8*len(kW),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kX,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pG,len(kW),len(tt),pI,byte_pad,
  len(text),mC,pG,len(tt),len(kP),len(
  kP),len(text),line_size,data_mode,len(kW),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kX.encode()),tuple(kQ.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kW)),("data_bytes",data_bytes),("lines",
  pG),("encoded_chars",len(tt)),("padding_count",pI),(
  "text_bytes",len(text)))
 return{"total":total,"header":kV,"preamble":kV,
  "payload":ju,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pL,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pI,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kV,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pI,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pI,"archive_pad_bytes":pI,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pG,len(tt),pI,mC)
  ,"trailer_hex":(tuple(kP),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kW),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kW),"main_block":len
  (kW),"file_block":len(kW),"archive_block_bytes":len(
  kW)+len(kP),"dir_offset":len(kW),
  "dir_length":pG,"offsets":(len(kW),),"header_bytes":
  kW,"base16_text":text,"base16_data":payload,"base16_encoded":
  tt}
def f7(payload,alphabet_mode):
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
def f6(payload,alphabet_mode,jr,container_mode):
 groups=f7(payload,alphabet_mode)
 if alphabet_mode=="space":
  tt=b" ".join(groups)
 else:
  tt=b"".join(groups)
 return tt,len(tt),0
def cf(tt,alphabet_mode):
 try:
  text=tt.decode("ascii")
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
   if f7(raw,"primary")[0].decode()!=group:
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
def kh(seq,line_size=64,alphabet_mode="primary",jr=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=il(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ow(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  p7=(data_bits+7)//8;data_bytes=dict_bytes+p7
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(p7*8-data_bits)).to_bytes(p7,"big")if p7 else b""
  else:
   sym=bytes(p7)
  payload=dictionary+sym;byte_pad=p7*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kX=(f"-----begin {member_name}-----")
  kQ=(f"-----end {member_name}-----")
 else:
  kX=(f"-----BEGIN {member_name}-----")
  kQ=(f"-----END {member_name}-----")
 if alphabet_mode=="adobe":
  kX="<~";kQ="~>"
 kW=kX.encode()+eol;kP=kQ.encode()+eol
 tt,mC,pI=f6(payload,alphabet_mode,
  jr,container_mode)
 if line_size:
  lines=[tt[i:i+line_size]for i in range(0,len(tt),line_size)]
 else:
  lines=[tt]if tt else[]
 pG=len(lines)
 r6=container_mode in("no_header_footer","header_footer_excluded")
 mX=b""if r6 else kW
 mY=b""if r6 else kP;body=b"".join(line+eol for line in lines)
 text=mX+body+mY
 split={"header":0 if r6 else 8*len(kX),"header_crlf":0 if
  r6 else 8*len(eol),"encoded_data_chars":8*mC,
  "padding_chars":8*pI,"encoded_line_crlfs":8*len(eol)*pG,
  "footer":0 if r6 else 8*len(kQ),"footer_crlf":0 if
  r6 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ju=data_bits;kV=total-ju;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not r6:
   if not raw.startswith(kW):
    ok=False
   raw=raw[len(kW):]
   if not raw.endswith(kP):
    ok=False
   raw=raw[:len(raw)-len(kP)]if kP else raw
  if not eol:
   i3=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pG:
    ok=False
   i3=b"".join(rows)
  if i3!=tt:
   ok=False
  jt=cf(i3,alphabet_mode)
  if jt is None:
   ok=False;jt=b""
  if jt!=payload:
   ok=False
  if len(jt)!=data_bytes:
   ok=False
  fork=jt
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gJ=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gJ-wlit*(t+1)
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
 elements=[];element_bases=[];mB=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mB+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mB))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kV/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kV\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pL=((0,n,"base85",data_mode,n,8*len(kW),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kX,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pG,len(kW),len(tt),pI,byte_pad,
  len(text),mC,pG,len(tt),len(kP),len(
  kP),len(text),line_size,data_mode,len(kW),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kX.encode()),tuple(kQ.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kW)),("data_bytes",data_bytes),("lines",
  pG),("encoded_chars",len(tt)),("padding_count",pI),(
  "text_bytes",len(text)))
 return{"total":total,"header":kV,"preamble":kV,
  "payload":ju,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pL,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pI,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kV,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pI,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pI,"archive_pad_bytes":pI,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pG,len(tt),pI,mC)
  ,"trailer_hex":(tuple(kP),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kW),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kW),"main_block":len
  (kW),"file_block":len(kW),"archive_block_bytes":len(
  kW)+len(kP),"dir_offset":len(kW),
  "dir_length":pG,"offsets":(len(kW),),"header_bytes":
  kW,"base85_text":text,"base85_data":payload,"base85_encoded":
  tt}
qz=("123456789ABCDEFGHJKLMNPQRSTUVWXYZ""abcdefghijkmnopqrstuvwxyz")
jO=("123456789abcdefghijkmnopqrstuvwxyz"
 "ABCDEFGHJKLMNPQRSTUVWXYZ")
jP=("rpshnaf39wBUDNEGHJKLM4PQRST7VWXYZ2bcde"
 "Cg65jkm8oFqi1tuvAxyz")
def es(alphabet_mode):
 if alphabet_mode=="flickr":
  return jO
 if alphabet_mode=="ripple":
  return jP
 return qz
def f3(payload,alphabet_mode,jr,container_mode):
 alpha=es(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,58);digits.append(alpha[rem])
 ly="".join(reversed(digits));tt=alpha[0]*zeros+ly
 if alphabet_mode=="space":
  groups=[tt[i:i+8]for i in range(0,len(tt),8)];tt=" ".join(groups)
 raw=tt.encode()
 return raw,len(raw)-zeros,zeros
def cb(tt,alphabet_mode):
 try:
  text=tt.decode("ascii")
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
 alpha=es(alphabet_mode)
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
def ke(seq,line_size=64,alphabet_mode="primary",jr=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=il(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ow(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  p7=(data_bits+7)//8;data_bytes=dict_bytes+p7
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(p7*8-data_bits)).to_bytes(p7,"big")if p7 else b""
  else:
   sym=bytes(p7)
  payload=dictionary+sym;byte_pad=p7*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kX=(f"-----begin {member_name}-----")
  kQ=(f"-----end {member_name}-----")
 else:
  kX=(f"-----BEGIN {member_name}-----")
  kQ=(f"-----END {member_name}-----")
 kW=kX.encode()+eol;kP=kQ.encode()+eol
 tt,mC,pI=f3(payload,alphabet_mode,
  jr,container_mode)
 if line_size:
  lines=[tt[i:i+line_size]for i in range(0,len(tt),line_size)]
 else:
  lines=[tt]if tt else[]
 pG=len(lines)
 r6=container_mode in("no_header_footer","header_footer_excluded")
 mX=b""if r6 else kW
 mY=b""if r6 else kP;body=b"".join(line+eol for line in lines)
 text=mX+body+mY
 split={"header":0 if r6 else 8*len(kX),"header_crlf":0 if
  r6 else 8*len(eol),"encoded_data_chars":8*mC,
  "padding_chars":8*pI,"encoded_line_crlfs":8*len(eol)*pG,
  "footer":0 if r6 else 8*len(kQ),"footer_crlf":0 if
  r6 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ju=data_bits;kV=total-ju;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not r6:
   if not raw.startswith(kW):
    ok=False
   raw=raw[len(kW):]
   if not raw.endswith(kP):
    ok=False
   raw=raw[:len(raw)-len(kP)]if kP else raw
  if not eol:
   i3=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pG:
    ok=False
   i3=b"".join(rows)
  if i3!=tt:
   ok=False
  jt=cb(i3,alphabet_mode)
  if jt is None:
   ok=False;jt=b""
  if jt!=payload:
   ok=False
  if len(jt)!=data_bytes:
   ok=False
  fork=jt
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gJ=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gJ-wlit*(t+1)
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
 elements=[];element_bases=[];mB=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mB+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mB))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kV/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kV\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pL=((0,n,"base58",data_mode,n,8*len(kW),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kX,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pG,len(kW),len(tt),pI,byte_pad,
  len(text),mC,pG,len(tt),len(kP),len(
  kP),len(text),line_size,data_mode,len(kW),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kX.encode()),tuple(kQ.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kW)),("data_bytes",data_bytes),("lines",
  pG),("encoded_chars",len(tt)),("padding_count",pI),(
  "text_bytes",len(text)))
 return{"total":total,"header":kV,"preamble":kV,
  "payload":ju,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pL,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pI,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kV,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pI,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pI,"archive_pad_bytes":pI,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pG,len(tt),pI,mC)
  ,"trailer_hex":(tuple(kP),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kW),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kW),"main_block":len
  (kW),"file_block":len(kW),"archive_block_bytes":len(
  kW)+len(kP),"dir_offset":len(kW),
  "dir_length":pG,"offsets":(len(kW),),"header_bytes":
  kW,"base58_text":text,"base58_data":payload,"base58_encoded":
  tt}
hY=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz")
lL=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789")
lK=("abcdefghijklmnopqrstuvwxyz"
 "ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789")
def et(alphabet_mode):
 if alphabet_mode=="upper":
  return lL
 if alphabet_mode=="lower":
  return lK
 return hY
def f4(payload,alphabet_mode,jr,container_mode):
 alpha=et(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,62);digits.append(alpha[rem])
 ly="".join(reversed(digits));tt=alpha[0]*zeros+ly
 if alphabet_mode=="space":
  groups=[tt[i:i+8]for i in range(0,len(tt),8)];tt=" ".join(groups)
 raw=tt.encode()
 return raw,len(raw)-zeros,zeros
def cd(tt,alphabet_mode):
 try:
  text=tt.decode("ascii")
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
 alpha=et(alphabet_mode)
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
def kf(seq,line_size=64,alphabet_mode="primary",jr=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=il(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ow(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  p7=(data_bits+7)//8;data_bytes=dict_bytes+p7
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(p7*8-data_bits)).to_bytes(p7,"big")if p7 else b""
  else:
   sym=bytes(p7)
  payload=dictionary+sym;byte_pad=p7*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kX=(f"-----begin {member_name}-----")
  kQ=(f"-----end {member_name}-----")
 else:
  kX=(f"-----BEGIN {member_name}-----")
  kQ=(f"-----END {member_name}-----")
 kW=kX.encode()+eol;kP=kQ.encode()+eol
 tt,mC,pI=f4(payload,alphabet_mode,
  jr,container_mode)
 if line_size:
  lines=[tt[i:i+line_size]for i in range(0,len(tt),line_size)]
 else:
  lines=[tt]if tt else[]
 pG=len(lines)
 r6=container_mode in("no_header_footer","header_footer_excluded")
 mX=b""if r6 else kW
 mY=b""if r6 else kP;body=b"".join(line+eol for line in lines)
 text=mX+body+mY
 split={"header":0 if r6 else 8*len(kX),"header_crlf":0 if
  r6 else 8*len(eol),"encoded_data_chars":8*mC,
  "padding_chars":8*pI,"encoded_line_crlfs":8*len(eol)*pG,
  "footer":0 if r6 else 8*len(kQ),"footer_crlf":0 if
  r6 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ju=data_bits;kV=total-ju;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not r6:
   if not raw.startswith(kW):
    ok=False
   raw=raw[len(kW):]
   if not raw.endswith(kP):
    ok=False
   raw=raw[:len(raw)-len(kP)]if kP else raw
  if not eol:
   i3=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pG:
    ok=False
   i3=b"".join(rows)
  if i3!=tt:
   ok=False
  jt=cd(i3,alphabet_mode)
  if jt is None:
   ok=False;jt=b""
  if jt!=payload:
   ok=False
  if len(jt)!=data_bytes:
   ok=False
  fork=jt
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gJ=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gJ-wlit*(t+1)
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
 elements=[];element_bases=[];mB=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mB+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mB))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kV/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kV\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pL=((0,n,"base62",data_mode,n,8*len(kW),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kX,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pG,len(kW),len(tt),pI,byte_pad,
  len(text),mC,pG,len(tt),len(kP),len(
  kP),len(text),line_size,data_mode,len(kW),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kX.encode()),tuple(kQ.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kW)),("data_bytes",data_bytes),("lines",
  pG),("encoded_chars",len(tt)),("padding_count",pI),(
  "text_bytes",len(text)))
 return{"total":total,"header":kV,"preamble":kV,
  "payload":ju,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pL,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pI,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kV,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pI,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pI,"archive_pad_bytes":pI,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pG,len(tt),pI,mC)
  ,"trailer_hex":(tuple(kP),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kW),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kW),"main_block":len
  (kW),"file_block":len(kW),"archive_block_bytes":len(
  kW)+len(kP),"dir_offset":len(kW),
  "dir_length":pG,"offsets":(len(kW),),"header_bytes":
  kW,"base62_text":text,"base62_data":payload,"base62_encoded":
  tt}
lJ=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"" $%*+-./:")
def f2(payload,alphabet_mode,jr,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 chars=[];i=0
 while i+1<len(data):
  value=data[i]*256+data[i+1];digits=[value%45,(value//45)%45,value//2025]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(lJ[d]for d in digits);i+=2
 mZ=len(chars);jC=0
 if i<len(data):
  digits=[data[i]%45,data[i]//45]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(lJ[d]for d in digits);jC=2
 tt="".join(chars)
 if alphabet_mode=="space":
  groups=[tt[j:j+8]for j in range(0,len(tt),8)];tt=" ".join(groups)
  if groups:
   mZ+=len(groups)-1
 raw=tt.encode()
 return raw,mZ,jC
def ca(tt,alphabet_mode):
 try:
  text=tt.decode("ascii")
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
 if any(c not in lJ for c in text):
  return None
 if len(text)%3==1:
  return None
 idx=[lJ.index(c)for c in text];raw=bytearray()
 rx=len(idx)-(2 if len(idx)%3==2 else 0)
 for j in range(0,rx,3):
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
def kd(seq,line_size=64,alphabet_mode="primary",jr=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=il(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ow(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  p7=(data_bits+7)//8;data_bytes=dict_bytes+p7
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(p7*8-data_bits)).to_bytes(p7,"big")if p7 else b""
  else:
   sym=bytes(p7)
  payload=dictionary+sym;byte_pad=p7*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kX=(f"-----begin {member_name}-----")
  kQ=(f"-----end {member_name}-----")
 else:
  kX=(f"-----BEGIN {member_name}-----")
  kQ=(f"-----END {member_name}-----")
 kW=kX.encode()+eol;kP=kQ.encode()+eol
 tt,mC,pI=f2(payload,alphabet_mode,
  jr,container_mode)
 if line_size:
  lines=[tt[i:i+line_size]for i in range(0,len(tt),line_size)]
 else:
  lines=[tt]if tt else[]
 pG=len(lines)
 r6=container_mode in("no_header_footer","header_footer_excluded")
 mX=b""if r6 else kW
 mY=b""if r6 else kP;body=b"".join(line+eol for line in lines)
 text=mX+body+mY
 split={"header":0 if r6 else 8*len(kX),"header_crlf":0 if
  r6 else 8*len(eol),"full_pair_chars":8*mC,
  "final_single_byte_chars":8*pI,"encoded_line_crlfs":8*len(eol)*
  pG,"footer":0 if r6 else 8*len(kQ),"footer_crlf":
  0 if r6 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ju=data_bits;kV=total-ju;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not r6:
   if not raw.startswith(kW):
    ok=False
   raw=raw[len(kW):]
   if not raw.endswith(kP):
    ok=False
   raw=raw[:len(raw)-len(kP)]if kP else raw
  if not eol:
   i3=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pG:
    ok=False
   i3=b"".join(rows)
  if i3!=tt:
   ok=False
  jt=ca(i3,alphabet_mode)
  if jt is None:
   ok=False;jt=b""
  if jt!=payload:
   ok=False
  if len(jt)!=data_bytes:
   ok=False
  fork=jt
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gJ=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gJ-wlit*(t+1)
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
 elements=[];element_bases=[];mB=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mB+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mB))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kV/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kV\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pL=((0,n,"base45",data_mode,n,8*len(kW),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kX,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pG,len(kW),len(tt),pI,byte_pad,
  len(text),mC,pG,tt.count(b" "),len(kP),len
  (kP),len(text),line_size,data_mode,len(kW),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kX.encode()),tuple(kQ.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kW)),("data_bytes",data_bytes),("lines",
  pG),("encoded_chars",len(tt)),("final_single_byte_chars",
  pI),("space_chars",tt.count(b" ")),("text_bytes",len(text))
  )
 return{"total":total,"header":kV,"preamble":kV,
  "payload":ju,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pL,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pI,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kV,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pI,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pI,"archive_pad_bytes":pI,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pG,len(tt),pI,mC)
  ,"trailer_hex":(tuple(kP),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kW),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kW),"main_block":len
  (kW),"file_block":len(kW),"archive_block_bytes":len(
  kW)+len(kP),"dir_offset":len(kW),
  "dir_length":pG,"offsets":(len(kW),),"header_bytes":
  kW,"base45_text":text,"space_chars":tt.count(b" "),
  "base45_data":payload,"base45_encoded":tt}
lP=("0123456789abcdefghijklmnopqrstu"
 "vwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ"".-:+=^!/*?&<>()[]{}@%$#")
def j5(payload,alphabet_mode,jr,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 pI=(-len(data))%4;padded=data+bytes(pI);chars=[]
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
  chars.extend(lP[d]for d in digits)
 tt="".join(chars)
 if alphabet_mode=="space":
  groups=[tt[j:j+8]for j in range(0,len(tt),8)];tt=" ".join(groups)
 raw=tt.encode()
 return raw,len(raw),pI
def de(tt,alphabet_mode):
 try:
  text=tt.decode("ascii")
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
 if any(c not in lP for c in text):
  return None
 if len(text)%5!=0:
  return None
 idx=[lP.index(c)for c in text];raw=bytearray()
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
def sY(seq,line_size=64,alphabet_mode="primary",jr=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=il(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ow(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  p7=(data_bits+7)//8;data_bytes=dict_bytes+p7
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(p7*8-data_bits)).to_bytes(p7,"big")if p7 else b""
  else:
   sym=bytes(p7)
  payload=dictionary+sym;byte_pad=p7*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kX=(f"-----begin {member_name}-----")
  kQ=(f"-----end {member_name}-----")
 else:
  kX=(f"-----BEGIN {member_name}-----")
  kQ=(f"-----END {member_name}-----")
 kW=kX.encode()+eol;kP=kQ.encode()+eol
 tt,mC,pI=j5(payload,alphabet_mode,
  jr,container_mode)
 if line_size:
  lines=[tt[i:i+line_size]for i in range(0,len(tt),line_size)]
 else:
  lines=[tt]if tt else[]
 pG=len(lines)
 r6=container_mode in("no_header_footer","header_footer_excluded")
 mX=b""if r6 else kW
 mY=b""if r6 else kP;body=b"".join(line+eol for line in lines)
 text=mX+body+mY
 split={"header":0 if r6 else 8*len(kX),"header_crlf":0 if
  r6 else 8*len(eol),"encoded_chars":8*mC,
  "encoded_line_crlfs":8*len(eol)*pG,"footer":0 if r6 else 8
  *len(kQ),"footer_crlf":0 if r6 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ju=data_bits;kV=total-ju;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not r6:
   if not raw.startswith(kW):
    ok=False
   raw=raw[len(kW):]
   if not raw.endswith(kP):
    ok=False
   raw=raw[:len(raw)-len(kP)]if kP else raw
  if not eol:
   i3=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pG:
    ok=False
   i3=b"".join(rows)
  if i3!=tt:
   ok=False
  jt=de(i3,alphabet_mode)
  if jt is None:
   ok=False;jt=b""
  mL=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jt)<mL:
   ok=False
  if any(jt[mL:]):
   ok=False
  jt=jt[:mL]
  if alphabet_mode=="check":
   if len(jt)<4:
    ok=False;jt=b""
   else:
    body,chk=(jt[:-4],jt[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jt=body
  if jt!=payload:
   ok=False
  if len(jt)!=data_bytes:
   ok=False
  fork=jt
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gJ=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gJ-wlit*(t+1)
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
 elements=[];element_bases=[];mB=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mB+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mB))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kV/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kV\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pL=((0,n,"z85",data_mode,n,8*len(kW),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kX,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pG,len(kW),len(tt),pI,byte_pad,
  len(text),mC,pG,tt.count(b" "),len(kP),len
  (kP),len(text),line_size,data_mode,len(kW),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kX.encode()),tuple(kQ.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kW)),("data_bytes",data_bytes),("lines",
  pG),("encoded_chars",len(tt)),("zero_pad_bytes",pI),
  ("space_chars",tt.count(b" ")),("text_bytes",len(text)))
 return{"total":total,"header":kV,"preamble":kV,
  "payload":ju,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pL,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pI,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kV,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pI,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pI,"archive_pad_bytes":pI,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pG,len(tt),pI,mC)
  ,"trailer_hex":(tuple(kP),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kW),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kW),"main_block":len
  (kW),"file_block":len(kW),"archive_block_bytes":len(
  kW)+len(kP),"dir_offset":len(kW),
  "dir_length":pG,"offsets":(len(kW),),"header_bytes":
  kW,"z85_text":text,"space_chars":tt.count(b" "),
  "z85_data":payload,"z85_encoded":tt}
gP=("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789!#$%&()*+,./:;<=>?""@[]^_`{|}~\"")
def gS(mode):
 if mode=="rev_alpha":
  return gP[::-1]
 return gP
def dn(data,mode):
 alpha=gS(mode);b=0;n=0;c13=0;c14=0;pairs=0;chars=[]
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
def f8(payload,alphabet_mode,jr,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 tt,stats=dn(data,alphabet_mode)
 if alphabet_mode=="space":
  groups=[tt[j:j+8]for j in range(0,len(tt),8)];tt=" ".join(groups)
 raw=tt.encode()
 return raw,len(raw),stats
def cg(tt,alphabet_mode):
 try:
  text=tt.decode("ascii")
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
 alpha=gS(alphabet_mode)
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
 back=bytes(raw);again,_stats=dn(back,alphabet_mode)
 if again!=text:
  return None
 return back
def ki(seq,line_size=64,alphabet_mode="primary",jr=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=il(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ow(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  p7=(data_bits+7)//8;data_bytes=dict_bytes+p7
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(p7*8-data_bits)).to_bytes(p7,"big")if p7 else b""
  else:
   sym=bytes(p7)
  payload=dictionary+sym;byte_pad=p7*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kX=(f"-----begin {member_name}-----")
  kQ=(f"-----end {member_name}-----")
 else:
  kX=(f"-----BEGIN {member_name}-----")
  kQ=(f"-----END {member_name}-----")
 kW=kX.encode()+eol;kP=kQ.encode()+eol
 tt,mC,stats=f8(payload,alphabet_mode,
  jr,container_mode)
 (tc,td,pair_count,final_n,final_b,pI)=stats
 if line_size:
  lines=[tt[i:i+line_size]for i in range(0,len(tt),line_size)]
 else:
  lines=[tt]if tt else[]
 pG=len(lines)
 r6=container_mode in("no_header_footer","header_footer_excluded")
 mX=b""if r6 else kW
 mY=b""if r6 else kP;body=b"".join(line+eol for line in lines)
 text=mX+body+mY
 split={"header":0 if r6 else 8*len(kX),"header_crlf":0 if
  r6 else 8*len(eol),"encoded_chars":8*mC,
  "encoded_line_crlfs":8*len(eol)*pG,"footer":0 if r6 else 8
  *len(kQ),"footer_crlf":0 if r6 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ju=data_bits;kV=total-ju;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not r6:
   if not raw.startswith(kW):
    ok=False
   raw=raw[len(kW):]
   if not raw.endswith(kP):
    ok=False
   raw=raw[:len(raw)-len(kP)]if kP else raw
  if not eol:
   i3=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=pG:
    ok=False
   i3=b"".join(rows)
  if i3!=tt:
   ok=False
  jt=cg(i3,alphabet_mode)
  if jt is None:
   ok=False;jt=b""
  mL=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jt)!=mL:
   ok=False
  if alphabet_mode=="check":
   if len(jt)<4:
    ok=False;jt=b""
   else:
    body,chk=(jt[:-4],jt[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jt=body
  if jt!=payload:
   ok=False
  if len(jt)!=data_bytes:
   ok=False
  fork=jt
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gJ=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gJ-wlit*(t+1)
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
 elements=[];element_bases=[];mB=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mB+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mB))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kV/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kV\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pL=((0,n,"base91",data_mode,n,8*len(kW),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kX,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pG,len(kW),len(tt),pI,byte_pad,
  len(text),mC,pG,tt.count(b" "),len(kP),len
  (kP),len(text),line_size,data_mode,len(kW),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kX.encode()),tuple(kQ.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kW)),("data_bytes",data_bytes),("lines",
  pG),("encoded_chars",len(tt)),("final_flush_chars",
  pI),("space_chars",tt.count(b" ")),("text_bytes",len(text))
  ,("chunk13_count",tc),("chunk14_count",td),("pair_count",
  pair_count),("final_n",final_n),("final_b",final_b))
 return{"total":total,"header":kV,"preamble":kV,
  "payload":ju,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pL,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pI,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kV,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pI,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pI,"archive_pad_bytes":pI,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pG,len(tt),pI,mC)
  ,"trailer_hex":(tuple(kP),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kW),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kW),"main_block":len
  (kW),"file_block":len(kW),"archive_block_bytes":len(
  kW)+len(kP),"dir_offset":len(kW),
  "dir_length":pG,"offsets":(len(kW),),"header_bytes":
  kW,"base91_text":text,"space_chars":tt.count(b" "),
  "base91_data":payload,"base91_encoded":tt}
def j1(data,i,cur,limit,mode):
 b=data[i]
 if b in(32,9):
  if mode=="escape_ws"or i==len(data)-1:
   return 3
  nxt=j1(data,i+1,cur+1,limit,mode)
  return 3 if cur+1+nxt>limit else 1
 if(33<=b<=60 or 62<=b<=126)and not(mode=="escape_dot_dash"and b in(46,45
  )):
  return 1
 return 3
def oi(data,i,cur,limit,mode):
 b=data[i];ln=j1(data,i,cur,limit,mode)
 if ln==1:
  kind="litws"if b in(32,9)else"literal"
  return bytes([b]),kind
 fmt="=%02x"if mode=="lower_hex"else"=%02X";kind="escws"if b in(32,9)else"escaped"
 return(fmt%b).encode(),kind
def gh(data,mode,line_size,eol):
 limit=line_size-1 if line_size else 10**9;lines=[];cur=bytearray()
 counts={"literal":0,"escaped":0,"litws":0,"escws":0}
 for i in range(len(data)):
  while True:
   tok,kind=oi(data,i,len(cur),limit,mode)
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
def l6(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return gh(data,alphabet_mode,line_size,eol)
def ff(body,mode,line_size,eol,pg):
 if not body:
  return b""if not pg else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(pg):
   return None
  q8=[]
  for j,row in enumerate(rows):
   if line_size and len(row)>line_size:
    return None
   if j<len(rows)-1:
    if not row.endswith(b"="):
     return None
    th=row[:-1]
   else:
    th=row
   if th[-1:]in(b" ",b"\t"):
    return None
   q8.append(th)
 else:
  q8=[];pos=0
  for j,ln in enumerate(pg):
   th=body[pos:pos+ln]
   if len(th)!=ln:
    return None
   pos+=ln
   if j<len(pg)-1:
    if body[pos:pos+1]!=b"=":
     return None
    pos+=1
   if th[-1:]in(b" ",b"\t"):
    return None
   q8.append(th)
  if pos!=len(body):
   return None
 if[len(c)for c in q8]!=pg:
  return None
 text=b"".join(q8)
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
 back=bytes(out);again,_c,_s,_l=gh(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def ua(seq,line_size=76,alphabet_mode="primary",jr=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=il(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ow(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  p7=(data_bits+7)//8;data_bytes=dict_bytes+p7
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(p7*8-data_bits)).to_bytes(p7,"big")if p7 else b""
  else:
   sym=bytes(p7)
  payload=dictionary+sym;byte_pad=p7*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kX=(f"-----begin {member_name}-----")
  kQ=(f"-----end {member_name}-----")
 else:
  kX=(f"-----BEGIN {member_name}-----")
  kQ=(f"-----END {member_name}-----")
 kW=kX.encode()+eol;kP=kQ.encode()+eol
 tt,mC,stats,lines=l6(payload,alphabet_mode,
  line_size,eol)
 (pk,oV,k3,kG,pI,lU,
  max_line_len,mean_line_len)=stats
 pG=len(lines)
 r6=container_mode in("no_header_footer","header_footer_excluded")
 mX=b""if r6 else kW
 mY=b""if r6 else kP;body=tt+(eol if lines else b"")
 text=mX+body+mY
 split={"header":0 if r6 else 8*len(kX),"header_crlf":0 if
  r6 else 8*len(eol),"literal_chars":8*pk,"escaped_triplets"
  :24*oV,"literal_space_tab":8*k3,"escaped_space_tab":24*
  kG,"soft_breaks":8*pI,"soft_break_crlfs":8*len(eol)*
  pI,"final_crlf":8*len(eol)if lines else 0,"footer":0 if r6
  else 8*len(kQ),"footer_crlf":0 if r6 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ju=data_bits;kV=total-ju;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not r6:
   if not raw.startswith(kW):
    ok=False
   raw=raw[len(kW):]
   if not raw.endswith(kP):
    ok=False
   raw=raw[:len(raw)-len(kP)]if kP else raw
  i3=raw
  if i3!=body:
   ok=False
  jt=ff(i3,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if jt is None:
   ok=False;jt=b""
  mL=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jt)!=mL:
   ok=False
  if alphabet_mode=="check":
   if len(jt)<4:
    ok=False;jt=b""
   else:
    body,chk=(jt[:-4],jt[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jt=body
  if jt!=payload:
   ok=False
  if len(jt)!=data_bytes:
   ok=False
  fork=jt
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gJ=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gJ-wlit*(t+1)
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
 elements=[];element_bases=[];mB=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mB+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mB))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kV/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kV\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pL=((0,n,"qp",data_mode,n,8*len(kW),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kX,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pG,len(kW),mC,pI,byte_pad,len
  (text),mC,pG,k3,len(kP),len(
  kP),len(text),line_size,data_mode,len(kW),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kX.encode()),tuple(kQ.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kW)),("data_bytes",data_bytes),("lines",
  pG),("encoded_chars",mC),("soft_breaks",pI),(
  "literal_space_tab",k3),("text_bytes",len(text)),(
  "literal_count",pk),("escaped_count",oV),(
  "escaped_space_tab",kG),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":kV,"preamble":kV,
  "payload":ju,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pL,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pI,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kV,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pI,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pI,"archive_pad_bytes":pI,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pG,mC,pI,mC),
  "trailer_hex":(tuple(kP),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kW),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kW),"main_block":len
  (kW),"file_block":len(kW),"archive_block_bytes":len(
  kW)+len(kP),"dir_offset":len(kW),
  "dir_length":pG,"offsets":(len(kW),),"header_bytes":
  kW,"qp_text":text,"space_chars":k3,"qp_data":payload,
  "qp_encoded":tt}
lN=set(b"ABCDEFGHIJKLMNOPQRSTUVWXYZ"b"abcdefghijklmnopqrstuvwxyz"
 b"0123456789-._~")
qC=set(b"!$&'()*+,;=")
def ig(byte,mode):
 if mode=="escape_tilde"and byte==126:
  return False
 if byte in lN:
  return True
 if mode=="subdelims"and byte in qC:
  return True
 if mode=="path"and byte in(47,58):
  return True
 return False
def l5(byte,mode):
 if mode=="form_plus"and byte==32:
  return b"+","plus"
 if ig(byte,mode):
  return bytes([byte]),"literal"
 fmt="%%%02x"if mode=="lower_hex"else"%%%02X"
 return(fmt%byte).encode(),"escaped"
def fe(data,mode,line_size,eol):
 lines=[];cur=bytearray();counts={"literal":0,"escaped":0,"space":0,"plus":0}
 for byte in data:
  tok,kind=l5(byte,mode)
  if line_size and cur and len(cur)+len(tok)>line_size:
   lines.append(bytes(cur));cur=bytearray()
  cur+=tok;counts[kind]+=1
  if kind=="plus":
   counts["literal"]+=1
  if byte==32:
   counts["space"]+=1
 if cur:
  lines.append(bytes(cur))
 pI=len(lines)-1 if lines else 0;body=eol.join(lines)
 encoded_chars=sum(len(r)for r in lines);phys=[len(r)for r in lines]
 stats=(counts["literal"],counts["escaped"],counts["space"],counts["plus"
  ],pI,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def j0(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return fe(data,alphabet_mode,line_size,eol)
def eA(body,mode,line_size,eol,pg):
 if not body:
  return b""if not pg else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(pg):
   return None
  q8=rows
 else:
  q8=[];pos=0
  for ln in pg:
   th=body[pos:pos+ln]
   if len(th)!=ln:
    return None
   pos+=ln;q8.append(th)
  if pos!=len(body):
   return None
 if[len(c)for c in q8]!=pg:
  return None
 for row in q8:
  if line_size and len(row)>line_size:
   return None
  if row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(q8)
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
  elif ig(c,mode):
   out.append(c);i+=1
  else:
   return None
 back=bytes(out);again,_c,_s,_l=fe(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def sj(seq,line_size=64,alphabet_mode="primary",jr=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=il(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ow(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  p7=(data_bits+7)//8;data_bytes=dict_bytes+p7
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(p7*8-data_bits)).to_bytes(p7,"big")if p7 else b""
  else:
   sym=bytes(p7)
  payload=dictionary+sym;byte_pad=p7*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kX=(f"-----begin {member_name}-----")
  kQ=(f"-----end {member_name}-----")
 else:
  kX=(f"-----BEGIN {member_name}-----")
  kQ=(f"-----END {member_name}-----")
 kW=kX.encode()+eol;kP=kQ.encode()+eol
 tt,mC,stats,lines=j0(payload,alphabet_mode,
  line_size,eol)
 (pk,oV,k3,kG,pI,lU,
  max_line_len,mean_line_len)=stats
 pG=len(lines)
 r6=container_mode in("no_header_footer","header_footer_excluded")
 mX=b""if r6 else kW
 mY=b""if r6 else kP;body=tt+(eol if lines else b"")
 text=mX+body+mY
 split={"header":0 if r6 else 8*len(kX),"header_crlf":0 if
  r6 else 8*len(eol),"literal_chars":8*pk,"percent_triplets"
  :24*oV,"line_crlfs":8*len(eol)*pI,"final_crlf":8*len(eol)
  if lines else 0,"footer":0 if r6 else 8*len(kQ),
  "footer_crlf":0 if r6 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ju=data_bits;kV=total-ju;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not r6:
   if not raw.startswith(kW):
    ok=False
   raw=raw[len(kW):]
   if not raw.endswith(kP):
    ok=False
   raw=raw[:len(raw)-len(kP)]if kP else raw
  i3=raw
  if i3!=body:
   ok=False
  jt=eA(i3,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if jt is None:
   ok=False;jt=b""
  mL=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jt)!=mL:
   ok=False
  if alphabet_mode=="check":
   if len(jt)<4:
    ok=False;jt=b""
   else:
    body,chk=(jt[:-4],jt[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jt=body
  if jt!=payload:
   ok=False
  if len(jt)!=data_bytes:
   ok=False
  fork=jt
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gJ=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gJ-wlit*(t+1)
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
 elements=[];element_bases=[];mB=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mB+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mB))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kV/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kV\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pL=((0,n,"pct",data_mode,n,8*len(kW),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kX,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pG,len(kW),mC,pI,byte_pad,len
  (text),mC,pG,k3,len(kP),len(
  kP),len(text),line_size,data_mode,len(kW),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kX.encode()),tuple(kQ.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kW)),("data_bytes",data_bytes),("lines",
  pG),("encoded_chars",mC),("line_breaks",pI),(
  "space_count",k3),("text_bytes",len(text)),("literal_count",
  pk),("escaped_count",oV),("plus_count",kG),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len))
 return{"total":total,"header":kV,"preamble":kV,
  "payload":ju,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pL,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pI,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kV,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pI,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pI,"archive_pad_bytes":pI,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pG,mC,pI,mC),
  "trailer_hex":(tuple(kP),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kW),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kW),"main_block":len
  (kW),"file_block":len(kW),"archive_block_bytes":len(
  kW)+len(kP),"dir_offset":len(kW),
  "dir_length":pG,"offsets":(len(kW),),"header_bytes":
  kW,"pct_text":text,"space_chars":k3,"pct_data":
  payload,"pct_encoded":tt}
def ij(mode):
 if mode=="offset0200":
  return 0x200
 if mode=="basic":
  return 0
 return 0x100
def ii(data,mode):
 offset=ij(mode)
 return"".join(chr(offset+byte)for byte in data)
def gg(data,mode):
 mapped=ii(data,mode)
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
def eB(data,mode,line_size,eol):
 raw=gg(data,mode);mapped=ii(data,mode)
 basic=sum(1 for ch in mapped if ord(ch)<128);r8=len(mapped)-basic
 tE=raw.count(b"-");i5=raw.find(b"-")
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pI=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(basic,r8,tE,i5,pI,encoded_chars,max(
  phys)if phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def ih(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return eB(data,alphabet_mode,line_size,eol)
def dO(body,mode,line_size,eol,pg):
 if not body:
  return b""if not pg else None
 q8=[];pos=0
 for idx,ln in enumerate(pg):
  th=body[pos:pos+ln]
  if len(th)!=ln:
   return None
  pos+=ln;q8.append(th)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in q8:
  if line_size and len(row)>line_size:
   return None
  if mode!="basic"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(q8)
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
 offset=ij(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=eB(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def pO(seq,line_size=64,alphabet_mode="primary",jr=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=il(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ow(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  p7=(data_bits+7)//8;data_bytes=dict_bytes+p7
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(p7*8-data_bits)).to_bytes(p7,"big")if p7 else b""
  else:
   sym=bytes(p7)
  payload=dictionary+sym;byte_pad=p7*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kX=(f"-----begin {member_name}-----")
  kQ=(f"-----end {member_name}-----")
 else:
  kX=(f"-----BEGIN {member_name}-----")
  kQ=(f"-----END {member_name}-----")
 kW=kX.encode()+eol;kP=kQ.encode()+eol
 tt,mC,stats,lines=ih(payload,alphabet_mode,
  line_size,eol)
 (pk,oV,k3,kG,pI,lU,
  max_line_len,mean_line_len)=stats
 pG=len(lines)
 r6=container_mode in("no_header_footer","header_footer_excluded")
 mX=b""if r6 else kW
 mY=b""if r6 else kP;body=tt+(eol if lines else b"")
 text=mX+body+mY
 split={"header":0 if r6 else 8*len(kX),"header_crlf":0 if
  r6 else 8*len(eol),"punycode_body_chars":8*(mC-
  k3),"delimiter_hyphens":8*k3,"line_crlfs":8*len(eol)*
  pI,"final_crlf":8*len(eol)if lines else 0,"footer":0 if r6
  else 8*len(kQ),"footer_crlf":0 if r6 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ju=data_bits;kV=total-ju;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not r6:
   if not raw.startswith(kW):
    ok=False
   raw=raw[len(kW):]
   if not raw.endswith(kP):
    ok=False
   raw=raw[:len(raw)-len(kP)]if kP else raw
  i3=raw
  if i3!=body:
   ok=False
  jt=dO(i3,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if jt is None:
   ok=False;jt=b""
  mL=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jt)!=mL:
   ok=False
  if alphabet_mode=="check":
   if len(jt)<4:
    ok=False;jt=b""
   else:
    body,chk=(jt[:-4],jt[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jt=body
  if jt!=payload:
   ok=False
  if len(jt)!=data_bytes:
   ok=False
  fork=jt
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gJ=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gJ-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mB=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mB+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mB))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kV/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kV\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pL=((0,n,"puny",data_mode,n,8*len(kW),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kX,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pG,len(kW),mC,pI,byte_pad,len
  (text),mC,pG,k3,len(kP),len(
  kP),len(text),line_size,data_mode,len(kW),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kX.encode()),tuple(kQ.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kW)),("data_bytes",data_bytes),("lines",
  pG),("encoded_chars",mC),("line_breaks",pI),(
  "delimiter_hyphens",k3),("text_bytes",len(text)),(
  "basic_count",pk),("nonbasic_count",oV),(
  "first_hyphen_pos",kG),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":kV,"preamble":kV,
  "payload":ju,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pL,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pI,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kV,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pI,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pI,"archive_pad_bytes":pI,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pG,mC,pI,mC),
  "trailer_hex":(tuple(kP),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kW),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kW),"main_block":len
  (kW),"file_block":len(kW),"archive_block_bytes":len(
  kW)+len(kP),"dir_offset":len(kW),
  "dir_length":pG,"offsets":(len(kW),),"header_bytes":
  kW,"puny_text":text,"hyphen_chars":k3,"puny_data":
  payload,"puny_encoded":tt}
def iw(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("basic","optional"):
  return 0
 return 0x100
def iv(data,mode):
 offset=iw(mode)
 return"".join(chr(offset+byte)for byte in data)
s4=set("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789'(),-./:? \t\r\n")
def ir(ch,mode):
 if mode=="optional":
  return ch in s4
 return ch.encode("utf-7")==ch.encode("ascii","ignore")and ord(ch)<128
def iu(mapped):
 import base64 as _b64;out=bytearray();i=0
 while i<len(mapped):
  ch=mapped[i]
  if ch=="+":
   out+=b"+-";i+=1
  elif ch in s4:
   out+=ch.encode();i+=1
  else:
   j=i
   while j<len(mapped)and mapped[j]not in s4 and mapped[j]!="+":
    j+=1
   raw=mapped[i:j].encode("utf-16-be")
   out+=b"+"+_b64.b64encode(raw).rstrip(b"=")+b"-";i=j
 return bytes(out)
def gm(data,mode):
 mapped=iv(data,mode)
 if mode=="optional":
  return iu(mapped)
 raw=mapped.encode("utf-7")
 if mode=="imap":
  raw=raw.replace(b"/",b",")
 return raw
def ma(raw,mode):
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
def eI(data,mode,line_size,eol):
 raw=gm(data,mode);mapped=iv(data,mode)
 direct=sum(1 for ch in mapped if ir(ch,mode));up=len(mapped)-direct
 starts,terms=ma(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pI=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(direct,up,len(starts),starts[0]if starts else-1,pI,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,len(terms),tuple(starts),tuple(terms))
 return body,encoded_chars,stats,lines
def it(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return eI(data,alphabet_mode,line_size,eol)
def dU(body,mode,line_size,eol,pg):
 if not body:
  return b""if not pg else None
 q8=[];pos=0
 for idx,ln in enumerate(pg):
  th=body[pos:pos+ln]
  if len(th)!=ln:
   return None
  pos+=ln;q8.append(th)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in q8:
  if line_size and len(row)>line_size:
   return None
  if mode not in("basic","optional")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(q8)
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
 offset=iw(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=eI(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def qg(seq,line_size=64,alphabet_mode="primary",jr=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=il(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ow(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  p7=(data_bits+7)//8;data_bytes=dict_bytes+p7
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(p7*8-data_bits)).to_bytes(p7,"big")if p7 else b""
  else:
   sym=bytes(p7)
  payload=dictionary+sym;byte_pad=p7*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kX=(f"-----begin {member_name}-----")
  kQ=(f"-----end {member_name}-----")
 else:
  kX=(f"-----BEGIN {member_name}-----")
  kQ=(f"-----END {member_name}-----")
 kW=kX.encode()+eol;kP=kQ.encode()+eol
 tt,mC,stats,lines=it(payload,alphabet_mode,
  line_size,eol)
 (pk,oV,k3,kG,pI,lU,
  max_line_len,mean_line_len,nW,p4,sO)=stats
 pG=len(lines)
 r6=container_mode in("no_header_footer","header_footer_excluded")
 mX=b""if r6 else kW
 mY=b""if r6 else kP;body=tt+(eol if lines else b"")
 text=mX+body+mY
 split={"header":0 if r6 else 8*len(kX),"header_crlf":0 if
  r6 else 8*len(eol),"utf7_body_chars":8*(mC-k3-
  nW),"shift_starts":8*k3,"shift_terminators":8*
  nW,"line_crlfs":8*len(eol)*pI,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if r6 else 8*len(kQ),
  "footer_crlf":0 if r6 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ju=data_bits;kV=total-ju;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not r6:
   if not raw.startswith(kW):
    ok=False
   raw=raw[len(kW):]
   if not raw.endswith(kP):
    ok=False
   raw=raw[:len(raw)-len(kP)]if kP else raw
  i3=raw
  if i3!=body:
   ok=False
  jt=dU(i3,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if jt is None:
   ok=False;jt=b""
  mL=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jt)!=mL:
   ok=False
  if alphabet_mode=="check":
   if len(jt)<4:
    ok=False;jt=b""
   else:
    body,chk=(jt[:-4],jt[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jt=body
  if jt!=payload:
   ok=False
  if len(jt)!=data_bytes:
   ok=False
  fork=jt
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gJ=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gJ-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mB=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mB+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mB))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kV/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kV\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pL=((0,n,"utf7",data_mode,n,8*len(kW),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kX,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pG,len(kW),mC,pI,byte_pad,len
  (text),mC,pG,k3,len(kP),len(
  kP),len(text),line_size,data_mode,len(kW),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kX.encode()),tuple(kQ.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kW)),("data_bytes",data_bytes),("lines",
  pG),("encoded_chars",mC),("line_breaks",pI),(
  "shift_starts",k3),("text_bytes",len(text)),("direct_count",
  pk),("shifted_count",oV),("first_shift_pos",kG),
  ("max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "shift_terminators",nW),("shift_start_positions",p4),(
  "shift_terminator_positions",sO))
 return{"total":total,"header":kV,"preamble":kV,
  "payload":ju,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pL,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pI,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kV,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pI,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pI,"archive_pad_bytes":pI,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pG,mC,pI,mC),
  "trailer_hex":(tuple(kP),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kW),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kW),"main_block":len
  (kW),"file_block":len(kW),"archive_block_bytes":len(
  kW)+len(kP),"dir_offset":len(kW),
  "dir_length":pG,"offsets":(len(kW),),"header_bytes":
  kW,"utf7_text":text,"shift_chars":k3,"utf7_data":
  payload,"utf7_encoded":tt}
def iq(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("xesc","chrprint"):
  return 0
 return 0x100
def ip(byte,mode):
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
def gl(data,mode):
 return"".join(ip(byte,mode)for byte in data).encode("ascii")
def l9(raw,mode):
 hexset=set(b"0123456789ABCDEFabcdef");dist=[0]*16;esc=0;first= -1;o5=0;i=0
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
    o5+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 op=raw.count(92);u_count=raw.count(117)+raw.count(85)
 if mode=="chrprint":
  u_count=esc
 elif mode in("xesc","html"):
  u_count=0
 other=len(raw)-op-u_count-o5
 return(op,u_count,esc,first,o5,tuple(dist),other)
def eH(data,mode,line_size,eol):
 raw=gl(data,mode)
 (op,u_count,esc,first,o5,dist,other)=l9(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pI=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(op,u_count,esc,first,pI,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,o5,
  dist,other)
 return body,encoded_chars,stats,lines
def io(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return eH(data,alphabet_mode,line_size,eol)
def dT(body,mode,line_size,eol,pg):
 if not body:
  return b""if not pg else None
 q8=[];pos=0
 for idx,ln in enumerate(pg):
  th=body[pos:pos+ln]
  if len(th)!=ln:
   return None
  pos+=ln;q8.append(th)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in q8:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(q8)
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
 back=bytes(out);again,_c,_s,_l=eH(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def qe(seq,line_size=64,alphabet_mode="primary",jr=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=il(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ow(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  p7=(data_bits+7)//8;data_bytes=dict_bytes+p7
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(p7*8-data_bits)).to_bytes(p7,"big")if p7 else b""
  else:
   sym=bytes(p7)
  payload=dictionary+sym;byte_pad=p7*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kX=(f"-----begin {member_name}-----")
  kQ=(f"-----end {member_name}-----")
 else:
  kX=(f"-----BEGIN {member_name}-----")
  kQ=(f"-----END {member_name}-----")
 kW=kX.encode()+eol;kP=kQ.encode()+eol
 tt,mC,stats,lines=io(payload,alphabet_mode,
  line_size,eol)
 (pk,oV,k3,kG,pI,lU,
  max_line_len,mean_line_len,nW,p4,sO)=stats
 pG=len(lines)
 r6=container_mode in("no_header_footer","header_footer_excluded")
 mX=b""if r6 else kW
 mY=b""if r6 else kP;body=tt+(eol if lines else b"")
 text=mX+body+mY
 split={"header":0 if r6 else 8*len(kX),"header_crlf":0 if
  r6 else 8*len(eol),"backslash_chars":8*pk,"u_chars":8*
  oV,"hex_digit_chars":8*nW,"other_body_chars":8*sO,
  "line_crlfs":8*len(eol)*pI,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if r6 else 8*len(kQ),"footer_crlf":0 if
  r6 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ju=data_bits;kV=total-ju;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not r6:
   if not raw.startswith(kW):
    ok=False
   raw=raw[len(kW):]
   if not raw.endswith(kP):
    ok=False
   raw=raw[:len(raw)-len(kP)]if kP else raw
  i3=raw
  if i3!=body:
   ok=False
  jt=dT(i3,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if jt is None:
   ok=False;jt=b""
  mL=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jt)!=mL:
   ok=False
  if alphabet_mode=="check":
   if len(jt)<4:
    ok=False;jt=b""
   else:
    body,chk=(jt[:-4],jt[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jt=body
  if jt!=payload:
   ok=False
  if len(jt)!=data_bytes:
   ok=False
  fork=jt
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gJ=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gJ-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mB=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mB+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mB))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kV/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kV\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pL=((0,n,"uesc",data_mode,n,8*len(kW),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kX,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pG,len(kW),mC,pI,byte_pad,len
  (text),mC,pG,k3,len(kP),len(
  kP),len(text),line_size,data_mode,len(kW),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kX.encode()),tuple(kQ.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kW)),("data_bytes",data_bytes),("lines",
  pG),("encoded_chars",mC),("line_breaks",pI),(
  "escape_count",k3),("text_bytes",len(text)),("backslash_count"
  ,pk),("u_count",oV),("first_escape_pos",kG),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",nW),("hex_digit_distribution",p4),(
  "other_body_chars",sO))
 return{"total":total,"header":kV,"preamble":kV,
  "payload":ju,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pL,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pI,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kV,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pI,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pI,"archive_pad_bytes":pI,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pG,mC,pI,mC),
  "trailer_hex":(tuple(kP),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kW),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kW),"main_block":len
  (kW),"file_block":len(kW),"archive_block_bytes":len(
  kW)+len(kP),"dir_offset":len(kW),
  "dir_length":pG,"offsets":(len(kW),),"header_bytes":
  kW,"uesc_text":text,"escape_chars":k3,"uesc_data":
  payload,"uesc_encoded":tt}
def h8(byte,mode):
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
def gd(data,mode):
 return"".join(h8(byte,mode)for byte in data).encode("ascii")
def gY(mode):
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
def lW(raw,mode):
 dist=[0]*16;ent=0;first= -1;o5=0;amp=0;hash_count=0;x_count=0;semi=0
 pat=gY(mode);i=0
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
     o5+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-amp-hash_count-x_count-o5-semi
 return(amp,hash_count,ent,first,o5,tuple(dist),other,x_count,semi
  )
def ey(data,mode,line_size,eol):
 raw=gd(data,mode)
 (amp,hash_count,ent,first,o5,dist,other,x_count,semi)=lW(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pI=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(amp,hash_count,ent,first,pI,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,o5,dist,
  other,x_count,semi)
 return body,encoded_chars,stats,lines
def h7(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return ey(data,alphabet_mode,line_size,eol)
def dM(body,mode,line_size,eol,pg):
 if not body:
  return b""if not pg else None
 q8=[];pos=0
 for idx,ln in enumerate(pg):
  th=body[pos:pos+ln]
  if len(th)!=ln:
   return None
  pos+=ln;q8.append(th)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in q8:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","css")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(q8)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=gY(mode)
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
 back=bytes(out);again,_c,_s,_l=ey(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def o4(seq,line_size=64,alphabet_mode="primary",jr=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=il(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ow(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  p7=(data_bits+7)//8;data_bytes=dict_bytes+p7
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(p7*8-data_bits)).to_bytes(p7,"big")if p7 else b""
  else:
   sym=bytes(p7)
  payload=dictionary+sym;byte_pad=p7*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kX=(f"-----begin {member_name}-----")
  kQ=(f"-----end {member_name}-----")
 else:
  kX=(f"-----BEGIN {member_name}-----")
  kQ=(f"-----END {member_name}-----")
 kW=kX.encode()+eol;kP=kQ.encode()+eol
 tt,mC,stats,lines=h7(payload,alphabet_mode,
  line_size,eol)
 (pk,oV,k3,kG,pI,lU,
  max_line_len,mean_line_len,nW,p4,sO,x_count,
  nP)=stats
 pG=len(lines)
 r6=container_mode in("no_header_footer","header_footer_excluded")
 mX=b""if r6 else kW
 mY=b""if r6 else kP;body=tt+(eol if lines else b"")
 text=mX+body+mY
 split={"header":0 if r6 else 8*len(kX),"header_crlf":0 if
  r6 else 8*len(eol),"ampersand_chars":8*pk,"hash_chars":8*
  oV,"x_chars":8*x_count,"hex_digit_chars":8*nW,
  "semicolon_chars":8*nP,"other_body_chars":8*sO,
  "line_crlfs":8*len(eol)*pI,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if r6 else 8*len(kQ),"footer_crlf":0 if
  r6 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ju=data_bits;kV=total-ju;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not r6:
   if not raw.startswith(kW):
    ok=False
   raw=raw[len(kW):]
   if not raw.endswith(kP):
    ok=False
   raw=raw[:len(raw)-len(kP)]if kP else raw
  i3=raw
  if i3!=body:
   ok=False
  jt=dM(i3,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if jt is None:
   ok=False;jt=b""
  mL=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jt)!=mL:
   ok=False
  if alphabet_mode=="check":
   if len(jt)<4:
    ok=False;jt=b""
   else:
    body,chk=(jt[:-4],jt[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jt=body
  if jt!=payload:
   ok=False
  if len(jt)!=data_bytes:
   ok=False
  fork=jt
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gJ=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gJ-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mB=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mB+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mB))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kV/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kV\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pL=((0,n,"hent",data_mode,n,8*len(kW),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kX,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pG,len(kW),mC,pI,byte_pad,len
  (text),mC,pG,k3,len(kP),len(
  kP),len(text),line_size,data_mode,len(kW),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kX.encode()),tuple(kQ.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kW)),("data_bytes",data_bytes),("lines",
  pG),("encoded_chars",mC),("line_breaks",pI),(
  "entity_count",k3),("text_bytes",len(text)),("ampersand_count"
  ,pk),("hash_count",oV),("first_entity_pos",kG),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",nW),("hex_digit_distribution",p4),(
  "other_body_chars",sO),("x_count",x_count),("semicolon_count",
  nP),("body_chars",mC))
 return{"total":total,"header":kV,"preamble":kV,
  "payload":ju,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pL,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pI,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kV,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pI,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pI,"archive_pad_bytes":pI,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pG,mC,pI,mC),
  "trailer_hex":(tuple(kP),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kW),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kW),"main_block":len
  (kW),"file_block":len(kW),"archive_block_bytes":len(
  kW)+len(kP),"dir_offset":len(kW),
  "dir_length":pG,"offsets":(len(kW),),"header_bytes":
  kW,"hent_text":text,"entity_chars":k3,"hent_data":
  payload,"hent_encoded":tt}
def jV(byte,mode):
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
def gT(data,mode):
 return"".join(jV(byte,mode)for byte in data).encode("ascii")
def h6(mode):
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
def od(raw,mode):
 dist=[0]*16;ent=0;first= -1;o5=0;op=0;tJ=0;space=0
 pat=h6(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);op+=token.count(92);space+=token.count(32)
   digits=m.group(1);lead=len(digits)-len(digits.lstrip(b"0"));tJ+=lead
   for c in digits:
    o5+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-op-o5-space
 return(op,tJ,ent,first,o5,tuple(dist),other,space,
  o5-tJ)
def e6(data,mode,line_size,eol):
 raw=gT(data,mode)
 (op,tJ,ent,first,o5,dist,other,space,sv)=od(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pI=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(op,tJ,ent,first,pI,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,o5,
  dist,other,space,sv)
 return body,encoded_chars,stats,lines
def jU(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return e6(data,alphabet_mode,line_size,eol)
def ev(body,mode,line_size,eol,pg):
 if not body:
  return b""if not pg else None
 q8=[];pos=0
 for idx,ln in enumerate(pg):
  th=body[pos:pos+ln]
  if len(th)!=ln:
   return None
  pos+=ln;q8.append(th)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in q8:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","minimal","hex4","hex5","hex6space")and row[-
   1:]in(b" ",b"\t"):
   return None
 text=b"".join(q8)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=h6(mode)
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
 back=bytes(out);again,_c,_s,_l=e6(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def rc(seq,line_size=64,alphabet_mode="primary",jr=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=il(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ow(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  p7=(data_bits+7)//8;data_bytes=dict_bytes+p7
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(p7*8-data_bits)).to_bytes(p7,"big")if p7 else b""
  else:
   sym=bytes(p7)
  payload=dictionary+sym;byte_pad=p7*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kX=(f"-----begin {member_name}-----")
  kQ=(f"-----end {member_name}-----")
 else:
  kX=(f"-----BEGIN {member_name}-----")
  kQ=(f"-----END {member_name}-----")
 kW=kX.encode()+eol;kP=kQ.encode()+eol
 tt,mC,stats,lines=jU(payload,alphabet_mode,
  line_size,eol)
 (pk,oV,k3,kG,pI,lU,
  max_line_len,mean_line_len,nW,p4,sO,x_count,
  nP)=stats
 pG=len(lines)
 r6=container_mode in("no_header_footer","header_footer_excluded")
 mX=b""if r6 else kW
 mY=b""if r6 else kP;body=tt+(eol if lines else b"")
 text=mX+body+mY
 split={"header":0 if r6 else 8*len(kX),"header_crlf":0 if
  r6 else 8*len(eol),"backslash_chars":8*pk,
  "leading_zero_hex_digit_chars":8*oV,"other_hex_digit_chars":8*
  nP,"space_chars":8*x_count,"other_body_chars":8*sO,
  "line_crlfs":8*len(eol)*pI,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if r6 else 8*len(kQ),"footer_crlf":0 if
  r6 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ju=data_bits;kV=total-ju;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not r6:
   if not raw.startswith(kW):
    ok=False
   raw=raw[len(kW):]
   if not raw.endswith(kP):
    ok=False
   raw=raw[:len(raw)-len(kP)]if kP else raw
  i3=raw
  if i3!=body:
   ok=False
  jt=ev(i3,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if jt is None:
   ok=False;jt=b""
  mL=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jt)!=mL:
   ok=False
  if alphabet_mode=="check":
   if len(jt)<4:
    ok=False;jt=b""
   else:
    body,chk=(jt[:-4],jt[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jt=body
  if jt!=payload:
   ok=False
  if len(jt)!=data_bytes:
   ok=False
  fork=jt
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gJ=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gJ-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mB=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mB+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mB))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kV/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kV\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pL=((0,n,"css",data_mode,n,8*len(kW),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kX,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pG,len(kW),mC,pI,byte_pad,len
  (text),mC,pG,k3,len(kP),len(
  kP),len(text),line_size,data_mode,len(kW),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kX.encode()),tuple(kQ.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kW)),("data_bytes",data_bytes),("lines",
  pG),("encoded_chars",mC),("line_breaks",pI),(
  "escape_count",k3),("text_bytes",len(text)),("backslash_count"
  ,pk),("leading_zero_hex_digit_count",oV),(
  "first_escape_pos",kG),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",nW),(
  "hex_digit_distribution",p4),("other_body_chars",sO),(
  "space_count",x_count),("other_hex_digit_count",nP),(
  "body_chars",mC))
 return{"total":total,"header":kV,"preamble":kV,
  "payload":ju,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pL,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pI,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kV,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pI,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pI,"archive_pad_bytes":pI,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pG,mC,pI,mC),
  "trailer_hex":(tuple(kP),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kW),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kW),"main_block":len
  (kW),"file_block":len(kW),"archive_block_bytes":len(
  kW)+len(kP),"dir_offset":len(kW),
  "dir_length":pG,"offsets":(len(kW),),"header_bytes":
  kW,"css_text":text,"escape_chars":k3,"css_data":
  payload,"css_encoded":tt}
def l0(byte,mode):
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
def ib(data,mode):
 return"".join(l0(byte,mode)for byte in data).encode("ascii")
def jY(mode):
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
def qP(raw,mode):
 dist=[0]*16;ent=0;first= -1;o5=0;op=0;u_count=0;brace=0;oX=0
 pat=jY(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);op+=token.count(92);u_count+=token.count(117)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    oX+=1
   for c in digits:
    o5+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-op-u_count-brace-o5
 return(op,u_count,ent,first,o5,tuple(dist),other,brace,
  oX)
def ge(data,mode,line_size,eol):
 raw=ib(data,mode)
 (op,u_count,ent,first,o5,dist,other,brace,oX)=qP(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pI=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(op,u_count,ent,first,pI,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,o5,
  dist,other,brace,oX)
 return body,encoded_chars,stats,lines
def lZ(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return ge(data,alphabet_mode,line_size,eol)
def fc(body,mode,line_size,eol,pg):
 if not body:
  return b""if not pg else None
 q8=[];pos=0
 for idx,ln in enumerate(pg):
  th=body[pos:pos+ln]
  if len(th)!=ln:
   return None
  pos+=ln;q8.append(th)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in q8:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(q8)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=jY(mode)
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
 back=bytes(out);again,_c,_s,_l=ge(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def tH(seq,line_size=64,alphabet_mode="primary",jr=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=il(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ow(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  p7=(data_bits+7)//8;data_bytes=dict_bytes+p7
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(p7*8-data_bits)).to_bytes(p7,"big")if p7 else b""
  else:
   sym=bytes(p7)
  payload=dictionary+sym;byte_pad=p7*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kX=(f"-----begin {member_name}-----")
  kQ=(f"-----end {member_name}-----")
 else:
  kX=(f"-----BEGIN {member_name}-----")
  kQ=(f"-----END {member_name}-----")
 kW=kX.encode()+eol;kP=kQ.encode()+eol
 tt,mC,stats,lines=lZ(payload,alphabet_mode,
  line_size,eol)
 (pk,oV,k3,kG,pI,lU,
  max_line_len,mean_line_len,nW,p4,sO,x_count,
  nP)=stats
 pG=len(lines)
 r6=container_mode in("no_header_footer","header_footer_excluded")
 mX=b""if r6 else kW
 mY=b""if r6 else kP;body=tt+(eol if lines else b"")
 text=mX+body+mY
 split={"header":0 if r6 else 8*len(kX),"header_crlf":0 if
  r6 else 8*len(eol),"backslash_chars":8*pk,"u_chars":8*
  oV,"brace_chars":8*x_count,"hex_digit_chars":8*nW,
  "other_body_chars":8*sO,"line_crlfs":8*len(eol)*pI,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if r6 else 8*
  len(kQ),"footer_crlf":0 if r6 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ju=data_bits;kV=total-ju;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not r6:
   if not raw.startswith(kW):
    ok=False
   raw=raw[len(kW):]
   if not raw.endswith(kP):
    ok=False
   raw=raw[:len(raw)-len(kP)]if kP else raw
  i3=raw
  if i3!=body:
   ok=False
  jt=fc(i3,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if jt is None:
   ok=False;jt=b""
  mL=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jt)!=mL:
   ok=False
  if alphabet_mode=="check":
   if len(jt)<4:
    ok=False;jt=b""
   else:
    body,chk=(jt[:-4],jt[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jt=body
  if jt!=payload:
   ok=False
  if len(jt)!=data_bytes:
   ok=False
  fork=jt
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gJ=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gJ-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mB=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mB+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mB))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kV/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kV\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pL=((0,n,"js",data_mode,n,8*len(kW),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kX,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pG,len(kW),mC,pI,byte_pad,len
  (text),mC,pG,k3,len(kP),len(
  kP),len(text),line_size,data_mode,len(kW),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kX.encode()),tuple(kQ.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kW)),("data_bytes",data_bytes),("lines",
  pG),("encoded_chars",mC),("line_breaks",pI),(
  "escape_count",k3),("text_bytes",len(text)),("backslash_count"
  ,pk),("u_count",oV),("first_escape_pos",kG),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",nW),("hex_digit_distribution",p4),(
  "other_body_chars",sO),("brace_count",x_count),(
  "first_hex_digit_one_count",nP),("body_chars",mC))
 return{"total":total,"header":kV,"preamble":kV,
  "payload":ju,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pL,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pI,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kV,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pI,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pI,"archive_pad_bytes":pI,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pG,mC,pI,mC),
  "trailer_hex":(tuple(kP),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kW),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kW),"main_block":len
  (kW),"file_block":len(kW),"archive_block_bytes":len(
  kW)+len(kP),"dir_offset":len(kW),
  "dir_length":pG,"offsets":(len(kW),),"header_bytes":
  kW,"js_text":text,"escape_chars":k3,"js_data":payload
  ,"js_encoded":tt}
def g5(byte,mode):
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
def fm(data,mode):
 return"".join(g5(byte,mode)for byte in data).encode("ascii")
def gj(mode):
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
def j2(raw,mode):
 dist=[0]*16;ent=0;first= -1;o5=0;op=0;x_count=0;brace=0;oX=0
 pat=gj(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);op+=token.count(92);x_count+=token.count(120)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    oX+=1
   for c in digits:
    o5+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-op-x_count-brace-o5
 return(op,x_count,ent,first,o5,tuple(dist),other,brace,
  oX)
def dQ(data,mode,line_size,eol):
 raw=fm(data,mode)
 (op,x_count,ent,first,o5,dist,other,brace,oX)=j2(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pI=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(op,x_count,ent,first,pI,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,o5,
  dist,other,brace,oX)
 return body,encoded_chars,stats,lines
def g4(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dQ(data,alphabet_mode,line_size,eol)
def dx(body,mode,line_size,eol,pg):
 if not body:
  return b""if not pg else None
 q8=[];pos=0
 for idx,ln in enumerate(pg):
  th=body[pos:pos+ln]
  if len(th)!=ln:
   return None
  pos+=ln;q8.append(th)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in q8:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(q8)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=gj(mode)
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
 back=bytes(out);again,_c,_s,_l=dQ(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def nM(seq,line_size=64,alphabet_mode="primary",jr=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=il(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ow(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  p7=(data_bits+7)//8;data_bytes=dict_bytes+p7
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(p7*8-data_bits)).to_bytes(p7,"big")if p7 else b""
  else:
   sym=bytes(p7)
  payload=dictionary+sym;byte_pad=p7*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kX=(f"-----begin {member_name}-----")
  kQ=(f"-----end {member_name}-----")
 else:
  kX=(f"-----BEGIN {member_name}-----")
  kQ=(f"-----END {member_name}-----")
 kW=kX.encode()+eol;kP=kQ.encode()+eol
 tt,mC,stats,lines=g4(payload,alphabet_mode,
  line_size,eol)
 (pk,oV,k3,kG,pI,lU,
  max_line_len,mean_line_len,nW,p4,sO,x_count,
  nP)=stats
 pG=len(lines)
 r6=container_mode in("no_header_footer","header_footer_excluded")
 mX=b""if r6 else kW
 mY=b""if r6 else kP;body=tt+(eol if lines else b"")
 text=mX+body+mY
 split={"header":0 if r6 else 8*len(kX),"header_crlf":0 if
  r6 else 8*len(eol),"backslash_chars":8*pk,"x_chars":8*
  oV,"brace_chars":8*x_count,"hex_digit_chars":8*nW,
  "other_body_chars":8*sO,"line_crlfs":8*len(eol)*pI,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if r6 else 8*
  len(kQ),"footer_crlf":0 if r6 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ju=data_bits;kV=total-ju;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not r6:
   if not raw.startswith(kW):
    ok=False
   raw=raw[len(kW):]
   if not raw.endswith(kP):
    ok=False
   raw=raw[:len(raw)-len(kP)]if kP else raw
  i3=raw
  if i3!=body:
   ok=False
  jt=dx(i3,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if jt is None:
   ok=False;jt=b""
  mL=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jt)!=mL:
   ok=False
  if alphabet_mode=="check":
   if len(jt)<4:
    ok=False;jt=b""
   else:
    body,chk=(jt[:-4],jt[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jt=body
  if jt!=payload:
   ok=False
  if len(jt)!=data_bytes:
   ok=False
  fork=jt
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gJ=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gJ-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mB=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mB+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mB))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kV/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kV\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pL=((0,n,"regex",data_mode,n,8*len(kW),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kX,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pG,len(kW),mC,pI,byte_pad,len
  (text),mC,pG,k3,len(kP),len(
  kP),len(text),line_size,data_mode,len(kW),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kX.encode()),tuple(kQ.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kW)),("data_bytes",data_bytes),("lines",
  pG),("encoded_chars",mC),("line_breaks",pI),(
  "escape_count",k3),("text_bytes",len(text)),("backslash_count"
  ,pk),("x_count",oV),("first_escape_pos",kG),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",nW),("hex_digit_distribution",p4),(
  "other_body_chars",sO),("brace_count",x_count),(
  "first_hex_digit_one_count",nP),("body_chars",mC))
 return{"total":total,"header":kV,"preamble":kV,
  "payload":ju,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pL,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pI,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kV,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pI,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pI,"archive_pad_bytes":pI,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pG,mC,pI,mC),
  "trailer_hex":(tuple(kP),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kW),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kW),"main_block":len
  (kW),"file_block":len(kW),"archive_block_bytes":len(
  kW)+len(kP),"dir_offset":len(kW),
  "dir_length":pG,"offsets":(len(kW),),"header_bytes":
  kW,"regex_text":text,"escape_chars":k3,"regex_data":
  payload,"regex_encoded":tt}
fW={}
def s1(n):
 if n<0x80:
  return 1
 if n<0x4000:
  return 2
 if n<0x200000:
  return 3
 if n<0x10000000:
  return 4
 return min(9,5+(max(0,n.bit_length()-28)+7)//8)
def hX(packed_bytes,n,coder="lzma2",pE="identifiers",bcj
 =False,kI=False,files=1,folders=None,hs=None,
 i6=None):
 if folders is None:
  folders=1;hs=[packed_bytes];i6=[n]
 pack=(1+s1(0)+s1(folders)+1+sum(s1(x)for x in
  hs)+1+1+4*folders+1)
 if coder=="lzma1":
  iR=1+3+s1(5)+5
 elif coder=="copy":
  iR=1+1
 else:
  iR=1+1+s1(1)+1
 if bcj:
  iR+=1+4
 unpack=(1+1+s1(folders)+1+folders*(s1(2 if bcj else 1)+
  iR)+1+sum(s1(x)for x in i6)+(s1(n)if bcj
  else 0)+1+1+4*folders+1)
 if pE=="none":
  name_prop=0;name_bytes=0
 elif pE=="x":
  name_bytes=4;name_prop=1+s1(1+4*files)+1+4*files
 else:
  name_bytes=24;name_prop=1+s1(1+24*files)+1+24*files
 mS=(1+s1(files)+name_prop+(32 if kI else 0)+1)
 total=1+1+pack+unpack+1+mS+1
 return{"bytes":total,"pack":pack,"unpack":unpack,"files":mS,
  "name_bytes":name_bytes,"name_prop":name_prop}
def lv(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,lC=False,sr=4,coder="lzma2",
 container_mode="primary",pE="identifiers",solid=None,bcj=False,
 kI=False):
 seq=list(seq);n=len(seq);distinct=il(set(seq));v=len(distinct)
 wlit=max(1,ow(v))if v else 0
 oO=chunk_size if coder=="lzma2"else max(1,n)
 mr=[seq[i:i+oO]for i in range(0,n,oO)]if n else[];elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;eZ=0
 lit_bits=rep_bits=exp_bits=0;uncomp_bits=0;fE=0;jq=0
 packed_bits=0;mB=0;decoded=[];ok=True;hs=[]
 for ci,chunk in enumerate(mr):
  base=ci*oO;m=len(chunk)
  if coder=="copy":
   payload=m*wlit;pad=(-payload)%8;kV=0;counts["uncompressed_chunk"]+=1
   mB+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    mB))
   element_bases.append(payload)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   uncomp_bits+=payload;jq+=pad;packed_bits+=payload+pad
   hs.append((payload+pad)//8)
   per_chunk.append((ci,m,"copy","copy",0,kV,payload,pad,0))
   decoded.extend(chunk)
   continue
  raw=[];i=0
  while i<m:
   ell,d=l4(chunk,i,window,max_len,overlap,lC)
   i1=ell<min_match
   if lazy and not i1 and i+1<m:
    ro,_dn=l4(chunk,i+1,window,max_len,overlap,lC)
    if ro>=ell+1:
     i1=True
   if i1:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[1,1,1,1]if sr>0 else[];tokens=[];nX=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=2+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    rJ=ow(ell)
    if sr>0 and arg in ring:
     slot=ring.index(arg);charge=4+rJ;tkind="rep_match"
    else:
     slot= -1;charge=20+rJ;tkind="explicit_match"
    if sr>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[sr:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   nX+=charge
  if coder=="lzma1":
   choice="lzma";kV=0;payload=nX+32;pad=(-payload)%8;um=0
   reset="lzma1"
  else:
   ji=nX+32;rV=(-ji)%8;gN=m*wlit
   n0=(-gN)%8
   if 48+ji+rV<=24+gN+n0:
    choice="lzma"
   else:
    choice="uncompressed"
   um=(24+gN+n0-(48+ji+rV))
   if choice=="lzma":
    kV=48;payload=ji;pad=rV;reset="dict+state+props"
   else:
    kV=24;payload=gN;pad=n0;reset="uncompressed"
    um= -um
  chunk_headers+=kV;jq+=pad;packed_bits+=kV+payload+pad
  hs.append((kV+payload+pad+8)//8 if solid==
   "nonsolid"else 0)
  counts[choice+"_chunk"]+=1
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   kV,payload,pad,um))
  if choice=="lzma":
   eZ+=nX;fE+=32
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1
    if tkind=="literal":
     lit_bits+=charge
    elif tkind=="rep_match":
     rep_bits+=charge
    else:
     exp_bits+=charge
    mB+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,mB))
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
   uncomp_bits+=payload;mB+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    mB))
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
 if solid=="nonsolid"and len(mr)>1:
  end_control=8*len(mr)
 packed_bits+=end_control;packed_bytes=packed_bits//8;files=1
 if solid in("solid","nonsolid"):
  files=max(1,-(-n//4096))if n else 1
 if solid=="nonsolid":
  meta=hX(packed_bytes,n,coder=coder,pE=pE,bcj=
   bcj,kI=kI,files=files,folders=len(mr)or 1,
   hs=hs or[0],i6=[len(c)for c in
   mr]or[0])
 else:
  meta=hX(packed_bytes,n,coder=coder,pE=pE,bcj=
   bcj,kI=kI,files=files)
 signature=256;hC=8*meta["bytes"]
 if container_mode=="encoded_header":
  tB=meta["bytes"];hv=24+8*tB+8
  enc=hX(hv//8,tB);oR=1+enc["pack"]+enc["unpack"]+1
  hC=8*oR+hv
  meta=dict(meta,bytes=oR,encoded_header_packed=hv)
 elif container_mode=="no_signature":
  signature=0
 elif container_mode=="no_metadata":
  hC=0
 elif container_mode=="no_container":
  signature=0;hC=0
 hQ=eZ+uncomp_bits
 split={"signature":signature,"metadata":hC,"chunk_headers":
  chunk_headers,"tokens":hQ,"end_marker":fE,
  "padding":jq,"end_control":end_control}
 total=sum(split.values());payload=hQ+fE;header=total-payload
 fixed=total-hQ
 if n:
  per=fixed/n
  for t in range(n):
   allocated[t]+=per
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(mr),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"packed_bits":packed_bits,"packed_bytes":
  packed_bytes,"metadata":meta,"lit_bits":lit_bits,"rep_bits":rep_bits,
  "exp_bits":exp_bits,"uncomp_bits":uncomp_bits,"files":files,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
fW={}
def g7(byte,mode):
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
def fn(data,mode):
 return"".join(g7(byte,mode)for byte in data).encode("ascii")
def gk(mode):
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
def j3(raw,mode):
 dist=[0]*16;ent=0;first= -1;o5=0;dollar=0;quote=0;op=0;u_count=0
 zero=0;one=0;pat=gk(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);op+=token.count(92);u_count+=token.count(117)
   rest=token.replace(digits,b"",1);zero+=rest.count(48);one+=rest.count(49)
   for c in digits:
    o5+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-op-u_count-zero-one-o5
 return(dollar,quote,op,u_count,zero,one,ent,first,o5,tuple
  (dist),other)
def dR(data,mode,line_size,eol):
 raw=fn(data,mode)
 (dollar,quote,op,u_count,zero,one,ent,first,o5,dist,other)\
  =j3(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pI=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,op,u_count,zero,one,ent,first,pI,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,o5,dist,other)
 return body,encoded_chars,stats,lines
def g6(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dR(data,alphabet_mode,line_size,eol)
def dy(body,mode,line_size,eol,pg):
 if not body:
  return b""if not pg else None
 q8=[];pos=0
 for idx,ln in enumerate(pg):
  th=body[pos:pos+ln]
  if len(th)!=ln:
   return None
  pos+=ln;q8.append(th)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in q8:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(q8)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=gk(mode)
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
 back=bytes(out);again,_c,_s,_l=dR(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def nR(seq,line_size=64,alphabet_mode="primary",jr=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=il(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ow(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  p7=(data_bits+7)//8;data_bytes=dict_bytes+p7
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(p7*8-data_bits)).to_bytes(p7,"big")if p7 else b""
  else:
   sym=bytes(p7)
  payload=dictionary+sym;byte_pad=p7*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kX=(f"-----begin {member_name}-----")
  kQ=(f"-----end {member_name}-----")
 else:
  kX=(f"-----BEGIN {member_name}-----")
  kQ=(f"-----END {member_name}-----")
 kW=kX.encode()+eol;kP=kQ.encode()+eol
 tt,mC,stats,lines=g6(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,pk,u_count,zero_count,one_count,
  k3,kG,pI,lU,max_line_len,mean_line_len
  ,nW,p4,sO)=stats
 pG=len(lines)
 r6=container_mode in("no_header_footer","header_footer_excluded")
 mX=b""if r6 else kW
 mY=b""if r6 else kP;body=tt+(eol if lines else b"")
 text=mX+body+mY
 split={"header":0 if r6 else 8*len(kX),"header_crlf":0 if
  r6 else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*pk,"u_chars":8*u_count,
  "zero_chars":8*zero_count,"one_chars":8*one_count,"hex_digit_chars":8*
  nW,"other_body_chars":8*sO,"line_crlfs":8*len(eol)*
  pI,"final_crlf":8*len(eol)if lines else 0,"footer":0 if r6
  else 8*len(kQ),"footer_crlf":0 if r6 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ju=data_bits;kV=total-ju;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not r6:
   if not raw.startswith(kW):
    ok=False
   raw=raw[len(kW):]
   if not raw.endswith(kP):
    ok=False
   raw=raw[:len(raw)-len(kP)]if kP else raw
  i3=raw
  if i3!=body:
   ok=False
  jt=dy(i3,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if jt is None:
   ok=False;jt=b""
  mL=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jt)!=mL:
   ok=False
  if alphabet_mode=="check":
   if len(jt)<4:
    ok=False;jt=b""
   else:
    body,chk=(jt[:-4],jt[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jt=body
  if jt!=payload:
   ok=False
  if len(jt)!=data_bytes:
   ok=False
  fork=jt
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gJ=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gJ-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mB=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mB+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mB))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kV/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kV\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pL=((0,n,"shell",data_mode,n,8*len(kW),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kX,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pG,len(kW),mC,pI,byte_pad,len
  (text),mC,pG,k3,len(kP),len(
  kP),len(text),line_size,data_mode,len(kW),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kX.encode()),tuple(kQ.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kW)),("data_bytes",data_bytes),("lines",
  pG),("encoded_chars",mC),("line_breaks",pI),(
  "escape_count",k3),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",pk)
  ,("u_count",u_count),("zero_count",zero_count),("one_count",one_count),
  ("first_escape_pos",kG),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",nW),(
  "hex_digit_distribution",p4),("other_body_chars",sO),(
  "body_chars",mC))
 return{"total":total,"header":kV,"preamble":kV,
  "payload":ju,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pL,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pI,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kV,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pI,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pI,"archive_pad_bytes":pI,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pG,mC,pI,mC),
  "trailer_hex":(tuple(kP),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kW),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kW),"main_block":len
  (kW),"file_block":len(kW),"archive_block_bytes":len(
  kW)+len(kP),"dir_offset":len(kW),
  "dir_length":pG,"offsets":(len(kW),),"header_bytes":
  kW,"shell_text":text,"escape_chars":k3,"shell_data":
  payload,"shell_encoded":tt}
h0=("primary","boundary","check","minimal","twodigit",
 "chrprint")
def g2(byte,mode):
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
def fd(data,mode):
 return"".join(g2(byte,mode)for byte in data).encode("ascii")
def gf(mode):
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
def jZ(raw,mode):
 nG=mode in h0;dist=[0]*(8 if nG else 16);ent=0;first= -1
 dollar=0;quote=0;op=0;u_count=0;x_count=0;k8=0;o5=0
 pat=gf(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);op+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if nG:
    k8+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    o5+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-op-u_count-x_count-k8-o5
 return(dollar,quote,op,u_count,x_count,k8,ent,first,
  o5,tuple(dist),other)
def dN(data,mode,line_size,eol):
 raw=fd(data,mode)
 (dollar,quote,op,u_count,x_count,k8,ent,first,o5,
  dist,other)=jZ(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=g2(byte,mode).encode("ascii")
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
 pI=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,op,u_count,x_count,k8,ent,first,
  pI,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,o5,dist,other)
 return body,encoded_chars,stats,lines
def g1(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dN(data,alphabet_mode,line_size,eol)
def dr(body,mode,line_size,eol,pg):
 if not body:
  return b""if not pg else None
 q8=[];pos=0
 for idx,ln in enumerate(pg):
  th=body[pos:pos+ln]
  if len(th)!=ln:
   return None
  pos+=ln;q8.append(th)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in q8:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(q8)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=gf(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in h0:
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
 back=bytes(out);again,_c,_s,_l=dN(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def nF(seq,line_size=64,alphabet_mode="primary",jr=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=il(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ow(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  p7=(data_bits+7)//8;data_bytes=dict_bytes+p7
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(p7*8-data_bits)).to_bytes(p7,"big")if p7 else b""
  else:
   sym=bytes(p7)
  payload=dictionary+sym;byte_pad=p7*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kX=(f"-----begin {member_name}-----")
  kQ=(f"-----end {member_name}-----")
 else:
  kX=(f"-----BEGIN {member_name}-----")
  kQ=(f"-----END {member_name}-----")
 kW=kX.encode()+eol;kP=kQ.encode()+eol
 tt,mC,stats,lines=g1(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,pk,u_count,x_count,octal_digit_count,
  k3,kG,pI,lU,max_line_len,mean_line_len
  ,nW,p4,sO)=stats
 pG=len(lines)
 r6=container_mode in("no_header_footer","header_footer_excluded")
 mX=b""if r6 else kW
 mY=b""if r6 else kP;body=tt+(eol if lines else b"")
 text=mX+body+mY
 split={"header":0 if r6 else 8*len(kX),"header_crlf":0 if
  r6 else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*pk,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  nW,"other_body_chars":8*sO,"line_crlfs":8*len(eol)*
  pI,"final_crlf":8*len(eol)if lines else 0,"footer":0 if r6
  else 8*len(kQ),"footer_crlf":0 if r6 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ju=data_bits;kV=total-ju;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not r6:
   if not raw.startswith(kW):
    ok=False
   raw=raw[len(kW):]
   if not raw.endswith(kP):
    ok=False
   raw=raw[:len(raw)-len(kP)]if kP else raw
  i3=raw
  if i3!=body:
   ok=False
  jt=dr(i3,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if jt is None:
   ok=False;jt=b""
  mL=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jt)!=mL:
   ok=False
  if alphabet_mode=="check":
   if len(jt)<4:
    ok=False;jt=b""
   else:
    body,chk=(jt[:-4],jt[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jt=body
  if jt!=payload:
   ok=False
  if len(jt)!=data_bytes:
   ok=False
  fork=jt
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gJ=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gJ-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mB=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mB+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mB))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kV/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kV\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pL=((0,n,"octal",data_mode,n,8*len(kW),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kX,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pG,len(kW),mC,pI,byte_pad,len
  (text),mC,pG,k3,len(kP),len(
  kP),len(text),line_size,data_mode,len(kW),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kX.encode()),tuple(kQ.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kW)),("data_bytes",data_bytes),("lines",
  pG),("encoded_chars",mC),("line_breaks",pI),(
  "escape_count",k3),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",pk)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",kG),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  nW),("digit_distribution",p4),("other_body_chars",
  sO),("body_chars",mC))
 return{"total":total,"header":kV,"preamble":kV,
  "payload":ju,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pL,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pI,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kV,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pI,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pI,"archive_pad_bytes":pI,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pG,mC,pI,mC),
  "trailer_hex":(tuple(kP),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kW),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kW),"main_block":len
  (kW),"file_block":len(kW),"archive_block_bytes":len(
  kW)+len(kP),"dir_offset":len(kW),
  "dir_length":pG,"offsets":(len(kW),),"header_bytes":
  kW,"octal_text":text,"escape_chars":k3,"octal_data":
  payload,"octal_encoded":tt}
er=("octalesc",)
def jX(byte,mode):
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
def gZ(data,mode):
 return"".join(jX(byte,mode)for byte in data).encode("ascii")
def h9(mode):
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
def og(raw,mode):
 nG=mode in er;dist=[0]*(8 if nG else 16);ent=0
 first= -1;dollar=0;quote=0;op=0;u_count=0;x_count=0;k8=0;o5=0
 pat=h9(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);op+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if nG:
    k8+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    o5+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-op-u_count-x_count-k8-o5
 return(dollar,quote,op,u_count,x_count,k8,ent,first,
  o5,tuple(dist),other)
def fa(data,mode,line_size,eol):
 raw=gZ(data,mode)
 (dollar,quote,op,u_count,x_count,k8,ent,first,o5,
  dist,other)=og(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=jX(byte,mode).encode("ascii")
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
 pI=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,op,u_count,x_count,k8,ent,first,
  pI,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,o5,dist,other)
 return body,encoded_chars,stats,lines
def jW(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return fa(data,alphabet_mode,line_size,eol)
def ez(body,mode,line_size,eol,pg):
 if not body:
  return b""if not pg else None
 q8=[];pos=0
 for idx,ln in enumerate(pg):
  th=body[pos:pos+ln]
  if len(th)!=ln:
   return None
  pos+=ln;q8.append(th)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in q8:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(q8)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=h9(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in er:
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
 back=bytes(out);again,_c,_s,_l=fa(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def rA(seq,line_size=64,alphabet_mode="primary",jr=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=il(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ow(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  p7=(data_bits+7)//8;data_bytes=dict_bytes+p7
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(p7*8-data_bits)).to_bytes(p7,"big")if p7 else b""
  else:
   sym=bytes(p7)
  payload=dictionary+sym;byte_pad=p7*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kX=(f"-----begin {member_name}-----")
  kQ=(f"-----end {member_name}-----")
 else:
  kX=(f"-----BEGIN {member_name}-----")
  kQ=(f"-----END {member_name}-----")
 kW=kX.encode()+eol;kP=kQ.encode()+eol
 tt,mC,stats,lines=jW(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,pk,u_count,x_count,octal_digit_count,
  k3,kG,pI,lU,max_line_len,mean_line_len
  ,nW,p4,sO)=stats
 pG=len(lines)
 r6=container_mode in("no_header_footer","header_footer_excluded")
 mX=b""if r6 else kW
 mY=b""if r6 else kP;body=tt+(eol if lines else b"")
 text=mX+body+mY
 split={"header":0 if r6 else 8*len(kX),"header_crlf":0 if
  r6 else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*pk,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  nW,"other_body_chars":8*sO,"line_crlfs":8*len(eol)*
  pI,"final_crlf":8*len(eol)if lines else 0,"footer":0 if r6
  else 8*len(kQ),"footer_crlf":0 if r6 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ju=data_bits;kV=total-ju;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not r6:
   if not raw.startswith(kW):
    ok=False
   raw=raw[len(kW):]
   if not raw.endswith(kP):
    ok=False
   raw=raw[:len(raw)-len(kP)]if kP else raw
  i3=raw
  if i3!=body:
   ok=False
  jt=ez(i3,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if jt is None:
   ok=False;jt=b""
  mL=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jt)!=mL:
   ok=False
  if alphabet_mode=="check":
   if len(jt)<4:
    ok=False;jt=b""
   else:
    body,chk=(jt[:-4],jt[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jt=body
  if jt!=payload:
   ok=False
  if len(jt)!=data_bytes:
   ok=False
  fork=jt
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gJ=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gJ-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mB=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mB+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mB))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kV/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kV\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pL=((0,n,"hex",data_mode,n,8*len(kW),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kX,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pG,len(kW),mC,pI,byte_pad,len
  (text),mC,pG,k3,len(kP),len(
  kP),len(text),line_size,data_mode,len(kW),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kX.encode()),tuple(kQ.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kW)),("data_bytes",data_bytes),("lines",
  pG),("encoded_chars",mC),("line_breaks",pI),(
  "escape_count",k3),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",pk)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",kG),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  nW),("digit_distribution",p4),("other_body_chars",
  sO),("body_chars",mC))
 return{"total":total,"header":kV,"preamble":kV,
  "payload":ju,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pL,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pI,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kV,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pI,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pI,"archive_pad_bytes":pI,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pG,mC,pI,mC),
  "trailer_hex":(tuple(kP),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kW),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kW),"main_block":len
  (kW),"file_block":len(kW),"archive_block_bytes":len(
  kW)+len(kP),"dir_offset":len(kW),
  "dir_length":pG,"offsets":(len(kW),),"header_bytes":
  kW,"hex_text":text,"escape_chars":k3,"hex_data":
  payload,"hex_encoded":tt}
gQ=("primary","boundary","check","minimal","prefix0b",
 "grouped","chrprint")
c6=("octalesc",)
def gb(byte,mode):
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
def eu(data,mode):
 return"".join(gb(byte,mode)for byte in data).encode("ascii")
def e4(mode):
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
def f9(m,mode):
 if mode=="grouped":
  return m.group(1)+m.group(2)
 return m.group(1)
def h4(raw,mode):
 kn=mode in gQ;nG=mode in c6
 if kn:
  dist=[0]*2
 elif nG:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;b_count=0;one_count=0;op=0;zero_count=0;x_count=0
 k8=0;o5=0;iK=0;pat=e4(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=f9(m,mode);b_count+=token.count(98)
   op+=token.count(92);x_count+=token.count(120)
   if kn:
    iK+=len(digits);zero_count+=digits.count(48)
    one_count+=digits.count(49);dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif nG:
    k8+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    o5+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-b_count-one_count-op-zero_count-x_count-k8\
  -o5
 return(b_count,one_count,op,zero_count,x_count,k8,ent,
  first,o5,tuple(dist),other,iK)
def do(data,mode,line_size,eol):
 raw=eu(data,mode)
 (b_count,one_count,op,zero_count,x_count,k8,ent,first,
  o5,dist,other,iK)=h4(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=gb(byte,mode).encode("ascii")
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
 pI=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(b_count,one_count,op,zero_count,x_count,k8,ent,
  first,pI,encoded_chars,max(phys)if phys else 0,round(sum(phys)/
  len(phys),12)if phys else 0.0,o5,dist,other,iK)
 return body,encoded_chars,stats,lines
def ga(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return do(data,alphabet_mode,line_size,eol)
def c7(body,mode,line_size,eol,pg):
 if not body:
  return b""if not pg else None
 q8=[];pos=0
 for idx,ln in enumerate(pg):
  th=body[pos:pos+ln]
  if len(th)!=ln:
   return None
  pos+=ln;q8.append(th)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in q8:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(q8)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=e4(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=f9(m,mode)
   if mode in gQ:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in c6:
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
 back=bytes(out);again,_c,_s,_l=do(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def km(seq,line_size=64,alphabet_mode="primary",jr=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=il(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ow(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  p7=(data_bits+7)//8;data_bytes=dict_bytes+p7
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(p7*8-data_bits)).to_bytes(p7,"big")if p7 else b""
  else:
   sym=bytes(p7)
  payload=dictionary+sym;byte_pad=p7*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kX=(f"-----begin {member_name}-----")
  kQ=(f"-----end {member_name}-----")
 else:
  kX=(f"-----BEGIN {member_name}-----")
  kQ=(f"-----END {member_name}-----")
 kW=kX.encode()+eol;kP=kQ.encode()+eol
 tt,mC,stats,lines=ga(payload,alphabet_mode,
  line_size,eol)
 (b_count,one_count,pk,zero_count,x_count,octal_digit_count,
  k3,kG,pI,lU,max_line_len,mean_line_len
  ,nW,p4,sO,binary_digit_count)=stats
 pG=len(lines)
 r6=container_mode in("no_header_footer","header_footer_excluded")
 mX=b""if r6 else kW
 mY=b""if r6 else kP;body=tt+(eol if lines else b"")
 text=mX+body+mY
 split={"header":0 if r6 else 8*len(kX),"header_crlf":0 if
  r6 else 8*len(eol),"b_chars":8*b_count,"one_bit_chars":8*
  one_count,"backslash_chars":8*pk,"zero_bit_chars":8*zero_count,
  "x_chars":8*x_count,"octal_digit_chars":8*octal_digit_count,
  "hex_digit_chars":8*nW,"other_body_chars":8*sO,
  "line_crlfs":8*len(eol)*pI,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if r6 else 8*len(kQ),"footer_crlf":0 if
  r6 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ju=data_bits;kV=total-ju;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not r6:
   if not raw.startswith(kW):
    ok=False
   raw=raw[len(kW):]
   if not raw.endswith(kP):
    ok=False
   raw=raw[:len(raw)-len(kP)]if kP else raw
  i3=raw
  if i3!=body:
   ok=False
  jt=c7(i3,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if jt is None:
   ok=False;jt=b""
  mL=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jt)!=mL:
   ok=False
  if alphabet_mode=="check":
   if len(jt)<4:
    ok=False;jt=b""
   else:
    body,chk=(jt[:-4],jt[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jt=body
  if jt!=payload:
   ok=False
  if len(jt)!=data_bytes:
   ok=False
  fork=jt
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gJ=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gJ-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mB=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mB+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mB))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kV/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kV\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pL=((0,n,"binary",data_mode,n,8*len(kW),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kX,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pG,len(kW),mC,pI,byte_pad,len
  (text),mC,pG,k3,len(kP),len(
  kP),len(text),line_size,data_mode,len(kW),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kX.encode()),tuple(kQ.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kW)),("data_bytes",data_bytes),("lines",
  pG),("encoded_chars",mC),("line_breaks",pI),(
  "escape_count",k3),("text_bytes",len(text)),("b_count",b_count
  ),("one_count",one_count),("backslash_count",pk),("zero_count",
  zero_count),("x_count",x_count),("octal_digit_count",octal_digit_count)
  ,("first_escape_pos",kG),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",nW),(
  "digit_distribution",p4),("other_body_chars",sO),(
  "body_chars",mC),("binary_digit_count",binary_digit_count))
 return{"total":total,"header":kV,"preamble":kV,
  "payload":ju,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pL,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pI,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kV,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pI,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pI,"archive_pad_bytes":pI,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pG,mC,pI,mC),
  "trailer_hex":(tuple(kP),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kW),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kW),"main_block":len
  (kW),"file_block":len(kW),"archive_block_bytes":len(
  kW)+len(kP),"dir_offset":len(kW),
  "dir_length":pG,"offsets":(len(kW),),"header_bytes":
  kW,"binary_text":text,"escape_chars":k3,"binary_data"
  :payload,"binary_encoded":tt}
fS=("primary","boundary","check","minimal","chrprint")
cK=("primary","boundary","check","minimal","chrprint",
 "dent")
cw=("binesc",)
cL=("octalesc",)
def e9(byte,mode):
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
def dK(data,mode):
 return"".join(e9(byte,mode)for byte in data).encode("ascii"
  )
def ew(mode):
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
def e7(m,mode):
 return m.group(1)
def gU(raw,mode):
 iX=mode in cK;kn=mode in cw
 nG=mode in cL
 if iX:
  dist=[0]*10
 elif kn:
  dist=[0]*2
 elif nG:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;d_count=0;decimal_digit_count=0;op=0;binary_digit_count=0
 x_count=0;k8=0;o5=0;pat=ew(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=e7(m,mode);d_count+=token.count(100)
   op+=token.count(92);x_count+=token.count(120)
   if iX:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif kn:
    binary_digit_count+=len(digits);dist[0]+=digits.count(48)
    dist[1]+=digits.count(49)
   elif nG:
    k8+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    o5+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-d_count-decimal_digit_count-op-binary_digit_count-x_count\
  -k8-o5
 total_digit_count=decimal_digit_count+binary_digit_count+k8+o5
 return(d_count,decimal_digit_count,op,binary_digit_count,x_count,
  k8,ent,first,o5,tuple(dist),other,total_digit_count)
def c8(data,mode,line_size,eol):
 raw=dK(data,mode)
 (d_count,decimal_digit_count,op,binary_digit_count,x_count,
  k8,ent,first,o5,dist,other,total_digit_count)=gU(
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
 pI=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(d_count,decimal_digit_count,op,binary_digit_count,x_count,
  k8,ent,first,pI,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,o5,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def e8(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return c8(data,alphabet_mode,line_size,eol)
def cQ(body,mode,line_size,eol,pg):
 if not body:
  return b""if not pg else None
 q8=[];pos=0
 for idx,ln in enumerate(pg):
  th=body[pos:pos+ln]
  if len(th)!=ln:
   return None
  pos+=ln;q8.append(th)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in q8:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(q8)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=ew(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=e7(m,mode)
   if mode in fS:
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in cw:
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
 back=bytes(out);again,_c,_s,_l=c8(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def iW(seq,line_size=64,alphabet_mode="primary",jr=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=il(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ow(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  p7=(data_bits+7)//8;data_bytes=dict_bytes+p7
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(p7*8-data_bits)).to_bytes(p7,"big")if p7 else b""
  else:
   sym=bytes(p7)
  payload=dictionary+sym;byte_pad=p7*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kX=(f"-----begin {member_name}-----")
  kQ=(f"-----end {member_name}-----")
 else:
  kX=(f"-----BEGIN {member_name}-----")
  kQ=(f"-----END {member_name}-----")
 kW=kX.encode()+eol;kP=kQ.encode()+eol
 tt,mC,stats,lines=e8(payload,alphabet_mode,
  line_size,eol)
 (d_count,decimal_digit_count,pk,binary_digit_count,x_count,
  octal_digit_count,k3,kG,pI,lU,
  max_line_len,mean_line_len,nW,p4,sO,
  total_digit_count)=stats
 pG=len(lines)
 r6=container_mode in("no_header_footer","header_footer_excluded")
 mX=b""if r6 else kW
 mY=b""if r6 else kP;body=tt+(eol if lines else b"")
 text=mX+body+mY
 split={"header":0 if r6 else 8*len(kX),"header_crlf":0 if
  r6 else 8*len(eol),"d_chars":8*d_count,"decimal_digit_chars":8*
  decimal_digit_count,"backslash_chars":8*pk,"binary_digit_chars":
  8*binary_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*nW,"other_body_chars":8*
  sO,"line_crlfs":8*len(eol)*pI,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if r6 else 8*len(kQ),
  "footer_crlf":0 if r6 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ju=data_bits;kV=total-ju;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not r6:
   if not raw.startswith(kW):
    ok=False
   raw=raw[len(kW):]
   if not raw.endswith(kP):
    ok=False
   raw=raw[:len(raw)-len(kP)]if kP else raw
  i3=raw
  if i3!=body:
   ok=False
  jt=cQ(i3,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if jt is None:
   ok=False;jt=b""
  mL=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jt)!=mL:
   ok=False
  if alphabet_mode=="check":
   if len(jt)<4:
    ok=False;jt=b""
   else:
    body,chk=(jt[:-4],jt[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jt=body
  if jt!=payload:
   ok=False
  if len(jt)!=data_bytes:
   ok=False
  fork=jt
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gJ=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gJ-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mB=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mB+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mB))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kV/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kV\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pL=((0,n,"decimal",data_mode,n,8*len(kW),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kX,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pG,len(kW),mC,pI,byte_pad,len
  (text),mC,pG,k3,len(kP),len(
  kP),len(text),line_size,data_mode,len(kW),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kX.encode()),tuple(kQ.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kW)),("data_bytes",data_bytes),("lines",
  pG),("encoded_chars",mC),("line_breaks",pI),(
  "escape_count",k3),("text_bytes",len(text)),("d_count",d_count
  ),("decimal_digit_count",decimal_digit_count),("backslash_count",
  pk),("binary_digit_count",binary_digit_count),("x_count",x_count
  ),("octal_digit_count",octal_digit_count),("first_escape_pos",
  kG),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",nW),("digit_distribution",
  p4),("other_body_chars",sO),("body_chars",mC),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":kV,"preamble":kV,
  "payload":ju,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pL,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pI,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kV,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pI,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pI,"archive_pad_bytes":pI,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pG,mC,pI,mC),
  "trailer_hex":(tuple(kP),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kW),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kW),"main_block":len
  (kW),"file_block":len(kW),"archive_block_bytes":len(
  kW)+len(kP),"dir_offset":len(kW),
  "dir_length":pG,"offsets":(len(kW),),"header_bytes":
  kW,"decimal_text":text,"escape_chars":k3,
  "decimal_data":payload,"decimal_encoded":tt}
fZ=("primary","boundary","check","minimal","chrprint")
cO=("primary","boundary","check","minimal","chrprint")
b7=("descesc","dent")
cy=("binesc",)
cP=("octalesc",)
def fo(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def eF(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def fq(byte,mode):
 if mode=="minimal":
  return"\\t"+eF(byte)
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
  return"\\t"+fo(byte)
 return"\\t"+fo(byte)
def dS(data,mode):
 return"".join(fq(byte,mode)for byte in data).encode("ascii"
  )
def eG(mode):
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
def dz(m,mode):
 return m.group(1)
def g9(raw,mode):
 jI=mode in cO
 iX=mode in b7
 kn=mode in cy;nG=mode in cP
 if jI:
  dist=[0]*3
 elif iX:
  dist=[0]*10
 elif kn:
  dist=[0]*2
 elif nG:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;t_count=0;ternary_digit_count=0;op=0;decimal_digit_count=0
 x_count=0;k8=0;o5=0;pat=eG(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=dz(m,mode)
   t_count+=token.count(116);op+=token.count(92);x_count+=token.count(120)
   if jI:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif iX:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif kn:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif nG:
    k8+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    o5+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-t_count-ternary_digit_count-op-decimal_digit_count\
  -x_count-k8-o5
 total_digit_count=ternary_digit_count+decimal_digit_count+k8+o5
 return(t_count,ternary_digit_count,op,decimal_digit_count,x_count
  ,k8,ent,first,o5,tuple(dist),other,total_digit_count)
def dd(data,mode,line_size,eol):
 raw=dS(data,mode)
 (t_count,ternary_digit_count,op,decimal_digit_count,x_count,
  k8,ent,first,o5,dist,other,total_digit_count)=g9(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=fq(byte,mode).encode("ascii")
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
 pI=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(t_count,ternary_digit_count,op,decimal_digit_count,x_count
  ,k8,ent,first,pI,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,o5,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def fp(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dd(data,alphabet_mode,line_size,eol)
def cT(body,mode,line_size,eol,pg):
 if not body:
  return b""if not pg else None
 q8=[];pos=0
 for idx,ln in enumerate(pg):
  th=body[pos:pos+ln]
  if len(th)!=ln:
   return None
  pos+=ln;q8.append(th)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in q8:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(q8)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=eG(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=dz(m,mode)
   if mode in fZ:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in cy:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in cP:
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
 back=bytes(out);again,_c,_s,_l=dd(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def jH(seq,line_size=64,alphabet_mode="primary",jr=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=il(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ow(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  p7=(data_bits+7)//8;data_bytes=dict_bytes+p7
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(p7*8-data_bits)).to_bytes(p7,"big")if p7 else b""
  else:
   sym=bytes(p7)
  payload=dictionary+sym;byte_pad=p7*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kX=(f"-----begin {member_name}-----")
  kQ=(f"-----end {member_name}-----")
 else:
  kX=(f"-----BEGIN {member_name}-----")
  kQ=(f"-----END {member_name}-----")
 kW=kX.encode()+eol;kP=kQ.encode()+eol
 tt,mC,stats,lines=fp(payload,alphabet_mode,
  line_size,eol)
 (t_count,ternary_digit_count,pk,decimal_digit_count,x_count,
  octal_digit_count,k3,kG,pI,lU,
  max_line_len,mean_line_len,nW,p4,sO,
  total_digit_count)=stats
 pG=len(lines)
 r6=container_mode in("no_header_footer","header_footer_excluded")
 mX=b""if r6 else kW
 mY=b""if r6 else kP;body=tt+(eol if lines else b"")
 text=mX+body+mY
 split={"header":0 if r6 else 8*len(kX),"header_crlf":0 if
  r6 else 8*len(eol),"t_chars":8*t_count,"ternary_digit_chars":8*
  ternary_digit_count,"backslash_chars":8*pk,"decimal_digit_chars"
  :8*decimal_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*nW,"other_body_chars":8*
  sO,"line_crlfs":8*len(eol)*pI,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if r6 else 8*len(kQ),
  "footer_crlf":0 if r6 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ju=data_bits;kV=total-ju;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not r6:
   if not raw.startswith(kW):
    ok=False
   raw=raw[len(kW):]
   if not raw.endswith(kP):
    ok=False
   raw=raw[:len(raw)-len(kP)]if kP else raw
  i3=raw
  if i3!=body:
   ok=False
  jt=cT(i3,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if jt is None:
   ok=False;jt=b""
  mL=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jt)!=mL:
   ok=False
  if alphabet_mode=="check":
   if len(jt)<4:
    ok=False;jt=b""
   else:
    body,chk=(jt[:-4],jt[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jt=body
  if jt!=payload:
   ok=False
  if len(jt)!=data_bytes:
   ok=False
  fork=jt
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gJ=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gJ-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mB=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mB+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mB))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kV/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kV\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pL=((0,n,"ternary",data_mode,n,8*len(kW),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kX,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pG,len(kW),mC,pI,byte_pad,len
  (text),mC,pG,k3,len(kP),len(
  kP),len(text),line_size,data_mode,len(kW),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kX.encode()),tuple(kQ.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kW)),("data_bytes",data_bytes),("lines",
  pG),("encoded_chars",mC),("line_breaks",pI),(
  "escape_count",k3),("text_bytes",len(text)),("t_count",t_count
  ),("ternary_digit_count",ternary_digit_count),("backslash_count",
  pk),("decimal_digit_count",decimal_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  kG),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",nW),("digit_distribution",
  p4),("other_body_chars",sO),("body_chars",mC),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":kV,"preamble":kV,
  "payload":ju,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pL,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pI,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kV,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pI,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pI,"archive_pad_bytes":pI,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pG,mC,pI,mC),
  "trailer_hex":(tuple(kP),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kW),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kW),"main_block":len
  (kW),"file_block":len(kW),"archive_block_bytes":len(
  kW)+len(kP),"dir_offset":len(kW),
  "dir_length":pG,"offsets":(len(kW),),"header_bytes":
  kW,"ternary_text":text,"escape_chars":k3,
  "ternary_data":payload,"ternary_encoded":tt}
dJ=("primary","boundary","check","minimal","chrprint")
bX=("primary","boundary","check","minimal",
 "chrprint")
bP=("ternesc",)
bO=("descesc","dent")
bW=("binesc",)
bY=("octalesc",)
def dt(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def da(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def bM(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def dv(byte,mode):
 if mode=="minimal":
  return"\\q"+da(byte)
 if mode=="ternesc":
  return"\\t"+bM(byte)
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
  return"\\q"+dt(byte)
 return"\\q"+dt(byte)
def cR(data,mode):
 return"".join(dv(byte,mode)for byte in data).encode(
  "ascii")
def db(mode):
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
def cz(m,mode):
 return m.group(1)
def eC(raw,mode):
 fM=mode in bX
 jI=mode in bP
 iX=mode in bO
 kn=mode in bW
 nG=mode in bY
 if fM:
  dist=[0]*4
 elif jI:
  dist=[0]*3
 elif iX:
  dist=[0]*10
 elif kn:
  dist=[0]*2
 elif nG:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;q_count=0;quaternary_digit_count=0;op=0;ternary_digit_count=0
 x_count=0;k8=0;o5=0;pat=db(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=cz(m,mode)
   q_count+=token.count(113);op+=token.count(92);x_count+=token.count(120)
   if fM:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif jI:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif iX:
    for c in digits:
     dist[c-48]+=1
   elif kn:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif nG:
    k8+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    o5+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-q_count-quaternary_digit_count-op-ternary_digit_count\
  -x_count-k8-o5
 total_digit_count=quaternary_digit_count+ternary_digit_count+k8\
  +o5
 return(q_count,quaternary_digit_count,op,ternary_digit_count,
  x_count,k8,ent,first,o5,tuple(dist),other,
  total_digit_count)
def cj(data,mode,line_size,eol):
 raw=cR(data,mode)
 (q_count,quaternary_digit_count,op,ternary_digit_count,x_count,
  k8,ent,first,o5,dist,other,total_digit_count)=eC(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=dv(byte,mode).encode("ascii")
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
 pI=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(q_count,quaternary_digit_count,op,ternary_digit_count,
  x_count,k8,ent,first,pI,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,o5,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def du(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cj(data,alphabet_mode,line_size,eol)
def b0(body,mode,line_size,eol,pg):
 if not body:
  return b""if not pg else None
 q8=[];pos=0
 for idx,ln in enumerate(pg):
  th=body[pos:pos+ln]
  if len(th)!=ln:
   return None
  pos+=ln;q8.append(th)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in q8:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(q8)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=db(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=cz(m,mode)
   if mode in dJ:
    value=int(digits,4)
   elif mode in bP:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in bW:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in bY:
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
def fL(seq,line_size=64,alphabet_mode="primary",jr
 ="primary",line_mode="crlf",label_mode="primary",container_mode=
 "primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=il(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ow(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  p7=(data_bits+7)//8;data_bytes=dict_bytes+p7
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(p7*8-data_bits)).to_bytes(p7,"big")if p7 else b""
  else:
   sym=bytes(p7)
  payload=dictionary+sym;byte_pad=p7*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kX=(f"-----begin {member_name}-----")
  kQ=(f"-----end {member_name}-----")
 else:
  kX=(f"-----BEGIN {member_name}-----")
  kQ=(f"-----END {member_name}-----")
 kW=kX.encode()+eol;kP=kQ.encode()+eol
 tt,mC,stats,lines=du(payload,alphabet_mode,
  line_size,eol)
 (q_count,quaternary_digit_count,pk,ternary_digit_count,x_count,
  octal_digit_count,k3,kG,pI,lU,
  max_line_len,mean_line_len,nW,p4,sO,
  total_digit_count)=stats
 pG=len(lines)
 r6=container_mode in("no_header_footer","header_footer_excluded")
 mX=b""if r6 else kW
 mY=b""if r6 else kP;body=tt+(eol if lines else b"")
 text=mX+body+mY
 split={"header":0 if r6 else 8*len(kX),"header_crlf":0 if
  r6 else 8*len(eol),"q_chars":8*q_count,"quaternary_digit_chars":8
  *quaternary_digit_count,"backslash_chars":8*pk,
  "ternary_digit_chars":8*ternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*nW,
  "other_body_chars":8*sO,"line_crlfs":8*len(eol)*pI,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if r6 else 8*
  len(kQ),"footer_crlf":0 if r6 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ju=data_bits;kV=total-ju;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not r6:
   if not raw.startswith(kW):
    ok=False
   raw=raw[len(kW):]
   if not raw.endswith(kP):
    ok=False
   raw=raw[:len(raw)-len(kP)]if kP else raw
  i3=raw
  if i3!=body:
   ok=False
  jt=b0(i3,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if jt is None:
   ok=False;jt=b""
  mL=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jt)!=mL:
   ok=False
  if alphabet_mode=="check":
   if len(jt)<4:
    ok=False;jt=b""
   else:
    body,chk=(jt[:-4],jt[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jt=body
  if jt!=payload:
   ok=False
  if len(jt)!=data_bytes:
   ok=False
  fork=jt
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gJ=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gJ-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mB=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mB+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mB))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kV/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kV\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pL=((0,n,"quaternary",data_mode,n,8*len(kW),8*data_bytes
  ,byte_pad,data_bytes),)
 header_vals=(kX,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pG,len(kW),mC,pI,byte_pad,len
  (text),mC,pG,k3,len(kP),len(
  kP),len(text),line_size,data_mode,len(kW),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kX.encode()),tuple(kQ.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kW)),("data_bytes",data_bytes),("lines",
  pG),("encoded_chars",mC),("line_breaks",pI),(
  "escape_count",k3),("text_bytes",len(text)),("q_count",q_count
  ),("quaternary_digit_count",quaternary_digit_count),("backslash_count",
  pk),("ternary_digit_count",ternary_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  kG),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",nW),("digit_distribution",
  p4),("other_body_chars",sO),("body_chars",mC),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":kV,"preamble":kV,
  "payload":ju,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pL,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pI,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kV,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pI,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pI,"archive_pad_bytes":pI,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pG,mC,pI,mC),
  "trailer_hex":(tuple(kP),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kW),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kW),"main_block":len
  (kW),"file_block":len(kW),"archive_block_bytes":len(
  kW)+len(kP),"dir_offset":len(kW),
  "dir_length":pG,"offsets":(len(kW),),"header_bytes":
  kW,"quaternary_text":text,"escape_chars":k3,
  "quaternary_data":payload,"quaternary_encoded":tt}
fX=("primary","boundary","check","minimal","chrprint")
cM=("primary","boundary","check","minimal","chrprint")
bQ=("quatesc",)
b6=("ternesc",)
b5=("descesc","dent")
cx=("binesc",)
cN=("octalesc",)
def fg(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def eD(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def bN(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def b1(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def fi(byte,mode):
 if mode=="minimal":
  return"\\5"+eD(byte)
 if mode=="quatesc":
  return"\\q"+bN(byte)
 if mode=="ternesc":
  return"\\t"+b1(byte)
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
  return"\\5"+fg(byte)
 return"\\5"+fg(byte)
def dP(data,mode):
 return"".join(fi(byte,mode)for byte in data).encode("ascii"
  )
def eE(mode):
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
def dw(m,mode):
 return m.group(1)
def g3(raw,mode):
 jx=mode in cM
 fM=mode in bQ
 jI=mode in b6
 iX=mode in b5
 kn=mode in cx;nG=mode in cN
 if jx:
  dist=[0]*5
 elif fM:
  dist=[0]*4
 elif jI:
  dist=[0]*3
 elif iX:
  dist=[0]*10
 elif kn:
  dist=[0]*2
 elif nG:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;five_count=0;senary_digit_count=0;op=0
 quaternary_digit_count=0;x_count=0;k8=0;o5=0
 pat=eE(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=dw(m,mode)
   if jx:
    five_count+=token.count(53)
   op+=token.count(92);x_count+=token.count(120)
   if jx:
    senary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif fM:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif jI:
    for c in digits:
     dist[c-48]+=1
   elif iX:
    for c in digits:
     dist[c-48]+=1
   elif kn:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif nG:
    k8+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    o5+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-five_count-senary_digit_count-op-quaternary_digit_count\
  -x_count-k8-o5
 total_digit_count=senary_digit_count+quaternary_digit_count+k8+o5
 return(five_count,senary_digit_count,op,quaternary_digit_count,
  x_count,k8,ent,first,o5,tuple(dist),other,
  total_digit_count)
def dc(data,mode,line_size,eol):
 raw=dP(data,mode)
 (five_count,senary_digit_count,op,quaternary_digit_count,x_count,
  k8,ent,first,o5,dist,other,total_digit_count)=g3(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=fi(byte,mode).encode("ascii")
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
 pI=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(five_count,senary_digit_count,op,quaternary_digit_count,
  x_count,k8,ent,first,pI,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,o5,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def fh(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dc(data,alphabet_mode,line_size,eol)
def cS(body,mode,line_size,eol,pg):
 if not body:
  return b""if not pg else None
 q8=[];pos=0
 for idx,ln in enumerate(pg):
  th=body[pos:pos+ln]
  if len(th)!=ln:
   return None
  pos+=ln;q8.append(th)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in q8:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(q8)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=eE(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=dw(m,mode)
   if mode in fX:
    value=int(digits,5)
   elif mode in bQ:
    value=int(digits,4)
   elif mode in b6:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in cx:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in cN:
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
def jw(seq,line_size=64,alphabet_mode="primary",jr=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=il(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ow(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  p7=(data_bits+7)//8;data_bytes=dict_bytes+p7
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(p7*8-data_bits)).to_bytes(p7,"big")if p7 else b""
  else:
   sym=bytes(p7)
  payload=dictionary+sym;byte_pad=p7*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kX=(f"-----begin {member_name}-----")
  kQ=(f"-----end {member_name}-----")
 else:
  kX=(f"-----BEGIN {member_name}-----")
  kQ=(f"-----END {member_name}-----")
 kW=kX.encode()+eol;kP=kQ.encode()+eol
 tt,mC,stats,lines=fh(payload,alphabet_mode,
  line_size,eol)
 (five_count,senary_digit_count,pk,quaternary_digit_count,x_count,
  octal_digit_count,k3,kG,pI,lU,
  max_line_len,mean_line_len,nW,p4,sO,
  total_digit_count)=stats
 pG=len(lines)
 r6=container_mode in("no_header_footer","header_footer_excluded")
 mX=b""if r6 else kW
 mY=b""if r6 else kP;body=tt+(eol if lines else b"")
 text=mX+body+mY
 split={"header":0 if r6 else 8*len(kX),"header_crlf":0 if
  r6 else 8*len(eol),"five_chars":8*five_count,"senary_digit_chars"
  :8*senary_digit_count,"backslash_chars":8*pk,
  "quaternary_digit_chars":8*quaternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*nW,
  "other_body_chars":8*sO,"line_crlfs":8*len(eol)*pI,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if r6 else 8*
  len(kQ),"footer_crlf":0 if r6 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ju=data_bits;kV=total-ju;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not r6:
   if not raw.startswith(kW):
    ok=False
   raw=raw[len(kW):]
   if not raw.endswith(kP):
    ok=False
   raw=raw[:len(raw)-len(kP)]if kP else raw
  i3=raw
  if i3!=body:
   ok=False
  jt=cS(i3,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if jt is None:
   ok=False;jt=b""
  mL=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jt)!=mL:
   ok=False
  if alphabet_mode=="check":
   if len(jt)<4:
    ok=False;jt=b""
   else:
    body,chk=(jt[:-4],jt[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jt=body
  if jt!=payload:
   ok=False
  if len(jt)!=data_bytes:
   ok=False
  fork=jt
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gJ=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gJ-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mB=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mB+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mB))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kV/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kV\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pL=((0,n,"quinary",data_mode,n,8*len(kW),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(kX,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pG,len(kW),mC,pI,byte_pad,len
  (text),mC,pG,k3,len(kP),len(
  kP),len(text),line_size,data_mode,len(kW),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kX.encode()),tuple(kQ.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kW)),("data_bytes",data_bytes),("lines",
  pG),("encoded_chars",mC),("line_breaks",pI),(
  "escape_count",k3),("text_bytes",len(text)),("five_count",
  five_count),("senary_digit_count",senary_digit_count),(
  "backslash_count",pk),("quaternary_digit_count",
  quaternary_digit_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",kG),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  nW),("digit_distribution",p4),("other_body_chars",
  sO),("body_chars",mC),("total_digit_count",
  total_digit_count))
 return{"total":total,"header":kV,"preamble":kV,
  "payload":ju,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pL,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pI,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kV,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pI,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pI,"archive_pad_bytes":pI,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pG,mC,pI,mC),
  "trailer_hex":(tuple(kP),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kW),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kW),"main_block":len
  (kW),"file_block":len(kW),"archive_block_bytes":len(
  kW)+len(kP),"dir_offset":len(kW),
  "dir_length":pG,"offsets":(len(kW),),"header_bytes":
  kW,"quinary_text":text,"escape_chars":k3,
  "quinary_data":payload,"quinary_encoded":tt}
def cm(seq,line_size=64,alphabet_mode="primary",
 jr="primary",line_mode="crlf",label_mode="primary",
 container_mode="primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=il(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,ow(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  p7=(data_bits+7)//8;data_bytes=dict_bytes+p7
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(p7*8-data_bits)).to_bytes(p7,"big")if p7 else b""
  else:
   sym=bytes(p7)
  payload=dictionary+sym;byte_pad=p7*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  kX=(f"-----begin {member_name}-----")
  kQ=(f"-----end {member_name}-----")
 else:
  kX=(f"-----BEGIN {member_name}-----")
  kQ=(f"-----END {member_name}-----")
 kW=kX.encode()+eol;kP=kQ.encode()+eol
 tt,mC,stats,lines=bS(payload,
  alphabet_mode,line_size,eol)
 (x_marker_count,heptaquadragesary_digit_count,pk,
  hexaquadragesary_digit_count,x_count,octal_digit_count,k3,
  kG,pI,lU,max_line_len,mean_line_len,nW,
  p4,sO,total_digit_count)=stats
 pG=len(lines)
 r6=container_mode in("no_header_footer","header_footer_excluded")
 mX=b""if r6 else kW
 mY=b""if r6 else kP;body=tt+(eol if lines else b"")
 text=mX+body+mY
 split={"header":0 if r6 else 8*len(kX),"header_crlf":0 if
  r6 else 8*len(eol),"x_marker_chars":8*x_marker_count,
  "heptaquadragesary_digit_chars":8*heptaquadragesary_digit_count,
  "backslash_chars":8*pk,"hexaquadragesary_digit_chars":8*
  hexaquadragesary_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*nW,"other_body_chars":8*
  sO,"line_crlfs":8*len(eol)*pI,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if r6 else 8*len(kQ),
  "footer_crlf":0 if r6 else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 ju=data_bits;kV=total-ju;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not r6:
   if not raw.startswith(kW):
    ok=False
   raw=raw[len(kW):]
   if not raw.endswith(kP):
    ok=False
   raw=raw[:len(raw)-len(kP)]if kP else raw
  i3=raw
  if i3!=body:
   ok=False
  jt=bG(i3,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if jt is None:
   ok=False;jt=b""
  mL=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(jt)!=mL:
   ok=False
  if alphabet_mode=="check":
   if len(jt)<4:
    ok=False;jt=b""
   else:
    body,chk=(jt[:-4],jt[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    jt=body
  if jt!=payload:
   ok=False
  if len(jt)!=data_bytes:
   ok=False
  fork=jt
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");gJ=len(sym)*8;decoded=[]
    for t in range(n):
     shift=gJ-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];mB=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;mB+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,mB))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+kV/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+kV\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 pL=((0,n,"icosididary",data_mode,n,8*len(kW),8*
  data_bytes,byte_pad,data_bytes),)
 header_vals=(kX,member_name,line_size,alphabet_mode,line_size,
  data_bytes,pG,len(kW),mC,pI,byte_pad,len
  (text),mC,pG,k3,len(kP),len(
  kP),len(text),line_size,data_mode,len(kW),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(kX.encode()),tuple(kQ.
  encode()),tuple(b"-----END"))
 fields=(("header",len(kW)),("data_bytes",data_bytes),("lines",
  pG),("encoded_chars",mC),("line_breaks",pI),(
  "escape_count",k3),("text_bytes",len(text)),("x_marker_count",
  x_marker_count),("heptaquadragesary_digit_count",
  heptaquadragesary_digit_count),("backslase_count",pk),(
  "hexaquadragesary_digit_count",hexaquadragesary_digit_count),("x_count"
  ,x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  kG),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",nW),("digit_distribution",
  p4),("other_body_chars",sO),("body_chars",mC),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":kV,"preamble":kV,
  "payload":ju,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  pL,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*pI,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":kV,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+pI,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+pI,"archive_pad_bytes":pI,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(pG,mC,pI,mC),
  "trailer_hex":(tuple(kP),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(kW),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(kW),"main_block":len
  (kW),"file_block":len(kW),"archive_block_bytes":len(
  kW)+len(kP),"dir_offset":len(kW),
  "dir_length":pG,"offsets":(len(kW),),"header_bytes":
  kW,"heptaquadragesary_text":text,"escape_chars":k3,
  "heptaquadragesary_data":payload,"heptaquadragesary_encoded":tt}
def bU(ids):
 key=tuple(ids)
 if key in fW:
  return fW[key]
 result=bh(list(ids));fW[key]=result
 return result
def bh(ids):
 freq=kR(ids);n,v=len(ids),len(freq);vk=vk_of(freq)
 freqs=list(freq.values());v1,v2=vk.get(1,0),vk.get(2,0)
 h=eW(freq)if n else 0.0;h_bits=h/math.log(2)
 ln_v=math.log(v)if v>1 else 0.0;even=ratio(h,ln_v)
 plugin=(r12(h),r12(h_bits),r12(h/math.log(10)),r12(math.exp(h))if n else
  0.0,r12(even),r12(1-even)if ln_v>0 else 0.0,r12(ln_v-h)if v else 0.0)
 core=cm(ids)
 cq=float(cm(ids,alphabet_mode=
  "hexaquadragesc")["total"])
 b3=float(cm(ids,alphabet_mode=
  "pentaquadragesc")["total"])
 b4=float(cm(ids,alphabet_mode=
  "tetraquadragesc")["total"])
 cJ=float(cm(ids,alphabet_mode=
  "triquadragesc")["total"])
 cA=float(cm(ids,alphabet_mode=
  "duoquadragesc")["total"])
 cl=float(cm(ids,alphabet_mode=
  "henaquadragesc")["total"])
 dI=float(cm(ids,alphabet_mode=
  "quadragesc")["total"])
 ck=float(cm(ids,alphabet_mode=
  "enneatriacontesc")["total"])
 cG=float(cm(ids,alphabet_mode=
  "octatriacontesc")["total"])
 co=float(cm(ids,alphabet_mode=
  "heptatriacontesc")["total"])
 cF=float(cm(ids,alphabet_mode=
  "hexatriacontesc")["total"])
 ct=float(cm(ids,alphabet_mode=
  "pentatriacontesc")["total"])
 cv=float(cm(ids,alphabet_mode=
  "tetratriacontesc")["total"])
 c5=float(cm(ids,alphabet_mode=
  "tritriacontesc")["total"])
 dh=float(cm(ids,alphabet_mode=
  "dotriacontesc")["total"])
 cW=float(cm(ids,alphabet_mode=
  "hentriacontesc")["total"])
 ep=float(cm(ids,alphabet_mode=
  "triacontesc")["total"])
 dD=float(cm(ids,alphabet_mode=
  "enneaicosesc")["total"])
 ej=float(cm(ids,alphabet_mode=
  "octaicosesc")["total"])
 dF=float(cm(ids,alphabet_mode=
  "heptaicosesc")["total"])
 ed=float(cm(ids,alphabet_mode=
  "hexaicosesc")["total"])
 dH=float(cm(ids,alphabet_mode=
  "pentaicosesc")["total"])
 cY=float(cm(ids,alphabet_mode=
  "icositetresc")["total"])
 dG=float(cm(ids,alphabet_mode=
  "icositriesc")["total"])
 ee=float(cm(ids,alphabet_mode=
  "icosididesc")["total"])
 ef=float(cm(ids,alphabet_mode=
  "icosihenesc")["total"])
 hw=float(cm(ids,alphabet_mode="icosaesc")
  ["total"])
 d0=float(cm(ids,alphabet_mode=
  "enneaesc")["total"])
 eU=float(cm(ids,alphabet_mode=
  "octaesc")["total"])
 eb=float(cm(ids,alphabet_mode=
  "heptaesc")["total"])
 eN=float(cm(ids,alphabet_mode=
  "hexaesc")["total"])
 ek=float(cm(ids,alphabet_mode=
  "pentaesc")["total"])
 eo=float(cm(ids,alphabet_mode=
  "tetraesc")["total"])
 fO=float(cm(ids,alphabet_mode="triesc")
  ["total"])
 fA=float(cm(ids,alphabet_mode="duoesc")
  ["total"])
 gO=float(cm(ids,alphabet_mode="unesc")[
  "total"])
 jn=float(cm(ids,alphabet_mode="nonesc")[
  "total"])
 gB=float(cm(ids,alphabet_mode="octesc")[
  "total"])
 fN=float(cm(ids,alphabet_mode="septesc"
  )["total"])
 jz=float(cm(ids,alphabet_mode="senesc")[
  "total"])
 hH=float(jw(ids)["total"])
 eX=float(fL(ids)["total"])
 hP=float(jH(ids)["total"])
 hf=float(iW(ids)["total"])
 iL=float(km(ids)["total"])
 o6=float(rA(ids)["total"]);k9=float(nF(ids)["total"])
 lx=float(nR(ids)["total"])
 le=float(nM(ids)["total"]);rF=float(tH(ids)["total"])
 oG=float(rc(ids)["total"]);m8=float(o4(ids)["total"])
 nZ=float(qe(ids)["total"]);n3=float(qg(ids)["total"])
 nK=float(pO(ids)["total"]);pK=float(sj(ids)["total"])
 sn=float(ua(ids)["total"]);iI=float(ki(ids)["total"])
 qm=float(sY(ids)["total"])
 iD=float(kd(ids)["total"])
 iF=float(kf(ids)["total"])
 iE=float(ke(ids)["total"])
 iH=float(kh(ids)["total"])
 iB=float(kb(ids)["total"])
 iC=float(kc(ids)["total"])
 iG=float(kg(ids)["total"])
 n7=float(ql(ids)["total"]);qk=float(sW(ids)["total"])
 qh=float(sT(ids)["total"]);o8=float(rC(ids)["total"])
 o7=float(rB(ids)["total"]);o2=float(ry(ids)["total"])
 qi=float(sU(ids)["total"]);pJ=float(si(ids)["total"])
 qt=float(s0(ids)["total"]);on=float(qX(ids)["total"])
 pf=float(rL(ids)["total"]);oo=float(qY(ids)["total"])
 ov=float(q4(ids)["total"]);pS=float(so(ids)["total"])
 qW=float(s9(ids)["total"]);mA=float(oF(ids)["total"])
 qa=float(sN(ids)["total"])
 jA=float(lv(ids)["total"])
 qp=float(sZ(ids)["total"]);n8=float(qr(ids)["total"])
 m0=float(o3(ids)["total"]);sX=float(uG(ids)["total"])
 kt=float(mj(ids)["total"]);px=float(rY(ids)["total"])
 gn=float(ha(ids,0.5)[0])if n else 0.0
 k5=float(no(ids)["total"])
 np=float(pv(ids)["total"]);nm=float(pr(ids)["total"])
 pq=float(rU(ids)["total"]);nn=float(pt(ids)["total"])
 pu=float(rW(ids)["total"])
 jD=float(lA(ids)["total"])
 pp=float(rR(ids)["total"]);n9=float(qu(ids)["total"])
 iN=float(kr(ids)["total"])
 hg=float(iY(ids)["total"]);b_lz=float(core["total"])
 per_token=ratio(b_lz,n);occ_lengths=core["allocated"];tr=mF(ids)
 pm_c=t5(ids);gol=kT(ids);rans_c=pR(ids);tans_c=p9(ids)
 pe,_,_=i9(freq)
 m9=float(sum(f*pe[x]for x,f in freq.items()))
 hM=float(sum(f*(0 if f==n else math.ceil(-math.log2(f/n)))for
  f in freq.values()))if n else 0.0
 tI=n*h_bits;_,rT=tM(ids);bwt=q3(ids);ppm=sl(ids)
 ctw=rf(ids);rep=gF(ids);dmc=rl(ids)
 nq=float(pw(ids)["total"])
 jp=[("heptaquadragesary",b_lz),("hexaquadragesary",
  cq),("pentaquadragesary",b3),(
  "tetraquadragesary",b4),("triquadragesary",
  cJ),("duoquadragesary",cA),(
  "henaquadragesary",cl),("quadragesary",
  dI),("enneatriacontary",ck),(
  "octatriacontary",cG),("heptatriacontary",
  co),("hexatriacontary",cF),(
  "pentatriacontary",ct),("tetratriacontary",
  cv),("tritriacontary",c5),(
  "dotriacontary",dh),("hentriacontary",
  cW),("triacontary",ep),("enneaicosary"
  ,dD),("octaicosary",ej),("heptaicosary",
  dF),("hexaicosary",ed),("pentaicosary",
  dH),("icositetradary",cY),(
  "icositridary",dG),("icosididary",ee),(
  "icosihenary",ef),("icosary",hw),(
  "enneadecary",d0),("octodecary",eU),(
  "heptadecary",eb),("hexadecary",eN),(
  "pentadecary",ek),("tetradecary",eo),(
  "tridecary",fO),("duodecary",fA),("undecary",
  gO),("nonary",jn),("octonary",gB),(
  "septenary",fN),("senary",jz),("quinary",
  hH),("quaternary",eX),("ternary",hP
  ),("decimal",hf),("binary",iL),("hex",o6),(
  "octal",k9),("shell",lx),("regex",le),("js",
  rF),("css",oG),("hent",m8),("uesc",nZ),(
  "utf7",n3),("puny",nK),("pct",pK),("qp",sn
  ),("base91",iI),("z85",qm),("base45",iD),(
  "base62",iF),("base58",iE),("base85",iH),
  ("base16",iB),("base32",iC),("base64",iG)
  ,("yenc",n7),("xxe",qk),("uue",qh),("hqx",
  o8),("hog",o7),("grp",o2),("wad",qi),("pak"
  ,pJ),("zoo",qt),("arc",on),("lha",pf),(
  "arj",oo),("cab",ov),("rar",pS),("ar",qW),(
  "cpio",mA),("tar",qa),("7z",jA),("zip",
  qp),("zlib",n8),("gzip",m0),("xz",sX),(
  "bzip2",kt),("lzx",px),("lznt1",k5),("lzrw",
  np),("lzjb",nm),("lzf",pq),("lzma",nn),(
  "lzo",pu),("snappy",jD),("lz4",pp),("zstd",
  n9),("brotli",iN),("deflate",hg),("lzss",
  nq),("lzw",float(rX(ids)["total"])),("lz77",nq),(
  "adaptive_huffman",float(hc(ids))),("elias_delta",float(
  tr["totals"]["delta"])),("elias_gamma",float(tr["totals"][
  "gamma"])),("elias_omega",float(tr["totals"]["omega"])),(
  "package_merge",float(pm_c["total"])),("golomb",float(gol["total"])),(
  "huffman",m9),("shannon_length",hM),("fixed_length",
  float(n*ow(v))if v>1 else 0.0),("byte_8n",float(8*n)),(
  "arithmetic_ideal",tI),("arithmetic_terminated",tI+2 if n
  else 0.0),("adaptive_arithmetic",gn),("tans",tans_c[
  "total_bits"]),("rans",rans_c["total_bits"]),("dmc",dmc["total_bits"]),
  ("repair",rep["b_fixed"]),("ctw",ctw["total_bits"]),("ppm",ppm[
  "total_bits"]),("bwt_mtf",bwt["b_mtf"]),("lz78",rT)]
 ky=tuple((label,r12(other),r12(b_lz-other),r12(ratio(b_lz,other
  )),r12(other-b_lz),r12(ratio(other,b_lz)))for label,other in
  jp)
 elems=core["elements"];counts=core["counts"];pm=counts.get("literal",0)
 rep_n=0;mM=0;ut=pm;jh=core["archive_blocks"]
 gM=core["extra_n"];te=core["chunks"]
 def p6(vals):
  return(r12(tU(vals)),r12(pC(vals)),min(vals)if vals else 0,
   max(vals)if vals else 0,r12(t6(vals)))
 def oK(vals):
  cnts=Counter(vals)
  return tuple((x,cnts[x],r12(ratio(cnts[x],len(vals))))for x in sorted(
   cnts))
 def ms(pairs):
  tot=sum(c for _lab,c in pairs)
  return tuple((lab,c,r12(ratio(c,tot)))for lab,c in pairs)
 lit_freq=core["lit_freq"];rN=[(x,lit_freq.get(x,0))for x in core["distinct"]]
 tK=sorted(rN,key=lambda r:(-r[1],repr(r[0])))[:10]
 ni=sorted(rN,key=lambda r:(r[1],repr(r[0])))[:10]
 width_v=ow(v)if v>1 else 0;header=core["header"];payload=core["payload"]
 split=core["split"]
 nT=tuple((label,bits,r12(ratio(bits,b_lz)))for label,bits in((
  "header",split["header"]),("header_crlf",split["header_crlf"]),(
  "x_marker_chars",split["x_marker_chars"]),(
  "heptaquadragesary_digit_chars",split["heptaquadragesary_digit_chars"])
  ,("backslash_chars",split["backslash_chars"]),(
  "hexaquadragesary_digit_chars",split["hexaquadragesary_digit_chars"]),(
  "x_chars",split["x_chars"]),("octal_digit_chars",split[
  "octal_digit_chars"]),("hex_digit_chars",split["hex_digit_chars"]),(
  "other_body_chars",split["other_body_chars"]),("line_crlfs",split[
  "line_crlfs"]),("final_crlf",split["final_crlf"]),("footer",split[
  "footer"]),("footer_crlf",split["footer_crlf"]),))
 um=tuple((label,r12(other),r12(other-b_lz),r12(ratio(other,b_lz)))
  for label,other in(("fixed_length",float(n*width_v)),("stored",float(8+
  8*n)),("byte_8n",float(8*n))))
 ml_vals=core["ml_vals"];of_vals=core["of_vals"];ku=[e[6]for e in elems]
 hG=(core["total"],r12(per_token),r12(ratio(payload,n)),r12(
  per_token-h_bits),r12(ratio(per_token,h_bits)),r12(ratio(h_bits,
  per_token)),r12(b_lz-tI),header,payload,r12(ratio(header,b_lz)),
  r12(ratio(payload,b_lz)),ut,pm,rep_n,mM,te,
  jh,gM,n,r12(ratio(ut,n)),r12(ratio(n,n)),r12
  (ratio(rep_n+mM,ut)),p6(ml_vals),p6(of_vals)
  ,p6(ku),oK(ml_vals),oK(of_vals),oK
  (core["rep_slots"]),oK([e[2]for e in elems]),nT,(core[
  "wlit"],core["chunk_size"],core["window"]),(te,jh,
  gM),(ut,te,n),tuple(tK),tuple(ni),(
  core["decode_ok"],core["covered"],core["consumed"],core["trailing"]),
  um,ms((("ml_2",sum(1 for x in ml_vals if x==2)),("ml_3",
  sum(1 for x in ml_vals if x==3)),("ml_4_6",sum(1 for x in ml_vals if 4
  <=x<=6)),("ml_7_12",sum(1 for x in ml_vals if 7<=x<=12)),("ml_13_32",
  sum(1 for x in ml_vals if 13<=x<=32)),("ml_33_plus",sum(1 for x in
  ml_vals if x>=33)))),ms((("of_1",sum(1 for x in of_vals if x==1
  )),("of_2",sum(1 for x in of_vals if x==2)),("of_3_4",sum(1 for x in
  of_vals if 3<=x<=4)),("of_5_8",sum(1 for x in of_vals if 5<=x<=8)),(
  "of_9_32",sum(1 for x in of_vals if 9<=x<=32)),("of_33_plus",sum(1 for
  x in of_vals if x>=33)))),tuple((lab,c,r12(ratio(c,tot)))for lab,c,tot
  in(("entry",te,te),("header_block",jh,te),(
  "extra_block",gM,te),("token",ut,ut),(
  "literal",pm,ut),("rep_match",rep_n,ut),(
  "explicit_match",mM,ut),("match",rep_n+mM,ut)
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
 lD=(list(elems[:10]),list(elems[max(0,len(elems)-10):]))
 ks=sorted({k for k in(1,2,4,8,16,32,64,128,256)if k<=n}|({n}if n else
  set()))
 lc,prev=[],None
 for k in ks:
  pc=cm(ids[:k]);pay_k=pc["total"];elem_k=len(pc["elements"])
  vals=(float(pay_k),ratio(pay_k,k),ratio(pay_k,k))
  if prev is None:
   tn=(0.0,)*6
  else:
   tn=(r12(vals[0]-prev[0]),r12(ratio(vals[0],prev[0])),r12(vals[1]-
    prev[1]),r12(ratio(vals[1],prev[1])),r12(vals[2]-prev[2]),r12(ratio(
    vals[2],prev[2])))
  lc.append((k,elem_k,pay_k,r12(vals[1]),r12(vals[2]))+tn);prev=vals
 b2=(hG,ky,lD,tuple(
  lc))
 primary=per_token
 def lE(label,seq=None,**kw):
  if seq is None:
   seq=ids
  seq=list(seq);c=cm(seq,**kw);bpt=ratio(c["total"],len(seq))
  return(label,c["total"],r12(bpt),c["header"],c["payload"],len(c[
   "elements"]),c["counts"].get("rep_match",0)+c["counts"].get(
   "explicit_match",0),c["counts"].get("uncompressed_chunk",0),r12(bpt-
   per_token),r12(ratio(bpt,per_token)),c["decode_ok"])
 hapax={x for x,f in freq.items()if f==1};dis={x for x,f in freq.items()if f<2}
 def mk(cap_k):
  seen=Counter();out=[]
  for x in ids:
   seen[x]+=1;out.append(x if seen[x]<=cap_k else"__overflow__")
  return out
 jJ=[lE("line_76",line_size=76),lE("line_72",
  line_size=72),lE("no_wrapping",line_size=0),lE(
  "escape_boundary_60",alphabet_mode="boundary",line_size=60),lE
  ("minimal_heptaquadragesary",alphabet_mode="minimal"),lE(
  "hexaquadragesary_escape",alphabet_mode="hexaquadragesc"),lE(
  "pentaquadragesary_escape",alphabet_mode="pentaquadragesc"),lE
  ("tetraquadragesary_escape",alphabet_mode="tetraquadragesc"),
  lE("triquadragesary_escape",alphabet_mode="triquadragesc"),
  lE("duoquadragesary_escape",alphabet_mode="duoquadragesc"),
  lE("henaquadragesary_escape",alphabet_mode="henaquadragesc"),
  lE("quadragesary_escape",alphabet_mode="quadragesc"),
  lE("enneatriacontary_escape",alphabet_mode="enneatriacontesc")
  ,lE("octatriacontary_escape",alphabet_mode="octatriacontesc"),
  lE("heptatriacontary_escape",alphabet_mode="heptatriacontesc")
  ,lE("hexatriacontary_escape",alphabet_mode="hexatriacontesc"),
  lE("pentatriacontary_escape",alphabet_mode="pentatriacontesc")
  ,lE("tetratriacontary_escape",alphabet_mode="tetratriacontesc"
  ),lE("tritriacontary_escape",alphabet_mode="tritriacontesc"),
  lE("dotriacontary_escape",alphabet_mode="dotriacontesc"),
  lE("hentriacontary_escape",alphabet_mode="hentriacontesc"),
  lE("triacontary_escape",alphabet_mode="triacontesc"),
  lE("enneaicosary_escape",alphabet_mode="enneaicosesc"),
  lE("octaicosary_escape",alphabet_mode="octaicosesc"),
  lE("heptaicosary_escape",alphabet_mode="heptaicosesc"),
  lE("hexaicosary_escape",alphabet_mode="hexaicosesc"),
  lE("pentaicosary_escape",alphabet_mode="pentaicosesc"),
  lE("icositetradary_escape",alphabet_mode="icositetresc"),
  lE("icositridary_escape",alphabet_mode="icositriesc"),
  lE("icosididary_escape",alphabet_mode="icosididesc"),
  lE("icosihenary_escape",alphabet_mode="icosihenesc"),
  lE("icosary_escape",alphabet_mode="icosaesc"),lE(
  "enneadecary_escape",alphabet_mode="enneaesc"),lE(
  "octodecary_escape",alphabet_mode="octaesc"),lE(
  "heptadecary_escape",alphabet_mode="heptaesc"),lE(
  "hexadecary_escape",alphabet_mode="hexaesc"),lE(
  "pentadecary_escape",alphabet_mode="pentaesc"),lE(
  "tetradecary_escape",alphabet_mode="tetraesc"),lE(
  "tridecary_escape",alphabet_mode="triesc"),lE(
  "duodecary_escape",alphabet_mode="duoesc"),lE(
  "undecary_escape",alphabet_mode="unesc"),lE("nonary_escape",
  alphabet_mode="nonesc"),lE("octonary_escape",alphabet_mode=
  "octesc"),lE("septenary_escape",alphabet_mode="septesc"),
  lE("senary_escape",alphabet_mode="senesc"),lE(
  "quinary_escape",alphabet_mode="quinesc"),lE(
  "quaternary_escape",alphabet_mode="quatesc"),lE(
  "ternary_escape",alphabet_mode="ternesc"),lE("decimal_escape",
  alphabet_mode="descesc"),lE("decimal_entity",alphabet_mode=
  "dent"),lE("binary_escape",alphabet_mode="binesc"),lE
  ("hex_escape",alphabet_mode="hexesc"),lE("octal_escape",
  alphabet_mode="octalesc"),lE("shell_escape",alphabet_mode=
  "shellesc"),lE("regex_escape",alphabet_mode="regexesc"),
  lE("js_escape",alphabet_mode="jsesc"),lE("css_escape"
  ,alphabet_mode="cssesc"),lE("html_entity",alphabet_mode="hent"
  ),lE("chr_printable",alphabet_mode="chrprint"),lE(
  "checksum_double_sha256",alphabet_mode="check"),lE("lf",
  line_mode="lf"),lE("longer_label",label_mode="longer"),
  lE("no_header_footer",container_mode="no_header_footer"),
  lE("header_footer_excluded",container_mode=
  "header_footer_excluded"),lE("crlfs_excluded",container_mode=
  "crlfs_excluded"),lE("container_excluded",container_mode=
  "data_only"),lE("data_8bit",data_mode="byte8"),lE(
  "data_utf8_newline",data_mode="utf8"),lE("data_dictionary",
  data_mode="dictionary"),lE("reversed",list(reversed(ids))),
  lE("hapax_merged",["__hapax__"if x in hapax else x for x in
  ids]),lE("hapax_removed",[x for x in ids if x not in hapax]),
  lE("dis_merged",["__dis__"if x in dis else x for x in ids])]
 for cap_k in(2,3,5):
  jJ.append(lE(f"cap_{cap_k}_overflow",mk(
   cap_k)))
 half=n//2
 t1=[lE("first_half",ids[:half]),lE("second_half",
  ids[half:]),lE("even_positions",ids[1::2]),lE(
  "odd_positions",ids[0::2])]
 if hapax:
  oN=il(hapax)[0];rm=[x for x in ids if x!=oN]
 else:
  rm=list(ids)
 tp=[]
 for x in ids:
  tp.append(x)
  if x in hapax:
   tp.append(x)
 lt=[lE("drop_one_hapax_type",rm),lE(
  "duplicate_hapax",tp)]
 variants=(tuple(jJ),tuple(t1),tuple(lt))
 sgt=uo(freq)if n else{"h":0.0,"p0":0.0}
 sG=(sgt["h"]-sgt["p0"]*math.log(sgt["p0"]/v1)if sgt["p0"]>0 and v1
  >0 else sgt["h"])
 sb_h=nO(freq)[0];katz_h=jb(freq)[0];jm_h=mI(jm_qs(freqs))
 kn_h,mkn_h,_=nf(freq);wb_h,qj,_=n5(freq)
 tv,sy,sd_b=fv(ids);huff_l=ratio(m9,n)
 p1=ratio(hM,n);ty=float(ow(v))if v>1 else 0.0
 j6=(ha(ids,0.5)[0]/n if n else 0.0);lz_pt=ratio(rT,n)
 lz_c=len(nl(ids)["phrases"]);tO=lz_c*math.log2(n)/n if n>1 else 0.0
 ln2=math.log(2);ppm_pt=ratio(ppm["total_bits"],n)
 t7=ratio(sum(ppm["escape_counts"].values()),n)
 tv=[("heptaquadragesary",ratio(b_lz,n)*ln2),("hexaquadragesary",
  ratio(cq,n)*ln2),("pentaquadragesary",ratio(
  b3,n)*ln2),("tetraquadragesary",ratio(
  b4,n)*ln2),("triquadragesary",ratio(
  cJ,n)*ln2),("duoquadragesary",ratio(
  cA,n)*ln2),("henaquadragesary",ratio(
  cl,n)*ln2),("quadragesary",ratio(dI
  ,n)*ln2),("enneatriacontary",ratio(ck,n)*ln2),(
  "octatriacontary",ratio(cG,n)*ln2),(
  "heptatriacontary",ratio(co,n)*ln2),(
  "hexatriacontary",ratio(cF,n)*ln2),(
  "pentatriacontary",ratio(ct,n)*ln2),(
  "tetratriacontary",ratio(cv,n)*ln2),(
  "tritriacontary",ratio(c5,n)*ln2),("dotriacontary",
  ratio(dh,n)*ln2),("hentriacontary",ratio(
  cW,n)*ln2),("triacontary",ratio(ep,n)*
  ln2),("enneaicosary",ratio(dD,n)*ln2),("octaicosary",
  ratio(ej,n)*ln2),("heptaicosary",ratio(
  dF,n)*ln2),("hexaicosary",ratio(ed,n)*
  ln2),("pentaicosary",ratio(dH,n)*ln2),("icositetradary"
  ,ratio(cY,n)*ln2),("icositridary",ratio(
  dG,n)*ln2),("icosididary",ratio(ee,n)*
  ln2),("icosihenary",ratio(ef,n)*ln2),("icosary",ratio(
  hw,n)*ln2),("enneadecary",ratio(d0,n)*ln2),(
  "octodecary",ratio(eU,n)*ln2),("heptadecary",ratio(
  eb,n)*ln2),("hexadecary",ratio(eN,n)*ln2),
  ("pentadecary",ratio(ek,n)*ln2),("tetradecary",ratio(
  eo,n)*ln2),("tridecary",ratio(fO,n)*ln2),(
  "duodecary",ratio(fA,n)*ln2),("undecary",ratio(
  gO,n)*ln2),("nonary",ratio(jn,n)*ln2),("octonary"
  ,ratio(gB,n)*ln2),("septenary",ratio(fN,n)*ln2
  ),("senary",ratio(jz,n)*ln2),("quinary",ratio(hH,n
  )*ln2),("quaternary",ratio(eX,n)*ln2),("ternary",ratio(
  hP,n)*ln2),("decimal",ratio(hf,n)*ln2),("binary",
  ratio(iL,n)*ln2),("hex",ratio(o6,n)*ln2),("octal",
  ratio(k9,n)*ln2),("shell",ratio(lx,n)*ln2),("regex",
  ratio(le,n)*ln2),("js",ratio(rF,n)*ln2),("css",ratio(
  oG,n)*ln2),("hent",ratio(m8,n)*ln2),("uesc",ratio(
  nZ,n)*ln2),("utf7",ratio(n3,n)*ln2),("puny",ratio(
  nK,n)*ln2),("pct",ratio(pK,n)*ln2),("qp",ratio(sn,
  n)*ln2),("base91",ratio(iI,n)*ln2),("z85",ratio(qm,n)*
  ln2),("base45",ratio(iD,n)*ln2),("base62",ratio(iF,
  n)*ln2),("base58",ratio(iE,n)*ln2),("base85",ratio(
  iH,n)*ln2),("base16",ratio(iB,n)*ln2),("base32",
  ratio(iC,n)*ln2),("base64",ratio(iG,n)*ln2),("yenc"
  ,ratio(n7,n)*ln2),("xxe",ratio(qk,n)*ln2),("uue",ratio(
  qh,n)*ln2),("hqx",ratio(o8,n)*ln2),("hog",ratio(o7
  ,n)*ln2),("grp",ratio(o2,n)*ln2),("wad",ratio(qi,n)*ln2),
  ("pak",ratio(pJ,n)*ln2),("zoo",ratio(qt,n)*ln2),("arc",
  ratio(on,n)*ln2),("lha",ratio(pf,n)*ln2),("arj",ratio(
  oo,n)*ln2),("cab",ratio(ov,n)*ln2),("rar",ratio(pS
  ,n)*ln2),("ar",ratio(qW,n)*ln2),("cpio",ratio(mA,n)*ln2),
  ("tar",ratio(qa,n)*ln2),("7z",ratio(jA,n)*ln2),("zip",
  ratio(qp,n)*ln2),("zlib",ratio(n8,n)*ln2),("gzip",ratio(
  m0,n)*ln2),("xz",ratio(sX,n)*ln2),("bzip2",ratio(
  kt,n)*ln2),("lzx",ratio(px,n)*ln2),("lznt1",ratio(
  k5,n)*ln2),("lzrw",ratio(np,n)*ln2),("lzjb",ratio(
  nm,n)*ln2),("lzf",ratio(pq,n)*ln2),("lzma",ratio(
  nn,n)*ln2),("lzo",ratio(pu,n)*ln2),("snappy",ratio(
  jD,n)*ln2),("lz4",ratio(pp,n)*ln2),("zstd",ratio(
  n9,n)*ln2),("brotli",ratio(iN,n)*ln2),("deflate",
  ratio(hg,n)*ln2),("lzss",ratio(nq,n)*ln2),("lzw",
  ratio(rX(ids)["total"],n)*ln2),("lz77",ratio(nq,n)*ln2),(
  "adaptive_huffman",ratio(hc(ids),n)*ln2),("elias_delta",
  ratio(tr["totals"]["delta"],n)*ln2),("elias_gamma",ratio(tr[
  "totals"]["gamma"],n)*ln2),("elias_omega",ratio(tr["totals"][
  "omega"],n)*ln2),("package_merge",ratio(pm_c["total"],n)*ln2),(
  "package_merge_l",10.0 if n else 0.0),("golomb",ratio(gol["total"],n)*
  ln2),("golomb_m",float(gol["m"])if n else 0.0),("tans",ratio(tans_c[
  "total_bits"],n)*ln2),("tans_e",float(tans_c["e"])if n else 0.0),(
  "rans",ratio(rans_c["total_bits"],n)*ln2),("rans_e",float(rans_c["e"])
  if n else 0.0),("dmc",ratio(dmc["total_bits"],n)*ln2),("dmc_states",
  float(len(dmc["states"]))if n else 0.0),("repair",rep["per_token"]*ln2)
  ,("repair_g_over_n",rep["g_over_n"]),("ctw",ratio(ctw["total_bits"],n)*
  ln2),("ppm",ppm_pt*ln2),("ppm_escapes_per_token",t7),("bwt_mtf",
  bwt["per_token"]*ln2),("bwt_run_count_share",ratio(bwt["run_count"],bwt
  ["m"])),("lz78",lz_pt*ln2),("lz78_normalized_complexity",tO),(
  "huffman",huff_l*ln2),("shannon_length",p1*ln2),("fixed_length",
  ty*ln2),("arithmetic_ideal",h_bits*ln2),("arithmetic_terminated",
  ratio(tI+2,n)*ln2 if n else 0.0),("adaptive_arithmetic_alpha_0p5",
  j6*ln2),("simple_good_turing",sgt["h"]),(
  "simple_good_turing_full",sG),("stupid_backoff",sb_h),(
  "katz_backoff",katz_h),("jelinek_mercer",jm_h),("kneser_ney",kn_h),(
  "modified_kneser_ney",mkn_h),("witten_bell",wb_h),("witten_bell_full",
  qj),("perks",iZ(freqs,ratio(1,v))[0]),("laplace",
  iZ(freqs,1.0)[0]),("jeffreys",iZ(freqs,0.5)[0]),(
  "wolpert_wolf",iZ(freqs,1/math.sqrt(n)if n else 0.0)[0]),(
  "nsb",tZ(freqs)["primary"])]+tv
 nL={"package_merge_l","golomb_m","tans_e","rans_e","simpson",
  "gini_simpson","berger_parker","lz78_normalized_complexity",
  "bwt_run_count_share","ppm_escapes_per_token","repair_g_over_n",
  "dmc_states"}
 un=sd_b/ln2;entropy_comp=[]
 for label,val in tv:
  val_b=val if label in nL else val/ln2
  entropy_comp.append((label,r12(val_b),r12(val_b-h_bits),r12(ratio(val_b
   ,h_bits)),r12(val_b-per_token),r12(ratio(val_b,per_token)),r12(ratio(
   val_b-h_bits,un)),r12(ratio(val_b-per_token,un))))
 exp_h=math.exp(h)if n else 0.0;two_lz=2.0**min(per_token,1000.0)if n else 0.0
 richness_comp=[(label,r12(val),r12(val-exp_h),r12(ratio(val,exp_h)),r12(
  val-two_lz),r12(ratio(val,two_lz)))for label,val in sy]
 shares=(r12(ratio(v1,v)),r12(ratio(v2,v)),r12(ratio(v-v1,v)),r12(ratio(
  v1,n)),r12(ratio(2*v2,n)))
 first_pos={}
 for _i,_x in enumerate(ids,1):
  first_pos.setdefault(_x,_i)
 spectrum=[];rg=oH=tk=cum_lz=0.0
 for k in range(1,11):
  group=[x for x in freq if freq[x]==k];count=len(group);rg+=ratio(count,v)
  oH+=ratio(k*count,n)
  o0=(count*(k/n)*(-math.log(k/n))/h if n and h>0 else 0.0);tk+=o0
  idx=[i for i,x in enumerate(ids)if freq[x]==k]
  rS=ratio(sum(occ_lengths[i]for i in idx),b_lz);cum_lz+=rS
  spectrum.append((k,count,r12(ratio(count,v)),r12(ratio(k*count,n)),r12(
   rg),r12(oH),r12(o0),r12(tk),r12(rS),r12
   (cum_lz),r12(tU([occ_lengths[i]for i in idx])),r12(tU([
   first_pos[x]for x in group]))))
 gt=[x for x in freq if freq[x]>10]
 gt_ent=sum((freq[x]/n)*(-math.log(freq[x]/n))/h for x in gt)if n and h>0 else 0.0
 gt_idx=[i for i,x in enumerate(ids)if freq[x]>10]
 gt_lz=ratio(sum(occ_lengths[i]for i in gt_idx),b_lz)
 spectrum.append(("gt10",len(gt),r12(ratio(len(gt),v)),r12(ratio(sum(freq
  [x]for x in gt),n)),r12(ratio(v,v)),r12(ratio(n,n)),r12(gt_ent),r12(
  tk+gt_ent),r12(gt_lz),r12(cum_lz+gt_lz),r12(tU([occ_lengths[i
  ]for i in gt_idx])),r12(tU([first_pos[x]for x in gt]))))
 oE=(h_bits,per_token)
 i0=il(x for x,f in freq.items()if f>=3);per_id=[]
 uc,ub={},{}
 for ident in i0:
  f=freq[ident];p=ratio(f,n);pY= -math.log2(p)if p>0 else 0.0
  term= -p*math.log(p)if p>0 else 0.0;t2=list(ids);t2.remove(ident)
  sR=[x for x in ids if x!=ident]
  def leave(seq):
   sE=kR(seq)
   hb=(eW(sE)/math.log(2)if seq else 0.0)
   vals=(hb,ratio(cm(seq)["total"],len(seq)))
   out=[r12(x)for x in vals]
   for val,base in zip(vals,oE):
    out.append(r12(val-base));out.append(r12(ratio(val,base)))
   return tuple(out),vals
  occ,sc=leave(t2);typ,sQ=leave(sR)
  uc[ident]=sQ[1]-oE[1];ub[ident]=sc[1]-oE[1]
  md=sum(occ_lengths[i]for i,x in enumerate(ids)if x==ident)
  per_id.append((ident,f,r12(p),r12(pY),r12(term),r12(ratio(term,h
   )),core["covering_counts"].get(ident,0),core["covered_counts"].get(
   ident,0),r12(md),r12(ratio(md,b_lz)))+occ+typ)
 if i0:
  oq=[lambda d:d< -0.1,lambda d:-0.1<=d< -0.01,lambda d:-0.01<=d<0
   ,lambda d:0<=d<0.01,lambda d:0.01<=d<0.1,lambda d:d>=0.1]
  ta=[il(x for x in i0 if test(uc[x]))for
   test in oq]
  oQ=sorted(i0,key=lambda x:(-freq[x],repr(x)))
  rn=sorted(i0,key=lambda x:(freq[x],repr(x)))
  def entry(x):
   p=ratio(freq[x],n)
   return(x,freq[x],r12(-math.log2(p))if p>0 else 0.0,r12(sum(occ_lengths
    [i]for i,y in enumerate(ids)if y==x)),r12(uc[x]),r12(ub[x])
    )
  eligible=(len(i0),stats4([uc[x]for x in i0]),
   stats4([ub[x]for x in i0]),[(len(bd),bd)for bd in
   ta],[entry(x)for x in oQ[:10]],[entry(x)for x in rn[
   :10]],per_id)
 else:
  eligible=(0,(0.0,)*4,(0.0,)*4,[(0,[])]*6,[],[],[])
 if n and v:
  vals=list(freq.values())
  summary=[r12(v/n),r12(n/v),r12(pC(vals)),r12(t6(vals))]
  bands={"above_mean":il(x for x,f in freq.items()if f*v>n),
   "at_mean":il(x for x,f in freq.items()if f*v==n),
   "below_mean":il(x for x,f in freq.items()if f*v<n)}
 else:
  summary=[0.0,0.0,0.0,0.0];bands={"above_mean":[],"at_mean":[],"below_mean":[]}
 return{"plugin":plugin,"heptaquadragesary":b2,
  "primary":r12(primary),"variants":variants,"entropy_comp":entropy_comp,
  "richness_comp":richness_comp,"shares":shares,"spectrum":spectrum,
  "eligible":eligible,"summary":summary,"bands":bands}
def nY(ids):
 freq=kR(ids);n=len(ids)
 if not n:
  return[0.0,0.0,0.0]
 desc=sorted(freq.values(),reverse=True)
 return[r12(sum(desc[:min(k,len(desc))])/n)for k in(1,5,10)]
def oL():
 return[p.read_text(errors="replace")for p in sorted(REPO.rglob("*.md"))]
def kC():
 out=[]
 for text in oL():
  out+=re.findall(r"analyze_results identifier-heptaquadragesary-escape",
   text,flags=re.IGNORECASE)
 return out
def fz():
 return sum(len(re.findall(r"identifier-heptaquadragesary-escape",t,flags
  =re.IGNORECASE))for t in oL())
def test_analyze_results_identifier_heptaquadragesary_escape_total():
 ids=eh();assert len(ids)==EXPECTED_TOTAL
 assert len(set(ids))==EXPECTED_DISTINCT
def test_analyze_results_identifier_heptaquadragesary_escape_maximum():
 ids=eh()
 assert max(kR(ids).values())==EXPECTED_MAX_FREQUENCY
 assert iA(ids,EXPECTED_MAX_FREQUENCY)==EXPECTED_MAX_SORTED
def test_analyze_results_identifier_heptaquadragesary_escape_minimum():
 ids=eh()
 assert min(kR(ids).values())==EXPECTED_MIN_FREQUENCY
 assert iA(ids,EXPECTED_MIN_FREQUENCY)==EXPECTED_MIN_SORTED
def test_analyze_results_identifier_heptaquadragesary_escape_plugin():
 t9=bU(eh())
 assert t9["plugin"]==EXPECTED_PLUGIN;h=EXPECTED_PLUGIN[0]
 assert abs(EXPECTED_PLUGIN[1]-h/math.log(2))<1e-9
 assert abs(EXPECTED_PLUGIN[3]-math.exp(h))<1e-9
def test_analyze_results_identifier_heptaquadragesary_escape_primary():
 t9=bU(eh())
 assert t9["heptaquadragesary"]==EXPECTED_HEPTAQUADRAGESARY
 assert t9["primary"]==EXPECTED_PRIMARY;prim=EXPECTED_HEPTAQUADRAGESARY[0]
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
  "heptaquadragesary_digit_chars","backslash_chars",
  "hexaquadragesary_digit_chars","x_chars","octal_digit_chars",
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
 assert sum(prim[42][22][17][1])==2*prim[42][23];assert len(prim[42][22][17][1])==47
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
 assert prim[42][39]==(0,11,0);assert len(EXPECTED_HEPTAQUADRAGESARY[1])==126
 assert EXPECTED_HEPTAQUADRAGESARY[1][0][0]=="heptaquadragesary"
 assert EXPECTED_HEPTAQUADRAGESARY[1][1][0]=="hexaquadragesary"
 assert EXPECTED_HEPTAQUADRAGESARY[1][2][0]=="pentaquadragesary"
 assert EXPECTED_HEPTAQUADRAGESARY[1][3][0]=="tetraquadragesary"
 assert EXPECTED_HEPTAQUADRAGESARY[1][4][0]=="triquadragesary"
 assert EXPECTED_HEPTAQUADRAGESARY[1][5][0]=="duoquadragesary"
 assert EXPECTED_HEPTAQUADRAGESARY[1][6][0]=="henaquadragesary"
 assert EXPECTED_HEPTAQUADRAGESARY[1][7][0]=="quadragesary"
 assert EXPECTED_HEPTAQUADRAGESARY[1][8][0]=="enneatriacontary"
 assert EXPECTED_HEPTAQUADRAGESARY[1][9][0]=="octatriacontary"
 assert EXPECTED_HEPTAQUADRAGESARY[1][10][0]=="heptatriacontary"
 assert EXPECTED_HEPTAQUADRAGESARY[1][11][0]=="hexatriacontary"
 assert EXPECTED_HEPTAQUADRAGESARY[1][12][0]=="pentatriacontary"
 assert EXPECTED_HEPTAQUADRAGESARY[1][13][0]=="tetratriacontary"
 assert EXPECTED_HEPTAQUADRAGESARY[1][14][0]=="tritriacontary"
 assert EXPECTED_HEPTAQUADRAGESARY[1][15][0]=="dotriacontary"
 assert EXPECTED_HEPTAQUADRAGESARY[1][16][0]=="hentriacontary"
 assert EXPECTED_HEPTAQUADRAGESARY[1][17][0]=="triacontary"
 assert EXPECTED_HEPTAQUADRAGESARY[1][18][0]=="enneaicosary"
 assert EXPECTED_HEPTAQUADRAGESARY[1][19][0]=="octaicosary"
 assert EXPECTED_HEPTAQUADRAGESARY[1][20][0]=="heptaicosary"
 assert EXPECTED_HEPTAQUADRAGESARY[1][21][0]=="hexaicosary"
 assert EXPECTED_HEPTAQUADRAGESARY[1][22][0]=="pentaicosary"
 assert EXPECTED_HEPTAQUADRAGESARY[1][23][0]=="icositetradary"
 assert EXPECTED_HEPTAQUADRAGESARY[1][24][0]=="icositridary"
 assert EXPECTED_HEPTAQUADRAGESARY[1][25][0]=="icosididary"
 assert EXPECTED_HEPTAQUADRAGESARY[1][26][0]=="icosihenary"
 assert EXPECTED_HEPTAQUADRAGESARY[1][27][0]=="icosary"
 assert EXPECTED_HEPTAQUADRAGESARY[1][28][0]=="enneadecary"
 assert EXPECTED_HEPTAQUADRAGESARY[1][29][0]=="octodecary"
 assert EXPECTED_HEPTAQUADRAGESARY[1][30][0]=="heptadecary"
 assert EXPECTED_HEPTAQUADRAGESARY[1][31][0]=="hexadecary"
 assert EXPECTED_HEPTAQUADRAGESARY[1][32][0]=="pentadecary"
 assert EXPECTED_HEPTAQUADRAGESARY[1][33][0]=="tetradecary"
 assert EXPECTED_HEPTAQUADRAGESARY[1][34][0]=="tridecary"
 assert EXPECTED_HEPTAQUADRAGESARY[1][35][0]=="duodecary"
 assert EXPECTED_HEPTAQUADRAGESARY[1][36][0]=="undecary"
 assert EXPECTED_HEPTAQUADRAGESARY[1][37][0]=="nonary"
 assert EXPECTED_HEPTAQUADRAGESARY[1][38][0]=="octonary"
 assert EXPECTED_HEPTAQUADRAGESARY[1][39][0]=="septenary"
 assert EXPECTED_HEPTAQUADRAGESARY[1][40][0]=="senary"
 assert EXPECTED_HEPTAQUADRAGESARY[1][41][0]=="quinary"
 assert EXPECTED_HEPTAQUADRAGESARY[1][42][0]=="quaternary"
 assert EXPECTED_HEPTAQUADRAGESARY[1][43][0]=="ternary"
 assert EXPECTED_HEPTAQUADRAGESARY[1][44][0]=="decimal"
 assert EXPECTED_HEPTAQUADRAGESARY[1][45][0]=="binary"
 assert EXPECTED_HEPTAQUADRAGESARY[1][46][0]=="hex"
 assert EXPECTED_HEPTAQUADRAGESARY[1][47][0]=="octal"
 assert EXPECTED_HEPTAQUADRAGESARY[1][48][0]=="shell"
 assert EXPECTED_HEPTAQUADRAGESARY[1][49][0]=="regex"
 assert EXPECTED_HEPTAQUADRAGESARY[1][50][0]=="js"
 assert EXPECTED_HEPTAQUADRAGESARY[1][51][0]=="css"
 assert EXPECTED_HEPTAQUADRAGESARY[1][52][0]=="hent"
 assert EXPECTED_HEPTAQUADRAGESARY[1][53][0]=="uesc"
 assert EXPECTED_HEPTAQUADRAGESARY[1][54][0]=="utf7"
 assert EXPECTED_HEPTAQUADRAGESARY[1][55][0]=="puny"
 assert EXPECTED_HEPTAQUADRAGESARY[1][56][0]=="pct"
 assert EXPECTED_HEPTAQUADRAGESARY[1][57][0]=="qp"
 assert EXPECTED_HEPTAQUADRAGESARY[1][58][0]=="base91"
 assert EXPECTED_HEPTAQUADRAGESARY[1][59][0]=="z85"
 assert EXPECTED_HEPTAQUADRAGESARY[1][60][0]=="base45"
 assert EXPECTED_HEPTAQUADRAGESARY[1][61][0]=="base62"
 assert EXPECTED_HEPTAQUADRAGESARY[1][62][0]=="base58"
 assert EXPECTED_HEPTAQUADRAGESARY[1][63][0]=="base85"
 assert EXPECTED_HEPTAQUADRAGESARY[1][64][0]=="base16"
 assert EXPECTED_HEPTAQUADRAGESARY[1][65][0]=="base32"
 assert EXPECTED_HEPTAQUADRAGESARY[1][66][0]=="base64"
 assert EXPECTED_HEPTAQUADRAGESARY[1][67][0]=="yenc"
 assert EXPECTED_HEPTAQUADRAGESARY[1][68][0]=="xxe"
 assert EXPECTED_HEPTAQUADRAGESARY[1][69][0]=="uue"
 assert EXPECTED_HEPTAQUADRAGESARY[1][70][0]=="hqx"
 assert EXPECTED_HEPTAQUADRAGESARY[1][71][0]=="hog"
 assert EXPECTED_HEPTAQUADRAGESARY[1][72][0]=="grp"
 assert EXPECTED_HEPTAQUADRAGESARY[1][73][0]=="wad"
 assert EXPECTED_HEPTAQUADRAGESARY[1][74][0]=="pak"
 assert EXPECTED_HEPTAQUADRAGESARY[1][75][0]=="zoo"
 assert EXPECTED_HEPTAQUADRAGESARY[1][76][0]=="arc"
 assert EXPECTED_HEPTAQUADRAGESARY[1][77][0]=="lha"
 assert EXPECTED_HEPTAQUADRAGESARY[1][78][0]=="arj"
 assert EXPECTED_HEPTAQUADRAGESARY[1][79][0]=="cab"
 assert EXPECTED_HEPTAQUADRAGESARY[1][80][0]=="rar"
 assert EXPECTED_HEPTAQUADRAGESARY[1][81][0]=="ar"
 assert EXPECTED_HEPTAQUADRAGESARY[1][82][0]=="cpio"
 assert EXPECTED_HEPTAQUADRAGESARY[1][83][0]=="tar"
 assert EXPECTED_HEPTAQUADRAGESARY[1][84][0]=="7z"
 assert EXPECTED_HEPTAQUADRAGESARY[1][85][0]=="zip"
 assert EXPECTED_HEPTAQUADRAGESARY[1][86][0]=="zlib"
 assert EXPECTED_HEPTAQUADRAGESARY[1][87][0]=="gzip"
 assert prim[42][22][7][0]=="x_marker_count"
 assert prim[42][22][8][0]=="heptaquadragesary_digit_count"
 assert prim[42][22][9][0]=="backslase_count"
 assert prim[42][22][10][0]=="hexaquadragesary_digit_count"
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
 assert EXPECTED_HEPTAQUADRAGESARY[1][88][0]=="xz"
 for row in EXPECTED_HEPTAQUADRAGESARY[1]:
  assert abs(row[2]-(prim[0]-row[1]))<1e-9;assert abs(row[4]-(row[1]-prim[0]))<1e-9
 token=EXPECTED_HEPTAQUADRAGESARY[2];assert len(token[0])==min(10,prim[11]+prim[17])
 assert len(token[1])==min(10,prim[11]+prim[17])
 for elem in token[0]+token[1]:
  assert elem[2]in("literal","rep_match","explicit_match","uncompressed")
  assert elem[6]>0
  if elem[2]=="literal":
   assert elem[4]==1
  elif elem[2]in("rep_match","explicit_match"):
   assert elem[4]>=2;assert elem[5]>=1
def test_analyze_results_identifier_heptaquadragesary_escape_prefix():
 rows=EXPECTED_HEPTAQUADRAGESARY[3];prim=EXPECTED_HEPTAQUADRAGESARY[0]
 assert rows[-1][0]==EXPECTED_TOTAL;assert rows[-1][2]==prim[0]
 for row in rows:
  assert abs(row[3]-row[2]/row[0])<1e-9;assert abs(row[4]-row[2]/row[0])<1e-9
def test_analyze_results_identifier_heptaquadragesary_escape_variants():
 t9=bU(eh())
 assert t9["variants"]==EXPECTED_VARIANTS;rows=EXPECTED_VARIANTS[0]
 assert len(rows)==76
 for row in rows:
  assert row[3]+row[4]==row[1];assert row[5]>=row[7]
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
  assert row[10]is True or(row[0]=="data_8bit"and EXPECTED_DISTINCT>256),row[
   0]
def test_analyze_results_identifier_heptaquadragesary_escape_nv_sens():
 nv=EXPECTED_VARIANTS[1]
 assert[r[0]for r in nv]==["first_half","second_half","even_positions",
  "odd_positions"]
 for row in nv:
  assert row[3]+row[4]==row[1];assert row[10]is True
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
 sens=EXPECTED_VARIANTS[2];assert len(sens)==2
 for row in sens:
  assert row[10]is True;assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_heptaquadragesary_escape_comp():
 t9=bU(eh())
 assert t9["entropy_comp"]==EXPECTED_ENTROPY_COMP
 assert len(EXPECTED_ENTROPY_COMP)==159
 assert[r[0]for r in EXPECTED_ENTROPY_COMP[:6]]==["heptaquadragesary",
  "hexaquadragesary","pentaquadragesary","tetraquadragesary",
  "triquadragesary","duoquadragesary"]
 for row in EXPECTED_ENTROPY_COMP:
  assert abs(row[2]-(row[1]-EXPECTED_PLUGIN[1]))<1e-9
  assert abs(row[4]-(row[1]-EXPECTED_PRIMARY))<1e-9
 assert t9["richness_comp"]==EXPECTED_RICHNESS_COMP
 assert len(EXPECTED_RICHNESS_COMP)==14;assert t9["shares"]==EXPECTED_SHARES
 assert abs(EXPECTED_RICHNESS_COMP[-1][1]-EXPECTED_DISTINCT/
  EXPECTED_TOTAL)<1e-9
def test_analyze_results_identifier_heptaquadragesary_escape_spectrum():
 t9=bU(eh())
 assert t9["spectrum"]==EXPECTED_SPECTRUM
 assert[r[0]for r in EXPECTED_SPECTRUM]==list(range(1,11))+["gt10"]
 assert sum(r[1]for r in EXPECTED_SPECTRUM)==EXPECTED_DISTINCT
 assert EXPECTED_SPECTRUM[-1][4]==1.0;assert EXPECTED_SPECTRUM[-1][5]==1.0
 assert EXPECTED_SPECTRUM[-1][9]==1.0
def test_analyze_results_identifier_heptaquadragesary_escape_eligible():
 t9=bU(eh())
 assert t9["eligible"]==EXPECTED_ELIGIBLE
def test_analyze_results_identifier_heptaquadragesary_escape_elig_ids():
 q0=[]
 for count,band in EXPECTED_ELIGIBLE[3]:
  assert count==len(band);assert band==sorted(band);q0+=band
 assert len(EXPECTED_ELIGIBLE[3])==6;assert len(q0)==EXPECTED_ELIGIBLE[0]
 assert len(set(q0))==len(q0);per_id=EXPECTED_ELIGIBLE[6]
 assert[e[0]for e in per_id]==sorted(q0);assert all(e[1]>=3 for e in per_id)
 for entry in per_id:
  assert len(entry)==22;assert abs(entry[2]-entry[1]/EXPECTED_TOTAL)<1e-9
  assert abs(entry[3]+math.log2(entry[2]))<1e-9;assert entry[6]>=1
  assert entry[7]<=entry[1];assert entry[8]>=0.0;assert 0.0<=entry[9]<=1.0
  assert abs(entry[14]-(entry[11]-EXPECTED_PRIMARY))<1e-9
  assert abs(entry[20]-(entry[17]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_heptaquadragesary_escape_elig_order():
 top_f=[e[1]for e in EXPECTED_ELIGIBLE[4]]
 q2=[e[1]for e in EXPECTED_ELIGIBLE[5]]
 assert top_f==sorted(top_f,reverse=True);assert q2==sorted(q2)
 for stats in EXPECTED_ELIGIBLE[1:3]:
  assert stats[2]<=stats[1]<=stats[3];assert stats[2]<=stats[0]<=stats[3]
def test_analyze_results_identifier_heptaquadragesary_escape_summary():
 t9=bU(eh())
 assert t9["summary"]==EXPECTED_SUMMARY
 assert abs(EXPECTED_SUMMARY[0]-EXPECTED_DISTINCT/EXPECTED_TOTAL)<1e-9
 assert abs(EXPECTED_SUMMARY[1]-EXPECTED_TOTAL/EXPECTED_DISTINCT)<1e-9
def test_analyze_results_identifier_heptaquadragesary_escape_bands():
 t9=bU(eh())
 assert t9["bands"]==EXPECTED_BANDS
 counts={k:len(v)for k,v in EXPECTED_BANDS.items()}
 assert counts==EXPECTED_BAND_COUNTS;assert sum(counts.values())==EXPECTED_DISTINCT
def test_analyze_results_identifier_heptaquadragesary_escape_top_shares():
 ids=eh();assert nY(ids)==EXPECTED_TOP_SHARES
 assert EXPECTED_TOP_SHARES[0]<=EXPECTED_TOP_SHARES[1]
 assert EXPECTED_TOP_SHARES[1]<=EXPECTED_TOP_SHARES[2]
def test_analyze_results_identifier_heptaquadragesary_escape_top10():
 freq=kR(eh())
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_TOP10
def test_analyze_results_identifier_heptaquadragesary_escape_bottom10():
 freq=kR(eh())
 ranked=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_BOTTOM10
def test_analyze_results_identifier_heptaquadragesary_escape_dist():
 freq=kR(eh())
 dist=dict(sorted(Counter(freq.values()).items()));assert dist==EXPECTED_FOF
 assert sum(dist.values())==EXPECTED_DISTINCT
 assert sum(f*c for f,c in dist.items())==EXPECTED_TOTAL
def test_analyze_results_identifier_heptaquadragesary_escape_probes():
 gamma=0.5772156649015328606;assert abs(to(1)+gamma)<1e-9
 assert abs(sP(1)-math.pi**2/6)<1e-9;assert gy(5)=="00101"
 assert gu(5)=="01101";assert gC(4)=="101000"
 assert dq(1)==[0];assert dq(2)==[1]
 assert dq(3)==[0,0];assert dq(4)==[1,0]
 assert fr(0)==8
 assert bS(b"","primary",64,b"\r\n")==(b"",0,(0,0,
  0,0,0,0,0,-1,0,0,0,0.0,0,(0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0
  ,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0),0,0),[])
 assert bS(b"\x00","primary",64,b"\r\n")[0]==b"\\x00"
 assert bS(b"Hello","primary",64,b"\r\n")[0]==b"\\x1P\\x27\\x2E"b"\\x2E\\x2H"
 assert bS(b"\x00\xff","primary",64,b"\r\n")[0]==b"\\x00\\x5K"
 assert bS(b"\x00\x01\x0a\xff","minimal",64,
  b"\r\n")[0]==b"\\x0\\x1\\xA\\x5K"
 assert bS(b"\x00\xff","heptaicosesc",64,b"\r\n")[
  0]==b"\\a00\\a9C"
 assert bG(b"\\a00\\a9C\r\n","heptaicosesc",
  64,b"\r\n",[8])==b"\x00\xff"
 assert bG(b"\\a9D\r\n","heptaicosesc",64,
  b"\r\n",[4])is None
 assert bS(b"\x00\xff","hexaquadragesc",64,b"\r\n"
  )[0]==b"\\x00\\x5P"
 assert bG(b"\\x00\\x5P\r\n","hexaquadragesc"
  ,64,b"\r\n",[8])==b"\x00\xff"
 assert bG(b"\\x5Q\r\n","hexaquadragesc",64,
  b"\r\n",[4])is None
 assert bS(b"\x00\xff","pentaquadragesc",64,
  b"\r\n")[0]==b"\\x00\\x5U"
 assert bG(b"\\x00\\x5U\r\n",
  "pentaquadragesc",64,b"\r\n",[8])==b"\x00\xff"
 assert bG(b"\\x5V\r\n","pentaquadragesc",64,
  b"\r\n",[4])is None
 assert bS(b"\x00\xff","tetraquadragesc",64,
  b"\r\n")[0]==b"\\x00\\x5Z"
 assert bG(b"\\x00\\x5Z\r\n",
  "tetraquadragesc",64,b"\r\n",[8])==b"\x00\xff"
 assert bG(b"\\x5a\r\n","tetraquadragesc",64,
  b"\r\n",[4])is None
 assert bS(b"\x00\xff","triquadragesc",64,b"\r\n")[
  0]==b"\\x00\\x5e"
 assert bG(b"\\x00\\x5e\r\n","triquadragesc",
  64,b"\r\n",[8])==b"\x00\xff"
 assert bG(b"\\x5f\r\n","triquadragesc",64,
  b"\r\n",[4])is None
 assert bS(b"\x00\xff","duoquadragesc",64,b"\r\n")[
  0]==b"\\x00\\x63"
 assert bG(b"\\x00\\x63\r\n","duoquadragesc",
  64,b"\r\n",[8])==b"\x00\xff"
 assert bG(b"\\x64\r\n","duoquadragesc",64,
  b"\r\n",[4])is None
 assert bS(b"\x00\xff","henaquadragesc",64,b"\r\n"
  )[0]==b"\\x00\\x69"
 assert bG(b"\\x00\\x69\r\n","henaquadragesc"
  ,64,b"\r\n",[8])==b"\x00\xff"
 assert bG(b"\\x6A\r\n","henaquadragesc",64,
  b"\r\n",[4])is None
 assert bS(b"\x00\xff","quadragesc",64,b"\r\n")[0]\
  ==b"\\x00\\x6F"
 assert bG(b"\\x00\\x6F\r\n","quadragesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bG(b"\\x6G\r\n","quadragesc",64,
  b"\r\n",[4])is None
 assert bS(b"\x00\xff","enneatriacontesc",64,
  b"\r\n")[0]==b"\\x00\\x6L"
 assert bG(b"\\x00\\x6L\r\n",
  "enneatriacontesc",64,b"\r\n",[8])==b"\x00\xff"
 assert bG(b"\\x6M\r\n","enneatriacontesc",64
  ,b"\r\n",[4])is None
 assert bS(b"\x00\xff","octatriacontesc",64,
  b"\r\n")[0]==b"\\x00\\x6R"
 assert bG(b"\\x00\\x6R\r\n",
  "octatriacontesc",64,b"\r\n",[8])==b"\x00\xff"
 assert bG(b"\\x6S\r\n","octatriacontesc",64,
  b"\r\n",[4])is None
 assert bS(b"\x00\xff","heptatriacontesc",64,
  b"\r\n")[0]==b"\\x00\\x6X"
 assert bG(b"\\x00\\x6X\r\n",
  "heptatriacontesc",64,b"\r\n",[8])==b"\x00\xff"
 assert bG(b"\\x6Y\r\n","heptatriacontesc",64
  ,b"\r\n",[4])is None
 assert bS(b"\x00\xff","hexatriacontesc",64,
  b"\r\n")[0]==b"\\x00\\x73"
 assert bG(b"\\x00\\x73\r\n",
  "hexatriacontesc",64,b"\r\n",[8])==b"\x00\xff"
 assert bG(b"\\x74\r\n","hexatriacontesc",64,
  b"\r\n",[4])is None
 assert bS(b"\x00\xff","pentatriacontesc",64,
  b"\r\n")[0]==b"\\x00\\x7A"
 assert bG(b"\\x00\\x7A\r\n",
  "pentatriacontesc",64,b"\r\n",[8])==b"\x00\xff"
 assert bG(b"\\x7B\r\n","pentatriacontesc",64
  ,b"\r\n",[4])is None
 assert bS(b"\x00\xff","tetratriacontesc",64,
  b"\r\n")[0]==b"\\v00\\v7H"
 assert bG(b"\\v00\\v7H\r\n",
  "tetratriacontesc",64,b"\r\n",[8])==b"\x00\xff"
 assert bG(b"\\v7I\r\n","tetratriacontesc",64
  ,b"\r\n",[4])is None
 assert bS(b"\x00\xff","tritriacontesc",64,b"\r\n"
  )[0]==b"\\b00\\b7O"
 assert bG(b"\\b00\\b7O\r\n","tritriacontesc"
  ,64,b"\r\n",[8])==b"\x00\xff"
 assert bG(b"\\b7P\r\n","tritriacontesc",64,
  b"\r\n",[4])is None
 assert bS(b"\x00\xff","dotriacontesc",64,b"\r\n")[
  0]==b"\\r00\\r7V"
 assert bG(b"\\r00\\r7V\r\n","dotriacontesc",
  64,b"\r\n",[8])==b"\x00\xff"
 assert bG(b"\\r80\r\n","dotriacontesc",64,
  b"\r\n",[4])is None
 assert bS(b"\x00\xff","hentriacontesc",64,b"\r\n"
  )[0]==b"\\f00\\f87"
 assert bG(b"\\f00\\f87\r\n","hentriacontesc"
  ,64,b"\r\n",[8])==b"\x00\xff"
 assert bG(b"\\f88\r\n","hentriacontesc",64,
  b"\r\n",[4])is None
 assert bS(b"\x00\xff","triacontesc",64,b"\r\n")[0
  ]==b"\\m00\\m8F"
 assert bG(b"\\m00\\m8F\r\n","triacontesc",64
  ,b"\r\n",[8])==b"\x00\xff"
 assert bG(b"\\m8G\r\n","triacontesc",64,
  b"\r\n",[4])is None
 assert bS(b"\x00\xff","enneaicosesc",64,b"\r\n")[
  0]==b"\\l00\\l8N"
 assert bG(b"\\l00\\l8N\r\n","enneaicosesc",
  64,b"\r\n",[8])==b"\x00\xff"
 assert bG(b"\\l8O\r\n","enneaicosesc",64,
  b"\r\n",[4])is None
 assert bS(b"\x00\xff","octaicosesc",64,b"\r\n")[0
  ]==b"\\j00\\j93"
 assert bG(b"\\j00\\j93\r\n","octaicosesc",64
  ,b"\r\n",[8])==b"\x00\xff"
 assert bG(b"\\j94\r\n","octaicosesc",64,
  b"\r\n",[4])is None
 assert bS(b"\x00\xff","hexaicosesc",64,b"\r\n")[0
  ]==b"\\z00\\z9L"
 assert bG(b"\\z00\\z9L\r\n","hexaicosesc",64
  ,b"\r\n",[8])==b"\x00\xff"
 assert bG(b"\\z9M\r\n","hexaicosesc",64,
  b"\r\n",[4])is None
 assert bS(b"\x00\xff","pentaicosesc",64,b"\r\n")[
  0]==b"\\y00\\yA5"
 assert bG(b"\\y00\\yA5\r\n","pentaicosesc",
  64,b"\r\n",[8])==b"\x00\xff"
 assert bG(b"\\yA6\r\n","pentaicosesc",64,
  b"\r\n",[4])is None
 assert bS(b"\x00\xff","icositetresc",64,b"\r\n")[
  0]==b"\\k00\\kAF"
 assert bG(b"\\k00\\kAF\r\n","icositetresc",
  64,b"\r\n",[8])==b"\x00\xff"
 assert bG(b"\\kB0\r\n","icositetresc",64,
  b"\r\n",[4])is None
 assert bS(b"\x00\xff","icositriesc",64,b"\r\n")[0
  ]==b"\\g00\\gB2"
 assert bG(b"\\g00\\gB2\r\n","icositriesc",64
  ,b"\r\n",[8])==b"\x00\xff"
 assert bG(b"\\gB3\r\n","icositriesc",64,
  b"\r\n",[4])is None
 assert bS(b"\x00\xff","icosididesc",64,b"\r\n")[0
  ]==b"\\v00\\vBD"
 assert bG(b"\\v00\\vBD\r\n","icosididesc",64
  ,b"\r\n",[8])==b"\x00\xff"
 assert bG(b"\\vBE\r\n","icosididesc",64,
  b"\r\n",[4])is None
 assert bS(b"\x00\xff","icosihenesc",64,b"\r\n")[0
  ]==b"\\w00\\wC3"
 assert bG(b"\\w00\\wC3\r\n","icosihenesc",64
  ,b"\r\n",[8])==b"\x00\xff"
 assert bG(b"\\wC4\r\n","icosihenesc",64,
  b"\r\n",[4])is None
 assert bS(b"\x00\xff","icosaesc",64,b"\r\n")[0]==b"\\i00\\iCF"
 assert bG(b"\\i00\\iCF\r\n","icosaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bG(b"\\iCG\r\n","icosaesc",64,b"\r\n"
  ,[4])is None
 assert bS(b"\x00\xff","enneaesc",64,b"\r\n")[0]==b"\\n00\\nD8"
 assert bG(b"\\n00\\nD8\r\n","enneaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bG(b"\\nD9\r\n","enneaesc",64,b"\r\n"
  ,[4])is None
 assert bS(b"\x00\xff","octaesc",64,b"\r\n")[0]==b"\\o00\\oE3"
 assert bG(b"\\o00\\oE3\r\n","octaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bG(b"\\oE4\r\n","octaesc",64,b"\r\n",
  [4])is None
 assert bS(b"\x00\xff","heptaesc",64,b"\r\n")[0]==b"\\e00\\eF0"
 assert bG(b"\\e00\\eF0\r\n","heptaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bG(b"\\eF1\r\n","heptaesc",64,b"\r\n"
  ,[4])is None
 assert bS(b"\x00\xff","hexaesc",64,b"\r\n")[0]==b"\\h00\\hFF"
 assert bG(b"\\h00\\hFF\r\n","hexaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bG(b"\\hff\r\n","hexaesc",64,b"\r\n",
  [4])is None
 assert bS(b"\x00\xff","pentaesc",64,b"\r\n")[0]==b"\\p000\\p120"
 assert bG(b"\\p000\\p120\r\n","pentaesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bG(b"\\p121\r\n","pentaesc",64,
  b"\r\n",[5])is None
 assert bS(b"\x00\xff","tetraesc",64,b"\r\n")[0]==b"\\q000\\q143"
 assert bG(b"\\q000\\q143\r\n","tetraesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bG(b"\\q144\r\n","tetraesc",64,
  b"\r\n",[5])is None
 assert bS(b"\x00\xff","triesc",64,b"\r\n")[0]==b"\\t000\\t168"
 assert bG(b"\\t000\\t168\r\n","triesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bG(b"\\t169\r\n","triesc",64,b"\r\n",
  [5])is None
 assert bS(b"\x00\xff","duoesc",64,b"\r\n")[0]==b"\\d000\\d193"
 assert bS(b"\x00\xff","unesc",64,b"\r\n")[0]==b"\\u000\\u212"
 assert bS(b"\x00\xff","nonesc",64,b"\r\n")[0]==b"\\9000\\9313"
 assert bS(b"\x00\xff","octesc",64,b"\r\n")[0]==b"\\8000\\8377"
 assert bS(b"\x00\xff","septesc",64,b"\r\n")[0]==b"\\7000\\7513"
 assert bS(b"\x00\xff","ternesc",64,b"\r\n")[0]==b"\\t000000\\t100110"
 assert bS(b"Hi&<>$'\\\x00","chrprint",64,b"\r\n")[
  0]==b"Hi&<>$'\\x1j\\x00"
 assert bG(b"\\x00\r\n","primary",64,b"\r\n",
  [4])==b"\x00"
 assert bG(b"\\x1P\\x27\r\n","primary",64,
  b"\r\n",[8])==b"He"
 assert bG(b"\\x5K\r\n","primary",64,b"\r\n",
  [4])==b"\xff"
 assert bG(b"\\x0a\r\n","primary",64,b"\r\n",
  [4])==b"$"
 assert bG(b"\\x0b\r\n","primary",64,b"\r\n",
  [4])==b"%"
 assert bG(b"\\x0c\r\n","primary",64,b"\r\n",
  [4])==b"&"
 assert bG(b"\\x0d\r\n","primary",64,b"\r\n",
  [4])==b"'"
 assert bG(b"\\x0e\r\n","primary",64,b"\r\n",
  [4])==b"("
 assert bG(b"\\x0f\r\n","primary",64,b"\r\n",
  [4])==b")"
 assert bG(b"\\x0g\r\n","primary",64,b"\r\n",
  [4])==b"*"
 assert bG(b"\\x0h\r\n","primary",64,b"\r\n",
  [4])==b"+"
 assert bG(b"\\x0i\r\n","primary",64,b"\r\n",
  [4])==b","
 assert bG(b"\\x0j\r\n","primary",64,b"\r\n",
  [4])==b"-"
 assert bG(b"\\x0k\r\n","primary",64,b"\r\n",
  [4])==b"."
 assert bG(b"\\x0l\r\n","primary",64,b"\r\n",
  [4])is None
 assert bG(b"\\x0m\r\n","primary",64,b"\r\n",
  [4])is None
 assert bG(b"\\x0n\r\n","primary",64,b"\r\n",
  [4])is None
 assert bG(b"\\x0o\r\n","primary",64,b"\r\n",
  [4])is None
 assert bG(b"\\x0p\r\n","primary",64,b"\r\n",
  [4])is None
 assert bG(b"\\x0q\r\n","primary",64,b"\r\n",
  [4])is None
 assert bG(b"\\x0r\r\n","primary",64,b"\r\n",
  [4])is None
 assert bG(b"\\x0s\r\n","primary",64,b"\r\n",
  [4])is None
 assert bG(b"\\x0t\r\n","primary",64,b"\r\n",
  [4])is None
 assert bG(b"\\x0u\r\n","primary",64,b"\r\n",
  [4])is None
 assert bG(b"\\x0v\r\n","primary",64,b"\r\n",
  [4])is None
 assert bG(b"\\x0w\r\n","primary",64,b"\r\n",
  [4])is None
 assert bG(b"\\x0x\r\n","primary",64,b"\r\n",
  [4])is None
 assert bG(b"\\x0y\r\n","primary",64,b"\r\n",
  [4])is None
 assert bG(b"\\x0z\r\n","primary",64,b"\r\n",
  [4])is None
 assert bG(b"\\x5L\r\n","primary",64,b"\r\n",
  [4])is None
 assert bG(b"\\xkk\r\n","primary",64,b"\r\n",
  [4])is None
 assert bG(b"\\x0Z\r\n","primary",64,b"\r\n",
  [4])==b"#"
 assert bG(b"\\v00\r\n","primary",64,b"\r\n",
  [4])is None
 assert bG(b"x00\r\n","primary",64,b"\r\n",[3
  ])is None
 assert bG(b"\\x0\r\n","primary",64,b"\r\n",[
  3])is None
 assert bG(b"\\x0\\x1\\xA\\x5K\r\n","minimal"
  ,64,b"\r\n",[13])==b"\x00\x01\x0a\xff"
 assert bG(b"\\x00\r\n","minimal",64,b"\r\n",
  [4])is None
 assert bG(b"\\d000\\d193\r\n","duoesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bG(b"\\d194\r\n","duoesc",64,b"\r\n",
  [5])is None
 assert bG(b"\\u000\\u212\r\n","unesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bG(b"\\u213\r\n","unesc",64,b"\r\n",[
  5])is None
 assert bG(b"\\9000\\9313\r\n","nonesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bG(b"\\9314\r\n","nonesc",64,b"\r\n",
  [5])is None
 assert bG(b"\\8000\\8377\r\n","octesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bG(b"\\8400\r\n","octesc",64,b"\r\n",
  [5])is None
 assert bG(b"\\7000\\7513\r\n","septesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bG(b"\\7514\r\n","septesc",64,b"\r\n"
  ,[5])is None
 assert bG(b"\\t000000\\t100110\r\n",
  "ternesc",64,b"\r\n",[16])==b"\x00\xff"
 assert bG(b"\\t100111\r\n","ternesc",64,
  b"\r\n",[8])is None
 assert bS(b"\x00\xff","quinesc",64,b"\r\n")[0]==b"\\50000\\52010"
 assert bG(b"\\50000\\52010\r\n","quinesc",64
  ,b"\r\n",[12])==b"\x00\xff"
 assert bS(b"\x00\xff","quatesc",64,b"\r\n")[0]==b"\\q0000\\q3333"
 assert bG(b"\\q0000\\q3333\r\n","quatesc",64
  ,b"\r\n",[12])==b"\x00\xff"
 assert bG(b"Hi&<>$'\\x1j\\x00\r\n",
  "chrprint",64,b"\r\n",[15])==b"Hi&<>$'\\\x00"
 assert bG(b"\\x00 \r\n","primary",64,b"\r\n"
  ,[5])is None
 assert bG(b"\\x00\t\r\n","primary",64,
  b"\r\n",[5])is None
 assert bG(b"\xff\\n00\r\n","primary",64,
  b"\r\n",[5])is None
 ox=bS(b"foob","check",64,b"\r\n")
 sp=bG(ox[0]+b"\r\n","check",64,
  b"\r\n",[len(r)for r in ox[3]])
 assert sp[:4]==b"foob";assert len(sp)==8
 single=cm(["a","a","a","a","a"])
 assert single["decode_ok"]is True;assert single["chunks"]==1
 assert single["total"]==sum(single["split"].values())
 assert single["header"]+single["payload"]==single["total"]
 assert single["header_vals"][1]=="IDENTIFIERS";assert single["header_vals"][2]==64
 assert single["header_bytes"]==(b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["heptaquadragesary_text"].startswith(
  b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["heptaquadragesary_text"].endswith(
  b"-----END IDENTIFIERS-----\r\n")
 assert single["fields"][7]==("x_marker_count",single["data_bytes"])
 assert single["fields"][8]==("heptaquadragesary_digit_count",2*single[
  "data_bytes"])
 assert single["fields"][9]==("backslase_count",single["data_bytes"])
 assert single["fields"][10]==("hexaquadragesary_digit_count",0)
 assert single["fields"][11]==("x_count",0)
 assert single["fields"][12]==("octal_digit_count",0)
 assert single["fields"][16]==("hex_digit_count",0)
 assert single["fields"][20]==("total_digit_count",2*single["data_bytes"]
  )
 assert single["fields"][5][1]==single["data_bytes"]
 assert single["fields"][13][1]==0;assert single["fields"][14][1]<=64
 pair=cm(["a","b","a","b","a","b"])
 assert pair["decode_ok"]is True;assert pair["wlit"]==1
 seq=["_a"]*20+["B"]*5+["c","d","e"];core=cm(seq)
 assert core["decode_ok"]is True;assert core["covered"]==len(seq)
 assert core["trailing"]==0;assert core["header"]+core["payload"]==core["total"]
 rP=cm([f"x{i}"for i in range(70)])
 assert rP["chunks"]==1;assert rP["decode_ok"]is True
 for kw in({"line_size":76},{"line_size":72},{"line_size":0},{
  "alphabet_mode":"boundary","line_size":60},{"alphabet_mode":"minimal"},
  {"alphabet_mode":"hexaquadragesc"},{"alphabet_mode":"pentaquadragesc"},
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
  assert cm(seq,**kw)["decode_ok"]is True,kw
 assert jw(seq)["decode_ok"]is True
 assert fL(seq)["decode_ok"]is True
 assert jH(seq)["decode_ok"]is True
 assert nR(seq)["decode_ok"]is True
 assert nM(seq)["decode_ok"]is True;assert tH(seq)["decode_ok"]is True
 assert rc(seq)["decode_ok"]is True;assert o4(seq)["decode_ok"]is True
 assert pO(seq)["decode_ok"]is True;assert sj(seq)["decode_ok"]is True
 assert ki(seq)["decode_ok"]is True;assert sY(seq)["decode_ok"]is True
 assert kd(seq)["decode_ok"]is True
 assert kd(seq)["decode_ok"]is True
 assert kf(seq)["decode_ok"]is True;assert sU(seq)["decode_ok"]is True
 assert si(seq)["decode_ok"]is True;assert qX(seq)["decode_ok"]is True
 assert qY(seq)["decode_ok"]is True;assert q4(seq)["decode_ok"]is True
 assert so(seq)["decode_ok"]is True;assert s9(seq)["decode_ok"]is True
 assert oF(seq)["decode_ok"]is True
 assert lv(seq)["decode_ok"]is True;assert sZ(seq)["decode_ok"]is True
 assert qr(seq)["decode_ok"]is True;assert o3(seq)["decode_ok"]is True
 assert uG(seq)["decode_ok"]is True;assert mj(seq)["decode_ok"]is True
 assert rY(seq)["decode_ok"]is True;assert no(seq)["decode_ok"]is True
 assert pr(seq)["decode_ok"]is True;assert rU(seq)["decode_ok"]is True
 assert pt(seq)["decode_ok"]is True;assert rW(seq)["decode_ok"]is True
 assert lA(seq)["decode_ok"]is True;assert rR(seq)["decode_ok"]is True
 assert qu(seq)["decode_ok"]is True
 assert kr(seq)["decode_ok"]is True
 assert iY(seq)["decode_ok"]is True
 assert pw(seq)["decode_ok"]is True;assert s8(seq)["decode_ok"]is True
 assert hc(seq)==s8(seq)["total"];empty=bU([])
 assert empty["primary"]==0.0;assert empty["eligible"][0]==0
 assert empty["summary"]==[0.0,0.0,0.0,0.0];assert empty["heptaquadragesary"][3]==()
 ss=bU(["a"]*20);assert ss["eligible"][0]==1
 assert ss["plugin"][0]==0.0;assert ss["primary"]>0.0
 pD=["a","b","a","c","a","b"];mixed=bU(pD)
 assert mixed["primary"]>0.0
 h_bits= -(0.5*math.log2(0.5)+(1/3)*math.log2(1/3)+(1/6)*math.log2(1/6))
 assert abs(mixed["plugin"][1]-h_bits)<1e-9;assert t5(seq)["decode_ok"]is True
 assert kT(seq)["decode_ok"]is True
 assert p9(seq)["decode_ok"]is True;assert pR(seq)["decode_ok"]is True
 assert mF(seq)["decode_ok"]is True;assert rX(seq)["decode_ok"]is True
def test_analyze_results_identifier_heptaquadragesary_escape_first_last():
 ids=eh();assert ids[:10]==EXPECTED_FIRST10
 assert ids[-10:]==EXPECTED_LAST10
 digest=hashlib.sha256(repr(ids).encode()).hexdigest();assert digest==EXPECTED_SHA256
 assert kC()==EXPECTED_DOC_ANCHORS
 assert fz()==EXPECTED_DOC_OCCURRENCES
