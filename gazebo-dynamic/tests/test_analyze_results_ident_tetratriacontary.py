"""Static parity contract (#9554): scripts/analyze_results.py identifier-tetratriacontary-escape
item-sequence codelength profile vs documented
anchors (none invented); assumptions in PR body.
EXPECTED tables and comparator core segment live in
analyze_results_ident_tetratriacontary_expected.py (split to stay under the 1048576-byte
inventory threshold)."""
import ast
import hashlib
import heapq
import math
import re
from collections import Counter
from pathlib import Path
from analyze_results_ident_tetratriacontary_expected import (
    EXPECTED_TOTAL,
    EXPECTED_DISTINCT,
    EXPECTED_MAX_FREQUENCY,
    EXPECTED_MAX_SORTED,
    EXPECTED_MIN_FREQUENCY,
    EXPECTED_MIN_SORTED,
    EXPECTED_PLUGIN,
    EXPECTED_TETRATRIACONTARY,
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
    by,
    bc,
    an,
    aF,
    am,
    aI,
    ad,
    ah,
    af,
    aC,
    ap,
    ae,
    ao,
    aD,
    aE,
    a4,
    aA,
    aN,
    aB,
    aM,
    aG,
    aH,
    aV,
    aT,
    aZ,
    ba,
    aY,
    aU,
    bb,
    a5,
    aO,
    a6,
    a3,
    a9,
    be,
    bs,
    bp,
    aj,
    aw,
    ai,
    az,
    aa,
    ag,
    ac,
    at,
    al,
    ab,
    ak,
    au,
    av,
    a0,
    aq,
    aK,
    ar,
    aJ,
    ax,
    ay,
    aS,
    aP,
    aX,
    a7,
    aW,
    aR,
    a8,
    a1,
    aL,
    a2,
    bu,
    bl,
    bq,
    bh,
    bN,
    bg,
    bt,
    bf,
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
def do():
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
def jX(ids):
 return Counter(ids)
def hE(ids,target):
 return sorted(x for x,f in jX(ids).items()if f==target)
def oI(vals):
 if not vals:
  return 0.0
 vals=sorted(vals);h=(len(vals)-1)*0.5;lo,hi=math.floor(h),math.ceil(h)
 return vals[lo]+(h-lo)*(vals[hi]-vals[lo])
def s4(vals):
 return sum(vals)/len(vals)if vals else 0.0
def tg(vals):
 if not vals:
  return 0.0
 mu=s4(vals)
 return math.sqrt(sum((v-mu)**2 for v in vals)/len(vals))
def stats4(vals):
 if not vals:
  return(0.0,0.0,0.0,0.0)
 return(r12(s4(vals)),r12(oI(vals)),r12(min(vals)),r12(max(
  vals)))
def vk_of(freq):
 return Counter(f for f in freq.values()if f>0)
def d5(freq):
 freq={x:f for x,f in freq.items()if f>0};n=sum(freq.values())
 if not n:
  return 0.0
 return-sum((f/n)*math.log(f/n)for f in freq.values())
def sx(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result-=1.0/x;x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(math.log(x)-0.5*inv-inv2/12.0+inv2**2/120.0-inv2**3/252.0)
 return result
def rV(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result+=1.0/(x*x);x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(inv+0.5*inv2+inv*inv2/6.0-inv2**2*inv/30.0+inv2**3*inv/42.0)
 return result
ALPHAS=[10**(-3+0.25*j)for j in range(17)]
def s9(freqs,n=None,v=None,js=None,ou=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 if js is None:
  js=list(range(17))
 if ou is None:
  ou=[0.0]*len(js)
 rows=[]
 for j,lp in zip(js,ou):
  a=ALPHAS[j];big_a=n+v*a
  if big_a>0 and v>0:
   e_val=sx(big_a+1)-sum(((f+a)/big_a)*sx(f+a+1)for f in freqs)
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
 primary=sum(r["w"]*r["e"]for r in rows);sZ=rows[0]if rows else None
 for r in rows:
  if sZ is None or r["w"]>sZ["w"]:
   sZ=r
 return{"rows":rows,"primary":primary,"map":sZ,"n":n,"v":v}
iU=0.5772156649015328606
def dR(k):
 qG=sum(1/j for j in range(1,k));psi_k= -iU+qG
 alt=sum(((-1)**(j-1))/j for j in range(1,k))
 qL=(math.log(2)-((-1)**(k-1))*(math.log(2)-alt))
 return-psi_k+((-1)**k)*qL
def dV(freq):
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
def eD(ids):
 freq=jX(ids);n,v=len(ids),len(freq)
 lK=("miller_madow","panzeri_treves","grassberger",
  "hausser_strimmer","chao_shen","basharin_sd","jackknife_entropy",
  "simpson","gini_simpson","renyi_2","berger_parker")
 kn=("chao1","chao1_bc","zelterman","chao_bunge10","chao_lee",
  "efron_thisted10","good_toulmin10","jackknife1","jackknife2",
  "bootstrap","good_turing_v_over_c","margalef","menhinick","ttr")
 if not n or not v:
  return([(label,0.0)for label in lK],[(label,0.0)for label in
   kn],0.0)
 vk=vk_of(freq);v1,v2=vk.get(1,0),vk.get(2,0);h=d5(freq)
 corr=(v-1)/(2*n);s_val=sum(n/f for f in freq.values())
 td=h+corr+(s_val-1)/(12*n*n)
 grassberger=sum((f/n)*(math.log(n)+dR(f))for f in freq.
  values())
 qi=1-v1/n;h_cs=0.0
 for f in freq.values():
  ph=qi*f/n;denom=1-(1-ph)**n
  if ph>0 and denom>0:
   h_cs-=ph*math.log(ph)/denom
 m2=sum((f/n)*math.log(f/n)**2 for f in freq.values());q_var=max(m2-h*h,0.0)
 sd_b=math.sqrt(q_var/n+(v-1)/(2*n*n))
 if n>=2:
  qX=0.0
  for ident,f in freq.items():
   to=dict(freq);to[ident]-=1;qX+=(f/n)*d5(to)
  oj=n*h-(n-1)*qX
 else:
  oj=h
 ps=[f/n for f in freq.values()];simpson=sum(p*p for p in ps)
 sF=[("miller_madow",h+corr),("panzeri_treves",td),(
  "grassberger",grassberger),("hausser_strimmer",dV(freq)),
  ("chao_shen",h_cs),("basharin_sd",sd_b),("jackknife_entropy",oj)
  ,("simpson",simpson),("gini_simpson",1-simpson),("renyi_2",-math.log(
  simpson)if simpson>0 else 0.0),("berger_parker",max(ps)),]
 chao1=(v+v1**2/(2*v2)if v2>0 else v+v1*(v1-1)/2);chao1_bc=v+v1*(v1-1)/(2*(v2+1))
 lam_z=2*v2/v1 if v1 else 0.0;q_z=1-math.exp(-lam_z)
 zelterman=v/q_z if q_z>0 else float(v);n_rare=sum(k*vk.get(k,0)for k in range(1,11))
 q_rare=sum(k*k*vk.get(k,0)for k in range(1,11))
 theta=(1-v1*q_rare/n_rare**2 if n_rare else 0.0)
 tv=sum(1 for f in freq.values()if f>10)
 ss=sum(1 for f in freq.values()if 2<=f<=10)
 lr=(tv+ss/theta if theta>0 else float(v))
 if qi>0 and n>1:
  kk=sum(f*(f-1)for f in freq.values());gamma2=max(v/qi*kk/(n*(n-1))-1.0,0.0)
  chao_lee=v/qi+v1/qi*gamma2
 else:
  chao_lee=float(v)
 s10=v+sum(((-1)**(k+1))*vk.get(k,0)for k in range(1,11));jack1=v+v1*(n-1)/n
 jack2=(v+v1*(2*n-3)/n-v2*(n-2)**2/(n*(n-1))if n>=2 else 0.0)
 bootstrap=v+sum((1-f/n)**n for f in freq.values())
 j0=(v/qi if qi>0 else float(v))
 rF=[("chao1",chao1),("chao1_bc",chao1_bc),("zelterman",zelterman),
  ("chao_bunge10",lr),("chao_lee",chao_lee),("efron_thisted10",
  float(s10)),("good_toulmin10",float(s10)),("jackknife1",jack1),(
  "jackknife2",jack2),("bootstrap",bootstrap),("good_turing_v_over_c",
  j0),("margalef",(v-1)/math.log(n)if n>1 else 0.0),("menhinick"
  ,v/math.sqrt(n)),("ttr",v/n),]
 return sF,rF,sd_b
def h5(freqs,beta,n=None,v=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 big_a=n+v*beta
 if big_a<=0 or not freqs:
  return 0.0,0.0,big_a
 h_val=sx(big_a+1)-sum(((f+beta)/big_a)*sx(f+beta+1)for f in
  freqs)
 hq= -sum(((f+beta)/big_a)*math.log((f+beta)/big_a)for f in freqs if f+
  beta>0)
 return h_val,hq,big_a
def g2(freqs,tp):
 freqs=[f for f in freqs if f>0];n=sum(freqs)
 if not n or tp>=1:
  return 0.0
 return-sum((1-tp)*(f/n)*math.log((1-tp)*(f/n))for f in freqs)
def tO(freqs,tp,split):
 base=g2(freqs,tp)
 if tp>0 and split>0:
  return base+tp*math.log(split/tp)
 return base
def ne(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values());n=sum(freqs)
 if not n:
  return 0.0,0.0,0.0
 v1=sum(1 for f in freqs if f==1);tp=v1/(n+v1)if n+v1>0 else 0.0
 return(g2(freqs,tp),tO(freqs,tp,v1),tp)
def lL(qs):
 return-sum(q*math.log(q)for q in qs if q>0)
def jH(ps,qs):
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
def kn_qs(freqs,qp=0.75,lam=None,lower=None):
 freqs=[f for f in freqs if f>0];n,v=sum(freqs),len(freqs)
 if not n or not v:
  return[],0.0
 if lam is None:
  lam=qp*v/n
 if lower is None:
  lower=[1/v]*v
 qs=[max(f-qp,0.0)/n+lam*u for f,u in zip(freqs,lower)]
 return qs,lam
def gK(freq):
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
 _,_,_,_,c1,c2,c3=gK(freq)
 def disc(f):
  return c1 if f==1 else c2 if f==2 else c3
 lam=sum(disc(f)for f in freqs)/n;qs=[max(f-disc(f),0.0)/n+lam/v for f in freqs]
 return qs,lam
def mh(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0,0.0
 qs,lam=kn_qs(freqs);qms,_=mkn_qs(freq)
 return lL(qs),lL(qms),lam
def ik(freq):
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
def mg(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0
 return(lL(jm_qs(freqs)),ik(freq))
def qN(freq,pj=5,qp=0.75,lower=None,n_q=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"alpha":0.0,"r":0.0,"qs":[],"seen":[],"sum_seen":0.0}
 seen=[f>pj for f in freqs];su=n if n_q is None else n_q
 qs=[(f-qp)/su if s else 0.0 for f,s in zip(freqs,seen)]
 sum_seen=sum(q for q,s in zip(qs,seen)if s);tp=1.0-sum_seen
 if not any(not s for s in seen):
  alpha=0.0
  if sum_seen>0:
   qs=[q/sum_seen if s else 0.0 for q,s in zip(qs,seen)];sum_seen=sum(qs)
 else:
  if lower is None:
   u_val=1.0/(v if v_u is None else v_u)if(v if v_u is None else v_u)else 0.0
   lower=[u_val]*v
  tA=sum(u for u,s in zip(lower,seen)if not s)
  alpha=tp/tA if tA else 0.0
  qs=[q if s else alpha*u for q,s,u in zip(qs,seen,lower)]
 return{"h":lL(qs),"alpha":alpha,"r":tp,"qs":qs,"seen":seen,
  "sum_seen":sum_seen}
def ij(freq):
 raw=qN(freq)
 return raw["h"],raw["alpha"],raw["r"]
def sb_raw(freq,pj=5,alpha=0.4,lower=None,n_s=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"z":0.0,"qs":[],"rs":[],"seen":[]}
 seen=[f>pj for f in freqs];su=n if n_s is None else n_s
 if lower is None:
  vv=v if v_u is None else v_u;u_val=1.0/vv if vv else 0.0;lower=[u_val]*v
 rs=[f/su if s and su else alpha*u if not s else 0.0 for f,s,u
  in zip(freqs,seen,lower)]
 z=sum(rs);qs=[r/z if z else 0.0 for r in rs]
 return{"h":lL(qs),"z":z,"qs":qs,"rs":rs,"seen":seen}
def mU(freq):
 raw=sb_raw(freq)
 return raw["h"],raw["z"]
def fR(freq,kmax=10,r1=False,use_z=True,kB=
 None):
 freq={x:f for x,f in freq.items()if f>0};vk=vk_of(freq)
 ri=sorted(k for k,c in vk.items()if c>0);z_of_k={}
 for idx,k in enumerate(ri):
  q=ri[idx-1]if idx else 0;t=(ri[idx+1]if idx+1<len(ri)else 2*k-q)
  z_of_k[k]=ratio(2*vk[k],t-q)
 ks=[k for k in ri if kmax is None or k<=kmax]
 if not ks:
  return ks,z_of_k,0.0,0.0,0.0,[]
 ys=[math.log(z_of_k[k])if use_z and z_of_k[k]>0 else math.log(vk[k])if
  not use_z else 0.0 for k in ks]
 xs=[math.log(k)for k in ks]
 if kB is not None:
  b=kB;a=s4([y-b*x for x,y in zip(xs,ys)])
 elif len(ks)<2:
  b,a=0.0,ys[0]
 else:
  ws=[vk[k]if r1 else 1.0 for k in ks];sw=sum(ws)
  mx=sum(w*x for w,x in zip(ws,xs))/sw;my=sum(w*y for w,y in zip(ws,ys))/sw
  denom=sum(w*(x-mx)**2 for w,x in zip(ws,xs))
  b=(sum(w*(x-mx)*(y-my)for w,x,y in zip(ws,xs,ys))/denom if denom else
   0.0)
  a=my-b*mx
 residuals=[y-(a+b*x)for x,y in zip(xs,ys)];my=s4(ys)
 ss_tot=sum((y-my)**2 for y in ys);ss_res=sum(r*r for r in residuals)
 r2=1-ss_res/ss_tot if ss_tot>0 else 0.0
 return ks,z_of_k,a,b,r2,residuals
def o5(k,b):
 if k<1:
  return 0.0
 return(k+1)*(1+1/k)**b
def ty(freq,kmax=10,r1=False,use_z=True,kB=None,
 tp=None,qp="smoothed"):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 ks,z_of_k,a,b,r2,residuals=fR(freq,kmax=kmax,r1=
  r1,use_z=use_z,kB=kB)
 if not n or not v:
  return{"h":0.0,"p0":0.0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":z_of_k,
   "residuals":residuals,"qs":[],"fstars":[],"sum_fstar":0.0}
 vk=vk_of(freq);v1=vk.get(1,0);p0=ratio(v1,n)if tp is None else tp
 def qD(k):
  if qp=="none":
   return float(k)
  if qp=="raw_turing"and vk.get(k+1,0)>0 and vk.get(k,0):
   return(k+1)*vk[k+1]/vk[k]
  return o5(k,b)
 fstars=[qD(f)for f in freqs];sum_fstar=sum(fstars)
 qs=[(1-p0)*fs/sum_fstar if sum_fstar else 0.0 for fs in fstars]
 return{"h":lL(qs),"p0":p0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":
  z_of_k,"residuals":residuals,"qs":qs,"fstars":fstars,"sum_fstar":
  sum_fstar}
def ky(freq):
 raw=ty(freq)
 return raw["h"],raw["p0"],raw["a"],raw["b"]
def dY(ids):
 left={x:set()for x in set(ids)};right={x:set()for x in set(ids)}
 for prev,cur in zip(ids,ids[1:]):
  left[cur].add(prev);right[prev].add(cur)
 return({x:len(s)for x,s in left.items()},{x:len(s)for x,s in right.items
  ()})
def ih(tP):
 items=sorted(tP.items())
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
def cm(lengths):
 out={};code,prev=0,0
 for ident,length in sorted(lengths.items(),key=lambda kv:(kv[1],kv[0])):
  code<<=(length-prev);out[ident]=format(code,"b").zfill(length);code+=1;prev=length
 return out
def iK(freq):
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
def eP(freq):
 freq={x:f for x,f in freq.items()if f>0};n,v=sum(freq.values()),len(freq)
 if not n or not v:
  return(0.0,0.0,0.0,0)
 lengths,_,_=ih(freq);h_bits=d5(freq)/math.log(2)
 length=sum(f*lengths[x]for x,f in freq.items())/n
 return(length,h_bits,length-h_bits,max(lengths.values()))
def gj(ids,alpha,ks=()):
 v=len(set(ids));counts={};total=0.0;prefix={};wanted=set(ks)
 for t,ident in enumerate(ids,start=1):
  before=counts.get(ident,0.0)+alpha;denom=(t-1)+alpha*v
  if denom>0 and before>0:
   total-=math.log2(before/denom)
  counts[ident]=counts.get(ident,0.0)+1
  if t in wanted:
   prefix[t]=total
 return total,prefix
def nD(x):
 return math.ceil(math.log2(x))if x>1 else 0
def mp(seq):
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
def sV(seq,nd=None):
 parse=mp(seq);v=(len(set(seq))if nd is None else nd)
 literal=nD(max(v,1))
 bits=sum(nD(max(b,1))+literal for b in parse["bounds"])
 if parse["incomplete"]is not None:
  bits+=nD(max(parse["dict_size"],1))
 return parse,float(bits)
def sW(seq):
 n=len(seq);freq=jX(seq)
 h_bits=(d5(freq)/math.log(2)if n else 0.0);parse,bits=sV(seq)
 c=len(parse["phrases"]);norm=(c*math.log2(n)/n if n>1 else 0.0)
 return(h_bits,c,bits,ratio(bits,n),norm)
def m0(x):
 return(1,x)if isinstance(x,str)else(0,x)
def ku(seq):
 sent="__sentinel__";ti=set(seq)
 while sent in ti:
  sent+="_"
 return sent
def iP(ranks):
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
def cH(ranks):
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
def mI(seq,alphabet):
 lst=list(alphabet);out=[]
 for x in seq:
  idx=lst.index(x);out.append(idx)
  if idx:
   lst.pop(idx);lst.insert(0,x)
 return out
def tu(seq):
 runs=[]
 for x in seq:
  if runs and runs[-1][0]==x:
   runs[-1]=(x,runs[-1][1]+1)
  else:
   runs.append((x,1))
 return runs
def co(counts,total):
 if not total:
  return 0.0
 return-sum((c/total)*math.log2(c/total)for c in counts if c)
def qb(seq,gS="first",ra=None):
 seq=list(seq);n=len(seq);alphabet=sorted(set(seq),key=m0)
 if gS=="none":
  sent=None;ext=seq;rank={x:i for i,x in enumerate(alphabet)}
  order=cH([rank[x]for x in ext])
  last=[ext[i-1]for i in order]if n else[];primary_index=order.index(0)if n else 0
 else:
  sent=ku(seq);ext=seq+[sent]
  if gS=="last":
   rank={x:i for i,x in enumerate(alphabet)};rank[sent]=len(alphabet)
  else:
   rank={sent:0};rank.update({x:i+1 for i,x in enumerate(alphabet)})
  order=iP([rank[x]for x in ext]);last=[ext[i-1]for i in order]
  primary_index=order.index(0)
 m=len(ext);runs=tu(last)
 if ra is not None:
  iw=list(ra)
 elif sent is not None:
  iw=[sent]+alphabet
 else:
  iw=alphabet
 mtf=mI(last,iw)
 h_mtf_bits=co(Counter(mtf).values(),m);b_mtf=m*h_mtf_bits
 h_l_bits=co(Counter(last).values(),m);starts={}
 for pos,x in enumerate(sorted(last,key=lambda y:rank[y])):
  starts.setdefault(x,pos)
 seen=Counter();lf=[]
 for x in last:
  lf.append(starts[x]+seen[x]);seen[x]+=1
 nJ=[];idx=primary_index
 for _ in range(m):
  nJ.append(last[idx]);idx=lf[idx]
 tn=nJ[::-1]
 return{"n":n,"m":m,"sentinel":sent,"primary_index":primary_index,"last":
  last,"runs":runs,"run_count":len(runs),"mtf":mtf,"zero_share":ratio(mtf
  .count(0),m),"h_mtf_bits":h_mtf_bits,"b_mtf":b_mtf,"per_token":ratio(
  b_mtf,n),"h_l_bits":h_l_bits,"b_bwt0":m*h_l_bits,"lf":lf,"inverse_ok":
  tn==ext,}
def rt(seq,oH=2,method="C",m9=True,q8=None):
 seq=list(seq);n=len(seq);tK=len(set(seq))
 tL=(tK if q8 is None else q8)
 contexts={o:{}for o in range(oH+1)};bits=[];probs=[];coded=[]
 escape_counts=Counter()
 for t,x in enumerate(seq):
  prob=1.0;kg=None
  for order in range(oH,-1,-1):
   if order>t:
    escape_counts[order]+=1
    continue
   ctx=tuple(seq[t-order:t])if order else();sp=contexts[order].get(ctx)
   if not sp:
    escape_counts[order]+=1
    continue
   total=sum(sp.values());distinct=len(sp);c=sp.get(x,0)
   if c>0:
    if method=="A":
     factor=c/(total+1)
    elif method=="B":
     factor=(c-0.5)/total
    elif method=="D":
     factor=(2*c-1)/(2*total)
    else:
     factor=c/(total+distinct)
    prob*=factor;kg=order
    break
   if method=="A":
    factor=1/(total+1)
   elif method in("B","D"):
    factor=distinct/(2*total)
   else:
    factor=distinct/(total+distinct)
   prob*=factor;escape_counts[order]+=1
  if kg is None:
   kg= -1;prob*=(1/tL if tL>0 else 1.0)
  probs.append(prob);bits.append(-math.log2(prob)if prob>0 else 0.0)
  coded.append(kg)
  if m9 or kg<0:
   top=oH
  else:
   top=kg
  for order in range(min(top,t)+1):
   ctx=tuple(seq[t-order:t])if order else()
   sp=contexts[order].setdefault(ctx,Counter());sp[x]+=1
 return{"bits":bits,"probs":probs,"coded":coded,"escape_counts":
  escape_counts,"contexts":contexts,"total_bits":sum(bits)}
def ov(a,b):
 m=max(a,b)
 return m+math.log(math.exp(a-m)+math.exp(b-m))
def ql(seq,oG=2,alpha=0.5,prior=0.5,lg=None):
 seq=list(seq);n=len(seq);tK=len(set(seq))
 tJ=(tK if lg is None else lg);nodes={};bits=[];probs=[]
 kt_bits=[[],[],[]]
 def s8(ctx):
  node=nodes.get(ctx)
  if node is None:
   node={"counts":Counter(),"total":0,"log_pe":0.0,"log_pw":0.0,
    "sum_child":0.0}
   nodes[ctx]=node
  return node
 for t,x in enumerate(seq):
  path=[tuple(seq[t-d:t])if d else()for d in range(min(oG,t)+1)]
  for ctx in path:
   s8(ctx)
  for d in range(3):
   ctx=(tuple(seq[t-d:t])if d and t>=d else());node=nodes.get(ctx)
   c=node["counts"].get(x,0)if node else 0;total=node["total"]if node else 0
   q=((c+alpha)/(total+alpha*tJ)if tJ>0 else 1.0)
   kt_bits[d].append(-math.log2(q)if q>0 else 0.0)
  ko=nodes[()]["log_pw"]
  for ctx in path:
   node=nodes[ctx]
   if tJ>0:
    node["log_pe"]+=math.log((node["counts"].get(x,0)+alpha)/(node[
     "total"]+alpha*tJ))
  nG=None;nF=None
  for depth in range(len(path)-1,-1,-1):
   node=nodes[path[depth]];old_pw=node["log_pw"]
   if depth==oG:
    new_pw=node["log_pe"]
   else:
    if nG is not None:
     node["sum_child"]+=(nF-nG)
    new_pw=ov(math.log(prior)+node["log_pe"],math.log(1-prior)+
     node["sum_child"])
   node["log_pw"]=new_pw;nG,nF=old_pw,new_pw
  delta=nodes[()]["log_pw"]-ko;probs.append(math.exp(delta))
  bits.append(-delta/math.log(2))
  for ctx in path:
   node=nodes[ctx];node["counts"][x]+=1;node["total"]+=1
 return{"bits":bits,"probs":probs,"total_bits":sum(bits),"nodes":nodes,
  "kt_bits":kt_bits}
def rf(node,depth,oG=2,prior=0.5):
 if depth==oG:
  return 1.0
 return math.exp(math.log(prior)+node["log_pe"]-node["log_pw"])
def kl(seq,tie="min_repr",lC="overlap",pj=2,cap=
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
  if lC=="nonoverlap":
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
  if best<pj:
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
def gr(sym,rules):
 if sym[0]=="T":
  return[sym[1]]
 a,b=rules[sym[1]]
 return gr(a,rules)+gr(b,rules)
def fO(seq,**kw):
 seq=list(seq);n=len(seq);v=len(set(seq));core=kl(seq,**kw)
 r_count=len(core["rules"]);m=len(core["final"]);g=m+2*r_count;alphabet=v+r_count
 b_fixed=float(g*nD(alphabet))if alphabet>1 else 0.0
 return{"core":core,"n":n,"v":v,"r_count":r_count,"m":m,"g":g,"alphabet":
  alphabet,"b_fixed":b_fixed,"per_token":ratio(b_fixed,n),"g_over_n":
  ratio(g,n)}
def qt(seq,alpha0=0.5,pj=4,beta=0.5,guard=True,reset=True):
 seq=list(seq);v=len(set(seq))
 def oL(b,total):
  return{"b":b,"e":{},"C":total,"next":{},"default":0,"tc":{},"visits":0}
 states=[oL(alpha0,v*alpha0)];current=0;clones=0;bits=[];probs=[];coded_at=[]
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
  cI=states[dest]["visits"]-(1 if dest==current else 0);cloned=False
  if st["tc"][x]>=pj and(not guard or cI>st["tc"][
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
def oV(vals,q):
 if not vals:
  return 0.0
 s=sorted(vals)
 if len(s)==1:
  return float(s[0])
 pos=q*(len(s)-1);lo=math.floor(pos);hi=math.ceil(pos)
 if lo==hi:
  return float(s[int(pos)])
 return s[lo]+(s[hi]-s[lo])*(pos-lo)
def hr(syms):
 try:
  return sorted(syms)
 except TypeError:
  return sorted(syms,key=repr)
def pM(freq,m,alloc="primary"):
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
def oX(seq,m=None,alloc="primary",fy="asc",sJ=
 False,lower=1<<23,flush=4):
 seq=list(seq);freq=jX(seq);n,v=len(seq),len(freq)
 if m is None:
  m=4096 if v<=4096 else 1
  while m<2*v:
   m<<=1
 elif m<v:
  m=1
  while m<2*v:
   m<<=1
 mbits=int(math.log2(m))if m>0 else 0
 if fy=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=hr(freq)
 q=pM(freq,m,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/m)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/m)*math.log2(q[x]/m)for x in alphabet)if v else 0.0)
 oN=(list(range(n))if sJ else list(range(n-1,-1,-1)));state=lower
 emitted=[];rows=[]
 for pos in oN:
  x=seq[pos];before=state;qq,cc=q[x],cum[x];x_max=((lower>>mbits)<<8)*qq;cnt=0
  while state>=x_max:
   emitted.append(state&255);state>>=8;cnt+=1
  state=((state//qq)<<mbits)+(state%qq)+cc
  rows.append((pos+1,x,qq,cc,before,cnt,state))
 x_final=state;sz=len(emitted)
 if not n:
  total_bits=0.0
 elif flush is None:
  total_bits=8*sz+math.log2(x_final)
 else:
  total_bits=float(8*(sz+flush))
 stack=list(emitted);dstate=x_final;decoded=[];rO=[None]*m if v else[]
 for x in alphabet:
  for slot in range(cum[x],cum[x]+q[x]):
   rO[slot]=x
 ok=True
 for _ in range(n):
  slot=dstate&(m-1);x=rO[slot]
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
 qz=list(reversed(seq))if sJ else list(seq)
 decode_ok=bool(ok and decoded==qz)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"m":m,"mbits":
  mbits,"lower":lower,"ideal":ideal,"cross":cross,"h_q":h_q,"x_final":
  x_final,"emitted":emitted,"e":sz,"total_bits":total_bits,"rows":
  rows,"decode_ok":decode_ok,"decode_final":dstate,"consumed":sz-len
  (stack),"decoded":decoded}
def hs(slot,table_l,r_bits,spread):
 if spread=="bitrev":
  rank=0;x=slot
  for _ in range(r_bits):
   rank=(rank<<1)|(x&1);x>>=1
  return rank
 return(slot*spread)%table_l
def pf(seq,table_l=None,alloc="primary",fy="asc",
 sJ=False,end_state=None,iN=None,spread=2654435761):
 seq=list(seq);freq=jX(seq);n,v=len(seq),len(freq)
 if table_l is None:
  table_l=4096 if v<=4096 else 1
  while table_l<2*v:
   table_l<<=1
 elif table_l<v:
  table_l=1
  while table_l<2*v:
   table_l<<=1
 r_bits=int(math.log2(table_l))if table_l>0 else 0
 if fy=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=hr(freq)
 q=pM(freq,table_l,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/table_l)*math.log2(q[x]/table_l)for x in alphabet)if v
  else 0.0)
 ends=[cum[x]+q[x]for x in alphabet];slot_symbol=[];slot_rank=[]
 for slot in range(table_l):
  rank=hs(slot,table_l,r_bits,spread);slot_rank.append(rank)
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
 oN=(list(range(n))if sJ else list(range(n-1,-1,-1)));cur=end_state
 emitted=[];rows=[];nb_by_pos=[0]*n
 for pos in oN:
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
 initial=cur;sz=sum(nb_by_pos)
 if iN is None:
  iN=r_bits
 total_bits=float(iN+sz)if n else 0.0;stack=list(emitted)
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
 qz=list(reversed(seq))if sJ else list(seq)
 decode_ok=bool(ok and decoded==qz and dstate==end_state and not
  stack)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"l":table_l,"r":
  r_bits,"ideal":ideal,"cross":cross,"h_q":h_q,"slot_symbol":slot_symbol,
  "slot_rank":slot_rank,"slots_of":slots_of,"slot_j":slot_j,"slot_t":
  slot_t,"slot_nb":slot_nb,"initial":initial,"end_state":end_state,
  "emitted":emitted,"e":sz,"total_bits":total_bits,"rows":rows,
  "nb_by_pos":nb_by_pos,"decode_ok":decode_ok,"decode_final":dstate,
  "consumed":sz if decode_ok else 0,"decoded":decoded,"visits":
  visits,"spread":spread}
def gB(m):
 b=0 if m==1 else(m-1).bit_length()
 return b,(1<<b)-m
def gA(n,m):
 q,rem=divmod(n,m)
 if m==1:
  return q+1
 b,cutoff=gB(m)
 return q+1+(b-1 if rem<cutoff else b)
def eN(n,m,unary="zeros_one"):
 q,rem=divmod(n,m)
 if unary=="ones_zero":
  prefix="1"*q+"0"
 else:
  prefix="0"*q+"1"
 if m==1:
  return prefix
 b,cutoff=gB(m)
 if rem<cutoff:
  return prefix+(format(rem,f"0{b-1}b")if b>1 else"")
 return prefix+format(rem+cutoff,f"0{b}b")
def gP(ids,freq,mode="freq_desc"):
 if mode=="id_asc":
  return hr(freq)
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
def jZ(ids,oW="freq_desc",sI=None,unary="zeros_one"):
 ids=list(ids);freq=jX(ids);order=gP(ids,freq,oW)
 ranks={x:i for i,x in enumerate(order)};occ_ranks=[ranks[x]for x in ids]
 if sI is not None:
  m_star=sI
 elif ids:
  m_star=min(range(1,65),key=lambda m:(sum(gA(r,m)for r in
   occ_ranks),m))
 else:
  m_star=1
 lengths=[gA(r,m_star)for r in occ_ranks]
 codewords={x:eN(ranks[x],m_star,unary)for x in order}
 bits="".join(codewords[x]for x in ids);decoded=[];pos=0
 b,cutoff=gB(m_star);ok=True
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
def eK(v):
 return 2*(v.bit_length()-1)+1
def eJ(v):
 fl=v.bit_length()-1
 return eK(fl+1)+fl
def eL(v):
 total=1;k=v
 while k>1:
  bits=k.bit_length();total+=bits;k=bits-1
 return total
def gw(v):
 a,b=1,2;k=2
 while b<=v:
  a,b=b,a+b;k+=1
 return k
def fH(v):
 fl=v.bit_length()-1
 return"0"*fl+format(v,"b")
def fD(v):
 fl=v.bit_length()-1;suffix=(format(v-(1<<fl),f"0{fl}b")if fl else"")
 return fH(fl+1)+suffix
def fL(v):
 groups=[];k=v
 while k>1:
  groups.append(format(k,"b"));k=len(groups[-1])-1
 return"".join(reversed(groups))+"0"
def cL(v):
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
def fU(v):
 return"0"*(v-1)+"1"
iT=(("delta",fD,eJ),("gamma",
 fH,eK),("omega",fL,eL)
 ,("fibonacci",cL,gw),("unary",fU,
 lambda v:v))
def f5(bits,pos):
 z=0
 while pos<len(bits)and bits[pos]=="0":
  z+=1;pos+=1
 if pos+z+1>len(bits):
  return None,pos
 return int(bits[pos:pos+z+1],2),pos+z+1
def f4(bits,pos):
 head,pos=f5(bits,pos)
 if head is None:
  return None,pos
 fl=head-1
 if pos+fl>len(bits):
  return None,pos
 suffix=int(bits[pos:pos+fl],2)if fl else 0
 return(1<<fl)+suffix,pos+fl
def f6(bits,pos):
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
eX={"delta":f4,"gamma":f5,"omega":
 f6}
def lI(ids,oW="freq_desc",offset=0):
 ids=list(ids);freq=jX(ids);order=gP(ids,freq,oW)
 ranks={x:i+1 for i,x in enumerate(order)};coded={x:ranks[x]+offset for x in order}
 totals,codewords,lengths={},{},{}
 for label,cw_fn,len_fn in iT:
  codewords[label]={x:cw_fn(coded[x])for x in order}
  lengths[label]={x:len_fn(coded[x])for x in order}
  totals[label]=sum(lengths[label][x]for x in ids)
 occ_lengths=[lengths["delta"][x]for x in ids];decode={}
 for label in("delta","gamma","omega"):
  bits="".join(codewords[label][x]for x in ids);inv={coded[x]:x for x in order}
  decoded,pos,ok=[],0,True
  for _ in ids:
   value,pos=eX[label](bits,pos)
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
def mP(freq,limit=10,ol=False,rR=False,
 fI=False):
 freq={x:f for x,f in freq.items()if f>0};v=len(freq)
 if not v:
  return{},True,limit
 feasible=v<=(1<<limit);used=limit if feasible else nD(v)
 if v==1:
  return{next(iter(freq)):1},feasible,used
 asc=hr(freq);rank={x:i for i,x in enumerate(asc)}
 def tB(x):
  return-rank[x]if rR else rank[x]
 tC=[(freq[x],0,tB(x),x)for x in asc]
 tC.sort(key=lambda t:(t[0],t[1],t[2]))
 if fI:
  queue=sorted(tC,key=lambda t:(-t[0],repr(t[3])))
 else:
  queue=list(tC)
 for _level in range(used,1,-1):
  rn=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];rn.append((a[0]+b[0],1,len(rn),(a,b)))
  merged=tC+rn
  merged.sort(key=lambda t:(t[0],-t[1]if ol else t[1],t[2]));queue=merged
 lengths={x:0 for x in freq}
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*v-2]:
  count(item)
 return lengths,feasible,used
def tf(ids,limit=10,**kw):
 ids=list(ids);freq=jX(ids)
 lengths,feasible,used=mP(freq,limit,**kw);codewords={}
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
pC="\uffffNYT"
def pL(counts,distinct,mK,j4,gF):
 rank={x:i for i,x in enumerate(distinct)};heap=[]
 for x in distinct:
  if x in counts or gF is not None:
   weight=counts.get(x,0)+(gF or 0.0)
   heap.append((weight,0,x,rank[x],("leaf",x)))
 if j4:
  heap.append((mK,0,pC,len(distinct),("leaf",pC)))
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
def kS(seq,bitstring,distinct,width,me,mK,
 mT,gF):
 counts={};pos=0;decoded=[];v=len(distinct)
 for _ in range(len(seq)):
  sO=(mT or gF is not None or len(counts)<v)
  root,_paths,sd=pL(counts,distinct,mK,sO,
   gF)
  if root is None:
   return False,pos,len(bitstring)-pos
  node=root
  while node[0]!="leaf":
   if pos>=len(bitstring):
    return False,pos,0
   bit=bitstring[pos];pos+=1;node=node[1]if bit=="0"else node[2]
  if node[1]==pC:
   if width:
    chunk=bitstring[pos:pos+width]
    if len(chunk)<width:
     return False,pos,0
    pos+=width;idx=int(chunk,2)
   else:
    idx=0
   if idx>=len(me):
    return False,pos,len(bitstring)-pos
   symbol=me[idx]
  else:
   symbol=node[1]
  decoded.append(symbol);counts[symbol]=counts.get(symbol,0)+1
 ok=decoded==list(seq)and pos==len(bitstring)
 return ok,pos,len(bitstring)-pos
def sf(seq,mK=1.0,mT=False,j5="id_asc",
 kH=False,g1=False,gF=None):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct)
 if kH:
  width=nD(v+1)
 else:
  width=nD(v)
 if j5=="first":
  me=[]
  for x in seq:
   if x not in me:
    me.append(x)
 else:
  me=list(distinct)
 qK={x:i for i,x in enumerate(me)};counts={};rows=[];nz=[]
 attributed={};first_pos={};first_bits={};split=[0,0,0];new_count=0;repeat_count=0
 cum=0
 for pos,x in enumerate(seq,1):
  kp=x in counts;hY=counts.get(x,0)
  if g1:
   counts[x]=hY+1
  sO=(mT or gF is not None or len(counts)<v)
  _root,paths,sd=pL(counts,distinct,mK,sO,
   gF)
  if kp:
   repeat_count+=1
  else:
   new_count+=1;first_pos[x]=pos
  if gF is not None or kp or g1:
   code=paths[x]
   if kp:
    split[2]+=len(code)
   else:
    split[0]+=len(code)
  else:
   rh=paths[pC];fixed=format(qK[x],"b").zfill(width)if width else""
   code=rh+fixed;split[0]+=len(rh);split[1]+=width
  if not kp:
   first_bits[x]=len(code)
  cum+=len(code);nz.append(code);attributed[x]=attributed.get(x,0)+len(code)
  rows.append((pos,x,kp,hY,code,len(code),cum))
  if not g1:
   counts[x]=hY+1
 bitstring="".join(nz)
 gE=(mT or gF is not None or len(counts)<v)
 _root,final_paths,final_depths=pL(counts,distinct,mK,
  gE,gF)
 if g1:
  decode_ok=False;consumed=0;trailing=len(bitstring)
 elif seq:
  decode_ok,consumed,trailing=kS(seq,bitstring,distinct,width,
   me,mK,mT,gF)
 else:
  decode_ok,consumed,trailing=True,0,0
 return{"total":cum,"rows":rows,"bitstring":bitstring,"occ_lengths":[r[5]
  for r in rows],"attributed":attributed,"first_pos":first_pos,
  "first_bits":first_bits,"split":tuple(split),"new_count":new_count,
  "repeat_count":repeat_count,"final_paths":final_paths,"final_depths":
  final_depths,"decode_ok":decode_ok,"consumed":consumed,"trailing":
  trailing,"width":width,"distinct":distinct}
def gk(seq):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct);width=nD(v)
 rank={x:i for i,x in enumerate(distinct)};counts={};total=0;pop=heapq.heappop
 push=heapq.heappush;sM=heapq.heapify
 for x in seq:
  nyt=x not in counts;leaves=[(c,0,s,rank[s],s==x)for s,c in counts.items()]
  if len(counts)<v:
   leaves.append((1.0,0,pC,v,nyt))
  sM(leaves);seqn=v+1;depth=0
  while len(leaves)>1:
   w1,h1,m1,_a,c1=pop(leaves);w2,h2,m2,_b,c2=pop(leaves);qf=c1 or c2
   if qf:
    depth+=1
   push(leaves,(w1+w2,1+(h1 if h1>h2 else h2),m1 if m1<m2 else m2,seqn,
    qf))
   seqn+=1
  total+=depth+(width if nyt else 0);counts[x]=counts.get(x,0)+1
 return total
def k4(seq,i,window,max_len,overlap,kE):
 n=len(seq);p9,best_d=0,0;s1=min(max_len,n-i)
 for d in range(1,min(window,i)+1):
  ell=0;limit=s1 if overlap else min(s1,d)
  while ell<limit and seq[i+ell]==seq[i-d+ell]:
   ell+=1
  if ell>p9 or(kE and ell==p9 and ell>0):
   p9,best_d=ell,d
   if p9==s1 and not kE:
    break
 return p9,best_d
def oC(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,kE=False,il=True,mF=True,gI=
 "sorted",width_v=None):
 seq=list(seq);n=len(seq);v=len(set(seq))if width_v is None else width_v
 width=nD(v)if v>1 else 0;mn=(1 if il else 0)+width
 nP=nD(window)if window>1 else 0
 qP=nD(max_len-min_match+1)if max_len>=min_match else 0;tokens=[]
 allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter();cum=0;i=0
 while i<n:
  ell,d=k4(seq,i,window,max_len,overlap,kE)
  h7=ell<min_match
  if lazy and not h7 and i+1<n:
   qw,sc=k4(seq,i+1,window,max_len,overlap,kE
    )
   if qw>=ell+1:
    h7=True
  if h7:
   charge=mn;cum+=charge
   tokens.append((i+1,"literal",seq[i],1,charge,cum,(seq[i],)));allocated[i]+=charge
   lit_counts[seq[i]]+=1;i+=1
  else:
   charge=((1 if mF else 0)+nP+qP);cum+=charge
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
def hk(seq,order):
 freq=jX(seq)
 if order=="freq_desc":
  return[x for x,_f in sorted(freq.items(),key=lambda kv:(-kv[1],repr(kv[
   0])))]
 if order=="first":
  seen=[]
  for x in seq:
   if x not in seen:
    seen.append(x)
  return seen
 return hr(freq)
def mw(codes,initial,offset=0,cap=None,qd=None,mG=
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
  out.extend(cur);skip=(mG is not None and len(prev)>=mG)
  if not skip:
   if cap is not None and qd=="freeze"and next_code>=cap:
    pass
   else:
    dictionary[next_code]=prev+(cur[0],);next_code+=1
    if cap is not None and qd=="reset"and next_code>=cap and cap>len(
     initial):
     dictionary={offset+i:(x,)for i,x in enumerate(initial)}
     next_code=offset+len(initial)
  prev=cur
 return{"ok":ok,"out":out,"kwkwk":kwkwk,"final_size":len(dictionary),
  "next_code":next_code}
def q4(seq,order="sorted",offset=0,cap=None,qd=None,
 mG=None,nf="primary",width_v=None):
 seq=list(seq);n=len(seq);initial=hk(seq,order);v=len(initial)
 dictionary={(x,):offset+i for i,x in enumerate(initial)};next_code=offset+v;raw=[]
 additions=[]
 if n:
  w=(seq[0],);start=1
  for i in range(1,n):
   c=seq[i]
   if mG is not None and len(w)>=mG:
    raw.append((start,dictionary[w],w,next_code));w=(c,);start=i+1
   elif w+(c,)in dictionary:
    w=w+(c,)
   else:
    raw.append((start,dictionary[w],w,next_code))
    if cap is not None and qd=="freeze"and next_code>=cap:
     pass
    else:
     phrase=w+(c,);dictionary[phrase]=next_code
     additions.append((next_code,phrase,len(phrase),len(raw)));next_code+=1
     if cap is not None and qd=="reset"and next_code>=cap and cap>v:
      dictionary={(x,):offset+j for j,x in enumerate(initial)};next_code=offset+v
    w=(c,);start=i+1
  raw.append((start,dictionary[w],w,next_code))
 final_size=len(dictionary);widths=[]
 for _start,code,se,s7 in raw:
  if nf=="fixed_final":
   width=nD(max(2,final_size))
  elif nf=="fixed_initial":
   vv=v if width_v is None else width_v;width=max(1,nD(vv))
  elif nf=="code_value":
   width=max(1,code.bit_length())
  elif v<=1:
   width=1
  elif offset:
   width=max(1,nD(s7+1))
  else:
   width=max(1,nD(s7))
  widths.append(width)
 emissions=[];allocated=[0.0]*n;contain_counts=Counter();multi_counts=Counter();cum=0
 for idx,((start,code,phrase,s7),width)in enumerate(zip(raw,widths),
  1):
  cum+=width;emissions.append((idx,start,code,phrase,len(phrase),width,cum,s7))
  for j,x in enumerate(phrase):
   allocated[start-1+j]+=width/len(phrase)
   if len(phrase)>1:
    multi_counts[x]+=1
  for x in set(phrase):
   contain_counts[x]+=1
 dec=mw([e[2]for e in emissions],initial,offset=offset,cap=cap,
  qd=qd,mG=mG)
 return{"total":cum,"emissions":emissions,"additions":additions,
  "allocated":allocated,"contain_counts":contain_counts,"multi_counts":
  multi_counts,"final_size":final_size,"final_next_code":next_code,
  "decode_ok":dec["ok"]and dec["out"]==seq,"covered":len(dec["out"]),
  "trailing":0,"kwkwk":dec["kwkwk"],"decoder_final_size":dec["final_size"
  ]}
def cd(freq,alphabet,limit=15):
 used=[x for x in alphabet if freq.get(x,0)>0];lengths={x:0 for x in alphabet}
 m=len(used)
 if not m:
  return lengths
 if m==1:
  lengths[used[0]]=1
  return lengths
 feasible=m<=(1<<limit);na=limit if feasible else nD(m)
 order={x:i for i,x in enumerate(alphabet)}
 tC=sorted([(freq[x],0,order[x],x)for x in used],key=lambda t:(t[0],
  t[1],t[2]))
 queue=list(tC)
 for _level in range(na,1,-1):
  rn=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];rn.append((a[0]+b[0],1,len(rn),(a,b)))
  queue=sorted(tC+rn,key=lambda t:(t[0],t[1],t[2]))
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*m-2]:
  count(item)
 return lengths
def kV(lengths,alphabet):
 codes={};code,prev=0,0
 for x in sorted((x for x in alphabet if lengths.get(x,0)>0),key=lambda x
  :(lengths[x],alphabet.index(x))):
  ln=lengths[x];code<<=(ln-prev);codes[x]=format(code,"b").zfill(ln);code+=1;prev=ln
 return codes
def h4(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,kE=False,header_mode="primary",jK=4,q6=15,
 qC=False,lZ=False,qe=False,io=False,
 dg=None):
 seq=list(seq);n=len(seq);distinct=hr(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if io:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=k4(seq,i,window,max_len,overlap,kE)
  h7=ell<min_match
  if lazy and not h7 and i+1<n:
   qw,_dn=k4(seq,i+1,window,max_len,overlap,kE)
   if qw>=ell+1:
    h7=True
  if h7:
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
 if qe:
  alphabet=(distinct+len_syms+[("dist",d)for d in dist_alphabet]+[("eob",
   )])
  freq=Counter(ll_freq)
  for d,c in dist_freq.items():
   freq[("dist",d)]+=c
  lengths=cd(freq,alphabet,q6)
  ll_lengths={x:lengths[x]for x in ll_alphabet}
  dist_lengths={d:lengths[("dist",d)]for d in dist_alphabet}
  codes=kV(lengths,alphabet)
  qV={x:codes[x]for x in ll_alphabet if x in codes}
  lH={d:codes[("dist",d)]for d in dist_alphabet if("dist",d)in
   codes}
 else:
  if qC:
   w_ll=nD(v+16)if v+16>1 else 1;ll_lengths={x:w_ll for x in ll_alphabet}
  else:
   ll_lengths=cd(ll_freq,ll_alphabet,q6)
  if lZ:
   dist_lengths={d:6 for d in dist_alphabet}
  else:
   dist_lengths=cd(dist_freq,dist_alphabet,q6)
  qV=kV(ll_lengths,ll_alphabet)
  lH=kV(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 elif header_mode=="three_only":
  header=3
 elif qe:
  header=3+jK*len(alphabet)
 else:
  mo=(len(ll_alphabet)if dg is None else
   dg)
  header=(3+jK*mo+jK*window)
 tokens=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;li=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   ll_len=ll_lengths[arg];d_len=0;charge=ll_len;shown=arg
   li.append(qV[arg]);lit_counts[arg]+=1;covering_counts[arg]+=1
  else:
   ll_len=ll_lengths[("len",ell)];d_len=dist_lengths[arg];charge=ll_len+d_len
   shown=(ell,arg);li.append(qV[("len",ell)])
   li.append(lH[arg])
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
 li.append(qV[("eob",)]);bits="".join(li)
 rev_ll={c:x for x,c in qV.items()}
 rD={c:x for x,c in lH.items()}
 max_ll=max((len(c)for c in rev_ll),default=0)
 max_d=max((len(c)for c in rD),default=0);decoded=[];pos=0;ok=True;trailing=0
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
    if bits[pos:end]in rD:
     hit_d=bits[pos:end]
     break
   if hit_d is None:
    ok=False
    break
   pos+=len(hit_d);d=rD[hit_d]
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
def ee(seq,pos,gx,mode):
 if mode=="single":
  return 0
 if gx:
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
  if gx:
   return 0
  return 1 if base in(1,2)else 2
 if mode=="eight":
  return 2*base+(pos%2)
 raise ValueError(mode)
def cx(mode):
 return{"primary":4,"single":1,"two":3,"eight":8}[mode]
def jA(seq,window=128,max_len=24,min_match=2,overlap=True,lazy=
 False,kE=False,hX="primary",o1=4,jK=4
 ,header_mode="primary",q6=15,io=False):
 seq=list(seq);n=len(seq);distinct=hr(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if io:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=k4(seq,i,window,max_len,overlap,kE)
  h7=ell<min_match
  if lazy and not h7 and i+1<n:
   qw,_dn=k4(seq,i+1,window,max_len,overlap,kE)
   if qw>=ell+1:
    h7=True
  if h7:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 hW=[];te=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   te.append((start,arg))
  else:
   o8=te[0][0]if te else start
   hW.append((o8,list(te),ell,arg));te=[]
 if te:
  hW.append((te[0][0],list(te),0,0))
 n_ctx=cx(hX);lit_freq=[Counter()for _ in range(n_ctx)]
 lit_contexts={};gx=True
 for _start,lits,_ell,_d in hW:
  for pos1,sym in lits:
   ctx=ee(seq,pos1-1,gx,hX);gx=False
   lit_contexts[pos1]=ctx;lit_freq[ctx][sym]+=1
 lit_lengths=[cd(lit_freq[c],distinct,64 if q6 is
  None else q6)for c in range(n_ctx)]
 op=[kV(lit_lengths[c],distinct)for c in range(n_ctx)]
 nI=sorted({(len(lits),ell)for _s,lits,ell,_d in hW})
 cmd_alphabet=nI+[("eob",)];cmd_freq=Counter()
 for _s,lits,ell,_d in hW:
  cmd_freq[(len(lits),ell)]+=1
 cmd_freq[("eob",)]+=1
 cmd_lengths=cd(cmd_freq,cmd_alphabet,64 if q6 is
  None else q6)
 nH=kV(cmd_lengths,cmd_alphabet)
 dist_alphabet=([("short",k)for k in range(o1)]+[("dist",d)for d
  in range(1,window+1)])
 dist_freq=Counter();ring=[];ring_hits=[0]*o1;explicit=0;hU=[]
 for _s,_lits,ell,d in hW:
  if not ell:
   hU.append(None)
   continue
  if o1 and d in ring:
   slot=ring.index(d);sym=("short",slot);ring_hits[slot]+=1
  else:
   sym=("dist",d);explicit+=1
  dist_freq[sym]+=1;hU.append(sym)
  if o1:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:o1]
 dist_lengths=cd(dist_freq,dist_alphabet,64 if q6
  is None else q6)
 lH=kV(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 else:
  header=(6+2+jK*(n_ctx*v+len(cmd_alphabet)+len(dist_alphabet))+
   10*(len(cmd_alphabet)-1))
 commands=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;li=[]
 for idx,(start,lits,ell,d)in enumerate(hW,1):
  pair=(len(lits),ell);sn=cmd_lengths[pair];li.append(nH[pair])
  qT=[];contexts=[]
  for pos1,sym in lits:
   ctx=lit_contexts[pos1];contexts.append(ctx);ln=lit_lengths[ctx][sym]
   qT.append(ln);li.append(op[ctx][sym]);allocated[pos1-1]+=ln
   lit_counts[sym]+=1
  qr=0
  if ell:
   sym_d=hU[idx-1];qr=dist_lengths[sym_d]
   li.append(lH[sym_d]);lB=start+len(lits)
   for j in range(ell):
    allocated[lB-1+j]+=(sn+qr)/ell
    covered_counts[seq[lB-1+j]]+=1
  charge=sn+sum(qT)+qr;payload+=charge
  commands.append((idx,start,len(lits),ell,d,tuple(contexts),sn,
   qr,tuple(qT),sum(qT),charge,payload))
  hZ=[sym for _p,sym in lits]
  if ell:
   cs=start+len(lits);hZ+=seq[cs-1:cs-1+ell]
  for x in set(hZ):
   covering_counts[x]+=1
 eob_len=cmd_lengths[("eob",)];payload+=eob_len
 li.append(nH[("eob",)]);bits="".join(li)
 tq={c:x for x,c in nH.items()}
 tr=[{c:x for x,c in codes.items()}for codes in op]
 rD={c:x for x,c in lH.items()}
 s0=max((len(c)for c in tq),default=0)
 s3=[max((len(c)for c in rev),default=0)for rev in tr]
 q7=max((len(c)for c in rD),default=0)
 def ry(rev,pos,maxlen):
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];pos=0;ok=True;trailing=0;qo=[];c9=True
 while True:
  sym,pos2=ry(tq,pos,s0)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   trailing=len(bits)-pos
   break
  ins,ell=sym
  for _ in range(ins):
   if hX=="single":
    ctx=0
   elif c9:
    base=0;ctx=(2*base+(len(decoded)%2)if hX=="eight"else base)
   else:
    prev=decoded[-1]
    if isinstance(prev,str)and prev.startswith("_"):
     base=1
    elif isinstance(prev,str)and prev[:1].isupper():
     base=2
    else:
     base=3
    if hX=="primary":
     ctx=base
    elif hX=="two":
     ctx=1 if base in(1,2)else 2
    else:
     ctx=2*base+(len(decoded)%2)
   c9=False;lit,pos2=ry(tr[ctx],pos,s3[ctx])
   if lit is None:
    ok=False
    break
   pos=pos2;decoded.append(lit)
  if not ok:
   break
  if ell:
   dsym,pos2=ry(rD,pos,q7)
   if dsym is None:
    ok=False
    break
   pos=pos2
   if dsym[0]=="short":
    if dsym[1]>=len(qo):
     ok=False
     break
    d=qo[dsym[1]]
   else:
    d=dsym[1]
   if d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
   if o1:
    qo=[d]+[x for x in qo if x!=d];qo=qo[:o1]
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
def kX(tP,alphabet,table_l):
 v=len(alphabet)
 if not v:
  return{}
 q={x:1 for x in alphabet};rest=table_l-v
 tF=sum(tP.get(x,0)for x in alphabet)
 if rest<=0 or tF<=0:
  return q
 raw={x:rest*tP.get(x,0)/tF for x in alphabet}
 base={x:math.floor(raw[x])for x in alphabet}
 for x in alphabet:
  q[x]+=base[x]
 rem=rest-sum(base.values())
 order=sorted(alphabet,key=lambda x:(-(raw[x]-base[x]),-tP.get(x,0),
  repr(x)))
 for x in order[:rem]:
  q[x]+=1
 return q
def pB(seq,window=128,max_len=24,min_match=3,overlap=True,lazy=
 False,kE=False,o1=3,fse_l=4096,im="fse",
 jK=4,header_mode="primary",q6=15,io=False):
 seq=list(seq);n=len(seq);distinct=hr(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if io:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=k4(seq,i,window,max_len,overlap,kE)
  h7=ell<min_match
  if lazy and not h7 and i+1<n:
   qw,_dn=k4(seq,i+1,window,max_len,overlap,kE)
   if qw>=ell+1:
    h7=True
  if h7:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 rL=[];te=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   te.append((start,arg))
  else:
   pa=te[0][0]if te else start
   rL.append((pa,list(te),ell,arg));te=[]
 if te:
  rL.append((te[0][0],list(te),0,0))
 gG=[];j8=[]
 for _s,lits,_ell,_d in rL:
  for pos1,sym in lits:
   gG.append(pos1);j8.append(sym)
 lit_n=len(j8);lit_freq=Counter(j8);table_l=fse_l
 while table_l<max(2,v):
  table_l<<=1
 r_bits=int(math.log2(table_l));q=kX(lit_freq,distinct,table_l);cum={};run=0
 for x in distinct:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in distinct};nb_by_pos={}
 if im=="huffman":
  lit_lengths=cd(lit_freq,distinct,64 if q6 is
   None else q6)
  for pos1,sym in zip(gG,j8):
   nb_by_pos[pos1]=lit_lengths[sym]
  renorm_bits=sum(nb_by_pos.values());final_bits=0;lit_bits=renorm_bits
  jY=list(j8);fse_ok=True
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
   x=j8[idx];found=None
   for nb in range(r_bits+1):
    t=cur>>nb
    if q[x]<=t<2*q[x]and nb==r_bits-(t.bit_length()-1):
     found=(t-q[x],nb,t)
     break
   if found is None:
    raise ValueError("FSE encode state")
   j,nb,t=found;emitted.append(cur-(t<<nb));nb_by_pos[gG[idx]]=nb
   cur=table_l+slots_of[x][j]
  initial=cur;renorm_bits=sum(nb_by_pos.values());final_bits=r_bits if lit_n else 0
  lit_bits=renorm_bits+final_bits;stack=list(emitted);dstate=initial;jY=[]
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
   jY.append(x);t=slot_t[slot];nb=slot_nb[slot]
   value=stack.pop()if stack else 0;dstate=(t<<nb)+value
  fse_ok=bool(fse_ok and jY==j8 and dstate==table_l and
   not stack)
 ll_values=sorted({len(lits)for _s,lits,_e,_d in rL})
 ll_alphabet=ll_values+[("eob",)]
 ll_freq=Counter(len(lits)for _s,lits,_e,_d in rL);ll_freq[("eob",)]+=1
 ml_alphabet=sorted({ell for _s,_l,ell,_d in rL if ell})
 ml_freq=Counter(ell for _s,_l,ell,_d in rL if ell);ring=[]
 ring_hits=[0]*o1;explicit=0;repeat_n=0;mW=[]
 for _s,_lits,ell,d in rL:
  if not ell:
   mW.append(None)
   continue
  if o1 and d in ring:
   slot=ring.index(d);sym=("R",slot+1);ring_hits[slot]+=1;repeat_n+=1
  else:
   sym=("OF",d);explicit+=1
  mW.append(sym)
  if o1:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:o1]
 mN={s for s in mW if s}
 of_alphabet=([("R",k+1)for k in range(o1)if("R",k+1)in mN
  ]+sorted((s for s in mN if s[0]=="OF"),key=lambda s:s[1]))
 of_freq=Counter(s for s in mW if s)
 limit=64 if q6 is None else q6
 ll_lengths=cd(ll_freq,ll_alphabet,limit)
 ml_lengths=cd(ml_freq,ml_alphabet,limit)
 of_lengths=cd(of_freq,of_alphabet,limit)
 qV=kV(ll_lengths,ll_alphabet)
 q9=kV(ml_lengths,ml_alphabet)
 rk=kV(of_lengths,of_alphabet)
 dd=sum(1 for s in of_alphabet if s[0]=="OF")
 if header_mode=="excluded":
  header=0
 else:
  header=(8+jK*(v+len(ll_alphabet)+len(ml_alphabet)+len(
   of_alphabet))+6*(len(ll_values)+len(ml_alphabet))+8*dd)
 sequences=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 rJ=0;lE=0;li=[];jQ=ratio(final_bits,lit_n)
 for idx,(start,lits,ell,d)in enumerate(rL,1):
  ll=len(lits);ll_len=ll_lengths[ll];ml_len=ml_lengths[ell]if ell else 0
  of_sym=mW[idx-1];of_len=of_lengths[of_sym]if ell else 0
  lit_nb=sum(nb_by_pos[pos1]for pos1,_sym in lits)
  for pos1,_sym in lits:
   allocated[pos1-1]+=nb_by_pos[pos1]+jQ
  if ell:
   lB=start+ll
   for j in range(ell):
    allocated[lB-1+j]+=(ll_len+ml_len+of_len)/ell
    covered_counts[seq[lB-1+j]]+=1
  charge=lit_nb+ll_len+ml_len+of_len;lE+=charge
  rJ+=ll_len+ml_len+of_len;li.append(qV[ll])
  if ell:
   li.append(q9[ell]);li.append(rk[of_sym])
  lz=(of_sym[0]+str(of_sym[1])if of_sym and of_sym[0]=="R"else d)
  sequences.append((idx,start,ll,ell,d,lz,lit_nb,ll_len,ml_len,
   of_len,charge,lE))
  hZ=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;hZ+=seq[cs-1:cs-1+ell]
  for x in set(hZ):
   covering_counts[x]+=1
 eob_len=ll_lengths[("eob",)];rJ+=eob_len;li.append(qV[("eob",)])
 bits="".join(li);payload=lit_bits+rJ
 rev_ll={c:x for x,c in qV.items()};rev_ml={c:x for x,c in q9.items()}
 rev_of={c:x for x,c in rk.items()}
 def ry(rev,pos):
  maxlen=max((len(c)for c in rev),default=0)
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];os=list(jY);pos=0;ok=fse_ok;qo=[]
 while ok:
  sym,pos2=ry(rev_ll,pos)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   break
  ll=sym
  if ll>len(os):
   ok=False
   break
  decoded.extend(os[:ll]);os=os[ll:]
  if len(decoded)==n:
   continue
  if len(decoded)>n:
   ok=False
   break
  ml,pos2=ry(rev_ml,pos)
  if ml is None:
   ok=False
   break
  pos=pos2;of_sym,pos2=ry(rev_of,pos)
  if of_sym is None:
   ok=False
   break
  pos=pos2
  if of_sym[0]=="R":
   if of_sym[1]-1>=len(qo):
    ok=False
    break
   d=qo[of_sym[1]-1]
  else:
   d=of_sym[1]
  if d>len(decoded)or not d:
   ok=False
   break
  for _ in range(ml):
   decoded.append(decoded[-d])
  if o1:
   qo=[d]+[x for x in qo if x!=d];qo=qo[:o1]
 trailing=len(bits)-pos;consumed=lit_bits+pos
 ok=bool(ok and decoded==seq and not os and pos==rJ==len(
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
def qY(seq,window=256,max_len=64,min_match=4,overlap=True,lazy=
 False,kE=False,iy=16,im="fixed",m5=
 8,header_mode="primary",io=False):
 seq=list(seq);n=len(seq);distinct=hr(set(seq));v=len(distinct)
 width_v=max(1,nD(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if io:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=k4(seq,i,window,max_len,overlap,kE)
  h7=ell<min_match
  if lazy and not h7 and i+1<n:
   qw,_dn=k4(seq,i+1,window,max_len,overlap,kE)
   if qw>=ell+1:
    h7=True
  if h7:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 rL=[];te=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   te.append((start,arg))
  else:
   pa=te[0][0]if te else start
   rL.append((pa,list(te),ell,arg));te=[]
 if te:
  rL.append((te[0][0],list(te),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in rL for _p,sym in lits)
 if im=="huffman":
  lit_lengths=cd(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def n3(x):
  return 0 if x<15 else(x-15)//255+1
 header=0 if header_mode=="excluded"else 64;sequences=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();lE=0
 split={"token":0,"ll_ext":0,"ml_ext":0,"offset":0,"literal":0}
 for idx,(start,lits,ell,d)in enumerate(rL,1):
  ll=len(lits);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
  ll_ext=8*n3(ll);ml_ext=8*n3(ell-4)if ell else 0
  rl=iy if ell else 0
  charge=(m5+ll_ext+ml_ext+rl+lit_bits);lE+=charge
  split["token"]+=m5;split["ll_ext"]+=ll_ext;split["ml_ext"]+=ml_ext
  split["offset"]+=rl;split["literal"]+=lit_bits
  for pos1,sym in lits:
   allocated[pos1-1]+=lit_lengths[sym]
  if ell:
   lB=start+ll;per=(m5+ll_ext+ml_ext+rl)/ell
   for j in range(ell):
    allocated[lB-1+j]+=per;covered_counts[seq[lB-1+j]]+=1
  sequences.append((idx,start,ll,ell,d,m5,lit_bits,ll_ext,ml_ext,
   rl,charge,lE))
  hZ=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;hZ+=seq[cs-1:cs-1+ell]
  for x in set(hZ):
   covering_counts[x]+=1
 payload=lE;decoded=[]
 os=[sym for _s,lits,_e,_d in rL for _p,sym in lits];ok=True
 for _start,lits,ell,d in rL:
  ll=len(lits)
  if ll>len(os):
   ok=False
   break
  decoded.extend(os[:ll]);os=os[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=header+payload;ok=bool(ok and decoded==seq and not os)
 return{"total":total,"header":header,"payload":payload,"sequences":
  sequences,"raw":raw,"allocated":allocated,"lit_freq":lit_freq,
  "lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def kC(seq,window=65536,max_len=64,min_match=4,overlap=True,lazy
 =False,kE=False,nK="cheapest",im="fixed",
 gM="primary",rS="primary",io=False):
 seq=list(seq);n=len(seq);distinct=hr(set(seq));v=len(distinct)
 width_v=max(1,nD(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if io:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=k4(seq,i,window,max_len,overlap,kE)
  h7=ell<min_match
  if lazy and not h7 and i+1<n:
   qw,_dn=k4(seq,i+1,window,max_len,overlap,kE)
   if qw>=ell+1:
    h7=True
  if h7:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 nW=[];te=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   te.append((start,arg))
  else:
   if te:
    nW.append((te[0][0],list(te),0,0));te=[]
   nW.append((start,[],ell,arg))
 if te:
  nW.append((te[0][0],list(te),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in nW for _p,sym in lits)
 if im=="huffman":
  lit_lengths=cd(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def pe(ll):
  if rS=="extended":
   return 2
  if ll-1<60:
   return 1
  return min(5,1+max(1,(ll-1).bit_length()//8+(1 if(ll-1).bit_length()%8
   else 0)))
 def jF(ell,d):
  if nK=="copy2":
   return 24,"copy_2"
  if nK=="copy4":
   return 40,"copy_4"
  if 4<=ell<=11 and d<2048:
   return 16,"copy_1"
  if d<65536:
   return 24,"copy_2"
  return 40,"copy_4"
 preamble=0
 if gM!="excluded":
  varint=max(1,(n.bit_length()+6)//7 if n else 1);preamble=8*varint
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 lE=0
 split={"preamble":preamble,"literal_tag":0,"literal_payload":0,"copy_1":
  0,"copy_2":0,"copy_4":0}
 for idx,(start,lits,ell,d)in enumerate(nW,1):
  if lits:
   ll=len(lits);tag=8*pe(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;lE+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    lE))
   hZ=[sym for _p,sym in lits]
  else:
   charge,label=jF(ell,d);lE+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,lE))
   hZ=seq[start-1:start-1+ell]
  for x in set(hZ):
   covering_counts[x]+=1
 payload=lE;decoded=[]
 os=[sym for _s,lits,_e,_d in nW for _p,sym in lits];ok=True
 for _start,lits,ell,d in nW:
  ll=len(lits)
  if ll>len(os):
   ok=False
   break
  decoded.extend(os[:ll]);os=os[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=preamble+payload;ok=bool(ok and decoded==seq and not os)
 return{"total":total,"header":preamble,"preamble":preamble,"payload":
  payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq":
  lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def q3(seq,window=65536,max_len=64,min_match=3,overlap=True,lazy=
 False,kE=False,nK="cheapest",im="fixed",
 header_mode="primary",rS="primary",io=False):
 seq=list(seq);n=len(seq);distinct=hr(set(seq));v=len(distinct)
 width_v=max(1,nD(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if io:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=k4(seq,i,window,max_len,overlap,kE)
  h7=ell<min_match
  if lazy and not h7 and i+1<n:
   qw,_dn=k4(seq,i+1,window,max_len,overlap,kE)
   if qw>=ell+1:
    h7=True
  if h7:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 nW=[];te=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   te.append((start,arg))
  else:
   if te:
    nW.append((te[0][0],list(te),0,0));te=[]
   nW.append((start,[],ell,arg))
 if te:
  nW.append((te[0][0],list(te),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in nW for _p,sym in lits)
 if im=="huffman":
  lit_lengths=cd(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def pe(ll):
  if rS=="extended":
   return 2
  if ll<=18:
   return 1
  return 1+(ll-18+254)//255
 def jF(ell,d):
  if nK=="medium":
   return 24,"medium_copy"
  if nK=="long":
   extra=(max(0,ell-33)+254)//255
   return 24+8*extra,"long_copy"
  if ell<=8 and d<=16384:
   return 16,"short_copy"
  if ell<=33 and d<=49151:
   return 24,"medium_copy"
  extra=(max(0,ell-33)+254)//255
  return 24+8*extra,"long_copy"
 l8=0
 if header_mode!="excluded":
  l8=48
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 lE=0
 split={"header":l8//2,"literal_tag":0,"literal_payload":0,
  "short_copy":0,"medium_copy":0,"long_copy":0,"eos":l8//2}
 for idx,(start,lits,ell,d)in enumerate(nW,1):
  if lits:
   ll=len(lits);tag=8*pe(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;lE+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    lE))
   hZ=[sym for _p,sym in lits]
  else:
   charge,label=jF(ell,d);lE+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,lE))
   hZ=seq[start-1:start-1+ell]
  for x in set(hZ):
   covering_counts[x]+=1
 payload=lE;decoded=[]
 os=[sym for _s,lits,_e,_d in nW for _p,sym in lits];ok=True
 for _start,lits,ell,d in nW:
  ll=len(lits)
  if ll>len(os):
   ok=False
   break
  decoded.extend(os[:ll]);os=os[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=l8+payload;ok=bool(ok and decoded==seq and not os)
 return{"total":total,"header":l8,"preamble":l8,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def oz(seq,window=4096,max_len=273,min_match=2,overlap=True,lazy=
 False,kE=False,rz=4,im="fixed",header_mode=
 "primary",io=False):
 seq=list(seq);n=len(seq);distinct=hr(set(seq));v=len(distinct)
 width_v=max(1,nD(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if io:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=k4(seq,i,window,max_len,overlap,kE)
  h7=ell<min_match
  if lazy and not h7 and i+1<n:
   qw,_dn=k4(seq,i+1,window,max_len,overlap,kE)
   if qw>=ell+1:
    h7=True
  if h7:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 lit_freq=Counter(arg for _s,kind,arg,_e in raw if kind=="literal")
 if im=="huffman":
  lit_lengths=cd(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 104
 end_marker=0 if header_mode=="excluded"else 32;l7=header+end_marker
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 lE=0
 split={"header":header,"literal":0,"rep_match":0,"explicit_match":0,
  "end_marker":end_marker}
 ring=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   charge=2+lit_lengths[arg];o0= -1;d=0;split["literal"]+=charge
   allocated[start-1]+=charge;hZ=[arg]
  else:
   d=arg;qQ=nD(ell)
   if rz>0 and d in ring:
    o0=ring.index(d);charge=4+qQ;split["rep_match"]+=charge
   else:
    o0= -1;charge=20+qQ;split["explicit_match"]+=charge
   if rz>0:
    if d in ring:
     ring.remove(d)
    ring.insert(0,d);del ring[rz:]
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   hZ=seq[start-1:start-1+ell]
  lE+=charge
  elements.append((idx,kind,start,ell,d,o0,charge,lE))
  for x in set(hZ):
   covering_counts[x]+=1
 payload=lE;decoded=[];ok=True
 for _s,kind,arg,ell in raw:
  if kind=="literal":
   decoded.append(arg)
  else:
   if not arg or arg>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-arg])
 total=l7+payload;ok=bool(ok and decoded==seq)
 return{"total":total,"header":l7,"preamble":l7,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "ring":list(ring),"covered_counts":covered_counts,"covering_counts":
  covering_counts,"distinct":distinct,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0}
def q1(seq,window=8192,max_len=262,min_match=3,overlap=True,lazy=
 False,kE=False,ts=32,im="fixed",header_mode=
 "primary",pj=8,io=False):
 seq=list(seq);n=len(seq);distinct=hr(set(seq));v=len(distinct)
 width_v=max(1,nD(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if io:
   raw.append(("literal",i));i+=1
   continue
  ell,d=k4(seq,i,window,max_len,overlap,kE)
  h7=ell<min_match
  if lazy and not h7 and i+1<n:
   qw,_dn=k4(seq,i+1,window,max_len,overlap,kE)
   if qw>=ell+1:
    h7=True
  if h7:
   raw.append(("literal",i));i+=1
  else:
   raw.append(("match",i,d,ell));i+=ell
 grouped=[];j=0
 while j<len(raw):
  if raw[j][0]=="match":
   grouped.append(raw[j]);j+=1
   continue
  start=raw[j][1];run=0
  while(j<len(raw)and raw[j][0]=="literal"and run<ts):
   run+=1;j+=1
  grouped.append(("literal",start,run))
 lit_freq=Counter()
 for item in grouped:
  if item[0]=="literal":
   for x in seq[item[1]:item[1]+item[2]]:
    lit_freq[x]+=1
 if im=="huffman":
  lit_lengths=cd(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;elements=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();lE=0
 split={"control":0,"literal_payload":0,"short_match":0,"long_match":0}
 for idx,item in enumerate(grouped,1):
  if item[0]=="literal":
   _k,start,ll=item;iD=sum(lit_lengths[x]for x in seq[start:start+ll])
   charge=8+iD;split["control"]+=8;split["literal_payload"]+=iD
   per=charge/ll
   for t in range(ll):
    allocated[start+t]+=per
   hZ=seq[start:start+ll]
   elements.append((idx,"literal",start+1,ll,0,charge,lE+charge))
  else:
   _k,start,d,ell=item
   if ell<=pj:
    charge=16;split["short_match"]+=charge
   else:
    charge=24;split["long_match"]+=charge
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   hZ=seq[start:start+ell]
   elements.append((idx,"match",start+1,ell,d,charge,lE+charge))
  lE+=charge
  for x in set(hZ):
   covering_counts[x]+=1
 payload=lE;decoded=[];ok=True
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
def oy(seq,window=1024,max_len=10,min_match=3,overlap=True,lazy=
 False,kE=False,block=8,im="fixed",header_mode=
 "primary",match_charge=16,io=False):
 seq=list(seq);n=len(seq);distinct=hr(set(seq));v=len(distinct)
 width_v=max(1,nD(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if io:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=k4(seq,i,window,max_len,overlap,kE)
  h7=ell<min_match
  if lazy and not h7 and i+1<n:
   qw,_dn=k4(seq,i+1,window,max_len,overlap,kE)
   if qw>=ell+1:
    h7=True
  if h7:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if im=="huffman":
  lit_lengths=cd(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;sP=len(raw)
 blocks=(sP+block-1)//block if sP else 0;full_blocks=sP//block
 partial_items=sP%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();lE=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  jy=block if idx<=full_blocks*block else partial_items
  mE=8.0/jy if jy else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+mE
   allocated[start]+=charge;hZ=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+mE;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   hZ=seq[start:start+ell]
  lE+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),lE if lE!=int(lE)else int(
   lE)))
  for x in set(hZ):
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
def oB(seq,window=4096,max_len=18,min_match=3,overlap=True,lazy=
 False,kE=False,block=8,im="fixed",header_mode=
 "primary",match_charge=16,io=False):
 seq=list(seq);n=len(seq);distinct=hr(set(seq));v=len(distinct)
 width_v=max(1,nD(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if io:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=k4(seq,i,window,max_len,overlap,kE)
  h7=ell<min_match
  if lazy and not h7 and i+1<n:
   qw,_dn=k4(seq,i+1,window,max_len,overlap,kE)
   if qw>=ell+1:
    h7=True
  if h7:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if im=="huffman":
  lit_lengths=cd(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;sP=len(raw)
 blocks=(sP+block-1)//block if sP else 0;full_blocks=sP//block
 partial_items=sP%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();lE=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  jy=block if idx<=full_blocks*block else partial_items
  mE=8.0/jy if jy else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+mE
   allocated[start]+=charge;hZ=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+mE;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   hZ=seq[start:start+ell]
  lE+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),lE if lE!=int(lE)else int(
   lE)))
  for x in set(hZ):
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
def hj(pos):
 for limit,bits in((16,12),(32,11),(64,10),(128,9),(256,8),(512,7),(1024,
  6),(2048,5)):
  if pos<limit:
   return bits
 return 4
def ms(seq,window=4096,chunk_size=4096,min_match=3,overlap=True,
 lazy=False,kE=False,block=8,im="fixed",header_mode=
 "primary",match_charge=16,io=False,de=None):
 seq=list(seq);n=len(seq);distinct=hr(set(seq));v=len(distinct)
 width_v=max(1,nD(v))if v>1 else 1
 chunks=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[];raw=[]
 for ci,chunk in enumerate(chunks):
  base=ci*chunk_size;i=0
  while i<len(chunk):
   if io:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
    continue
   lb=de if de else hj(i);cap=(1<<lb)+2
   eff_w=min(window,i,1<<(16-lb))
   ell,d=k4(chunk,i,eff_w,cap,overlap,kE);h7=ell<min_match
   if lazy and not h7 and i+1<len(chunk):
    lb2=de if de else hj(i+1)
    qw,_dn=k4(chunk,i+1,min(window,i+1,1<<(16-lb2)),(1<<lb2
     )+2,overlap,kE)
    if qw>=ell+1:
     h7=True
   if h7:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
   else:
    raw.append((ci,"match",base+i,i,ell,d,lb));i+=ell
 lit_freq=Counter()
 for _ci,kind,start,_pos,_ell,_d,_lb in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if im=="huffman":
  lit_lengths=cd(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 16*len(chunks)
 eS=[0]*len(chunks)
 for item in raw:
  eS[item[0]]+=1
 blocks=sum((c+block-1)//block for c in eS)
 full_blocks=sum(c//block for c in eS)
 partial_blocks=sum(1 for c in eS if c%block)
 partial_items=eS[-1]%block if eS else 0;qh=Counter()
 jz=[];mf=[]
 for item in raw:
  ci=item[0];iE=qh[ci];qh[ci]+=1;bi=iE//block
  mf.append((ci,bi))
 jx=Counter(mf);block_starts=[];kq=set()
 for item,key in zip(raw,mf):
  if key not in kq:
   kq.add(key);block_starts.append(item[2]+1)
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 lE=0.0
 split={"chunk_header":header,"flag_mask":8*blocks,"literal":0,"match":0}
 fN=[0]*len(chunks)
 for idx,(ci,kind,start,pos,ell,d,lb)in enumerate(raw,1):
  mE=8.0/jx[mf[idx-1]]
  ig=(16.0/eS[ci]if header else 0.0)
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base
   charge=base+mE+ig;allocated[start]+=charge
   hZ=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+mE+ig
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   hZ=seq[start:start+ell]
  fN[ci]+=base;lE+=charge
  elements.append((idx,ci,kind,start+1,pos,ell,d,lb,charge if charge!=int
   (charge)else int(charge),lE if lE!=int(lE)else
   int(lE)))
  for x in set(hZ):
   covering_counts[x]+=1
 for ci in range(len(chunks)):
  si=(eS[ci]+block-1)//block
  fN[ci]+=8*si+(16 if header else 0)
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
 per_chunk=tuple((ci,min(chunk_size,n-ci*chunk_size),eS[ci],
  sum(1 for r in raw if r[0]==ci and r[1]=="literal"),sum(1 for r in raw
  if r[0]==ci and r[1]=="match"),fN[ci])for ci in range(len(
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
def np(of,ring,km):
 if km and of in ring:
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
 if km:
  ring[:]=[of,ring[0],ring[1]]
 return slot,extra,value
def q5(seq,window=32768,block_size=32768,min_match=2,max_len=257,
 overlap=True,lazy=False,kE=False,km=True,im=
 "huffman",header_mode="primary",lR=0,io=False):
 seq=list(seq);n=len(seq);distinct=hr(set(seq));v=len(distinct)
 qK={x:i for i,x in enumerate(distinct)}
 width_v=max(1,nD(v))if v>1 else 1
 lk=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 raw=[]
 for bi,block in enumerate(lk):
  base=bi*block_size;ring=[1,1,1];i=0
  while i<len(block):
   if io:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,qK[block[i]],None
     ))
    i+=1
    continue
   ell,d=k4(block,i,window,max_len,overlap,kE)
   h7=ell<min_match
   if lazy and not h7 and i+1<len(block):
    qw,_dn=k4(block,i+1,window,max_len,overlap,kE)
    if qw>=ell+1:
     h7=True
   if h7:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,qK[block[i]],None
     ))
    i+=1
   else:
    slot,extra,value=np(d,ring,km);lh=min(ell-2,7)
    ls=ell-10 if ell>=10 else None
    raw.append((bi,"match",base+i,ell,d,slot,lh,extra,value,v+slot*8+lh,
     ls))
    i+=ell
 lit_freq=Counter()
 for item in raw:
  if item[1]=="literal":
   lit_freq[seq[item[2]]]+=1
 eR=[0]*len(lk)
 for item in raw:
  eR[item[0]]+=1
 it=[];fJ=[];block_headers=[]
 for bi in range(len(lk)):
  items=[r for r in raw if r[0]==bi];oF=Counter(r[9]for r in items)
  qR=Counter(r[10]for r in items if r[10]is not None)
  ml,_,_=ih(oF);ll,_,_=ih(qR)
  it.append(ml);fJ.append(ll)
  block_headers.append(0 if header_mode=="excluded"else 24+4*len(
   oF)+4*len(qR))
 header=sum(block_headers);elements=[];element_bases=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();lE=0.0
 split={"block_header":header,"main_tree":0,"length_tree":0,
  "extra_offset":0}
 fM=list(block_headers)
 for idx,(bi,kind,start,ell,d,slot,lh,extra,_value,sym,ls)in enumerate(
  raw,1):
  if kind=="literal"and im=="fixed":
   oE=width_v
  else:
   oE=it[bi][sym]
  j6=fJ[bi][ls]if ls is not None else 0
  lQ=extra+(lR if kind=="match"and slot>=3 else 0)
  split["main_tree"]+=oE;split["length_tree"]+=j6
  split["extra_offset"]+=lQ;jt=oE+j6+lQ
  element_bases.append(jt)
  ig=(block_headers[bi]/eR[bi]if eR[
   bi]else 0.0)
  charge=jt+ig
  if kind=="literal":
   allocated[start]+=charge;hZ=seq[start:start+1]
  else:
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   hZ=seq[start:start+ell]
  fM[bi]+=jt;lE+=charge
  elements.append((idx,bi,kind,start+1,ell,d,slot,lh,extra,charge if
   charge!=int(charge)else int(charge),lE if lE!=int(
   lE)else int(lE)))
  for x in set(hZ):
   covering_counts[x]+=1
 payload=split["main_tree"]+split["length_tree"]+split["extra_offset"];decoded=[]
 ok=True
 for bi,block in enumerate(lk):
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
     if km:
      ring[:]=[of,ring[0],ring[1]]
    else:
     e=slot-3;of=(1<<e)+value
     if km:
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
 per_block=tuple((bi,min(block_size,n-bi*block_size),eR[bi],
  sum(1 for r in raw if r[0]==bi and r[1]=="literal"),sum(1 for r in raw
  if r[0]==bi and r[1]=="match"),fM[bi])for bi in range(len(
  lk)))
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"raw":raw,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"width_v":width_v,"split":
  split,"blocks":len(lk),"block_size":block_size,"window":window,
  "min_match":min_match,"max_len":max_len,"block_headers":block_headers,
  "main_distinct":sum(len(x)for x in it),"length_distinct":sum(
  len(x)for x in fJ),"covered_counts":covered_counts,
  "covering_counts":covering_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "per_block":per_block}
def cy(tt):
 bits=bin(tt+1)[3:]
 return[int(ch)for ch in reversed(bits)]
def lm(seq,block_size=4096,tG=True,tH=True,tI=True
 ,fP=False,group_size=50,header_mode="primary",jT=
 False):
 seq=list(seq);n=len(seq);distinct=hr(set(seq))
 lk=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 elements=[];element_bases=[];element_ends=[];allocated=[0.0]*n
 covering_counts=Counter();covered_counts=Counter()
 split={"block_header":0,"selector":0,"table_header":0,"coded":0};block_headers=[]
 block_overheads=[];per_block=[];s5=[];zero_runs=[];huff_lengths=[]
 counts=Counter();a_sizes=[];ie=0;lE=0.0;decoded=[];ok=True
 for bi,block in enumerate(lk):
  base=bi*block_size;fA=hr(set(block));sent=ku(block)
  if fP:
   alphabet=[sent]+fA
  else:
   alphabet=fA+[sent]
  a_size=len(alphabet);a_sizes.append(a_size)
  rank={x:i for i,x in enumerate(alphabet)}
  if tG:
   ext=block+[sent];order=cH([rank[x]for x in ext])
   last=[ext[i-1]for i in order];primary_index=order.index(0)
   jG=[base+i-1 if i else None for i in order]
  else:
   ext=list(block);last=list(block);primary_index=0
   jG=[base+j for j in range(len(block))]
  if tH:
   mtf=mI(last,alphabet)
  else:
   mtf=[]
  s5.extend(mtf)
  eC=([ln for val,ln in tu(mtf)if val==0]if tH
   else[])
  zero_runs.extend(eC);coded=[]
  if tH:
   j=0
   while j<len(mtf):
    if mtf[j]==0 and tI:
     tt=1
     while j+tt<len(mtf)and mtf[j+tt]==0:
      tt+=1
     cover=tuple(range(j,j+tt))
     for sym in cy(tt):
      coded.append((sym,"runa"if sym==0 else"runb",cover))
     j+=tt
    elif mtf[j]==0:
     coded.append((0,"zero",(j,)));j+=1
    else:
     coded.append((mtf[j]+1,"nonzero",(j,)));j+=1
   eob=a_size+1;jD=a_size+2
  else:
   for j,x in enumerate(last):
    coded.append((rank[x],"bwt",(j,)))
   eob=a_size;jD=a_size+1
  coded.append((eob,"eob",()));freq=Counter(sym for sym,_k,_c in coded)
  if jT:
   width=max(1,nD(jD))if jD>1 else 1
   lengths={sym:(width if freq.get(sym)else 0)for sym in range(
    jD)}
   m3=0
  else:
   lengths=cd(freq,list(range(jD)),20);m3=5
   ru=lengths[0]
   for sym in range(jD):
    m3+=1+2*abs(lengths[sym]-ru);ru=lengths[sym]
  huff_lengths.extend(lengths[sym]for sym in range(jD))
  groups= -(-len(coded)//group_size);ie+=groups;gR=3+15+groups
  j1=0 if header_mode=="excluded"else 48+16+16*(-(-a_size//16))
  lA=sum(lengths[sym]for sym,_k,_c in coded)
  rm=(j1+gR+m3);block_headers.append(j1)
  block_overheads.append(rm);split["block_header"]+=j1
  split["selector"]+=gR;split["table_header"]+=m3
  split["coded"]+=lA
  per_block.append((bi,len(block),a_size,primary_index,len(
   eC),len(coded),groups,rm+lA))
  spread=(rm+lengths[eob])/len(block)
  for t in range(len(block)):
   allocated[base+t]+=spread
  for sym,kind,cover in coded:
   counts[kind]+=1;element_bases.append(lengths[sym])
   if kind=="eob":
    element_ends.append(len(block))
   else:
    element_ends.append(max(cover)+1)
   charge=lengths[sym]+rm/len(coded);lE+=charge
   elements.append((len(elements)+1,bi,sym,kind,charge if charge!=int(
    charge)else int(charge),lE if lE!=int(lE)else
    int(lE)))
   if kind=="eob":
    continue
   share=lengths[sym]/len(cover);o3=set()
   for j in cover:
    pos=jG[j]
    if pos is None:
     for t in range(len(block)):
      allocated[base+t]+=share/len(block)
    else:
     allocated[pos]+=share;o3.add(seq[pos])
   for x in o3:
    covering_counts[x]+=1
  if tH:
   for j,v in enumerate(mtf):
    if v==0 and jG[j]is not None:
     covered_counts[seq[jG[j]]]+=1
  tC=[sym for sym,_k,_c in coded]
  if jT:
   bitstr="".join(format(sym,"b").zfill(width)for sym in tC)
   got=[int(bitstr[i:i+width],2)for i in range(0,len(bitstr),width)]
   consumed=len(bitstr)
  else:
   codes=kV(lengths,list(range(jD)))
   bitstr="".join(codes[sym]for sym in tC)
   rev={c:sym for sym,c in codes.items()};got=[];cur=""
   for ch in bitstr:
    cur+=ch
    if cur in rev:
     got.append(rev[cur]);cur=""
   consumed=len(bitstr)-len(cur)
   if cur:
    ok=False
  if got!=tC or consumed!=lA:
   ok=False
  if tH:
   s6=[];te=[]
   for sym in got:
    if sym==eob:
     break
    if tI and sym in(0,1):
     te.append(sym)
     continue
    if te:
     tt=sum((d+1)*(1<<k)for k,d in enumerate(te))
     s6.extend([0]*tt);te=[]
    s6.append(0 if sym==0 else sym-1)
   if te:
    tt=sum((d+1)*(1<<k)for k,d in enumerate(te))
    s6.extend([0]*tt)
   lst=list(alphabet);qO=[]
   for idx in s6:
    x=lst[idx];qO.append(x)
    if idx:
     lst.pop(idx);lst.insert(0,x)
  else:
   qO=[alphabet[sym]for sym in got if sym!=eob]
  if tG:
   starts={}
   for pos,x in enumerate(sorted(qO,key=lambda y:rank[y])):
    starts.setdefault(x,pos)
   seen=Counter();lf=[]
   for x in qO:
    lf.append(starts[x]+seen[x]);seen[x]+=1
   nJ=[];idx=primary_index
   for _ in range(len(qO)):
    nJ.append(qO[idx]);idx=lf[idx]
   tn=nJ[::-1];nA=tn[:-1]
   if tn!=ext:
    ok=False
  else:
   nA=qO
  if nA!=block:
   ok=False
  decoded.extend(nA)
 header=split["block_header"];total=sum(split.values());payload=total-header
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"element_ends":
  element_ends,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"blocks":len(lk),"block_size":block_size,"group_size":
  group_size,"block_headers":block_headers,"block_overheads":
  block_overheads,"per_block":tuple(per_block),"mtf":s5,"zero_runs":
  zero_runs,"huff_lengths":huff_lengths,"counts":counts,"a_sizes":a_sizes
  ,"groups":ie,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def eA(value):
 return 8*(-(-max(1,value.bit_length())//7))
def tQ(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,kE=False,rz=4,dP=
 False,dt=True,lv="choice",container_mode=
 "primary",gH=2):
 seq=list(seq);n=len(seq);distinct=hr(set(seq));v=len(distinct)
 wlit=max(1,nD(v))if v else 0
 lx=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[
  ]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;chunk_payloads=0;lE=0;decoded=[]
 ok=True
 for ci,chunk in enumerate(lx):
  base=ci*chunk_size;m=len(chunk);raw=[];i=0
  while i<m:
   ell,d=k4(chunk,i,window,max_len,overlap,kE)
   h7=ell<min_match
   if lazy and not h7 and i+1<m:
    qw,_dn=k4(chunk,i+1,window,max_len,overlap,kE)
    if qw>=ell+1:
     h7=True
   if h7:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[];tokens=[];m5=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=gH+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    qQ=nD(ell)
    if rz>0 and arg in ring:
     slot=ring.index(arg);charge=4+qQ;tkind="rep_match"
    else:
     slot= -1;charge=20+qQ;tkind="explicit_match"
    if rz>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[rz:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   m5+=charge
  props=8 if(dt or ci==0)else 0;ka=40+props
  ir=m5+32;gZ=24;fW=m*wlit
  if lv=="uncompressed":
   choice="uncompressed"
  elif lv=="lzma":
   choice="lzma"
  else:
   choice=("lzma"if ka+ir<=gZ+
    fW else"uncompressed")
  if dP or ci==0:
   reset="dict+state+props"
  elif dt:
   reset="state+props"
  else:
   reset="none"
  if choice=="lzma":
   j1=ka;iD=ir
  else:
   j1=gZ;iD=fW;reset="uncompressed"
  chunk_headers+=j1;chunk_payloads+=iD
  tw=(gZ+fW-j1-iD)
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   j1,iD,tw))
  counts[choice+"_chunk"]+=1;spread=j1/m
  for t in range(m):
   allocated[base+t]+=spread
  if choice=="lzma":
   lJ=32/m
   for t in range(m):
    allocated[base+t]+=lJ
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1;lE+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,lE))
    element_bases.append(charge);hZ=chunk[start:start+ell];per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    for x in set(hZ):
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
   lE+=iD
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,
    iD,lE))
   element_bases.append(iD)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   out=list(chunk)
  if out!=chunk:
   ok=False
  decoded.extend(out)
 end_control=8;block_padding=(-(64+chunk_headers+chunk_payloads+end_control))%32
 lt=64
 unpadded= -(-(64+chunk_headers+chunk_payloads+end_control+lt)//8
  )
 varints=(eA(1),eA(unpadded),eA(n)
  )
 oi=8+sum(varints);md=oi+(-oi)%32+32
 split={"stream_header":96,"block_header":64,"chunk_headers":
  chunk_headers,"chunk_payloads":chunk_payloads,"end_control":end_control
  ,"block_padding":block_padding,"check":lt,"index":md,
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
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(lx),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"unpadded":unpadded,"varints":varints,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
e2=(3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,
 83,99,115,131,163,195,227,258)
eb=(0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,
 0)
ea=(1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,
 769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577)
dw=(0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11
 ,12,12,13,13)
def dD(ml):
 if ml<=3:
  return 257,3,0
 if ml>=258:
  return 285,258,0
 for idx in range(len(e2)-1):
  if e2[idx]<=ml<e2[idx+1]:
   return(257+idx,e2[idx],eb[idx])
 return 285,258,0
def cR(of):
 of=min(max(of,1),32768)
 for idx in range(len(ea)-1):
  if ea[idx]<=of<ea[idx+1]:
   return(idx,ea[idx],dw[idx])
 return(29,ea[29],dw[29])
def nn(lengths):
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
def oa(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,kE=False,lj="dynamic",container_mode="primary",
 kc=None,df=0):
 seq=list(seq);n=len(seq);distinct=hr(set(seq));v=len(distinct)
 wlit=max(1,nD(v))if v else 0
 if kc:
  chunks=[seq[i:i+kc]for i in range(0,n,kc)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"gzip_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 lE=0;decoded=[];ok=True;qB=tuple(0 for _ in range(286))
 lW=tuple(0 for _ in range(30));qA=tuple(0 for _ in range(19))
 n5=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*kc if kc else 0);m=len(chunk)
  fC=hr(set(chunk))
  sym_of={x:i for i,x in enumerate(fC)};raw=[]
  if lj=="stored":
   raw=[]
  elif lj=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=k4(chunk,i,window,max_len,overlap,kE);emit=ell<min_match
    if lazy and not emit and i+1<m:
     qw,_dn=k4(chunk,i+1,window,max_len,overlap,kE
      )
     if qw>=ell+1:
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
    ll_freq[dD(ell)[0]]+=1;dist_freq[cR(arg)[0]]+=1
  if lj!="stored":
   ll_freq[256]+=1
  if lj in("dynamic","static"):
   ip=cd(ll_freq,list(range(286)),15)
   fE=cd(dist_freq,list(range(30)),15)
  elif lj=="fixed":
   ip={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   fE={x:5 for x in range(30)}
  else:
   ip={x:0 for x in range(286)};fE={x:0 for x in range(30)}
  sU=[ip[x]for x in range(286)]
  nQ=[fE[x]for x in range(30)]
  if lj in("dynamic","static"):
   rle=nn(sU+nQ);sm=Counter(sym for sym,_t,_e in rle)
   hT=cd(sm,list(range(19)),7)
   table=sum(hT[sym]+extra for sym,_t,extra in rle);block_header=74
  elif lj=="fixed":
   rle=[];hT={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];hT={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   qB=tuple(sU);lW=tuple(nQ)
   qA=tuple(hT[x]for x in range(19));n5=list(rle)
  m5=0;mH=0;iu=0
  if lj=="stored":
   m5=m*wlit;lE+=m5
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,m5,
    lE))
   element_bases.append(m5)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=ip[sym_of[arg]];mH+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=dD(ell);dsym,_db,dextra=cR(arg)
     charge=(ip[lsym]+lextra+fE[dsym]+dextra);iu+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     hZ=chunk[start:start+ell]
     for x in set(hZ):
      covering_counts[x]+=1
     for x in hZ:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    m5+=charge;lE+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     lE))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  qy=(0 if lj=="stored"else ip[256])
  if lj!="stored":
   lE+=qy
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,qy,
    lE))
   element_bases.append(qy);counts["eob"]+=1
  if lj=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+m5+qy))%8
  gzip_header=80+df;trailer=64;gV=table
  if container_mode=="no_container":
   gzip_header=0;trailer=0
  elif container_mode=="no_header":
   gzip_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   gV=0
  iv=(gzip_header+block_header+gV+m5+
   qy+padding+trailer)
  split["gzip_header"]+=gzip_header;split["block_header"]+=block_header
  split["table"]+=gV;split["tokens"]+=m5;split["eob"]+=qy
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,mH+iu,mH,iu
   ,gzip_header,block_header,gV,m5,qy,padding,
   trailer,iv))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":qB
  ,"dist_lengths":lW,"cl_lengths":qA,"rle":n5,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def pz(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,kE=False,lj="dynamic",container_mode="primary",
 kc=None,df=0,cinfo=7,flevel=2,fdict=False):
 seq=list(seq);n=len(seq);distinct=hr(set(seq));v=len(distinct)
 wlit=max(1,nD(v))if v else 0
 if kc:
  chunks=[seq[i:i+kc]for i in range(0,n,kc)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"zlib_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 lE=0;decoded=[];ok=True;qB=tuple(0 for _ in range(286))
 lW=tuple(0 for _ in range(30));qA=tuple(0 for _ in range(19))
 n5=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*kc if kc else 0);m=len(chunk)
  fC=hr(set(chunk))
  sym_of={x:i for i,x in enumerate(fC)};raw=[]
  if lj=="stored":
   raw=[]
  elif lj=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=k4(chunk,i,window,max_len,overlap,kE);emit=ell<min_match
    if lazy and not emit and i+1<m:
     qw,_dn=k4(chunk,i+1,window,max_len,overlap,kE
      )
     if qw>=ell+1:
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
    ll_freq[dD(ell)[0]]+=1;dist_freq[cR(arg)[0]]+=1
  if lj!="stored":
   ll_freq[256]+=1
  if lj in("dynamic","static"):
   ip=cd(ll_freq,list(range(286)),15)
   fE=cd(dist_freq,list(range(30)),15)
  elif lj=="fixed":
   ip={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   fE={x:5 for x in range(30)}
  else:
   ip={x:0 for x in range(286)};fE={x:0 for x in range(30)}
  sU=[ip[x]for x in range(286)]
  nQ=[fE[x]for x in range(30)]
  if lj in("dynamic","static"):
   rle=nn(sU+nQ);sm=Counter(sym for sym,_t,_e in rle)
   hT=cd(sm,list(range(19)),7)
   table=sum(hT[sym]+extra for sym,_t,extra in rle);block_header=74
  elif lj=="fixed":
   rle=[];hT={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];hT={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   qB=tuple(sU);lW=tuple(nQ)
   qA=tuple(hT[x]for x in range(19));n5=list(rle)
  m5=0;mH=0;iu=0
  if lj=="stored":
   m5=m*wlit;lE+=m5
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,m5,
    lE))
   element_bases.append(m5)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=ip[sym_of[arg]];mH+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=dD(ell);dsym,_db,dextra=cR(arg)
     charge=(ip[lsym]+lextra+fE[dsym]+dextra);iu+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     hZ=chunk[start:start+ell]
     for x in set(hZ):
      covering_counts[x]+=1
     for x in hZ:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    m5+=charge;lE+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     lE))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  qy=(0 if lj=="stored"else ip[256])
  if lj!="stored":
   lE+=qy
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,qy,
    lE))
   element_bases.append(qy);counts["eob"]+=1
  if lj=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+m5+qy))%8
  zlib_header=16+df;trailer=32;gV=table
  if container_mode=="no_container":
   zlib_header=0;trailer=0
  elif container_mode=="no_header":
   zlib_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   gV=0
  iv=(zlib_header+block_header+gV+m5+
   qy+padding+trailer)
  split["zlib_header"]+=zlib_header;split["block_header"]+=block_header
  split["table"]+=gV;split["tokens"]+=m5;split["eob"]+=qy
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,mH+iu,mH,iu
   ,zlib_header,block_header,gV,m5,qy,padding,
   trailer,iv))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":qB
  ,"dist_lengths":lW,"cl_lengths":qA,"rle":n5,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,"cmf"
  :(cinfo<<4)|8,"flg":((flevel<<6)|(32 if fdict else 0)|((-(((cinfo<<4)|8
  )*256+(flevel<<6)+(32 if fdict else 0)))%31))}
def r6(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,kE=False,lj="dynamic",container_mode="primary",
 kc=None,df=0):
 seq=list(seq);n=len(seq);distinct=hr(set(seq));v=len(distinct)
 wlit=max(1,nD(v))if v else 0
 if kc:
  chunks=[seq[i:i+kc]for i in range(0,n,kc)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"local_header":0,"central_directory":0,"eocd":0,"extra":0,
  "block_header":0,"table":0,"tokens":0,"eob":0,"padding":0}
 lE=0;decoded=[];ok=True;qB=tuple(0 for _ in range(286))
 lW=tuple(0 for _ in range(30));qA=tuple(0 for _ in range(19))
 n5=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*kc if kc else 0);m=len(chunk)
  fC=hr(set(chunk))
  sym_of={x:i for i,x in enumerate(fC)};raw=[]
  if lj=="stored":
   raw=[]
  elif lj=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=k4(chunk,i,window,max_len,overlap,kE);emit=ell<min_match
    if lazy and not emit and i+1<m:
     qw,_dn=k4(chunk,i+1,window,max_len,overlap,kE
      )
     if qw>=ell+1:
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
    ll_freq[dD(ell)[0]]+=1;dist_freq[cR(arg)[0]]+=1
  if lj!="stored":
   ll_freq[256]+=1
  if lj in("dynamic","static"):
   ip=cd(ll_freq,list(range(286)),15)
   fE=cd(dist_freq,list(range(30)),15)
  elif lj=="fixed":
   ip={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   fE={x:5 for x in range(30)}
  else:
   ip={x:0 for x in range(286)};fE={x:0 for x in range(30)}
  sU=[ip[x]for x in range(286)]
  nQ=[fE[x]for x in range(30)]
  if lj in("dynamic","static"):
   rle=nn(sU+nQ);sm=Counter(sym for sym,_t,_e in rle)
   hT=cd(sm,list(range(19)),7)
   table=sum(hT[sym]+extra for sym,_t,extra in rle);block_header=74
  elif lj=="fixed":
   rle=[];hT={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];hT={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   qB=tuple(sU);lW=tuple(nQ)
   qA=tuple(hT[x]for x in range(19));n5=list(rle)
  m5=0;mH=0;iu=0
  if lj=="stored":
   m5=m*wlit;lE+=m5
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,m5,
    lE))
   element_bases.append(m5)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=ip[sym_of[arg]];mH+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=dD(ell);dsym,_db,dextra=cR(arg)
     charge=(ip[lsym]+lextra+fE[dsym]+dextra);iu+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     hZ=chunk[start:start+ell]
     for x in set(hZ):
      covering_counts[x]+=1
     for x in hZ:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    m5+=charge;lE+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     lE))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  qy=(0 if lj=="stored"else ip[256])
  if lj!="stored":
   lE+=qy
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,qy,
    lE))
   element_bases.append(qy);counts["eob"]+=1
  if lj=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+m5+qy))%8
  local_header=328;central_directory=456;eocd=176 if mi==0 else 0
  extra=df if mi==0 else 0;gV=table
  if container_mode=="no_container":
   local_header=0;central_directory=0;eocd=0;extra=0
  elif container_mode=="no_local":
   local_header=0
  elif container_mode=="no_cd":
   central_directory=0
  elif container_mode=="no_eocd":
   eocd=0
  elif container_mode=="no_table":
   gV=0
  iv=(local_header+central_directory+eocd+extra+block_header+
   gV+m5+qy+padding)
  split["local_header"]+=local_header;split["central_directory"]+=central_directory
  split["eocd"]+=eocd;split["extra"]+=extra;split["block_header"]+=block_header
  split["table"]+=gV;split["tokens"]+=m5;split["eob"]+=qy
  split["padding"]+=padding;counts["member"]+=1;counts["rle"]+=len(rle)
  per_member.append((mi,m,mH+iu,mH,iu
   ,local_header,block_header,gV,m5,qy,padding,
   central_directory,eocd,extra,iv))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":qB
  ,"dist_lengths":lW,"cl_lengths":qA,"rle":n5,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "container":(split["local_header"]+split["central_directory"]+split[
  "eocd"]+split["extra"]),"filename_len":11,"entries":len(chunks),
  "method":(0 if lj=="stored"else 8)}
i1=(("name",100),("mode",8),("uid",8),("gid",8),("size",12),(
 "mtime",12),("chksum",8),("typeflag",1),("linkname",100),("magic",6),(
 "version",2),("uname",32),("gname",32),("devmajor",8),("devminor",8),(
 "prefix",155),("padding",12))
def jd(name,size,fmt="ustar",typeflag=b"0",prefix=b""):
 magic=b"ustar "if fmt=="gnu"else b"ustar\x00"
 version=b" \x00"if fmt=="gnu"else b"00"
 parts=[name,b"0000644\x00",b"0000000\x00",b"0000000\x00",("%011o\x00"%
  size).encode(),b"00000000000\x00",b"        ",typeflag,b"",magic,
  version,b"",b"",b"0000000\x00",b"0000000\x00",prefix,b""]
 out=b""
 for(_label,width),val in zip(i1,parts):
  out+=val[:width].ljust(width,b"\x00")
 assert len(out)==512
 return out
def gh(header):
 return sum(header)
def rT(seq,blocking=20,end_blocks=2,record_padding=True,fmt="ustar"
 ,container_mode="primary",data_mode="wlit",lN=None):
 seq=list(seq);n=len(seq);distinct=hr(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nD(v))if v else 0
 if lN:
  chunks=[seq[i:i+lN]for i in range(0,n,lN)]or[[]]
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
 gu=0;jN=0
 if fmt in("pax","longname"):
  gu=1;jN=1024
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oR=[]
 eF=0;gm=0;fB=0;j1=0;eG=0
 lE=0;decoded=[];ok=True;ia=None;lX=0;rr=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m
  elif data_mode=="utf8":
   data_bytes=sum(len(str(x).encode())+1 for x in chunk);data_bits=8*data_bytes
  elif data_mode=="dictionary":
   rQ=m*wlit;data_bytes=dict_bytes+(rQ+7)//8;data_bits=rQ
  else:
   data_bits=m*wlit;data_bytes=(data_bits+7)//8
  byte_pad=data_bytes*8-data_bits if data_mode in("wlit","dictionary")else 0
  if data_mode=="dictionary":
   byte_pad=(data_bytes-dict_bytes)*8-data_bits
  hQ=((data_bytes+511)//512)*512 if data_bytes else 0
  nB=hQ-data_bytes
  hdr=jd(name if fmt!="longname"else b"identifiers",data_bytes,
   fmt="gnu"if fmt=="gnu"else"ustar",prefix=prefix)
  if ei==0:
   ia=hdr;lX=data_bytes
  j1+=4096;eG+=8*hQ;eF+=data_bits
  gm+=byte_pad;fB+=nB;counts["entry"]+=1
  counts["literal"]+=m;counts["data_block"]+=hQ//512
  oR.append((ei,m,fmt,data_mode,m,4096,8*hQ,8*nB+
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   lE+=wlit if data_mode in("wlit","dictionary")else 8
   charge=wlit if data_mode in("wlit","dictionary")else 8
   elements.append((len(elements)+1,ei,"literal",rr+t+1,1,(x,index[
    x]),charge,lE))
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
  rr+=m
 qx=8*512*end_blocks
 subtotal_bytes=512*gu+(512 if gu else 0)+sum(512+(
  (r[8]+511)//512)*512 if r[8]else 512 for r in oR)+512*end_blocks
 if record_padding and blocking:
  record_bytes=(-subtotal_bytes)%(512*blocking)
 else:
  record_bytes=0
 ki=8*record_bytes;lQ=8*jN;n1=len(chunks)
 split={"header_name":800*n1,"header_rest":3296*n1,
  "extra_entry":lQ,"data_bits":eF,"dictionary":8*
  dict_bytes*n1 if data_mode=="dictionary"else 0,"byte_padding":
  gm,"block_padding":8*(sum((((r[8]+511)//512)*512-r[8])if r[8
  ]else 0 for r in oR)),"end_blocks":qx,"record_padding":
  ki}
 if data_mode in("byte8","utf8"):
  pass
 total=sum(split.values());payload=eF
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
 checksum=gh(ia)if ia else 0;total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":n1,
  "chunk_size":lN or 0,"window":blocking,"per_chunk":tuple(
  oR),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":eG,"packed_bytes":
  eG//8,"metadata":{"bytes":total_bytes,"pack":n1,
  "unpack":end_blocks,"files":n1+gu,"name_bytes":len(
  name)},"lit_bits":eF,"rep_bits":gm,"exp_bits":
  split["block_padding"],"uncomp_bits":ki,"files":n1+
  gu,"fixed":fixed,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"checksum":checksum
  ,"checksum_octal":"%06o"%checksum,"data_bytes":lX,
  "data_blocks_bytes":((lX+511)//512)*512 if lX else 0,
  "total_bytes":total_bytes,"blocking":blocking,"end_blocks":end_blocks,
  "record_bytes":record_bytes,"subtotal_bytes":subtotal_bytes,
  "dict_bytes":dict_bytes,"decode_ok":ok,"covered":len(decoded),
  "consumed":total if ok else 0,"trailing":0}
g6=(("magic",6),("ino",8),("mode",8),("uid",8),("gid",8),(
 "nlink",8),("mtime",8),("filesize",8),("devMajor",8),("devMinor",8),(
 "rdevMajor",8),("rdevMinor",8),("namesize",8),("check",8))
def ha(name,size,fmt="newc",ino=1,mode=0o100644,nlink=1,check=0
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
def nl(fmt,l9,rb):
 total=l9+rb+1
 if fmt in("newc","newc_crc"):
  return(-total)%4
 if fmt=="binary":
  return total%2
 return 0
def fk(fmt,data_bytes):
 if fmt in("newc","newc_crc"):
  return(-data_bytes)%4
 if fmt=="binary":
  return data_bytes%2
 return 0
def nM(seq,fmt="newc",trailer=True,archive_block=512,oK=
 "primary",extra_entry=None,container_mode="primary",data_mode="wlit",
 lN=None):
 seq=list(seq);n=len(seq);distinct=hr(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nD(v))if v else 0
 if lN:
  chunks=[seq[i:i+lN]for i in range(0,n,lN)]or[[]]
 else:
  chunks=[seq]
 if oK=="short":
  name=b"x"
 elif oK=="long":
  name=b"a"*101
 else:
  name=b"identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oR=[]
 eF=0;gm=0;lE=0;decoded=[];ok=True;rr=0
 split={"header_magic":0,"header_fields":0,"name":0,"name_padding":0,
  "extra_entry":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0,"trailer_header":0,"trailer_name":0,"trailer_padding":
  0,"archive_padding":0}
 lY=();lX=0;jR=0;fG=0;subtotal_bytes=0
 def jN(kind):
  if kind=="directory":
   return(b"d",0o040755,b"",2)
  if kind=="symlink":
   return(b"link",0o120777,b"identifiers",2)
  return(name,0o100644,b"",1)
 def ns(kind):
  nonlocal subtotal_bytes;ename,emode,edata,eino=jN(kind)
  hdr,_vals=ha(ename,len(edata),fmt=fmt,ino=eino,mode=emode)
  npad=nl(fmt,len(hdr),len(ename));dpad=fk(fmt,len(edata))
  tE=len(hdr)+len(ename)+1+npad+len(edata)+dpad;split["extra_entry"]+=8*tE
  subtotal_bytes+=tE;counts["extra_entry"]+=1
 if extra_entry in("directory","symlink"):
  ns(extra_entry)
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pd=(data_bits+7)//8;data_bytes=dict_bytes+pd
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
  hdr,vals=ha(name,data_bytes,fmt=fmt,check=check)
  npad=nl(fmt,len(hdr),len(name));dpad=fk(fmt,data_bytes)
  if ei==0:
   lY=vals;lX=data_bytes;jR=check;fG=dpad
  sY=6 if fmt!="binary"else 2;split["header_magic"]+=8*sY
  split["header_fields"]+=8*(len(hdr)-sY);split["name"]+=8*(len(name)+1)
  split["name_padding"]+=8*npad;split["data_bits"]+=data_bits
  split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
  split["byte_padding"]+=byte_pad;split["data_padding"]+=8*dpad
  jJ=len(hdr)+len(name)+1+npad+data_bytes+dpad;subtotal_bytes+=jJ
  eF+=data_bits;gm+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  oR.append((ei,m,fmt,data_mode,m,8*(len(hdr)+len(name)+1+npad),8*
   (data_bytes+dpad),byte_pad+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lE+=charge
   elements.append((len(elements)+1,ei,"literal",rr+t+1,1,(x,index[
    x]),charge,lE))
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
  rr+=m
 if extra_entry=="hardlink":
  ns("hardlink")
 trailer_vals=()
 if trailer:
  thdr,trailer_vals=ha(b"TRAILER!!!",0,fmt=fmt,ino=0,mode=0)
  tpad=nl(fmt,len(thdr),10);split["trailer_header"]=8*len(thdr)
  split["trailer_name"]=8*11;split["trailer_padding"]=8*tpad
  subtotal_bytes+=len(thdr)+11+tpad
 if archive_block:
  jg=(-subtotal_bytes)%archive_block
 else:
  jg=0
 split["archive_padding"]=8*jg;total=sum(split.values())
 iD=eF
 if container_mode=="data_only":
  total=iD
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
 header=total-iD
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);n1=len(chunks)
 extra_n=counts.get("extra_entry",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  iD,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  n1,"chunk_size":lN or 0,"window":archive_block,
  "per_chunk":tuple(oR),"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*(lX+fG),
  "packed_bytes":lX+fG,"metadata":{"bytes":
  total_bytes,"pack":n1,"unpack":1 if trailer else 0,"files":
  n1+extra_n+(1 if trailer else 0),"name_bytes":len(name)},
  "lit_bits":eF,"rep_bits":gm,"exp_bits":split[
  "data_padding"],"uncomp_bits":split["archive_padding"],"files":
  n1+extra_n,"extra_n":extra_n,"archive_blocks":total_bytes//512
  if archive_block==512 else(total_bytes+511)//512,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":jR,"check_hex":"%08x"%jR,
  "data_bytes":lX,"data_padded_bytes":lX+fG,
  "total_bytes":total_bytes,"archive_block":archive_block,"trailer":1 if
  trailer else 0,"archive_pad_bytes":jg,"subtotal_bytes":
  subtotal_bytes,"dict_bytes":dict_bytes,"header_vals":lY,
  "header_hex":tuple("%08x"%x for x in lY),"trailer_vals":
  trailer_vals,"trailer_hex":tuple("%08x"%x for x in trailer_vals),
  "magic":"070702"if fmt=="newc_crc"else"070707"if fmt in("odc","binary")
  else"070701","namesize":len(name)+1,"mode":0o100644,
  "header_name_padded":oR[0][5]//8 if oR else 0,
  "trailer_padded":(split["trailer_header"]+split["trailer_name"]+split[
  "trailer_padding"])//8,"decode_ok":ok,"covered":len(decoded),"consumed"
  :total if ok else 0,"trailing":0}
kJ=(("name",16),("mtime",12),("uid",6),("gid",6),("mode",8),(
 "size",10),("end_magic",2))
nj=b"!<arch>\n"
eY=b"!<thin>\n"
def kT(name_field,size,mtime=0,uid=0,gid=0,mode="100644"):
 vals=(name_field,mtime,uid,gid,mode,size,"`\n")
 renders=(name_field.ljust(16),str(mtime).ljust(12),str(uid).ljust(6),str
  (gid).ljust(6),mode.ljust(8),str(size).ljust(10),"`\n")
 hdr="".join(renders).encode();assert len(hdr)==60,renders
 return hdr,vals,renders
def g8(data_bytes):
 return data_bytes%2
def sg(seq,fmt="primary",oK="primary",extra_member=None,
 container_mode="primary",data_mode="wlit",lN=None,nonzero=False):
 seq=list(seq);n=len(seq);distinct=hr(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nD(v))if v else 0
 if lN:
  chunks=[seq[i:i+lN]for i in range(0,n,lN)]or[[]]
 else:
  chunks=[seq]
 if oK=="short":
  member_name="x/"
 elif oK=="no_slash":
  member_name="identifiers"
 elif oK=="long":
  member_name="a"*101
 else:
  member_name="identifiers/"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oR=[]
 eF=0;gm=0;lE=0;decoded=[];ok=True;rr=0
 split={"global_magic":64,"header_name":0,"header_mtime":0,"header_uid":0
  ,"header_gid":0,"header_mode":0,"header_size":0,"header_end_magic":0,
  "extra_member":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0}
 lY=();gy=();lX=0;fG=0;lS=()
 gv=();mtime,uid,gid=(1,1000,1000)if nonzero else(0,0,0)
 def nt(kD):
  nonlocal lS,gv
  hdr,vals,renders=kT("//",len(kD),mtime=mtime,uid=uid,
   gid=gid)
  dpad=g8(len(kD));tE=60+len(kD)+dpad
  split["extra_member"]+=8*tE;counts["extra_member"]+=1;lS=vals
  gv=renders
 if fmt=="gnu"or oK=="long":
  nt((member_name+"\n").encode())
 if extra_member=="symbol_table":
  hdr,vals,renders=kT("/",4,mtime=mtime,uid=uid,gid=gid)
  split["extra_member"]+=8*(60+4);counts["extra_member"]+=1;lS=vals
  gv=renders
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pd=(data_bits+7)//8;data_bytes=dict_bytes+pd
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
   name_field="#1/11";mY=data_bytes+11;split["extra_member"]+=88
   dpad=g8(mY)
  elif fmt=="gnu"or oK=="long":
   name_field="/0";mY=data_bytes;dpad=g8(data_bytes)
  else:
   name_field=member_name;mY=data_bytes;dpad=g8(data_bytes)
  if fmt=="thin":
   dpad=0
  hdr,vals,renders=kT(name_field,mY,mtime=mtime,uid=uid,
   gid=gid)
  if ei==0:
   lY=vals;gy=renders;lX=data_bytes;fG=dpad
  split["header_name"]+=128;split["header_mtime"]+=96;split["header_uid"]+=48
  split["header_gid"]+=48;split["header_mode"]+=64;split["header_size"]+=80
  split["header_end_magic"]+=16
  if fmt=="thin":
   split["data_bits"]+=0;split["byte_padding"]+=0
  else:
   split["data_bits"]+=data_bits
   split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
   split["byte_padding"]+=byte_pad
  split["data_padding"]+=8*dpad;eF+=data_bits
  gm+=byte_pad if fmt!="thin"else 0;counts["entry"]+=1
  counts["literal"]+=m;stored=0 if fmt=="thin"else data_bytes
  oR.append((ei,m,fmt,data_mode,m,480,8*(stored+dpad),(byte_pad if
   fmt!="thin"else 0)+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lE+=charge
   elements.append((len(elements)+1,ei,"literal",rr+t+1,1,(x,index[
    x]),charge,lE))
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
  rr+=m
 total=sum(split.values());iD=0 if fmt=="thin"else eF
 if container_mode=="data_only":
  total=iD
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
 header=total-iD
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);n1=len(chunks)
 extra_n=counts.get("extra_member",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  iD,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  n1,"chunk_size":lN or 0,"window":68,"per_chunk":tuple(
  oR),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*((0 if fmt=="thin"else lX)+
  fG),"packed_bytes":(0 if fmt=="thin"else lX)+
  fG,"metadata":{"bytes":total_bytes,"pack":n1,
  "unpack":extra_n,"files":n1+extra_n,"name_bytes":len(member_name
  )},"lit_bits":eF,"rep_bits":gm,"exp_bits":split
  ["data_padding"],"uncomp_bits":split["extra_member"],"files":n1+
  extra_n,"extra_n":extra_n,"archive_blocks":n1+extra_n,"fixed":
  header,"covering_counts":covering_counts,"covered_counts":
  covered_counts,"distinct":distinct,"check":lX,"check_hex":str(
  lX).ljust(10),"data_bytes":lX,"data_padded_bytes":
  lX+fG,"total_bytes":total_bytes,"archive_block":2,
  "trailer":0,"archive_pad_bytes":fG,"subtotal_bytes":
  total_bytes,"dict_bytes":dict_bytes,"header_vals":lY,
  "header_hex":gy,"trailer_vals":lS,"trailer_hex":
  gv,"magic":"!<thin>"if fmt=="thin"else"!<arch>","namesize":
  len(member_name),"mode":"100644","header_name_padded":60,
  "trailer_padded":8,"member_name":member_name,"end_magic":(0x60,0x0A),
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
e6=(0x52,0x61,0x72,0x21,0x1A,0x07,0x01,0x00)
ec=(0x52,0x61,0x72,0x21,0x1A,0x07,0x00)
def nr(value):
 out=[];value=int(value)
 while True:
  byte=value&0x7F;value>>=7
  if value:
   out.append(byte|0x80)
  else:
   out.append(byte)
   return bytes(out)
def hp(value):
 return len(nr(value))
def k8(data):
 crc=0xFFFFFFFF
 for byte in data:
  crc^=byte
  for _ in range(8):
   crc=(crc>>1)^(0xEDB88320 if crc&1 else 0)
 return crc^0xFFFFFFFF
def k7(fields):
 size=len(fields);body=nr(size)+fields;crc=k8(body)
 return crc.to_bytes(4,"little")+body,crc,size
def eu(solid=False):
 fields=(nr(1)+nr(0)+nr(1 if solid else 0))
 return k7(fields)
def fr():
 fields=(nr(5)+nr(0)+nr(0))
 return k7(fields)
def et(name,data_bytes,rY=None):
 if rY is None:
  rY=data_bytes
 name_b=name.encode();vals=(2,2,data_bytes,0,rY,32,0,2,len(name_b))
 fields=b"".join(nr(x)for x in vals)+name_b;block,crc,size=k7(fields)
 renders=tuple(tuple(nr(x))for x in vals)+(tuple(name_b),)
 widths=(("crc32",4),("header_size",hp(size)),("type",1),(
  "header_flags",1),("data_size",hp(data_bytes)),("file_flags",
  1),("unpacked_size",hp(rY)),("attributes",1),(
  "compression_info",1),("host_os",1),("name_length",hp(len(
  name_b))),("name",len(name_b)))
 return block,crc,size,vals,renders,widths
def rw(seq,rar4=False,solid=False,extra_block=None,oK=
 "primary",container_mode="primary",data_mode="wlit",lN=None,
 gU=False):
 seq=list(seq);n=len(seq);distinct=hr(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nD(v))if v else 0
 if lN or gU:
  size=lN or 4096;chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if oK=="short":
  member_name="x"
 elif oK=="long":
  member_name="a"*101
 elif oK=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oR=[]
 eF=0;gm=0;lE=0;decoded=[];ok=True;rr=0
 split={"signature":0,"main_header":0,"file_crc":0,"file_header_size":0,
  "file_type":0,"file_header_flags":0,"file_data_size":0,"file_flags":0,
  "file_unpacked":0,"file_attributes":0,"file_compression":0,"file_host":
  0,"file_name_length":0,"file_name":0,"extra_block":0,"data_bits":0,
  "dictionary":0,"byte_padding":0,"end_header":0}
 jP={"recovery":24,"encryption":32,"comment":16}
 extra_n=1 if extra_block else 0
 if extra_block:
  split["extra_block"]+=8*jP[extra_block];counts["extra_member"]+=1
 first={};tN=len(chunks)if gU else 1;o7=7 if rar4 else 8
 mB=13 if rar4 else 8;split["signature"]+=8*o7*tN
 split["main_header"]+=8*mB*tN;split["end_header"]+=64*tN
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pd=(data_bits+7)//8;data_bytes=dict_bytes+pd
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
  directory=oK=="directory";stored=0 if directory else data_bytes
  rY=0 if directory else data_bytes
  block,crc,hsize,vals,renders,widths=et(member_name,stored,
   rY)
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
  eF+=data_bits;gm+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  oR.append((ei,m,"rar4"if rar4 else"rar5",data_mode,m,8*len(block
   ),8*stored,byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lE+=charge
   elements.append((len(elements)+1,ei,"literal",rr+t+1,1,(x,index[
    x]),charge,lE))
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
  rr+=m
 total=sum(split.values())
 iD=0 if oK=="directory"else eF
 if container_mode=="data_only":
  total=iD
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_signature":
  total-=split["signature"];split["signature"]=0
 elif container_mode=="no_headers":
  nT=("main_header","file_crc","file_header_size","file_type",
   "file_header_flags","file_data_size","file_flags","file_unpacked",
   "file_attributes","file_compression","file_host","file_name_length",
   "file_name","extra_block","end_header")
  total-=sum(split[k]for k in nT)
  for k in nT:
   split[k]=0
 elif container_mode=="no_end":
  total-=split["end_header"];split["end_header"]=0
 header=total-iD
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);n1=len(chunks);total_bytes=total//8
 main_block,main_crc,mD=eu(solid)
 nZ,sD,n0=fr()
 return{"total":total,"header":header,"preamble":header,"payload":
  iD,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  n1,"chunk_size":(lN or 4096)if(lN or
  gU)else 0,"window":51,"per_chunk":tuple(oR),"counts":
  counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*first["stored"],"packed_bytes":first["stored"],
  "metadata":{"bytes":total_bytes,"pack":n1,"unpack":extra_n,
  "files":n1+extra_n,"name_bytes":len(member_name)},"lit_bits":
  eF,"rep_bits":gm,"exp_bits":split["extra_block"
  ],"uncomp_bits":split["dictionary"],"files":n1+extra_n,"extra_n"
  :extra_n,"archive_blocks":n1+extra_n,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":first["data_bytes"],"check_hex":tuple(
  nr(first["data_bytes"])),"data_bytes":first["data_bytes"],
  "data_padded_bytes":first["stored"],"total_bytes":total_bytes,
  "archive_block":2+n1+extra_n+(2*(tN-1)if gU else
  0),"trailer":8,"archive_pad_bytes":0,"subtotal_bytes":total_bytes,
  "dict_bytes":dict_bytes,"header_vals":first["vals"]+(first["hsize"],
  first["crc"],1 if solid else 0,main_crc,mD,sD,n0),
  "header_hex":first["renders"],"trailer_vals":(5,0,0,n0,sD),
  "trailer_hex":tuple(tuple(nr(x))for x in(5,0,0)),"magic":
  ec if rar4 else e6,"namesize":len(member_name)
  ,"mode":32,"header_name_padded":first["block_bytes"],"trailer_padded":8
  ,"member_name":member_name,"end_magic":(5,0,0),"fields":first["widths"]
  ,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
eZ=tuple(b"MSCF")
def pS(value):
 return int(value).to_bytes(2,"little")
def pT(value):
 return int(value).to_bytes(4,"little")
def qc(seq,gY=0,reserved_area=False,oT=False,
 set_id=0,oh=0,oK="primary",container_mode="primary",
 data_mode="wlit",lN=None,jU=None,block_size=32768):
 seq=list(seq);n=len(seq);distinct=hr(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nD(v))if v else 0
 size=lN or jU
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if oK=="short":
  member_name="x"
 elif oK=="long":
  member_name="a"*101
 elif oK=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 directory=oK=="directory";files=len(chunks)
 folders=files if jU else 1
 jN=12 if reserved_area else 24 if oT else 0
 extra_n=1 if reserved_area else 2 if oT else 0
 flags=0x0004 if reserved_area else 0x0003 if oT else 0
 coff_files=36+jN+8*folders;hS=16+len(member_name)+1
 data_start=coff_files+hS*files;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();oR=[];lw=[];eF=0
 gm=0;lE=0;decoded=[];ok=True;rr=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pd=(data_bits+7)//8;data_bytes=dict_bytes+pd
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
  lw.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"blocks":blocks,"byte_pad":byte_pad,"payload":payload}
   )
  eF+=data_bits;gm+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  oR.append((ei,m,"cab",data_mode,m,8*hS,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lE+=charge
   elements.append((len(elements)+1,ei,"literal",rr+t+1,1,(x,index[
    x]),charge,lE))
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
  rr+=m
 total_blocks=sum(r["blocks"]for r in lw)
 iO=sum(r["stored"]for r in lw)
 total_bytes=data_start+iO+8*total_blocks;folder_starts=[]
 cursor=data_start
 if jU:
  for row in lw:
   folder_starts.append(cursor);cursor+=8*row["blocks"]+row["stored"]
 else:
  folder_starts=[data_start]
 cq=[r["blocks"]for r in lw]if jU else[
  total_blocks]
 split={"cfheader_signature":32,"cfheader_reserved1":32,
  "cfheader_cb_cabinet":32,"cfheader_reserved2":32,"cfheader_coff_files":
  32,"cfheader_reserved3":32,"cfheader_version_minor":8,
  "cfheader_version_major":8,"cfheader_c_folders":16,"cfheader_c_files":
  16,"cfheader_flags":16,"cfheader_set_id":16,"cfheader_i_cabinet":16,
  "reserved_area":8*12 if reserved_area else 0,"prev_next_strings":8*24
  if oT else 0,"cffolder_coff_cab_start":32*folders,
  "cffolder_c_cf_data":16*folders,"cffolder_type_compress":16*folders,
  "cffile_cb_file":32*files,"cffile_uoff_folder_start":32*files,
  "cffile_i_folder":16*files,"cffile_date":16*files,"cffile_time":16*
  files,"cffile_attribs":16*files,"cffile_name":8*len(member_name)*files,
  "cffile_nul":8*files,"extra_entry":0,"cfdata_headers":64*total_blocks,
  "data_bits":0 if directory else eF,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":gm}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());iD=0 if directory else eF
 if container_mode=="data_only":
  total=iD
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
 header=total-iD
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lw[0]
 jS=min(block_size,first["stored"])
 archive_blocks=1+folders+files+total_blocks
 header_vals=(0,total_bytes,0,coff_files,0,3,1,folders,files,flags,set_id
  ,oh,folder_starts[0],total_blocks,gY,first["stored"],
  0,0,0x0021,0,0x20)
 header_hex=(tuple(b"MSCF"),tuple(pT(total_bytes)),tuple(pT(
  coff_files)),tuple(pT(folder_starts[0])),tuple(pS(
  total_blocks)),tuple(pS(gY)),tuple(pT(first[
  "stored"])),tuple(member_name.encode()),(0,))
 fields=(("cfheader",36),("cffolder",8),("cffile_fixed",16),("name",len(
  member_name)),("nul",1),("cfdata_header",8))
 return{"total":total,"header":header,"preamble":header,"payload":
  iD,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":block_size,"per_chunk":tuple(oR)
  ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*iO,"packed_bytes":iO,"metadata":{
  "bytes":total_bytes,"pack":folders,"unpack":total_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":eF,"rep_bits":
  gm,"exp_bits":split["reserved_area"]+split[
  "prev_next_strings"],"uncomp_bits":split["dictionary"],"files":files,
  "extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(pT(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  iO,"total_bytes":total//8,"trailer":8,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0,jS,jS,first["blocks"]),
  "trailer_hex":(tuple(pT(0)),tuple(pS(jS)),tuple(
  pS(jS))),"magic":eZ,"namesize":len(
  member_name),"mode":0x20,"header_name_padded":hS,
  "trailer_padded":8,"member_name":member_name,"end_magic":(gY
  ,flags,coff_files),"fields":fields,"decode_ok":ok,"covered":len(decoded
  ),"consumed":total if ok else 0,"trailing":0,"folders":folders,
  "folder_starts":tuple(folder_starts),"folder_blocks":tuple(
  cq),"data_start":data_start,"coff_files":coff_files,
  "total_blocks":total_blocks}
r9=(0x60,0xEA)
def pQ(value):
 return int(value).to_bytes(2,"little")
def pR(value):
 return int(value).to_bytes(4,"little")
def pP(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def p6(seq,method=0,n6=None,extended=False,eB=0
 ,file_comment=0,oK="primary",container_mode="primary",data_mode=
 "wlit",lN=None):
 seq=list(seq);n=len(seq);distinct=hr(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nD(v))if v else 0
 size=lN
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if oK=="short":
  member_name="x"
 elif oK=="long":
  member_name="a"*101
 elif oK=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 hD="identifiers.arj";directory=oK=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);mC={"volume":0x04,"chapter":0x08}.get(n6,0)
 file_flags=0x01 if n6=="garble"else 0
 extra_n=((1 if extended else 0)+(1 if eB else 0)+(1 if
  file_comment else 0))
 main_block=(34+len(hD)+1+eB+1+4+2+(16 if extended
  else 0))
 file_block=(34+len(member_name)+1+file_comment+1+4+2);elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();oR=[];lw=[];eF=0
 gm=0;lE=0;decoded=[];ok=True;rr=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pd=(data_bits+7)//8;data_bytes=dict_bytes+pd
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
  lw.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  eF+=data_bits;gm+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  oR.append((ei,m,"arj",data_mode,m,8*file_block,8*stored,byte_pad
   if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lE+=charge
   elements.append((len(elements)+1,ei,"literal",rr+t+1,1,(x,index[
    x]),charge,lE))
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
  rr+=m
 iO=sum(r["stored"]for r in lw)
 total_bytes=main_block+files*file_block+iO+4
 split={"main_header_id":16,"main_basic_size":16,"main_first_size":8,
  "main_archiver_version":8,"main_min_version":8,"main_host_os":8,
  "main_arj_flags":8,"main_security_version":8,"main_file_type":8,
  "main_reserved":8,"main_time_created":32,"main_time_modified":32,
  "main_archive_size":32,"main_security_offset":32,"main_filespec_pos":16
  ,"main_security_length":16,"main_encryption_version":8,
  "main_last_chapter":8,"main_name":8*len(hD),"main_name_nul":8
  ,"main_comment":8*eB,"main_comment_nul":8,"main_crc":32,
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
  directory else eF,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":gm,
  "end_marker_id":16,"end_marker_size":16}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());iD=0 if directory else eF
 if container_mode=="data_only":
  total=iD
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
 header=total-iD
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lw[0];archive_blocks=files+2
 mA=(pQ(0xEA60)+pQ(30)+bytes([30,11,1,2,mC,0,
  2,0])+pR(0)+pR(0)+pR(total_bytes)+pR(0)+
  pQ(0)+pQ(0)+bytes([0,0]))
 assert len(mA)==34
 main_crc=pP(mA+hD.encode()+b"\x00"+b"c"*
  eB+b"\x00")
 lU=(pQ(0xEA60)+pQ(30)+bytes([30,11,1,2,file_flags,
  method,1 if directory else 0,0])+pR(0)+pR(first["stored"])+
  pR(first["stored"])+pR(pP(first["payload"]))+pQ
  (0)+pQ(0x20)+pQ(0))
 assert len(lU)==34
 file_crc=pP(lU+member_name.encode()+b"\x00"+b"c"*
  file_comment+b"\x00")
 header_vals=(0xEA60,30,30,11,1,2,mC,0,2,0,0,0,total_bytes,0,0,0,
  0,0,main_crc,16 if extended else 0,0xEA60,30,30,11,1,2,file_flags,
  method,1 if directory else 0,0,0,first["stored"],first["stored"],
  pP(first["payload"]),0,0x20,0,file_crc,0)
 header_hex=(tuple(mA),tuple(hD.encode()),(0,),tuple(
  pR(main_crc)),tuple(lU),tuple(member_name.encode()),(0,),
  tuple(pR(file_crc)),tuple(pQ(0xEA60)+pQ(0)))
 fields=(("main_header",main_block),("file_header",file_block),(
  "end_marker",4))
 return{"total":total,"header":header,"preamble":header,"payload":
  iD,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":114,"per_chunk":tuple(oR),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*iO,"packed_bytes":iO,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":eF,"rep_bits":
  gm,"exp_bits":split["main_comment"]+split["file_comment"]+
  split["main_extended_data"],"uncomp_bits":split["dictionary"],"files":
  files,"extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(pR(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  iO,"total_bytes":total//8,"trailer":4,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0xEA60,0,method,mC,file_flags),"trailer_hex":(
  tuple(pQ(0xEA60)),tuple(pQ(0)),tuple(pR(main_crc))),
  "magic":r9,"namesize":len(member_name),"mode":0x20,
  "header_name_padded":file_block,"trailer_padded":4,"member_name":
  member_name,"end_magic":(method,mC,file_flags),"fields":fields,
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0,"main_block":main_block,"file_block":file_block,"main_crc"
  :main_crc,"file_crc":file_crc}
i0="-lh0-"
def pX(value):
 return int(value).to_bytes(2,"little")
def pY(value):
 return int(value).to_bytes(4,"little")
def k3(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def f9(mode):
 if mode=="extended16":
  return bytes(16)
 if mode=="directory":
  return b"\x02identifiers/\x00"
 if mode=="comment16":
  return b"\x3f"+b"c"*16+b"\x00"
 return b""
def qS(seq,method="-lh0-",level=1,gs=None,oK=
 "primary",container_mode="primary",data_mode="wlit",lN=None):
 seq=list(seq);n=len(seq);distinct=hr(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nD(v))if v else 0
 size=lN
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if oK=="short":
  member_name="x"
 elif oK=="long":
  member_name="a"*101
 elif oK=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 directory=oK=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extended_data=f9(gs)
 extra_n=1 if gs else 0
 if level==0:
  header_block=22+len(member_name)
 elif level==2:
  header_block=28+len(member_name)
 else:
  header_block=27+len(member_name)
 header_block+=len(extended_data)
 dh=(20+len(member_name)if level==0 else 25+len(
  member_name))
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oR=[]
 lw=[];eF=0;gm=0;lE=0;decoded=[];ok=True
 rr=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pd=(data_bits+7)//8;data_bytes=dict_bytes+pd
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
  lw.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  eF+=data_bits;gm+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  oR.append((ei,m,"lha",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lE+=charge
   elements.append((len(elements)+1,ei,"literal",rr+t+1,1,(x,index[
    x]),charge,lE))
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
  rr+=m
 iO=sum(r["stored"]for r in lw)
 total_bytes=files*header_block+iO+1;sL=0 if level==0 else 1
 split={"header_size":(16 if level==2 else 8)*files,"header_checksum":8*
  files,"method_id":40*files,"compressed_size":32*files,"original_size":
  32*files,"timestamp":32*files,"file_attribute":8*files,"level":8*files,
  "filename_length":8*files,"filename":8*len(member_name)*files,"crc16":
  16*sL*files,"os_id":8*sL*files,"extended_size":16*sL*
  files,"extended_data":8*len(extended_data)*files,"extra_entry":0,
  "data_bits":0 if directory else eF,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":gm,"end_marker":8}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());iD=0 if directory else eF
 if container_mode=="data_only":
  total=iD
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
 header=total-iD
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lw[0];archive_blocks=files+1
 crc16=k3(first["payload"])
 body=(method.encode()+pY(first["stored"])+pY(first["stored"]
  )+pY(0)+bytes([0x20,level,len(member_name)])+member_name.encode()
  )
 if level:
  body+=(pX(crc16)+b"U"+pX(len(extended_data)))
 assert len(body)==dh;checksum=sum(body)%256
 mY=(pX(dh)if level==2 else bytes([
  dh]))
 header_bytes=(mY+bytes([checksum])+body+extended_data)
 assert len(header_bytes)==header_block
 header_vals=(dh,checksum,method,first["stored"],first[
  "stored"],0,0x20,level,len(member_name),crc16 if level else 0,0x55 if
  level else 0,len(extended_data)if level else 0,total_bytes,files,
  header_block,1)
 header_hex=(tuple(mY),(checksum,),tuple(method.encode()),tuple(
  pY(first["stored"])),tuple(member_name.encode()),tuple(pX(
  crc16)),(0x55,)if level else(),tuple(pX(len(extended_data))),(0,)
  )
 fields=(("header",header_block),("end_marker",1))
 return{"total":total,"header":header,"preamble":header,"payload":
  iD,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":39,"per_chunk":tuple(oR),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*iO,"packed_bytes":iO,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":eF,"rep_bits":
  gm,"exp_bits":split["extended_data"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(method.encode()),"data_bytes":first["data_bytes"],
  "data_padded_bytes":iO,"total_bytes":total//8,"trailer":1,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,level,len(
  extended_data),files),"trailer_hex":((0,),tuple(method.encode()),tuple(
  pX(crc16))),"magic":tuple(method.encode()),"namesize":len(
  member_name),"mode":0x20,"header_name_padded":header_block,
  "trailer_padded":1,"member_name":member_name,"end_magic":(method,level,
  len(extended_data)),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "header_checksum":checksum,"crc16":crc16,"header_bytes":header_bytes}
iW=2
iV=0x1A
def pN(value):
 return int(value).to_bytes(2,"little")
def pO(value):
 return int(value).to_bytes(4,"little")
def kU(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def p5(seq,method=2,oK="primary",container_mode="primary",
 data_mode="wlit",lN=None):
 seq=list(seq);n=len(seq);distinct=hr(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nD(v))if v else 0
 size=lN
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if oK=="short":
  member_name="x"
 elif oK=="long13":
  member_name="a"*13
 elif oK=="truncated":
  member_name=("a"*101)[:13]
 elif oK=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 lT=member_name[:13];ta=13-len(lT)
 directory=oK=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=29;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();oR=[];lw=[];eF=0
 gm=0;lE=0;decoded=[];ok=True;rr=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pd=(data_bits+7)//8;data_bytes=dict_bytes+pd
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
  lw.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  eF+=data_bits;gm+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  oR.append((ei,m,"arc",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lE+=charge
   elements.append((len(elements)+1,ei,"literal",rr+t+1,1,(x,index[
    x]),charge,lE))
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
  rr+=m
 iO=sum(r["stored"]for r in lw)
 total_bytes=files*header_block+iO+2
 split={"marker":8*files,"method":8*files,"filename":8*len(lT)*
  files,"nul_padding":8*ta*files,"compressed_size":32*files,
  "dos_date":16*files,"dos_time":16*files,"crc16":16*files,
  "original_size":32*files,"extra_entry":0,"data_bits":0 if directory
  else eF,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":gm,
  "end_marker":16}
 total=sum(split.values());iD=0 if directory else eF
 if container_mode=="data_only":
  total=iD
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
 header=total-iD
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lw[0];archive_blocks=files+1
 crc16=kU(first["payload"]);field=lT.encode()+bytes(ta)
 assert len(field)==13
 header_bytes=(bytes([0x1A,method])+field+pO(first["stored"])+
  pN(0x0021)+pN(0)+pN(crc16)+pO(first["stored"]))
 assert len(header_bytes)==header_block;checksum=crc16
 header_vals=(0x1A,method,lT,first["stored"],0x0021,0,crc16,first
  ["stored"],total_bytes,files,header_block,2,len(lT),ta,13,
  method)
 header_hex=((0x1A,),(method,),tuple(field),tuple(pO(first["stored"
  ])),tuple(pN(0x0021)),tuple(pN(crc16)),tuple(pO(first
  ["stored"])),(0x1A,0),(13,))
 fields=(("header",header_block),("end_marker",2))
 return{"total":total,"header":header,"preamble":header,"payload":
  iD,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":31,"per_chunk":tuple(oR),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*iO,"packed_bytes":iO,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":eF,"rep_bits":
  gm,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":iO,"total_bytes":total//8,"trailer":2,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0x1A,0,method,ta,files),
  "trailer_hex":((0x1A,0),tuple(field),tuple(pN(crc16))),"magic":(
  0x1A,method),"namesize":len(lT),"mode":method,
  "header_name_padded":header_block,"trailer_padded":2,"member_name":
  member_name,"end_magic":(method,len(lT),ta),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc16":
  crc16,"header_bytes":header_bytes}
i2=0
pK=0xFDC4A7DC
def p2(value):
 return int(value).to_bytes(2,"little")
def p3(value):
 return int(value).to_bytes(4,"little")
def lc(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def ld(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def r7(seq,method=0,oK="primary",container_mode="primary",
 data_mode="wlit",lN=None,eB=0,gq=0,
 tM=0,deleted=0):
 seq=list(seq);n=len(seq);distinct=hr(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nD(v))if v else 0
 size=lN
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if oK=="short":
  member_name="x"
 elif oK=="long13":
  member_name="a"*13
 elif oK=="truncated":
  member_name=("a"*101)[:13]
 else:
  member_name="identifiers"
 lT=member_name[:13];ta=13-len(lT);directory=False;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks)
 extra_n=((1 if eB else 0)+(1 if gq else 0)+(1 if
  tM else 0))
 header_block=56;archive_block_bytes=34;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();oR=[];lw=[];eF=0
 gm=0;lE=0;decoded=[];ok=True;rr=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pd=(data_bits+7)//8;data_bytes=dict_bytes+pd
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
  lw.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  eF+=data_bits;gm+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  oR.append((ei,m,"zoo",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lE+=charge
   elements.append((len(elements)+1,ei,"literal",rr+t+1,1,(x,index[
    x]),charge,lE))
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
  rr+=m
 iO=sum(r["stored"]for r in lw)
 jN=eB+files*(gq+tM)
 total_bytes=archive_block_bytes+eB+files*header_block+jN\
  -eB+iO
 split={"archive_tag":32,"first_offset":32,"zero":32,"major_version":8,
  "minor_version":8,"archive_comment_offset":32,"archive_comment_length":
  16,"reserved":96,"archive_padding":16,"entry_tag":32*files,
  "next_offset":32*files,"entry_offset":32*files,"dos_date":16*files,
  "dos_time":16*files,"crc16":16*files,"original_size":32*files,
  "compressed_size":32*files,"entry_major":8*files,"entry_minor":8*files,
  "deleted":8*files,"structure":8*files,"entry_comment_offset":32*files,
  "entry_comment_length":16*files,"filename":8*len(lT)*files,
  "nul_padding":8*ta*files,"variable_dir_length":8*files,"timezone":
  8*files,"crc32":32*files,"entry_padding":8*files,"extra_entry":8*
  jN,"data_bits":0 if directory else eF,
  "dictionary":8*dict_bytes if data_mode=="dictionary"and not directory
  else 0,"byte_padding":gm}
 total=sum(split.values());iD=0 if directory else eF
 hC=tuple(k for k in split if k in("archive_tag","first_offset"
  ,"zero","major_version","minor_version","archive_comment_offset",
  "archive_comment_length","reserved","archive_padding"))
 lM=tuple(k for k in split if k not in hC and k not in(
  "extra_entry","data_bits","dictionary","byte_padding"))
 if container_mode=="data_only":
  total=iD
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in hC)
  for k in hC:
   split[k]=0
 elif container_mode=="no_entry_header":
  total-=sum(split[k]for k in lM)
  for k in lM:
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
 header=total-iD
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lw[0];archive_blocks=files+1
 crc16=lc(first["payload"]);field=lT.encode()+bytes(ta)
 assert len(field)==13;first_offset=archive_block_bytes+eB;offsets=[]
 pos=first_offset
 for r in lw:
  offsets.append(pos);pos+=header_block+tM+gq+r["stored"]
 assert pos==total_bytes,(pos,total_bytes);crc16=lc(first["payload"])
 crc32=ld(first["payload"])
 cl=archive_block_bytes if eB else 0
 dc=(offsets[0]+header_block+tM if gq else
  0)
 next_offset=offsets[1]if files>1 else 0
 gl=(p3(pK)+p3(first_offset)+p3(0)+
  bytes([2,10])+p3(cl)+p2(eB)+
  bytes(12)+bytes(2))
 assert len(gl)==34
 jJ=(p3(pK)+p3(next_offset)+p3(offsets[0
  ])+p2(0x0021)+p2(0)+p2(crc16)+p3(first["stored"
  ])+p3(first["stored"])+bytes([2,10,deleted,0])+p3(
  dc)+p2(gq)+field+bytes([tM,0])+
  p3(crc32)+bytes(1))
 assert len(jJ)==header_block;header_bytes=gl+jJ
 checksum=crc16
 header_vals=(pK,first_offset,0,2,10,cl,
  eB,12,pK,next_offset,offsets[0],0x0021,0,crc16,first
  ["stored"],first["stored"],2,10,deleted,0,dc,
  gq,lT,tM,0,crc32,total_bytes,files,
  archive_block_bytes,header_block,len(lT),ta,13,method)
 header_hex=(tuple(p3(pK)),tuple(p3(first_offset)),
  tuple(p3(0)),(2,),(10,),tuple(p3(cl)),
  tuple(p2(eB)),tuple(bytes(12)),tuple(bytes(2)),tuple
  (p3(pK)),tuple(p3(next_offset)),tuple(p3(
  offsets[0])),tuple(p2(0x0021)),tuple(p2(0)),tuple(p2(
  crc16)),tuple(p3(first["stored"])),tuple(p3(first["stored"]
  )),(2,),(10,),(deleted,),(0,),tuple(p3(dc)),tuple(
  p2(gq)),tuple(field),(tM,),(0,),tuple(p3(
  crc32)),tuple(bytes(1)))
 fields=(("archive_header",archive_block_bytes),("entry_header",
  header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  iD,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":90,"per_chunk":tuple(oR),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*iO,"packed_bytes":iO,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":eF,"rep_bits":
  gm,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":iO,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,deleted,ta,files)
  ,"trailer_hex":((0,),tuple(field),tuple(p2(crc16))),"magic":(
  pK,),"namesize":len(lT),"mode":method,
  "header_name_padded":header_block,"trailer_padded":0,"member_name":
  member_name,"end_magic":(method,len(lT),ta),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc32":
  crc32,"archive_block_bytes":archive_block_bytes,"first_offset":
  first_offset,"offsets":tuple(offsets),"crc16":crc16,"header_bytes":
  header_bytes}
kO=b"PACK"
def pZ(value):
 return int(value).to_bytes(4,"little")
def rp(seq,oK="primary",container_mode="primary",data_mode=
 "wlit",lN=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=hr(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nD(v))if v else 0
 size=lN
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if oK=="short":
  member_name="x"
 elif oK=="long56":
  member_name="a"*56
 elif oK=="truncated":
  member_name=("a"*101)[:56]
 else:
  member_name="identifiers"
 lT=member_name[:56];ta=56-len(lT);dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=64;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oR=[]
 lw=[];eF=0;gm=0;lE=0;decoded=[];ok=True
 rr=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pd=(data_bits+7)//8;data_bytes=dict_bytes+pd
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
  lw.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  eF+=data_bits;gm+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  oR.append((ei,m,"pak",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lE+=charge
   elements.append((len(elements)+1,ei,"literal",rr+t+1,1,(x,index[
    x]),charge,lE))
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
  rr+=m
 iO=sum(r["stored"]for r in lw);jN=0
 total_bytes=archive_block_bytes+iO+files*header_block
 split={"magic":32,"directory_offset":32,"directory_length":32,"filename"
  :8*len(lT)*files,"nul_padding":8*ta*files,"file_offset":32
  *files,"file_length":32*files,"extra_entry":0,"data_bits":
  eF,"dictionary":8*dict_bytes if data_mode=="dictionary"
  else 0,"byte_padding":gm}
 total=sum(split.values());iD=eF
 hC=("magic","directory_offset","directory_length")
 lM=("filename","nul_padding","file_offset","file_length")
 if container_mode=="data_only":
  total=iD
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in hC)
  for k in hC:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in lM)
  for k in lM:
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
 header=total-iD
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lw[0];archive_blocks=files+1
 field=lT.encode()+bytes(ta);assert len(field)==56
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in lw:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in lw:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 gl=(kO+pZ(dir_offset)+pZ(dir_length))
 assert len(gl)==12
 jJ=(field+pZ(offsets[0])+pZ(first["stored"]))
 assert len(jJ)==header_block;header_bytes=gl+jJ
 header_vals=("PACK",dir_offset,dir_length,lT,offsets[0],first[
  "stored"],total_bytes,files,archive_block_bytes,header_block,len(
  lT),ta,56,0,layout,data_mode)
 header_hex=(tuple(kO),tuple(pZ(dir_offset)),tuple(pZ
  (dir_length)),tuple(field),tuple(pZ(offsets[0])),tuple(pZ(
  first["stored"])))
 fields=(("archive_header",archive_block_bytes),("directory",header_block
  ))
 return{"total":total,"header":header,"preamble":header,"payload":
  iD,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":76,"per_chunk":tuple(oR),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*iO,"packed_bytes":iO,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":eF,"rep_bits":
  gm,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":iO,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,ta,files),
  "trailer_hex":((0,),tuple(field)),"magic":("PACK",),"namesize":len(
  lT),"mode":0,"header_name_padded":header_block,"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(lT),ta),
  "fields":fields,"decode_ok":ok,"covered":len(decoded),"consumed":total
  if ok else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"crc32":0,"archive_block_bytes":
  archive_block_bytes,"dir_offset":dir_offset,"dir_length":dir_length,
  "offsets":tuple(offsets),"header_bytes":header_bytes}
kQ=b"PWAD"
def p1(value):
 return int(value).to_bytes(4,"little")
def r0(seq,oK="primary",mz="primary",container_mode=
 "primary",data_mode="wlit",lN=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=hr(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nD(v))if v else 0
 size=lN
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if oK=="short":
  member_name="X"
 elif oK=="lower":
  member_name="identifi"
 elif oK=="truncated":
  member_name="identifiers".upper()[:8]
 else:
  member_name="IDENTIFI"
 lT=member_name[:8];ta=8-len(lT)
 magic=b"IWAD"if mz=="iwad"else kQ;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oR=[]
 lw=[];eF=0;gm=0;lE=0;decoded=[];ok=True
 rr=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pd=(data_bits+7)//8;data_bytes=dict_bytes+pd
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
  lw.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  eF+=data_bits;gm+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  oR.append((ei,m,"wad",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lE+=charge
   elements.append((len(elements)+1,ei,"literal",rr+t+1,1,(x,index[
    x]),charge,lE))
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
  rr+=m
 iO=sum(r["stored"]for r in lw);jN=0
 total_bytes=archive_block_bytes+iO+files*header_block
 split={"magic":32,"numlumps":32,"infotableofs":32,"filepos":32*files,
  "size":32*files,"name_field":8*len(lT)*files,"nul_padding":8*
  ta*files,"extra_entry":0,"data_bits":eF,"dictionary":
  8*dict_bytes if data_mode=="dictionary"else 0,"byte_padding":
  gm}
 total=sum(split.values());iD=eF
 hC=("magic","numlumps","infotableofs")
 lM=("filepos","size","name_field","nul_padding")
 if container_mode=="data_only":
  total=iD
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in hC)
  for k in hC:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in lM)
  for k in lM:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_filepos_size":
  drop=("filepos","size");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-iD
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lw[0];archive_blocks=files+1
 field=lT.encode()+bytes(ta);assert len(field)==8
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in lw:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in lw:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 gl=(magic+p1(files)+p1(dir_offset))
 assert len(gl)==12
 jJ=(p1(offsets[0])+p1(first["stored"])+field)
 assert len(jJ)==header_block;header_bytes=gl+jJ
 header_vals=(magic.decode(),files,dir_offset,lT,offsets[0],first
  ["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  lT),ta,8,0,layout,data_mode)
 header_hex=(tuple(magic),tuple(p1(files)),tuple(p1(
  dir_offset)),tuple(p1(offsets[0])),tuple(p1(first["stored"]
  )),tuple(field))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  iD,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":28,"per_chunk":tuple(oR),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*iO,"packed_bytes":iO,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":eF,"rep_bits":
  gm,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":iO,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,ta,files),
  "trailer_hex":((0,),tuple(field)),"magic":(magic.decode(),),"namesize":
  len(lT),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  lT),ta),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
e1=b"KenSilverman"
def pU(value):
 return int(value).to_bytes(4,"little")
def qF(seq,oK="primary",rN="primary",container_mode=
 "primary",data_mode="wlit",lN=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=hr(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nD(v))if v else 0
 size=lN
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if oK=="short":
  member_name="X.DAT"
 elif oK=="lower":
  member_name="identifi.dat"
 elif oK=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFI.DAT"
 lT=member_name[:12];ta=12-len(lT)
 signature=b"kensilverman"if rN=="lower_sig"else e1;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=16;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oR=[]
 lw=[];eF=0;gm=0;lE=0;decoded=[];ok=True
 rr=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pd=(data_bits+7)//8;data_bytes=dict_bytes+pd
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
  lw.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  eF+=data_bits;gm+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  oR.append((ei,m,"grp",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lE+=charge
   elements.append((len(elements)+1,ei,"literal",rr+t+1,1,(x,index[
    x]),charge,lE))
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
  rr+=m
 iO=sum(r["stored"]for r in lw);jN=0
 total_bytes=archive_block_bytes+iO+files*header_block
 split={"signature":96,"numfiles":32,"name_field":8*len(lT)*files
  ,"nul_padding":8*ta*files,"size":32*files,"extra_entry":0,
  "data_bits":eF,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":gm}
 total=sum(split.values());iD=eF
 hC=("signature","numfiles");lM=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=iD
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in hC)
  for k in hC:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in lM)
  for k in lM:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-iD
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lw[0];archive_blocks=files+1
 field=lT.encode()+bytes(ta);assert len(field)==12
 if layout=="dir_after":
  offsets=[];pos=16
  for r in lw:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=16;offsets=[];pos=16+files*header_block
  for r in lw:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 gl=(signature+pU(files));assert len(gl)==16
 jJ=(field+pU(first["stored"]));assert len(jJ)==header_block
 header_bytes=gl+jJ
 header_vals=(signature.decode(),files,dir_offset,lT,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  lT),ta,12,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(pU(files)),tuple(pU(
  dir_offset)),tuple(field),tuple(pU(first["stored"])),tuple(
  pU(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  iD,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":32,"per_chunk":tuple(oR),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*iO,"packed_bytes":iO,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":eF,"rep_bits":
  gm,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":iO,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,ta,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(lT),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  lT),ta),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
e3=b"DHF"
def pV(value):
 return int(value).to_bytes(4,"little")
def qI(seq,oK="primary",rN="primary",container_mode=
 "primary",data_mode="wlit",lN=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=hr(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nD(v))if v else 0
 size=lN
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if oK=="short":
  member_name="X.DAT"
 elif oK=="lower":
  member_name="identifiers.d"
 elif oK=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFIERS.D"
 lT=member_name[:13];ta=13-len(lT)
 signature=b"dhf"if rN=="lower_sig"else e3;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=17;archive_block_bytes=7;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oR=[]
 lw=[];eF=0;gm=0;lE=0;decoded=[];ok=True
 rr=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;pd=(data_bits+7)//8;data_bytes=dict_bytes+pd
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
  lw.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  eF+=data_bits;gm+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  oR.append((ei,m,"hog",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;lE+=charge
   elements.append((len(elements)+1,ei,"literal",rr+t+1,1,(x,index[
    x]),charge,lE))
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
  rr+=m
 iO=sum(r["stored"]for r in lw);jN=0
 total_bytes=archive_block_bytes+iO+files*header_block
 split={"signature":24,"numfiles":32,"name_field":8*len(lT)*files
  ,"nul_padding":8*ta*files,"size":32*files,"extra_entry":0,
  "data_bits":eF,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":gm}
 total=sum(split.values());iD=eF
 hC=("signature","numfiles");lM=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=iD
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in hC)
  for k in hC:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in lM)
  for k in lM:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-iD
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=lw[0];archive_blocks=files+1
 field=lT.encode()+bytes(ta);assert len(field)==13
 if layout=="dir_after":
  offsets=[];pos=7
  for r in lw:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=7;offsets=[];pos=7+files*header_block
  for r in lw:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 gl=(signature+pV(files));assert len(gl)==7
 jJ=(field+pV(first["stored"]));assert len(jJ)==header_block
 header_bytes=gl+jJ
 header_vals=(signature.decode(),files,dir_offset,lT,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  lT),ta,13,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(pV(files)),tuple(pV(
  dir_offset)),tuple(field),tuple(pV(first["stored"])),tuple(
  pV(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  iD,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":24,"per_chunk":tuple(oR),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*iO,"packed_bytes":iO,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":eF,"rep_bits":
  gm,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":iO,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,ta,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(lT),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  lT),ta),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
iZ=b"(This file must be converted with BinHex 4.0)"
f0=("!\"#$%&'()*+,-012345689@ABCDEFGHIJKLMN"
 "PQRSTUVXYZ[`abcdefhijklmpqr")
assert len(f0)==64
assert len(iZ)==45
def kZ(data):
 crc=0
 for byte in data:
  crc^=byte<<8
  for _ in range(8):
   crc=((crc<<1)^0x1021)&0xFFFF if crc&0x8000 else(crc<<1)&0xFFFF
 return crc
def el(data):
 out=bytearray();escaped=0
 for byte in data:
  out.append(byte)
  if byte==0x90:
   out.append(0);escaped+=1
 return bytes(out),escaped
def hg(data):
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
def k0(data,rI):
 out=bytearray();i=0
 while i<len(data):
  byte=data[i]
  if byte==0x90:
   if i+1>=len(data):
    return None
   nxt=data[i+1]
   if nxt==0:
    out.append(0x90);i+=2
   elif rI and out:
    out.extend([out[-1]]*nxt);i+=2
   else:
    return None
  else:
   out.append(byte);i+=1
 return bytes(out)
def qJ(seq,ji="primary",line_mode="lf",wrap=64,oK=
 "primary",pl="primary",gQ="empty",rH="escape",
 container_mode="primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hr(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nD(v))if v else 0
 if oK=="short":
  member_name="X.DAT"
 elif oK=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 pk="BINA"if pl=="bina_muse"else"TEXT"
 sq="MUSE"if pl=="bina_muse"else"????";dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pd=(data_bits+7)//8;data_bytes=dict_bytes+pd
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pd*8-data_bits)).to_bytes(pd,"big")if pd else b""
  else:
   sym=bytes(pd)
  payload=dictionary+sym;byte_pad=pd*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 rB=payload if gQ=="copy"else b"";name_bytes=member_name.encode()
 ma=(bytes([len(name_bytes)])+name_bytes+bytes([0])+pk.
  encode()+sq.encode()+(0).to_bytes(2,"big")+data_bytes.to_bytes(4,
  "big")+len(rB).to_bytes(4,"big"))
 l6=kZ(ma);qn=kZ(payload)
 iH=kZ(rB);header=ma+l6.to_bytes(2,"big")
 assert len(header)==22+len(name_bytes)
 if container_mode=="no_header":
  binary=(payload+qn.to_bytes(2,"big")+rB+iH.
   to_bytes(2,"big"))
 elif container_mode=="no_crcs":
  binary=ma+payload+rB
 else:
  binary=(header+payload+qn.to_bytes(2,"big")+rB+iH
   .to_bytes(2,"big"))
 hN=len(binary)
 if rH=="run":
  rle,escaped=hg(binary)
 else:
  rle,escaped=el(binary)
 o2=len(rle);encoded_chars=(8*o2+5)//6
 ro=encoded_chars*6-8*o2
 acc=int.from_bytes(rle,"big")<<ro if o2 else 0;chars=[]
 for pos in range(encoded_chars):
  shift=6*(encoded_chars-1-pos);chars.append(f0[(acc>>shift)&63])
 sC="".join(chars).encode();assert len(sC)==encoded_chars
 width=wrap if wrap else max(1,encoded_chars)
 lines=[sC[i:i+width]for i in range(0,encoded_chars,width)]or[b""]
 mj=len(lines)if encoded_chars else 0
 if not encoded_chars:
  lines=[]
 eol=b"\r\n"if line_mode=="crlf"else b"\n";banner=iZ
 if ji in("no_banner","banner_excluded"):
  jj=b"";jh=0;fz=0
 elif ji=="banner_no_lf":
  jj=banner;jh=8*len(banner);fz=0
 else:
  jj=banner+eol;jh=8*len(banner);fz=8*len(eol)
 if ji=="colons_lfs_excluded":
  text=banner+sC
  split={"banner":jh,"banner_lf":0,"opening_colon":0,
   "encoded_chars":8*encoded_chars,"line_lfs":0,"closing_colon":0,
   "final_lf":0}
 else:
  body=eol.join(lines)
  if lines:
   body+=eol
  text=(jj+b":"+body+b":"+eol)
  split={"banner":jh,"banner_lf":fz,"opening_colon":
   8,"encoded_chars":8*encoded_chars,"line_lfs":8*len(eol)*mj,
   "closing_colon":8,"final_lf":8*len(eol)}
 total=sum(split.values());assert total==8*len(text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split};split["encoded_chars"]=0
 iD=data_bits;j1=total-iD;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if ji not in("no_banner","banner_excluded",
   "colons_lfs_excluded"):
   if ji=="banner_no_lf":
    assert raw.startswith(banner);raw=raw[len(banner):]
   else:
    assert raw.startswith(banner+eol);raw=raw[len(banner)+len(eol):]
  elif ji=="colons_lfs_excluded":
   assert raw.startswith(banner);raw=raw[len(banner):]
  if ji!="colons_lfs_excluded":
   assert raw.startswith(b":");assert raw.endswith(b":"+eol);raw=raw[1:-1-len(eol)]
   raw=raw.replace(eol,b"")
  if raw!=sC:
   ok=False
  rev={c:i for i,c in enumerate(f0)};value=0
  for byte in raw:
   value=(value<<6)|rev[chr(byte)]
  if ro and value&((1<<ro)-1):
   ok=False
  rG=(value>>ro).to_bytes(o2,"big")if o2 else b""
  if rG!=rle:
   ok=False
  ju=k0(rG,rH=="run")
  if ju!=binary:
   ok=False
  if container_mode=="no_header":
   fork=ju[:data_bytes]if ju else b""
   rest=ju[data_bytes:]if ju else b""
   if len(rest)!=4+len(rB):
    ok=False
   elif int.from_bytes(rest[:2],"big")!=qn:
    ok=False
   elif rest[2:2+len(rB)]!=rB:
    ok=False
   elif int.from_bytes(rest[2+len(rB):],"big")!=iH:
    ok=False
  elif container_mode=="no_crcs":
   fork=ju[len(ma):len(ma)+data_bytes]if ju else b""
   if ju[:len(ma)]!=ma:
    ok=False
  else:
   if ju[:len(header)]!=header:
    ok=False
   fork=ju[len(header):len(header)+data_bytes]if ju else b""
   tail=ju[len(header)+data_bytes:]if ju else b""
   if len(tail)!=4+len(rB):
    ok=False
   elif int.from_bytes(tail[:2],"big")!=qn:
    ok=False
   elif tail[2:2+len(rB)]!=rB:
    ok=False
   elif int.from_bytes(tail[2+len(rB):],"big")!=iH:
    ok=False
   if kZ(ma)!=l6:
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
    packed=int.from_bytes(sym,"big");fS=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fS-wlit*(t+1)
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
 elements=[];element_bases=[];lE=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lE+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lE))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+j1/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+j1\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oR=((0,n,"hqx",data_mode,n,8*len(header),8*data_bytes,byte_pad,
  data_bytes),)
 header_vals=(iZ.decode(),member_name,0,pk,sq,0,
  data_bytes,len(rB),l6,qn,iH,hN,
  o2,escaped,encoded_chars,mj,ro,len(text),wrap,
  data_mode,len(header),byte_pad)
 header_hex=(tuple(name_bytes),tuple(pk.encode()),tuple(sq.
  encode()),tuple(l6.to_bytes(2,"big")),tuple(qn.to_bytes(2
  ,"big")),tuple(iH.to_bytes(2,"big")))
 fields=(("banner",45),("header",len(header)),("data_fork",data_bytes),(
  "resource_fork",len(rB)),("encoded_chars",encoded_chars),("lines"
  ,mj))
 return{"total":total,"header":j1,"preamble":j1,
  "payload":iD,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":0,"window":wrap,"per_chunk":oR,
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*o2,"packed_bytes":o2,"metadata":{"bytes":
  len(text),"pack":1,"unpack":2,"files":1,"name_bytes":len(member_name)},
  "lit_bits":data_bits,"rep_bits":byte_pad,"exp_bits":8*escaped,
  "uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,"archive_blocks":2,
  "fixed":j1,"covering_counts":Counter(seq),"covered_counts":
  Counter(),"distinct":distinct,"check":hN,"check_hex":tuple(
  name_bytes),"data_bytes":data_bytes,"data_padded_bytes":data_bytes,
  "total_bytes":total//8 if container_mode!="data_only"else data_bytes,
  "trailer":0,"subtotal_bytes":hN,"archive_pad_bytes":ro,
  "archive_block":2,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(l6,qn,
  iH,escaped),"trailer_hex":(tuple(l6.to_bytes(2,"big")
  ),tuple(name_bytes)),"magic":(iZ.decode(),),"namesize":len(
  member_name),"mode":0,"header_name_padded":len(header),"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(member_name),0),
  "fields":fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,
  "consumed":total if ok else 0,"trailing":0,"header_block":len(header),
  "main_block":len(header),"file_block":len(header),"crc32":0,
  "archive_block_bytes":41,"dir_offset":len(header),"dir_length":
  mj,"offsets":(len(header),),"header_bytes":header,"hqx_text":
  text,"hqx_binary":binary,"hqx_rle":rle,"hqx_encoded":sC}
def c6(data,px):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];spaces=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    spaces+=1;out.append(96 if px=="backtick"else 32)
   else:
    out.append(32+group)
 return bytes(out),pad,spaces
def c5(chars,px):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if byte==32 or byte==96:
    group=0;want=96 if px=="backtick"else 32
    if byte!=want:
     return None
   else:
    group=byte-32
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def rZ(seq,oS="644",oK="primary",line_mode="lf",
 px="space",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=hr(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nD(v))if v else 0
 if oK=="short":
  member_name="X.DAT"
 elif oK=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=oS;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pd=(data_bits+7)//8;data_bytes=dict_bytes+pd
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pd*8-data_bits)).to_bytes(pd,"big")if pd else b""
  else:
   sym=bytes(pd)
  payload=dictionary+sym;byte_pad=pd*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
 j3=f"begin {perm} {member_name}";j2=j3.encode()+eol
 pw=b"`"if px=="backtick"else b" ";zero_line=pw+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 mJ=len(chunks);gp=[];n8=0;space_count=0;lG=[]
 for chunk in chunks:
  enc,pad,spaces=c6(chunk,px);n8+=pad
  space_count+=spaces;gp.append(enc)
  if container_mode=="length_excluded":
   lG.append(enc)
  else:
   lG.append(bytes([32+len(chunk)])+enc)
 sC=b"".join(gp);encoded_chars=len(sC)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 rc=container_mode in("no_header_end","header_end_excluded")
 l0=b""if rc else j2;l3=b""if rc else end_line
 body=b"".join(line+eol for line in lG)
 text=l0+body+zero_line+l3
 split={"header":0 if rc else 8*len(j3),"header_lf":0 if
  rc else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*mJ,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*mJ,"zero_line":8*len(zero_line),
  "end_line":0 if rc else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iD=data_bits;j1=total-iD;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rc:
   if not raw.startswith(j2):
    ok=False
   raw=raw[len(j2):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  iC=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=pw:
    length=raw[0]-32;sB=4*((length+2)//3)
    lu=c5(raw[1:1+sB],px)
    if lu is None or length<1:
     ok=False
     break
    parts.append(lu[:length]);raw=raw[1+sB:]
   if raw!=pw:
    ok=False
   iC=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=pw:
    ok=False;eE=lines
   else:
    eE=lines[:-1]
   if len(eE)!=mJ:
    ok=False
   parts=[]
   for line in eE:
    if container_mode=="length_excluded":
     lu=c5(line,px)
     if lu is None:
      ok=False;lu=b""
     parts.append(lu)
    else:
     if not line:
      ok=False
      continue
     length=line[0]-32
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     lu=c5(line[1:],px)
     if lu is None:
      ok=False;lu=b""
     parts.append(lu[:length])
   iC=b"".join(parts)
   if container_mode=="length_excluded":
    iC=iC[:data_bytes]
  if iC!=payload:
   ok=False
  fork=iC
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fS=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fS-wlit*(t+1)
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
 elements=[];element_bases=[];lE=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lE+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lE))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+j1/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+j1\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oR=((0,n,"uue",data_mode,n,8*len(j2),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(j3,member_name,int(perm),px,chunk_size,
  data_bytes,mJ,len(j2),encoded_chars,n8,byte_pad
  ,len(text),mJ,mJ,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(j2),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(j3.encode()),tuple(pw),tuple(b"end"))
 fields=(("header",len(j2)),("data_bytes",data_bytes),("chunks",
  mJ),("encoded_chars",encoded_chars),("length_chars",mJ)
  ,("text_bytes",len(text)))
 return{"total":total,"header":j1,"preamble":j1,
  "payload":iD,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":oR,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*n8,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":j1,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+n8,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+n8,"archive_pad_bytes":n8,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(mJ,encoded_chars,n8,
  space_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode()
  )),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(j2),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(j2),"main_block":len
  (j2),"file_block":len(j2),"crc32":0,
  "archive_block_bytes":len(j2)+len(zero_line)+len(end_line),
  "dir_offset":len(j2),"dir_length":mJ,"offsets":(len(
  j2),),"header_bytes":j2,"uue_text":text,"uue_data":
  payload,"uue_encoded":sC}
g3=(b"+-0123456789ABCDEFGHIJKLMNOPQR"
 b"STUVWXYZabcdefghijklmnopqrstuv"b"wxyz")
def c8(data,alphabet_mode):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];kI=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    kI+=1
   if alphabet_mode=="uue":
    out.append(32+group)
   else:
    out.append(g3[group])
 return bytes(out),pad,kI
def c7(chars,alphabet_mode):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if alphabet_mode=="uue":
    group=byte-32
   elif byte in g3:
    group=g3.index(byte)
   else:
    return None
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def r3(seq,oS="644",oK="primary",line_mode="lf",
 alphabet_mode="xxe",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=hr(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nD(v))if v else 0
 if oK=="short":
  member_name="X.DAT"
 elif oK=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=oS;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pd=(data_bits+7)//8;data_bytes=dict_bytes+pd
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pd*8-data_bits)).to_bytes(pd,"big")if pd else b""
  else:
   sym=bytes(pd)
  payload=dictionary+sym;byte_pad=pd*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
 j3=f"begin {perm} {member_name}";j2=j3.encode()+eol
 pw=b" "if alphabet_mode=="uue"else b"+";zero_line=pw+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 mJ=len(chunks);gp=[];n8=0;zero_count=0;lG=[]
 for chunk in chunks:
  enc,pad,zeros=c8(chunk,alphabet_mode);n8+=pad
  zero_count+=zeros;gp.append(enc)
  if container_mode=="length_excluded":
   lG.append(enc)
  else:
   if alphabet_mode=="uue":
    j7=bytes([32+len(chunk)])
   else:
    j7=g3[len(chunk):len(chunk)+1]
   lG.append(j7+enc)
 sC=b"".join(gp);encoded_chars=len(sC)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 rc=container_mode in("no_header_end","header_end_excluded")
 l0=b""if rc else j2;l3=b""if rc else end_line
 body=b"".join(line+eol for line in lG)
 text=l0+body+zero_line+l3
 split={"header":0 if rc else 8*len(j3),"header_lf":0 if
  rc else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*mJ,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*mJ,"zero_line":8*len(zero_line),
  "end_line":0 if rc else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iD=data_bits;j1=total-iD;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rc:
   if not raw.startswith(j2):
    ok=False
   raw=raw[len(j2):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  iC=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=pw:
    if alphabet_mode=="uue":
     length=raw[0]-32
    elif raw[0]in g3:
     length=g3.index(raw[0])
    else:
     length= -1
    sB=4*((length+2)//3)
    lu=c7(raw[1:1+sB],alphabet_mode)
    if lu is None or length<1:
     ok=False
     break
    parts.append(lu[:length]);raw=raw[1+sB:]
   if raw!=pw:
    ok=False
   iC=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=pw:
    ok=False;eE=lines
   else:
    eE=lines[:-1]
   if len(eE)!=mJ:
    ok=False
   parts=[]
   for line in eE:
    if container_mode=="length_excluded":
     lu=c7(line,alphabet_mode)
     if lu is None:
      ok=False;lu=b""
     parts.append(lu)
    else:
     if not line:
      ok=False
      continue
     if alphabet_mode=="uue":
      length=line[0]-32
     elif line[0]in g3:
      length=g3.index(line[0])
     else:
      length= -1
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     lu=c7(line[1:],alphabet_mode)
     if lu is None:
      ok=False;lu=b""
     parts.append(lu[:length])
   iC=b"".join(parts)
   if container_mode=="length_excluded":
    iC=iC[:data_bytes]
  if iC!=payload:
   ok=False
  fork=iC
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fS=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fS-wlit*(t+1)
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
 elements=[];element_bases=[];lE=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lE+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lE))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+j1/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+j1\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oR=((0,n,"xxe",data_mode,n,8*len(j2),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(j3,member_name,int(perm),alphabet_mode,chunk_size,
  data_bytes,mJ,len(j2),encoded_chars,n8,byte_pad
  ,len(text),mJ,mJ,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(j2),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(j3.encode()),tuple(pw),tuple(b"end"))
 fields=(("header",len(j2)),("data_bytes",data_bytes),("chunks",
  mJ),("encoded_chars",encoded_chars),("length_chars",mJ)
  ,("text_bytes",len(text)))
 return{"total":total,"header":j1,"preamble":j1,
  "payload":iD,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":oR,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*n8,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":j1,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+n8,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+n8,"archive_pad_bytes":n8,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(mJ,encoded_chars,n8,
  zero_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode())
  ),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(j2),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(j2),"main_block":len
  (j2),"file_block":len(j2),"crc32":0,
  "archive_block_bytes":len(j2)+len(zero_line)+len(end_line),
  "dir_offset":len(j2),"dir_length":mJ,"offsets":(len(
  j2),),"header_bytes":j2,"xxe_text":text,"xxe_data":
  payload,"xxe_encoded":sC,"xxe_alphabet":g3}
def hB(payload,line_size,jL,container_mode):
 qj={0,10,13,61}
 if jL=="tab":
  qj=qj|{9}
 emitted=bytearray();pn=0;sG=0;line_start_escapes=0
 for byte in payload:
  c=(byte+42)%256;p7=len(emitted)%line_size==0
  mk=(p7 and c in(32,46)and jL!="no_line_start")
  if container_mode=="escapes_excluded":
   emitted.append(c);pn+=1
  elif c in qj or mk:
   emitted.append(61);emitted.append((c+64)%256);sG+=1
   if mk and c not in qj:
    line_start_escapes+=1
  else:
   emitted.append(c);pn+=1
 return(bytes(emitted),pn,sG,line_start_escapes)
def b5(emitted,container_mode):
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
def pu(seq,line_size=128,oK="primary",line_mode="crlf",
 jL="primary",header_mode="primary",container_mode="primary",
 data_mode="wlit"):
 import binascii;seq=list(seq);n=len(seq);distinct=hr(set(seq))
 v=len(distinct);index={x:i for i,x in enumerate(distinct)}
 wlit=max(1,nD(v))if v else 0
 if oK=="short":
  member_name="X.DAT"
 elif oK=="lower":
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
  pd=(data_bits+7)//8;data_bytes=dict_bytes+pd
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pd*8-data_bits)).to_bytes(pd,"big")if pd else b""
  else:
   sym=bytes(pd)
  payload=dictionary+sym;byte_pad=pd*8-data_bits
 else:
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
  j3=(f"=ybegin part=1 total=1 "f"line={line_size} size={
   data_bytes} "f"name={member_name}")
 else:
  j3=(f"=ybegin line={line_size} "f"size={data_bytes} "f"name={
   member_name}")
 jW=(f"=yend size={data_bytes} "f"crc32={crc32:08x}")
 if header_mode=="pcrc32":
  jW+=f" pcrc32={crc32:08x}"
 j2=j3.encode()+eol;jV=jW.encode()+eol
 emitted,pn,sG,line_start_escapes=hB(payload,
  line_size,jL,container_mode)
 lines=[emitted[i:i+line_size]for i in range(0,len(emitted),line_size)]
 oM=len(lines)
 rc=container_mode in("no_header_footer","header_footer_excluded")
 l0=b""if rc else j2
 l3=b""if rc else jV;body=b"".join(line+eol for line in lines)
 text=l0+body+l3
 split={"header":0 if rc else 8*len(j3),"header_crlf":0 if
  rc else 8*len(eol),"unescaped_bytes":8*pn,
  "escape_introducers":8*(sG-line_start_escapes),"escaped_bytes":8*(
  sG-line_start_escapes),"line_start_escapes":16*line_start_escapes,
  "encoded_line_crlfs":8*len(eol)*oM,"footer":0 if rc else 8
  *len(jW),"footer_crlf":0 if rc else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iD=data_bits;j1=total-iD;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rc:
   if not raw.startswith(j2):
    ok=False
   if f"size={data_bytes}"not in j3:
    ok=False
   raw=raw[len(j2):]
   if not raw.endswith(jV):
    ok=False
   if f"crc32={crc32:08x}"not in jW:
    ok=False
   raw=raw[:len(raw)-len(jV)]if jV else raw
  if container_mode=="escapes_excluded":
   parts=[];pos=0;oZ=len(emitted)
   while oZ>0:
    take=min(line_size,oZ);parts.append(raw[pos:pos+take]);pos+=take
    if raw[pos:pos+len(eol)]!=eol:
     ok=False
    pos+=len(eol);oZ-=take
   if pos!=len(raw):
    ok=False
   h8=b"".join(parts)
  elif not eol:
   h8=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=oM:
    ok=False
   h8=b"".join(rows)
  if h8!=emitted:
   ok=False
  iC=b5(h8,container_mode)
  if iC is None:
   ok=False;iC=b""
  if iC!=payload:
   ok=False
  if binascii.crc32(iC)&0xFFFFFFFF!=crc32:
   ok=False
  fork=iC
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fS=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fS-wlit*(t+1)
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
 elements=[];element_bases=[];lE=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lE+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lE))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+j1/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+j1\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oR=((0,n,"yenc",data_mode,n,8*len(j2),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(j3,member_name,line_size,jL,line_size,
  data_bytes,oM,len(j2),len(emitted),sG,byte_pad,len
  (text),pn,oM,len(emitted),len(jV),len(
  jV),len(text),line_size,data_mode,len(j2),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"=ybegin"),tuple(str(
  line_size).encode()),tuple(j3.encode()),tuple(jW.
  encode()),tuple(b"=yend"))
 fields=(("header",len(j2)),("data_bytes",data_bytes),("lines",
  oM),("emitted_bytes",len(emitted)),("escape_count",sG),(
  "text_bytes",len(text)))
 return{"total":total,"header":j1,"preamble":j1,
  "payload":iD,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oR,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*sG,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,
  "archive_blocks":2,"fixed":j1,"covering_counts":Counter(seq),
  "covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+sG,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+sG,"archive_pad_bytes":sG,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oM,len(emitted),sG,
  line_start_escapes),"trailer_hex":(tuple(jV),tuple(member_name
  .encode())),"magic":("=ybegin",),"namesize":len(member_name),"mode":
  line_size,"header_name_padded":len(j2),"trailer_padded":0,
  "member_name":member_name,"end_magic":(0,len(member_name),0),"fields":
  fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":
  total if ok else 0,"trailing":0,"header_block":len(j2),
  "main_block":len(j2),"file_block":len(j2),"crc32":
  crc32,"archive_block_bytes":len(j2)+len(jV),
  "dir_offset":len(j2),"dir_length":oM,"offsets":(len(
  j2),),"header_bytes":j2,"yenc_text":text,"yenc_data":
  payload,"yenc_emitted":emitted,"yenc_crc32":crc32}
pH=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789+/")
pI=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789-_")
def fd(payload,alphabet_mode,iB,container_mode):
 alphabet=pI if alphabet_mode=="urlsafe"else pH;chars=[]
 for i in range(0,len(payload),3):
  group=payload[i:i+3];value=int.from_bytes(group.ljust(3,b"\x00"),"big")
  take=len(group)+1
  for shift in(18,12,6,0)[:take]:
   chars.append(alphabet[(value>>shift)&63])
 lF=len(chars);mO=(-lF)%4
 if iB=="none"or container_mode=="padding_excluded":
  oO=0
 else:
  oO=mO
 sC=("".join(chars)+"="*oO).encode()
 return sC,lF,oO
def bJ(sC,alphabet_mode):
 alphabet=pI if alphabet_mode=="urlsafe"else pH
 try:
  text=sC.decode("ascii")
 except Exception:
  return None
 rP=text.rstrip("=");oO=len(text)-len(rP)
 if oO>2 or"="in rP:
  return None
 if oO and len(text)%4:
  return None
 if len(rP)%4==1:
  return None
 if any(c not in alphabet for c in rP):
  return None
 padded=rP+"="*((-len(rP))%4);out=bytearray()
 for i in range(0,len(padded),4):
  group=padded[i:i+4];value=0
  for c in group:
   value=(value<<6)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(3,"big");take=3-group.count("=");out+=raw[:take]
 return bytes(out)
def jp(seq,line_size=64,alphabet_mode="primary",iB=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hr(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nD(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pd=(data_bits+7)//8;data_bytes=dict_bytes+pd
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pd*8-data_bits)).to_bytes(pd,"big")if pd else b""
  else:
   sym=bytes(pd)
  payload=dictionary+sym;byte_pad=pd*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  j3=(f"-----begin {member_name}-----")
  jW=(f"-----end {member_name}-----")
 else:
  j3=(f"-----BEGIN {member_name}-----")
  jW=(f"-----END {member_name}-----")
 j2=j3.encode()+eol;jV=jW.encode()+eol
 sC,lF,oO=fd(payload,alphabet_mode,
  iB,container_mode)
 if line_size:
  lines=[sC[i:i+line_size]for i in range(0,len(sC),line_size)]
 else:
  lines=[sC]if sC else[]
 oM=len(lines)
 rc=container_mode in("no_header_footer","header_footer_excluded")
 l0=b""if rc else j2
 l3=b""if rc else jV;body=b"".join(line+eol for line in lines)
 text=l0+body+l3
 split={"header":0 if rc else 8*len(j3),"header_crlf":0 if
  rc else 8*len(eol),"encoded_data_chars":8*lF,
  "padding_chars":8*oO,"encoded_line_crlfs":8*len(eol)*oM,
  "footer":0 if rc else 8*len(jW),"footer_crlf":0 if
  rc else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iD=data_bits;j1=total-iD;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rc:
   if not raw.startswith(j2):
    ok=False
   raw=raw[len(j2):]
   if not raw.endswith(jV):
    ok=False
   raw=raw[:len(raw)-len(jV)]if jV else raw
  if not eol:
   h9=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=oM:
    ok=False
   h9=b"".join(rows)
  if h9!=sC:
   ok=False
  iC=bJ(h9,alphabet_mode)
  if iC is None:
   ok=False;iC=b""
  if iC!=payload:
   ok=False
  if len(iC)!=data_bytes:
   ok=False
  fork=iC
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fS=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fS-wlit*(t+1)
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
 elements=[];element_bases=[];lE=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lE+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lE))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+j1/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+j1\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oR=((0,n,"base64",data_mode,n,8*len(j2),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(j3,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oM,len(j2),len(sC),oO,byte_pad,
  len(text),lF,oM,len(sC),len(jV),len(
  jV),len(text),line_size,data_mode,len(j2),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(j3.encode()),tuple(jW.
  encode()),tuple(b"-----END"))
 fields=(("header",len(j2)),("data_bytes",data_bytes),("lines",
  oM),("encoded_chars",len(sC)),("padding_count",oO),(
  "text_bytes",len(text)))
 return{"total":total,"header":j1,"preamble":j1,
  "payload":iD,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oR,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oO,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":j1,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oO,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oO,"archive_pad_bytes":oO,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oM,len(sC),oO,lF)
  ,"trailer_hex":(tuple(jV),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(j2),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(j2),"main_block":len
  (j2),"file_block":len(j2),"archive_block_bytes":len(
  j2)+len(jV),"dir_offset":len(j2),
  "dir_length":oM,"offsets":(len(j2),),"header_bytes":
  j2,"base64_text":text,"base64_data":payload,"base64_encoded":
  sC}
pF=("ABCDEFGHIJKLMNOPQRSTUVWXYZ234567")
pD=("0123456789ABCDEFGHIJKLMNOPQRSTUV")
nk={0:0,1:2,2:4,3:5,4:7,5:8}
pE={0:0,2:6,4:4,5:3,7:1}
def e9(payload,alphabet_mode,iB,container_mode):
 alphabet=pD if alphabet_mode=="hex"else pF;chars=[]
 for i in range(0,len(payload),5):
  group=payload[i:i+5];value=int.from_bytes(group.ljust(5,b"\x00"),"big")
  take=nk[len(group)]
  for shift in(35,30,25,20,15,10,5,0)[:take]:
   chars.append(alphabet[(value>>shift)&31])
 lF=len(chars);mO=(-lF)%8
 if iB=="none"or container_mode=="padding_excluded":
  oO=0
 else:
  oO=mO
 sC=("".join(chars)+"="*oO).encode()
 return sC,lF,oO
def bF(sC,alphabet_mode):
 alphabet=pD if alphabet_mode=="hex"else pF
 try:
  text=sC.decode("ascii").upper()
 except Exception:
  return None
 rP=text.rstrip("=");oO=len(text)-len(rP)
 if"="in rP:
  return None
 rem=len(rP)%8
 if rem not in pE:
  return None
 if oO and(len(text)%8 or oO!=pE[rem]):
  return None
 if any(c not in alphabet for c in rP):
  return None
 padded=rP+"="*((-len(rP))%8);out=bytearray()
 for i in range(0,len(padded),8):
  group=padded[i:i+8];value=0
  for c in group:
   value=(value<<5)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(5,"big");take=(8-group.count("="))*5//8;out+=raw[:take]
 return bytes(out)
def jl(seq,line_size=64,alphabet_mode="primary",iB=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hr(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nD(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pd=(data_bits+7)//8;data_bytes=dict_bytes+pd
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pd*8-data_bits)).to_bytes(pd,"big")if pd else b""
  else:
   sym=bytes(pd)
  payload=dictionary+sym;byte_pad=pd*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  j3=(f"-----begin {member_name}-----")
  jW=(f"-----end {member_name}-----")
 else:
  j3=(f"-----BEGIN {member_name}-----")
  jW=(f"-----END {member_name}-----")
 j2=j3.encode()+eol;jV=jW.encode()+eol
 sC,lF,oO=e9(payload,alphabet_mode,
  iB,container_mode)
 if label_mode=="lower_encoded":
  sC=sC.lower()
 if line_size:
  lines=[sC[i:i+line_size]for i in range(0,len(sC),line_size)]
 else:
  lines=[sC]if sC else[]
 oM=len(lines)
 rc=container_mode in("no_header_footer","header_footer_excluded")
 l0=b""if rc else j2
 l3=b""if rc else jV;body=b"".join(line+eol for line in lines)
 text=l0+body+l3
 split={"header":0 if rc else 8*len(j3),"header_crlf":0 if
  rc else 8*len(eol),"encoded_data_chars":8*lF,
  "padding_chars":8*oO,"encoded_line_crlfs":8*len(eol)*oM,
  "footer":0 if rc else 8*len(jW),"footer_crlf":0 if
  rc else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iD=data_bits;j1=total-iD;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rc:
   if not raw.startswith(j2):
    ok=False
   raw=raw[len(j2):]
   if not raw.endswith(jV):
    ok=False
   raw=raw[:len(raw)-len(jV)]if jV else raw
  if not eol:
   h9=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=oM:
    ok=False
   h9=b"".join(rows)
  if h9!=sC:
   ok=False
  iC=bF(h9,alphabet_mode)
  if iC is None:
   ok=False;iC=b""
  if iC!=payload:
   ok=False
  if len(iC)!=data_bytes:
   ok=False
  fork=iC
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fS=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fS-wlit*(t+1)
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
 elements=[];element_bases=[];lE=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lE+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lE))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+j1/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+j1\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oR=((0,n,"base32",data_mode,n,8*len(j2),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(j3,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oM,len(j2),len(sC),oO,byte_pad,
  len(text),lF,oM,len(sC),len(jV),len(
  jV),len(text),line_size,data_mode,len(j2),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(j3.encode()),tuple(jW.
  encode()),tuple(b"-----END"))
 fields=(("header",len(j2)),("data_bytes",data_bytes),("lines",
  oM),("encoded_chars",len(sC)),("padding_count",oO),(
  "text_bytes",len(text)))
 return{"total":total,"header":j1,"preamble":j1,
  "payload":iD,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oR,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oO,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":j1,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oO,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oO,"archive_pad_bytes":oO,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oM,len(sC),oO,lF)
  ,"trailer_hex":(tuple(jV),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(j2),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(j2),"main_block":len
  (j2),"file_block":len(j2),"archive_block_bytes":len(
  j2)+len(jV),"dir_offset":len(j2),
  "dir_length":oM,"offsets":(len(j2),),"header_bytes":
  j2,"base32_text":text,"base32_data":payload,"base32_encoded":
  sC}
_B16="0123456789ABCDEF"
kK="0123456789abcdef"
def e8(payload,alphabet_mode,iB,container_mode):
 pairs=[_B16[b>>4]+_B16[b&15]for b in payload]
 if alphabet_mode=="lower":
  sC="".join(p.lower()for p in pairs)
 elif alphabet_mode=="space":
  sC=" ".join(pairs)
 elif alphabet_mode=="colon":
  sC=":".join(pairs)
 elif alphabet_mode=="0x":
  sC="".join("0x"+p for p in pairs)
 else:
  sC="".join(pairs)
 raw=sC.encode()
 return raw,len(raw),0
def bE(sC,alphabet_mode):
 try:
  text=sC.decode("ascii")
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
 alphabet=kK if alphabet_mode=="lower"else _B16
 if len(text)%2:
  return None
 if any(c not in alphabet for c in text):
  return None
 return bytes(int(text[i:i+2],16)for i in range(0,len(text),2))
def jk(seq,line_size=64,alphabet_mode="primary",iB=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hr(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nD(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pd=(data_bits+7)//8;data_bytes=dict_bytes+pd
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pd*8-data_bits)).to_bytes(pd,"big")if pd else b""
  else:
   sym=bytes(pd)
  payload=dictionary+sym;byte_pad=pd*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  j3=(f"-----begin {member_name}-----")
  jW=(f"-----end {member_name}-----")
 else:
  j3=(f"-----BEGIN {member_name}-----")
  jW=(f"-----END {member_name}-----")
 j2=j3.encode()+eol;jV=jW.encode()+eol
 sC,lF,oO=e8(payload,alphabet_mode,
  iB,container_mode)
 if line_size:
  lines=[sC[i:i+line_size]for i in range(0,len(sC),line_size)]
 else:
  lines=[sC]if sC else[]
 oM=len(lines)
 rc=container_mode in("no_header_footer","header_footer_excluded")
 l0=b""if rc else j2
 l3=b""if rc else jV;body=b"".join(line+eol for line in lines)
 text=l0+body+l3
 split={"header":0 if rc else 8*len(j3),"header_crlf":0 if
  rc else 8*len(eol),"encoded_data_chars":8*lF,
  "padding_chars":8*oO,"encoded_line_crlfs":8*len(eol)*oM,
  "footer":0 if rc else 8*len(jW),"footer_crlf":0 if
  rc else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iD=data_bits;j1=total-iD;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rc:
   if not raw.startswith(j2):
    ok=False
   raw=raw[len(j2):]
   if not raw.endswith(jV):
    ok=False
   raw=raw[:len(raw)-len(jV)]if jV else raw
  if not eol:
   h9=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=oM:
    ok=False
   h9=b"".join(rows)
  if h9!=sC:
   ok=False
  iC=bE(h9,alphabet_mode)
  if iC is None:
   ok=False;iC=b""
  if iC!=payload:
   ok=False
  if len(iC)!=data_bytes:
   ok=False
  fork=iC
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fS=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fS-wlit*(t+1)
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
 elements=[];element_bases=[];lE=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lE+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lE))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+j1/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+j1\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oR=((0,n,"base16",data_mode,n,8*len(j2),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(j3,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oM,len(j2),len(sC),oO,byte_pad,
  len(text),lF,oM,len(sC),len(jV),len(
  jV),len(text),line_size,data_mode,len(j2),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(j3.encode()),tuple(jW.
  encode()),tuple(b"-----END"))
 fields=(("header",len(j2)),("data_bytes",data_bytes),("lines",
  oM),("encoded_chars",len(sC)),("padding_count",oO),(
  "text_bytes",len(text)))
 return{"total":total,"header":j1,"preamble":j1,
  "payload":iD,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oR,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oO,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":j1,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oO,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oO,"archive_pad_bytes":oO,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oM,len(sC),oO,lF)
  ,"trailer_hex":(tuple(jV),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(j2),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(j2),"main_block":len
  (j2),"file_block":len(j2),"archive_block_bytes":len(
  j2)+len(jV),"dir_offset":len(j2),
  "dir_length":oM,"offsets":(len(j2),),"header_bytes":
  j2,"base16_text":text,"base16_data":payload,"base16_encoded":
  sC}
def ff(payload,alphabet_mode):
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
def fe(payload,alphabet_mode,iB,container_mode):
 groups=ff(payload,alphabet_mode)
 if alphabet_mode=="space":
  sC=b" ".join(groups)
 else:
  sC=b"".join(groups)
 return sC,len(sC),0
def bK(sC,alphabet_mode):
 try:
  text=sC.decode("ascii")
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
   if ff(raw,"primary")[0].decode()!=group:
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
def jq(seq,line_size=64,alphabet_mode="primary",iB=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hr(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nD(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pd=(data_bits+7)//8;data_bytes=dict_bytes+pd
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pd*8-data_bits)).to_bytes(pd,"big")if pd else b""
  else:
   sym=bytes(pd)
  payload=dictionary+sym;byte_pad=pd*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  j3=(f"-----begin {member_name}-----")
  jW=(f"-----end {member_name}-----")
 else:
  j3=(f"-----BEGIN {member_name}-----")
  jW=(f"-----END {member_name}-----")
 if alphabet_mode=="adobe":
  j3="<~";jW="~>"
 j2=j3.encode()+eol;jV=jW.encode()+eol
 sC,lF,oO=fe(payload,alphabet_mode,
  iB,container_mode)
 if line_size:
  lines=[sC[i:i+line_size]for i in range(0,len(sC),line_size)]
 else:
  lines=[sC]if sC else[]
 oM=len(lines)
 rc=container_mode in("no_header_footer","header_footer_excluded")
 l0=b""if rc else j2
 l3=b""if rc else jV;body=b"".join(line+eol for line in lines)
 text=l0+body+l3
 split={"header":0 if rc else 8*len(j3),"header_crlf":0 if
  rc else 8*len(eol),"encoded_data_chars":8*lF,
  "padding_chars":8*oO,"encoded_line_crlfs":8*len(eol)*oM,
  "footer":0 if rc else 8*len(jW),"footer_crlf":0 if
  rc else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iD=data_bits;j1=total-iD;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rc:
   if not raw.startswith(j2):
    ok=False
   raw=raw[len(j2):]
   if not raw.endswith(jV):
    ok=False
   raw=raw[:len(raw)-len(jV)]if jV else raw
  if not eol:
   h9=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=oM:
    ok=False
   h9=b"".join(rows)
  if h9!=sC:
   ok=False
  iC=bK(h9,alphabet_mode)
  if iC is None:
   ok=False;iC=b""
  if iC!=payload:
   ok=False
  if len(iC)!=data_bytes:
   ok=False
  fork=iC
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fS=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fS-wlit*(t+1)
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
 elements=[];element_bases=[];lE=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lE+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lE))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+j1/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+j1\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oR=((0,n,"base85",data_mode,n,8*len(j2),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(j3,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oM,len(j2),len(sC),oO,byte_pad,
  len(text),lF,oM,len(sC),len(jV),len(
  jV),len(text),line_size,data_mode,len(j2),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(j3.encode()),tuple(jW.
  encode()),tuple(b"-----END"))
 fields=(("header",len(j2)),("data_bytes",data_bytes),("lines",
  oM),("encoded_chars",len(sC)),("padding_count",oO),(
  "text_bytes",len(text)))
 return{"total":total,"header":j1,"preamble":j1,
  "payload":iD,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oR,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oO,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":j1,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oO,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oO,"archive_pad_bytes":oO,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oM,len(sC),oO,lF)
  ,"trailer_hex":(tuple(jV),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(j2),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(j2),"main_block":len
  (j2),"file_block":len(j2),"archive_block_bytes":len(
  j2)+len(jV),"dir_offset":len(j2),
  "dir_length":oM,"offsets":(len(j2),),"header_bytes":
  j2,"base85_text":text,"base85_data":payload,"base85_encoded":
  sC}
pG=("123456789ABCDEFGHJKLMNPQRSTUVWXYZ""abcdefghijkmnopqrstuvwxyz")
iX=("123456789abcdefghijkmnopqrstuvwxyz"
 "ABCDEFGHJKLMNPQRSTUVWXYZ")
iY=("rpshnaf39wBUDNEGHJKLM4PQRST7VWXYZ2bcde"
 "Cg65jkm8oFqi1tuvAxyz")
def dy(alphabet_mode):
 if alphabet_mode=="flickr":
  return iX
 if alphabet_mode=="ripple":
  return iY
 return pG
def fb(payload,alphabet_mode,iB,container_mode):
 alpha=dy(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,58);digits.append(alpha[rem])
 kA="".join(reversed(digits));sC=alpha[0]*zeros+kA
 if alphabet_mode=="space":
  groups=[sC[i:i+8]for i in range(0,len(sC),8)];sC=" ".join(groups)
 raw=sC.encode()
 return raw,len(raw)-zeros,zeros
def bH(sC,alphabet_mode):
 try:
  text=sC.decode("ascii")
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
 alpha=dy(alphabet_mode)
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
def jn(seq,line_size=64,alphabet_mode="primary",iB=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hr(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nD(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pd=(data_bits+7)//8;data_bytes=dict_bytes+pd
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pd*8-data_bits)).to_bytes(pd,"big")if pd else b""
  else:
   sym=bytes(pd)
  payload=dictionary+sym;byte_pad=pd*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  j3=(f"-----begin {member_name}-----")
  jW=(f"-----end {member_name}-----")
 else:
  j3=(f"-----BEGIN {member_name}-----")
  jW=(f"-----END {member_name}-----")
 j2=j3.encode()+eol;jV=jW.encode()+eol
 sC,lF,oO=fb(payload,alphabet_mode,
  iB,container_mode)
 if line_size:
  lines=[sC[i:i+line_size]for i in range(0,len(sC),line_size)]
 else:
  lines=[sC]if sC else[]
 oM=len(lines)
 rc=container_mode in("no_header_footer","header_footer_excluded")
 l0=b""if rc else j2
 l3=b""if rc else jV;body=b"".join(line+eol for line in lines)
 text=l0+body+l3
 split={"header":0 if rc else 8*len(j3),"header_crlf":0 if
  rc else 8*len(eol),"encoded_data_chars":8*lF,
  "padding_chars":8*oO,"encoded_line_crlfs":8*len(eol)*oM,
  "footer":0 if rc else 8*len(jW),"footer_crlf":0 if
  rc else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iD=data_bits;j1=total-iD;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rc:
   if not raw.startswith(j2):
    ok=False
   raw=raw[len(j2):]
   if not raw.endswith(jV):
    ok=False
   raw=raw[:len(raw)-len(jV)]if jV else raw
  if not eol:
   h9=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=oM:
    ok=False
   h9=b"".join(rows)
  if h9!=sC:
   ok=False
  iC=bH(h9,alphabet_mode)
  if iC is None:
   ok=False;iC=b""
  if iC!=payload:
   ok=False
  if len(iC)!=data_bytes:
   ok=False
  fork=iC
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fS=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fS-wlit*(t+1)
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
 elements=[];element_bases=[];lE=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lE+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lE))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+j1/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+j1\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oR=((0,n,"base58",data_mode,n,8*len(j2),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(j3,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oM,len(j2),len(sC),oO,byte_pad,
  len(text),lF,oM,len(sC),len(jV),len(
  jV),len(text),line_size,data_mode,len(j2),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(j3.encode()),tuple(jW.
  encode()),tuple(b"-----END"))
 fields=(("header",len(j2)),("data_bytes",data_bytes),("lines",
  oM),("encoded_chars",len(sC)),("padding_count",oO),(
  "text_bytes",len(text)))
 return{"total":total,"header":j1,"preamble":j1,
  "payload":iD,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oR,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oO,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":j1,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oO,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oO,"archive_pad_bytes":oO,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oM,len(sC),oO,lF)
  ,"trailer_hex":(tuple(jV),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(j2),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(j2),"main_block":len
  (j2),"file_block":len(j2),"archive_block_bytes":len(
  j2)+len(jV),"dir_offset":len(j2),
  "dir_length":oM,"offsets":(len(j2),),"header_bytes":
  j2,"base58_text":text,"base58_data":payload,"base58_encoded":
  sC}
g5=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz")
kN=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789")
kM=("abcdefghijklmnopqrstuvwxyz"
 "ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789")
def dz(alphabet_mode):
 if alphabet_mode=="upper":
  return kN
 if alphabet_mode=="lower":
  return kM
 return g5
def fc(payload,alphabet_mode,iB,container_mode):
 alpha=dz(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,62);digits.append(alpha[rem])
 kA="".join(reversed(digits));sC=alpha[0]*zeros+kA
 if alphabet_mode=="space":
  groups=[sC[i:i+8]for i in range(0,len(sC),8)];sC=" ".join(groups)
 raw=sC.encode()
 return raw,len(raw)-zeros,zeros
def bI(sC,alphabet_mode):
 try:
  text=sC.decode("ascii")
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
 alpha=dz(alphabet_mode)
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
def jo(seq,line_size=64,alphabet_mode="primary",iB=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hr(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nD(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pd=(data_bits+7)//8;data_bytes=dict_bytes+pd
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pd*8-data_bits)).to_bytes(pd,"big")if pd else b""
  else:
   sym=bytes(pd)
  payload=dictionary+sym;byte_pad=pd*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  j3=(f"-----begin {member_name}-----")
  jW=(f"-----end {member_name}-----")
 else:
  j3=(f"-----BEGIN {member_name}-----")
  jW=(f"-----END {member_name}-----")
 j2=j3.encode()+eol;jV=jW.encode()+eol
 sC,lF,oO=fc(payload,alphabet_mode,
  iB,container_mode)
 if line_size:
  lines=[sC[i:i+line_size]for i in range(0,len(sC),line_size)]
 else:
  lines=[sC]if sC else[]
 oM=len(lines)
 rc=container_mode in("no_header_footer","header_footer_excluded")
 l0=b""if rc else j2
 l3=b""if rc else jV;body=b"".join(line+eol for line in lines)
 text=l0+body+l3
 split={"header":0 if rc else 8*len(j3),"header_crlf":0 if
  rc else 8*len(eol),"encoded_data_chars":8*lF,
  "padding_chars":8*oO,"encoded_line_crlfs":8*len(eol)*oM,
  "footer":0 if rc else 8*len(jW),"footer_crlf":0 if
  rc else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iD=data_bits;j1=total-iD;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rc:
   if not raw.startswith(j2):
    ok=False
   raw=raw[len(j2):]
   if not raw.endswith(jV):
    ok=False
   raw=raw[:len(raw)-len(jV)]if jV else raw
  if not eol:
   h9=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=oM:
    ok=False
   h9=b"".join(rows)
  if h9!=sC:
   ok=False
  iC=bI(h9,alphabet_mode)
  if iC is None:
   ok=False;iC=b""
  if iC!=payload:
   ok=False
  if len(iC)!=data_bytes:
   ok=False
  fork=iC
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fS=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fS-wlit*(t+1)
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
 elements=[];element_bases=[];lE=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lE+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lE))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+j1/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+j1\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oR=((0,n,"base62",data_mode,n,8*len(j2),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(j3,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oM,len(j2),len(sC),oO,byte_pad,
  len(text),lF,oM,len(sC),len(jV),len(
  jV),len(text),line_size,data_mode,len(j2),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(j3.encode()),tuple(jW.
  encode()),tuple(b"-----END"))
 fields=(("header",len(j2)),("data_bytes",data_bytes),("lines",
  oM),("encoded_chars",len(sC)),("padding_count",oO),(
  "text_bytes",len(text)))
 return{"total":total,"header":j1,"preamble":j1,
  "payload":iD,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oR,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oO,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":j1,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oO,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oO,"archive_pad_bytes":oO,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oM,len(sC),oO,lF)
  ,"trailer_hex":(tuple(jV),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(j2),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(j2),"main_block":len
  (j2),"file_block":len(j2),"archive_block_bytes":len(
  j2)+len(jV),"dir_offset":len(j2),
  "dir_length":oM,"offsets":(len(j2),),"header_bytes":
  j2,"base62_text":text,"base62_data":payload,"base62_encoded":
  sC}
kL=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"" $%*+-./:")
def fa(payload,alphabet_mode,iB,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 chars=[];i=0
 while i+1<len(data):
  value=data[i]*256+data[i+1];digits=[value%45,(value//45)%45,value//2025]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(kL[d]for d in digits);i+=2
 l4=len(chars);iL=0
 if i<len(data):
  digits=[data[i]%45,data[i]//45]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(kL[d]for d in digits);iL=2
 sC="".join(chars)
 if alphabet_mode=="space":
  groups=[sC[j:j+8]for j in range(0,len(sC),8)];sC=" ".join(groups)
  if groups:
   l4+=len(groups)-1
 raw=sC.encode()
 return raw,l4,iL
def bG(sC,alphabet_mode):
 try:
  text=sC.decode("ascii")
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
 if any(c not in kL for c in text):
  return None
 if len(text)%3==1:
  return None
 idx=[kL.index(c)for c in text];raw=bytearray()
 qE=len(idx)-(2 if len(idx)%3==2 else 0)
 for j in range(0,qE,3):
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
def jm(seq,line_size=64,alphabet_mode="primary",iB=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hr(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nD(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pd=(data_bits+7)//8;data_bytes=dict_bytes+pd
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pd*8-data_bits)).to_bytes(pd,"big")if pd else b""
  else:
   sym=bytes(pd)
  payload=dictionary+sym;byte_pad=pd*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  j3=(f"-----begin {member_name}-----")
  jW=(f"-----end {member_name}-----")
 else:
  j3=(f"-----BEGIN {member_name}-----")
  jW=(f"-----END {member_name}-----")
 j2=j3.encode()+eol;jV=jW.encode()+eol
 sC,lF,oO=fa(payload,alphabet_mode,
  iB,container_mode)
 if line_size:
  lines=[sC[i:i+line_size]for i in range(0,len(sC),line_size)]
 else:
  lines=[sC]if sC else[]
 oM=len(lines)
 rc=container_mode in("no_header_footer","header_footer_excluded")
 l0=b""if rc else j2
 l3=b""if rc else jV;body=b"".join(line+eol for line in lines)
 text=l0+body+l3
 split={"header":0 if rc else 8*len(j3),"header_crlf":0 if
  rc else 8*len(eol),"full_pair_chars":8*lF,
  "final_single_byte_chars":8*oO,"encoded_line_crlfs":8*len(eol)*
  oM,"footer":0 if rc else 8*len(jW),"footer_crlf":
  0 if rc else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iD=data_bits;j1=total-iD;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rc:
   if not raw.startswith(j2):
    ok=False
   raw=raw[len(j2):]
   if not raw.endswith(jV):
    ok=False
   raw=raw[:len(raw)-len(jV)]if jV else raw
  if not eol:
   h9=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=oM:
    ok=False
   h9=b"".join(rows)
  if h9!=sC:
   ok=False
  iC=bG(h9,alphabet_mode)
  if iC is None:
   ok=False;iC=b""
  if iC!=payload:
   ok=False
  if len(iC)!=data_bytes:
   ok=False
  fork=iC
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fS=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fS-wlit*(t+1)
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
 elements=[];element_bases=[];lE=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lE+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lE))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+j1/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+j1\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oR=((0,n,"base45",data_mode,n,8*len(j2),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(j3,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oM,len(j2),len(sC),oO,byte_pad,
  len(text),lF,oM,sC.count(b" "),len(jV),len
  (jV),len(text),line_size,data_mode,len(j2),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(j3.encode()),tuple(jW.
  encode()),tuple(b"-----END"))
 fields=(("header",len(j2)),("data_bytes",data_bytes),("lines",
  oM),("encoded_chars",len(sC)),("final_single_byte_chars",
  oO),("space_chars",sC.count(b" ")),("text_bytes",len(text))
  )
 return{"total":total,"header":j1,"preamble":j1,
  "payload":iD,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oR,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oO,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":j1,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oO,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oO,"archive_pad_bytes":oO,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oM,len(sC),oO,lF)
  ,"trailer_hex":(tuple(jV),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(j2),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(j2),"main_block":len
  (j2),"file_block":len(j2),"archive_block_bytes":len(
  j2)+len(jV),"dir_offset":len(j2),
  "dir_length":oM,"offsets":(len(j2),),"header_bytes":
  j2,"base45_text":text,"space_chars":sC.count(b" "),
  "base45_data":payload,"base45_encoded":sC}
kR=("0123456789abcdefghijklmnopqrstu"
 "vwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ"".-:+=^!/*?&<>()[]{}@%$#")
def je(payload,alphabet_mode,iB,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 oO=(-len(data))%4;padded=data+bytes(oO);chars=[]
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
  chars.extend(kR[d]for d in digits)
 sC="".join(chars)
 if alphabet_mode=="space":
  groups=[sC[j:j+8]for j in range(0,len(sC),8)];sC=" ".join(groups)
 raw=sC.encode()
 return raw,len(raw),oO
def ck(sC,alphabet_mode):
 try:
  text=sC.decode("ascii")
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
 if any(c not in kR for c in text):
  return None
 if len(text)%5!=0:
  return None
 idx=[kR.index(c)for c in text];raw=bytearray()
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
def r5(seq,line_size=64,alphabet_mode="primary",iB=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hr(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nD(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pd=(data_bits+7)//8;data_bytes=dict_bytes+pd
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pd*8-data_bits)).to_bytes(pd,"big")if pd else b""
  else:
   sym=bytes(pd)
  payload=dictionary+sym;byte_pad=pd*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  j3=(f"-----begin {member_name}-----")
  jW=(f"-----end {member_name}-----")
 else:
  j3=(f"-----BEGIN {member_name}-----")
  jW=(f"-----END {member_name}-----")
 j2=j3.encode()+eol;jV=jW.encode()+eol
 sC,lF,oO=je(payload,alphabet_mode,
  iB,container_mode)
 if line_size:
  lines=[sC[i:i+line_size]for i in range(0,len(sC),line_size)]
 else:
  lines=[sC]if sC else[]
 oM=len(lines)
 rc=container_mode in("no_header_footer","header_footer_excluded")
 l0=b""if rc else j2
 l3=b""if rc else jV;body=b"".join(line+eol for line in lines)
 text=l0+body+l3
 split={"header":0 if rc else 8*len(j3),"header_crlf":0 if
  rc else 8*len(eol),"encoded_chars":8*lF,
  "encoded_line_crlfs":8*len(eol)*oM,"footer":0 if rc else 8
  *len(jW),"footer_crlf":0 if rc else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iD=data_bits;j1=total-iD;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rc:
   if not raw.startswith(j2):
    ok=False
   raw=raw[len(j2):]
   if not raw.endswith(jV):
    ok=False
   raw=raw[:len(raw)-len(jV)]if jV else raw
  if not eol:
   h9=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=oM:
    ok=False
   h9=b"".join(rows)
  if h9!=sC:
   ok=False
  iC=ck(h9,alphabet_mode)
  if iC is None:
   ok=False;iC=b""
  lO=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iC)<lO:
   ok=False
  if any(iC[lO:]):
   ok=False
  iC=iC[:lO]
  if alphabet_mode=="check":
   if len(iC)<4:
    ok=False;iC=b""
   else:
    body,chk=(iC[:-4],iC[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iC=body
  if iC!=payload:
   ok=False
  if len(iC)!=data_bytes:
   ok=False
  fork=iC
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fS=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fS-wlit*(t+1)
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
 elements=[];element_bases=[];lE=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lE+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lE))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+j1/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+j1\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oR=((0,n,"z85",data_mode,n,8*len(j2),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(j3,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oM,len(j2),len(sC),oO,byte_pad,
  len(text),lF,oM,sC.count(b" "),len(jV),len
  (jV),len(text),line_size,data_mode,len(j2),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(j3.encode()),tuple(jW.
  encode()),tuple(b"-----END"))
 fields=(("header",len(j2)),("data_bytes",data_bytes),("lines",
  oM),("encoded_chars",len(sC)),("zero_pad_bytes",oO),
  ("space_chars",sC.count(b" ")),("text_bytes",len(text)))
 return{"total":total,"header":j1,"preamble":j1,
  "payload":iD,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oR,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oO,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":j1,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oO,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oO,"archive_pad_bytes":oO,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oM,len(sC),oO,lF)
  ,"trailer_hex":(tuple(jV),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(j2),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(j2),"main_block":len
  (j2),"file_block":len(j2),"archive_block_bytes":len(
  j2)+len(jV),"dir_offset":len(j2),
  "dir_length":oM,"offsets":(len(j2),),"header_bytes":
  j2,"z85_text":text,"space_chars":sC.count(b" "),
  "z85_data":payload,"z85_encoded":sC}
fY=("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789!#$%&()*+,./:;<=>?""@[]^_`{|}~\"")
def f1(mode):
 if mode=="rev_alpha":
  return fY[::-1]
 return fY
def cv(data,mode):
 alpha=f1(mode);b=0;n=0;c13=0;c14=0;pairs=0;chars=[]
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
def fg(payload,alphabet_mode,iB,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 sC,stats=cv(data,alphabet_mode)
 if alphabet_mode=="space":
  groups=[sC[j:j+8]for j in range(0,len(sC),8)];sC=" ".join(groups)
 raw=sC.encode()
 return raw,len(raw),stats
def bL(sC,alphabet_mode):
 try:
  text=sC.decode("ascii")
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
 alpha=f1(alphabet_mode)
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
 back=bytes(raw);again,_stats=cv(back,alphabet_mode)
 if again!=text:
  return None
 return back
def jr(seq,line_size=64,alphabet_mode="primary",iB=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hr(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nD(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pd=(data_bits+7)//8;data_bytes=dict_bytes+pd
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pd*8-data_bits)).to_bytes(pd,"big")if pd else b""
  else:
   sym=bytes(pd)
  payload=dictionary+sym;byte_pad=pd*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  j3=(f"-----begin {member_name}-----")
  jW=(f"-----end {member_name}-----")
 else:
  j3=(f"-----BEGIN {member_name}-----")
  jW=(f"-----END {member_name}-----")
 j2=j3.encode()+eol;jV=jW.encode()+eol
 sC,lF,stats=fg(payload,alphabet_mode,
  iB,container_mode)
 (sj,sk,pair_count,final_n,final_b,oO)=stats
 if line_size:
  lines=[sC[i:i+line_size]for i in range(0,len(sC),line_size)]
 else:
  lines=[sC]if sC else[]
 oM=len(lines)
 rc=container_mode in("no_header_footer","header_footer_excluded")
 l0=b""if rc else j2
 l3=b""if rc else jV;body=b"".join(line+eol for line in lines)
 text=l0+body+l3
 split={"header":0 if rc else 8*len(j3),"header_crlf":0 if
  rc else 8*len(eol),"encoded_chars":8*lF,
  "encoded_line_crlfs":8*len(eol)*oM,"footer":0 if rc else 8
  *len(jW),"footer_crlf":0 if rc else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iD=data_bits;j1=total-iD;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rc:
   if not raw.startswith(j2):
    ok=False
   raw=raw[len(j2):]
   if not raw.endswith(jV):
    ok=False
   raw=raw[:len(raw)-len(jV)]if jV else raw
  if not eol:
   h9=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=oM:
    ok=False
   h9=b"".join(rows)
  if h9!=sC:
   ok=False
  iC=bL(h9,alphabet_mode)
  if iC is None:
   ok=False;iC=b""
  lO=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iC)!=lO:
   ok=False
  if alphabet_mode=="check":
   if len(iC)<4:
    ok=False;iC=b""
   else:
    body,chk=(iC[:-4],iC[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iC=body
  if iC!=payload:
   ok=False
  if len(iC)!=data_bytes:
   ok=False
  fork=iC
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fS=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fS-wlit*(t+1)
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
 elements=[];element_bases=[];lE=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lE+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lE))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+j1/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+j1\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oR=((0,n,"base91",data_mode,n,8*len(j2),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(j3,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oM,len(j2),len(sC),oO,byte_pad,
  len(text),lF,oM,sC.count(b" "),len(jV),len
  (jV),len(text),line_size,data_mode,len(j2),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(j3.encode()),tuple(jW.
  encode()),tuple(b"-----END"))
 fields=(("header",len(j2)),("data_bytes",data_bytes),("lines",
  oM),("encoded_chars",len(sC)),("final_flush_chars",
  oO),("space_chars",sC.count(b" ")),("text_bytes",len(text))
  ,("chunk13_count",sj),("chunk14_count",sk),("pair_count",
  pair_count),("final_n",final_n),("final_b",final_b))
 return{"total":total,"header":j1,"preamble":j1,
  "payload":iD,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oR,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oO,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":j1,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oO,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oO,"archive_pad_bytes":oO,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oM,len(sC),oO,lF)
  ,"trailer_hex":(tuple(jV),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(j2),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(j2),"main_block":len
  (j2),"file_block":len(j2),"archive_block_bytes":len(
  j2)+len(jV),"dir_offset":len(j2),
  "dir_length":oM,"offsets":(len(j2),),"header_bytes":
  j2,"base91_text":text,"space_chars":sC.count(b" "),
  "base91_data":payload,"base91_encoded":sC}
def ja(data,i,cur,limit,mode):
 b=data[i]
 if b in(32,9):
  if mode=="escape_ws"or i==len(data)-1:
   return 3
  nxt=ja(data,i+1,cur+1,limit,mode)
  return 3 if cur+1+nxt>limit else 1
 if(33<=b<=60 or 62<=b<=126)and not(mode=="escape_dot_dash"and b in(46,45
  )):
  return 1
 return 3
def nq(data,i,cur,limit,mode):
 b=data[i];ln=ja(data,i,cur,limit,mode)
 if ln==1:
  kind="litws"if b in(32,9)else"literal"
  return bytes([b]),kind
 fmt="=%02x"if mode=="lower_hex"else"=%02X";kind="escws"if b in(32,9)else"escaped"
 return(fmt%b).encode(),kind
def fq(data,mode,line_size,eol):
 limit=line_size-1 if line_size else 10**9;lines=[];cur=bytearray()
 counts={"literal":0,"escaped":0,"litws":0,"escws":0}
 for i in range(len(data)):
  while True:
   tok,kind=nq(data,i,len(cur),limit,mode)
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
def k6(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return fq(data,alphabet_mode,line_size,eol)
def ep(body,mode,line_size,eol,oo):
 if not body:
  return b""if not oo else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(oo):
   return None
  qg=[]
  for j,row in enumerate(rows):
   if line_size and len(row)>line_size:
    return None
   if j<len(rows)-1:
    if not row.endswith(b"="):
     return None
    so=row[:-1]
   else:
    so=row
   if so[-1:]in(b" ",b"\t"):
    return None
   qg.append(so)
 else:
  qg=[];pos=0
  for j,ln in enumerate(oo):
   so=body[pos:pos+ln]
   if len(so)!=ln:
    return None
   pos+=ln
   if j<len(oo)-1:
    if body[pos:pos+1]!=b"=":
     return None
    pos+=1
   if so[-1:]in(b" ",b"\t"):
    return None
   qg.append(so)
  if pos!=len(body):
   return None
 if[len(c)for c in qg]!=oo:
  return None
 text=b"".join(qg)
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
 back=bytes(out);again,_c,_s,_l=fq(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def tk(seq,line_size=76,alphabet_mode="primary",iB=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hr(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nD(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pd=(data_bits+7)//8;data_bytes=dict_bytes+pd
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pd*8-data_bits)).to_bytes(pd,"big")if pd else b""
  else:
   sym=bytes(pd)
  payload=dictionary+sym;byte_pad=pd*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  j3=(f"-----begin {member_name}-----")
  jW=(f"-----end {member_name}-----")
 else:
  j3=(f"-----BEGIN {member_name}-----")
  jW=(f"-----END {member_name}-----")
 j2=j3.encode()+eol;jV=jW.encode()+eol
 sC,lF,stats,lines=k6(payload,alphabet_mode,
  line_size,eol)
 (oq,n2,j9,jM,oO,kW,
  max_line_len,mean_line_len)=stats
 oM=len(lines)
 rc=container_mode in("no_header_footer","header_footer_excluded")
 l0=b""if rc else j2
 l3=b""if rc else jV;body=sC+(eol if lines else b"")
 text=l0+body+l3
 split={"header":0 if rc else 8*len(j3),"header_crlf":0 if
  rc else 8*len(eol),"literal_chars":8*oq,"escaped_triplets"
  :24*n2,"literal_space_tab":8*j9,"escaped_space_tab":24*
  jM,"soft_breaks":8*oO,"soft_break_crlfs":8*len(eol)*
  oO,"final_crlf":8*len(eol)if lines else 0,"footer":0 if rc
  else 8*len(jW),"footer_crlf":0 if rc else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iD=data_bits;j1=total-iD;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rc:
   if not raw.startswith(j2):
    ok=False
   raw=raw[len(j2):]
   if not raw.endswith(jV):
    ok=False
   raw=raw[:len(raw)-len(jV)]if jV else raw
  h9=raw
  if h9!=body:
   ok=False
  iC=ep(h9,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if iC is None:
   ok=False;iC=b""
  lO=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iC)!=lO:
   ok=False
  if alphabet_mode=="check":
   if len(iC)<4:
    ok=False;iC=b""
   else:
    body,chk=(iC[:-4],iC[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iC=body
  if iC!=payload:
   ok=False
  if len(iC)!=data_bytes:
   ok=False
  fork=iC
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fS=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fS-wlit*(t+1)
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
 elements=[];element_bases=[];lE=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lE+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lE))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+j1/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+j1\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oR=((0,n,"qp",data_mode,n,8*len(j2),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(j3,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oM,len(j2),lF,oO,byte_pad,len
  (text),lF,oM,j9,len(jV),len(
  jV),len(text),line_size,data_mode,len(j2),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(j3.encode()),tuple(jW.
  encode()),tuple(b"-----END"))
 fields=(("header",len(j2)),("data_bytes",data_bytes),("lines",
  oM),("encoded_chars",lF),("soft_breaks",oO),(
  "literal_space_tab",j9),("text_bytes",len(text)),(
  "literal_count",oq),("escaped_count",n2),(
  "escaped_space_tab",jM),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":j1,"preamble":j1,
  "payload":iD,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oR,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oO,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":j1,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oO,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oO,"archive_pad_bytes":oO,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oM,lF,oO,lF),
  "trailer_hex":(tuple(jV),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(j2),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(j2),"main_block":len
  (j2),"file_block":len(j2),"archive_block_bytes":len(
  j2)+len(jV),"dir_offset":len(j2),
  "dir_length":oM,"offsets":(len(j2),),"header_bytes":
  j2,"qp_text":text,"space_chars":j9,"qp_data":payload,
  "qp_encoded":sC}
kP=set(b"ABCDEFGHIJKLMNOPQRSTUVWXYZ"b"abcdefghijklmnopqrstuvwxyz"
 b"0123456789-._~")
pJ=set(b"!$&'()*+,;=")
def hl(byte,mode):
 if mode=="escape_tilde"and byte==126:
  return False
 if byte in kP:
  return True
 if mode=="subdelims"and byte in pJ:
  return True
 if mode=="path"and byte in(47,58):
  return True
 return False
def k5(byte,mode):
 if mode=="form_plus"and byte==32:
  return b"+","plus"
 if hl(byte,mode):
  return bytes([byte]),"literal"
 fmt="%%%02x"if mode=="lower_hex"else"%%%02X"
 return(fmt%byte).encode(),"escaped"
def eo(data,mode,line_size,eol):
 lines=[];cur=bytearray();counts={"literal":0,"escaped":0,"space":0,"plus":0}
 for byte in data:
  tok,kind=k5(byte,mode)
  if line_size and cur and len(cur)+len(tok)>line_size:
   lines.append(bytes(cur));cur=bytearray()
  cur+=tok;counts[kind]+=1
  if kind=="plus":
   counts["literal"]+=1
  if byte==32:
   counts["space"]+=1
 if cur:
  lines.append(bytes(cur))
 oO=len(lines)-1 if lines else 0;body=eol.join(lines)
 encoded_chars=sum(len(r)for r in lines);phys=[len(r)for r in lines]
 stats=(counts["literal"],counts["escaped"],counts["space"],counts["plus"
  ],oO,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def i9(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return eo(data,alphabet_mode,line_size,eol)
def dG(body,mode,line_size,eol,oo):
 if not body:
  return b""if not oo else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(oo):
   return None
  qg=rows
 else:
  qg=[];pos=0
  for ln in oo:
   so=body[pos:pos+ln]
   if len(so)!=ln:
    return None
   pos+=ln;qg.append(so)
  if pos!=len(body):
   return None
 if[len(c)for c in qg]!=oo:
  return None
 for row in qg:
  if line_size and len(row)>line_size:
   return None
  if row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qg)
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
  elif hl(c,mode):
   out.append(c);i+=1
  else:
   return None
 back=bytes(out);again,_c,_s,_l=eo(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def rq(seq,line_size=64,alphabet_mode="primary",iB=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hr(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nD(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pd=(data_bits+7)//8;data_bytes=dict_bytes+pd
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pd*8-data_bits)).to_bytes(pd,"big")if pd else b""
  else:
   sym=bytes(pd)
  payload=dictionary+sym;byte_pad=pd*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  j3=(f"-----begin {member_name}-----")
  jW=(f"-----end {member_name}-----")
 else:
  j3=(f"-----BEGIN {member_name}-----")
  jW=(f"-----END {member_name}-----")
 j2=j3.encode()+eol;jV=jW.encode()+eol
 sC,lF,stats,lines=i9(payload,alphabet_mode,
  line_size,eol)
 (oq,n2,j9,jM,oO,kW,
  max_line_len,mean_line_len)=stats
 oM=len(lines)
 rc=container_mode in("no_header_footer","header_footer_excluded")
 l0=b""if rc else j2
 l3=b""if rc else jV;body=sC+(eol if lines else b"")
 text=l0+body+l3
 split={"header":0 if rc else 8*len(j3),"header_crlf":0 if
  rc else 8*len(eol),"literal_chars":8*oq,"percent_triplets"
  :24*n2,"line_crlfs":8*len(eol)*oO,"final_crlf":8*len(eol)
  if lines else 0,"footer":0 if rc else 8*len(jW),
  "footer_crlf":0 if rc else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iD=data_bits;j1=total-iD;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rc:
   if not raw.startswith(j2):
    ok=False
   raw=raw[len(j2):]
   if not raw.endswith(jV):
    ok=False
   raw=raw[:len(raw)-len(jV)]if jV else raw
  h9=raw
  if h9!=body:
   ok=False
  iC=dG(h9,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if iC is None:
   ok=False;iC=b""
  lO=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iC)!=lO:
   ok=False
  if alphabet_mode=="check":
   if len(iC)<4:
    ok=False;iC=b""
   else:
    body,chk=(iC[:-4],iC[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iC=body
  if iC!=payload:
   ok=False
  if len(iC)!=data_bytes:
   ok=False
  fork=iC
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fS=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fS-wlit*(t+1)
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
 elements=[];element_bases=[];lE=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lE+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lE))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+j1/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+j1\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oR=((0,n,"pct",data_mode,n,8*len(j2),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(j3,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oM,len(j2),lF,oO,byte_pad,len
  (text),lF,oM,j9,len(jV),len(
  jV),len(text),line_size,data_mode,len(j2),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(j3.encode()),tuple(jW.
  encode()),tuple(b"-----END"))
 fields=(("header",len(j2)),("data_bytes",data_bytes),("lines",
  oM),("encoded_chars",lF),("line_breaks",oO),(
  "space_count",j9),("text_bytes",len(text)),("literal_count",
  oq),("escaped_count",n2),("plus_count",jM),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len))
 return{"total":total,"header":j1,"preamble":j1,
  "payload":iD,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oR,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oO,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":j1,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oO,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oO,"archive_pad_bytes":oO,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oM,lF,oO,lF),
  "trailer_hex":(tuple(jV),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(j2),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(j2),"main_block":len
  (j2),"file_block":len(j2),"archive_block_bytes":len(
  j2)+len(jV),"dir_offset":len(j2),
  "dir_length":oM,"offsets":(len(j2),),"header_bytes":
  j2,"pct_text":text,"space_chars":j9,"pct_data":
  payload,"pct_encoded":sC}
def ho(mode):
 if mode=="offset0200":
  return 0x200
 if mode=="basic":
  return 0
 return 0x100
def hn(data,mode):
 offset=ho(mode)
 return"".join(chr(offset+byte)for byte in data)
def fp(data,mode):
 mapped=hn(data,mode)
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
def dH(data,mode,line_size,eol):
 raw=fp(data,mode);mapped=hn(data,mode)
 basic=sum(1 for ch in mapped if ord(ch)<128);rg=len(mapped)-basic
 sN=raw.count(b"-");ib=raw.find(b"-")
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 oO=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(basic,rg,sN,ib,oO,encoded_chars,max(
  phys)if phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def hm(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dH(data,alphabet_mode,line_size,eol)
def cU(body,mode,line_size,eol,oo):
 if not body:
  return b""if not oo else None
 qg=[];pos=0
 for idx,ln in enumerate(oo):
  so=body[pos:pos+ln]
  if len(so)!=ln:
   return None
  pos+=ln;qg.append(so)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qg:
  if line_size and len(row)>line_size:
   return None
  if mode!="basic"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qg)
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
 offset=ho(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=dH(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def oU(seq,line_size=64,alphabet_mode="primary",iB=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hr(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nD(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pd=(data_bits+7)//8;data_bytes=dict_bytes+pd
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pd*8-data_bits)).to_bytes(pd,"big")if pd else b""
  else:
   sym=bytes(pd)
  payload=dictionary+sym;byte_pad=pd*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  j3=(f"-----begin {member_name}-----")
  jW=(f"-----end {member_name}-----")
 else:
  j3=(f"-----BEGIN {member_name}-----")
  jW=(f"-----END {member_name}-----")
 j2=j3.encode()+eol;jV=jW.encode()+eol
 sC,lF,stats,lines=hm(payload,alphabet_mode,
  line_size,eol)
 (oq,n2,j9,jM,oO,kW,
  max_line_len,mean_line_len)=stats
 oM=len(lines)
 rc=container_mode in("no_header_footer","header_footer_excluded")
 l0=b""if rc else j2
 l3=b""if rc else jV;body=sC+(eol if lines else b"")
 text=l0+body+l3
 split={"header":0 if rc else 8*len(j3),"header_crlf":0 if
  rc else 8*len(eol),"punycode_body_chars":8*(lF-
  j9),"delimiter_hyphens":8*j9,"line_crlfs":8*len(eol)*
  oO,"final_crlf":8*len(eol)if lines else 0,"footer":0 if rc
  else 8*len(jW),"footer_crlf":0 if rc else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iD=data_bits;j1=total-iD;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rc:
   if not raw.startswith(j2):
    ok=False
   raw=raw[len(j2):]
   if not raw.endswith(jV):
    ok=False
   raw=raw[:len(raw)-len(jV)]if jV else raw
  h9=raw
  if h9!=body:
   ok=False
  iC=cU(h9,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if iC is None:
   ok=False;iC=b""
  lO=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iC)!=lO:
   ok=False
  if alphabet_mode=="check":
   if len(iC)<4:
    ok=False;iC=b""
   else:
    body,chk=(iC[:-4],iC[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iC=body
  if iC!=payload:
   ok=False
  if len(iC)!=data_bytes:
   ok=False
  fork=iC
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fS=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fS-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lE=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lE+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lE))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+j1/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+j1\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oR=((0,n,"puny",data_mode,n,8*len(j2),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(j3,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oM,len(j2),lF,oO,byte_pad,len
  (text),lF,oM,j9,len(jV),len(
  jV),len(text),line_size,data_mode,len(j2),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(j3.encode()),tuple(jW.
  encode()),tuple(b"-----END"))
 fields=(("header",len(j2)),("data_bytes",data_bytes),("lines",
  oM),("encoded_chars",lF),("line_breaks",oO),(
  "delimiter_hyphens",j9),("text_bytes",len(text)),(
  "basic_count",oq),("nonbasic_count",n2),(
  "first_hyphen_pos",jM),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":j1,"preamble":j1,
  "payload":iD,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oR,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oO,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":j1,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oO,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oO,"archive_pad_bytes":oO,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oM,lF,oO,lF),
  "trailer_hex":(tuple(jV),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(j2),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(j2),"main_block":len
  (j2),"file_block":len(j2),"archive_block_bytes":len(
  j2)+len(jV),"dir_offset":len(j2),
  "dir_length":oM,"offsets":(len(j2),),"header_bytes":
  j2,"puny_text":text,"hyphen_chars":j9,"puny_data":
  payload,"puny_encoded":sC}
def hA(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("basic","optional"):
  return 0
 return 0x100
def hz(data,mode):
 offset=hA(mode)
 return"".join(chr(offset+byte)for byte in data)
sb=set("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789'(),-./:? \t\r\n")
def hw(ch,mode):
 if mode=="optional":
  return ch in sb
 return ch.encode("utf-7")==ch.encode("ascii","ignore")and ord(ch)<128
def hy(mapped):
 import base64 as _b64;out=bytearray();i=0
 while i<len(mapped):
  ch=mapped[i]
  if ch=="+":
   out+=b"+-";i+=1
  elif ch in sb:
   out+=ch.encode();i+=1
  else:
   j=i
   while j<len(mapped)and mapped[j]not in sb and mapped[j]!="+":
    j+=1
   raw=mapped[i:j].encode("utf-16-be")
   out+=b"+"+_b64.b64encode(raw).rstrip(b"=")+b"-";i=j
 return bytes(out)
def fw(data,mode):
 mapped=hz(data,mode)
 if mode=="optional":
  return hy(mapped)
 raw=mapped.encode("utf-7")
 if mode=="imap":
  raw=raw.replace(b"/",b",")
 return raw
def la(raw,mode):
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
def dO(data,mode,line_size,eol):
 raw=fw(data,mode);mapped=hz(data,mode)
 direct=sum(1 for ch in mapped if hw(ch,mode));tz=len(mapped)-direct
 starts,terms=la(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 oO=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(direct,tz,len(starts),starts[0]if starts else-1,oO,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,len(terms),tuple(starts),tuple(terms))
 return body,encoded_chars,stats,lines
def hx(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dO(data,alphabet_mode,line_size,eol)
def c4(body,mode,line_size,eol,oo):
 if not body:
  return b""if not oo else None
 qg=[];pos=0
 for idx,ln in enumerate(oo):
  so=body[pos:pos+ln]
  if len(so)!=ln:
   return None
  pos+=ln;qg.append(so)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qg:
  if line_size and len(row)>line_size:
   return None
  if mode not in("basic","optional")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qg)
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
 offset=hA(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=dO(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def po(seq,line_size=64,alphabet_mode="primary",iB=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hr(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nD(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pd=(data_bits+7)//8;data_bytes=dict_bytes+pd
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pd*8-data_bits)).to_bytes(pd,"big")if pd else b""
  else:
   sym=bytes(pd)
  payload=dictionary+sym;byte_pad=pd*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  j3=(f"-----begin {member_name}-----")
  jW=(f"-----end {member_name}-----")
 else:
  j3=(f"-----BEGIN {member_name}-----")
  jW=(f"-----END {member_name}-----")
 j2=j3.encode()+eol;jV=jW.encode()+eol
 sC,lF,stats,lines=hx(payload,alphabet_mode,
  line_size,eol)
 (oq,n2,j9,jM,oO,kW,
  max_line_len,mean_line_len,m4,o9,rU)=stats
 oM=len(lines)
 rc=container_mode in("no_header_footer","header_footer_excluded")
 l0=b""if rc else j2
 l3=b""if rc else jV;body=sC+(eol if lines else b"")
 text=l0+body+l3
 split={"header":0 if rc else 8*len(j3),"header_crlf":0 if
  rc else 8*len(eol),"utf7_body_chars":8*(lF-j9-
  m4),"shift_starts":8*j9,"shift_terminators":8*
  m4,"line_crlfs":8*len(eol)*oO,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if rc else 8*len(jW),
  "footer_crlf":0 if rc else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iD=data_bits;j1=total-iD;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rc:
   if not raw.startswith(j2):
    ok=False
   raw=raw[len(j2):]
   if not raw.endswith(jV):
    ok=False
   raw=raw[:len(raw)-len(jV)]if jV else raw
  h9=raw
  if h9!=body:
   ok=False
  iC=c4(h9,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if iC is None:
   ok=False;iC=b""
  lO=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iC)!=lO:
   ok=False
  if alphabet_mode=="check":
   if len(iC)<4:
    ok=False;iC=b""
   else:
    body,chk=(iC[:-4],iC[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iC=body
  if iC!=payload:
   ok=False
  if len(iC)!=data_bytes:
   ok=False
  fork=iC
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fS=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fS-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lE=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lE+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lE))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+j1/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+j1\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oR=((0,n,"utf7",data_mode,n,8*len(j2),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(j3,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oM,len(j2),lF,oO,byte_pad,len
  (text),lF,oM,j9,len(jV),len(
  jV),len(text),line_size,data_mode,len(j2),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(j3.encode()),tuple(jW.
  encode()),tuple(b"-----END"))
 fields=(("header",len(j2)),("data_bytes",data_bytes),("lines",
  oM),("encoded_chars",lF),("line_breaks",oO),(
  "shift_starts",j9),("text_bytes",len(text)),("direct_count",
  oq),("shifted_count",n2),("first_shift_pos",jM),
  ("max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "shift_terminators",m4),("shift_start_positions",o9),(
  "shift_terminator_positions",rU))
 return{"total":total,"header":j1,"preamble":j1,
  "payload":iD,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oR,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oO,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":j1,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oO,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oO,"archive_pad_bytes":oO,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oM,lF,oO,lF),
  "trailer_hex":(tuple(jV),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(j2),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(j2),"main_block":len
  (j2),"file_block":len(j2),"archive_block_bytes":len(
  j2)+len(jV),"dir_offset":len(j2),
  "dir_length":oM,"offsets":(len(j2),),"header_bytes":
  j2,"utf7_text":text,"shift_chars":j9,"utf7_data":
  payload,"utf7_encoded":sC}
def hv(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("xesc","chrprint"):
  return 0
 return 0x100
def hu(byte,mode):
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
def fv(data,mode):
 return"".join(hu(byte,mode)for byte in data).encode("ascii")
def k9(raw,mode):
 hexset=set(b"0123456789ABCDEFabcdef");dist=[0]*16;esc=0;first= -1;oc=0;i=0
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
    oc+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 nx=raw.count(92);u_count=raw.count(117)+raw.count(85)
 if mode=="chrprint":
  u_count=esc
 elif mode in("xesc","html"):
  u_count=0
 other=len(raw)-nx-u_count-oc
 return(nx,u_count,esc,first,oc,tuple(dist),other)
def dN(data,mode,line_size,eol):
 raw=fv(data,mode)
 (nx,u_count,esc,first,oc,dist,other)=k9(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 oO=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(nx,u_count,esc,first,oO,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oc,
  dist,other)
 return body,encoded_chars,stats,lines
def ht(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dN(data,alphabet_mode,line_size,eol)
def cZ(body,mode,line_size,eol,oo):
 if not body:
  return b""if not oo else None
 qg=[];pos=0
 for idx,ln in enumerate(oo):
  so=body[pos:pos+ln]
  if len(so)!=ln:
   return None
  pos+=ln;qg.append(so)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qg:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qg)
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
 back=bytes(out);again,_c,_s,_l=dN(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def pm(seq,line_size=64,alphabet_mode="primary",iB=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hr(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nD(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pd=(data_bits+7)//8;data_bytes=dict_bytes+pd
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pd*8-data_bits)).to_bytes(pd,"big")if pd else b""
  else:
   sym=bytes(pd)
  payload=dictionary+sym;byte_pad=pd*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  j3=(f"-----begin {member_name}-----")
  jW=(f"-----end {member_name}-----")
 else:
  j3=(f"-----BEGIN {member_name}-----")
  jW=(f"-----END {member_name}-----")
 j2=j3.encode()+eol;jV=jW.encode()+eol
 sC,lF,stats,lines=ht(payload,alphabet_mode,
  line_size,eol)
 (oq,n2,j9,jM,oO,kW,
  max_line_len,mean_line_len,m4,o9,rU)=stats
 oM=len(lines)
 rc=container_mode in("no_header_footer","header_footer_excluded")
 l0=b""if rc else j2
 l3=b""if rc else jV;body=sC+(eol if lines else b"")
 text=l0+body+l3
 split={"header":0 if rc else 8*len(j3),"header_crlf":0 if
  rc else 8*len(eol),"backslash_chars":8*oq,"u_chars":8*
  n2,"hex_digit_chars":8*m4,"other_body_chars":8*rU,
  "line_crlfs":8*len(eol)*oO,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if rc else 8*len(jW),"footer_crlf":0 if
  rc else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iD=data_bits;j1=total-iD;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rc:
   if not raw.startswith(j2):
    ok=False
   raw=raw[len(j2):]
   if not raw.endswith(jV):
    ok=False
   raw=raw[:len(raw)-len(jV)]if jV else raw
  h9=raw
  if h9!=body:
   ok=False
  iC=cZ(h9,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if iC is None:
   ok=False;iC=b""
  lO=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iC)!=lO:
   ok=False
  if alphabet_mode=="check":
   if len(iC)<4:
    ok=False;iC=b""
   else:
    body,chk=(iC[:-4],iC[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iC=body
  if iC!=payload:
   ok=False
  if len(iC)!=data_bytes:
   ok=False
  fork=iC
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fS=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fS-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lE=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lE+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lE))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+j1/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+j1\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oR=((0,n,"uesc",data_mode,n,8*len(j2),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(j3,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oM,len(j2),lF,oO,byte_pad,len
  (text),lF,oM,j9,len(jV),len(
  jV),len(text),line_size,data_mode,len(j2),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(j3.encode()),tuple(jW.
  encode()),tuple(b"-----END"))
 fields=(("header",len(j2)),("data_bytes",data_bytes),("lines",
  oM),("encoded_chars",lF),("line_breaks",oO),(
  "escape_count",j9),("text_bytes",len(text)),("backslash_count"
  ,oq),("u_count",n2),("first_escape_pos",jM),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",m4),("hex_digit_distribution",o9),(
  "other_body_chars",rU))
 return{"total":total,"header":j1,"preamble":j1,
  "payload":iD,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oR,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oO,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":j1,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oO,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oO,"archive_pad_bytes":oO,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oM,lF,oO,lF),
  "trailer_hex":(tuple(jV),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(j2),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(j2),"main_block":len
  (j2),"file_block":len(j2),"archive_block_bytes":len(
  j2)+len(jV),"dir_offset":len(j2),
  "dir_length":oM,"offsets":(len(j2),),"header_bytes":
  j2,"uesc_text":text,"escape_chars":j9,"uesc_data":
  payload,"uesc_encoded":sC}
def he(byte,mode):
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
def fm(data,mode):
 return"".join(he(byte,mode)for byte in data).encode("ascii")
def f7(mode):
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
def kY(raw,mode):
 dist=[0]*16;ent=0;first= -1;oc=0;amp=0;hash_count=0;x_count=0;semi=0
 pat=f7(mode);i=0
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
     oc+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-amp-hash_count-x_count-oc-semi
 return(amp,hash_count,ent,first,oc,tuple(dist),other,x_count,semi
  )
def dE(data,mode,line_size,eol):
 raw=fm(data,mode)
 (amp,hash_count,ent,first,oc,dist,other,x_count,semi)=kY(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 oO=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(amp,hash_count,ent,first,oO,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oc,dist,
  other,x_count,semi)
 return body,encoded_chars,stats,lines
def hd(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dE(data,alphabet_mode,line_size,eol)
def cS(body,mode,line_size,eol,oo):
 if not body:
  return b""if not oo else None
 qg=[];pos=0
 for idx,ln in enumerate(oo):
  so=body[pos:pos+ln]
  if len(so)!=ln:
   return None
  pos+=ln;qg.append(so)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qg:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","css")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qg)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=f7(mode)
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
 back=bytes(out);again,_c,_s,_l=dE(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def ob(seq,line_size=64,alphabet_mode="primary",iB=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hr(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nD(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pd=(data_bits+7)//8;data_bytes=dict_bytes+pd
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pd*8-data_bits)).to_bytes(pd,"big")if pd else b""
  else:
   sym=bytes(pd)
  payload=dictionary+sym;byte_pad=pd*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  j3=(f"-----begin {member_name}-----")
  jW=(f"-----end {member_name}-----")
 else:
  j3=(f"-----BEGIN {member_name}-----")
  jW=(f"-----END {member_name}-----")
 j2=j3.encode()+eol;jV=jW.encode()+eol
 sC,lF,stats,lines=hd(payload,alphabet_mode,
  line_size,eol)
 (oq,n2,j9,jM,oO,kW,
  max_line_len,mean_line_len,m4,o9,rU,x_count,
  mV)=stats
 oM=len(lines)
 rc=container_mode in("no_header_footer","header_footer_excluded")
 l0=b""if rc else j2
 l3=b""if rc else jV;body=sC+(eol if lines else b"")
 text=l0+body+l3
 split={"header":0 if rc else 8*len(j3),"header_crlf":0 if
  rc else 8*len(eol),"ampersand_chars":8*oq,"hash_chars":8*
  n2,"x_chars":8*x_count,"hex_digit_chars":8*m4,
  "semicolon_chars":8*mV,"other_body_chars":8*rU,
  "line_crlfs":8*len(eol)*oO,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if rc else 8*len(jW),"footer_crlf":0 if
  rc else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iD=data_bits;j1=total-iD;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rc:
   if not raw.startswith(j2):
    ok=False
   raw=raw[len(j2):]
   if not raw.endswith(jV):
    ok=False
   raw=raw[:len(raw)-len(jV)]if jV else raw
  h9=raw
  if h9!=body:
   ok=False
  iC=cS(h9,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if iC is None:
   ok=False;iC=b""
  lO=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iC)!=lO:
   ok=False
  if alphabet_mode=="check":
   if len(iC)<4:
    ok=False;iC=b""
   else:
    body,chk=(iC[:-4],iC[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iC=body
  if iC!=payload:
   ok=False
  if len(iC)!=data_bytes:
   ok=False
  fork=iC
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fS=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fS-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lE=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lE+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lE))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+j1/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+j1\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oR=((0,n,"hent",data_mode,n,8*len(j2),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(j3,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oM,len(j2),lF,oO,byte_pad,len
  (text),lF,oM,j9,len(jV),len(
  jV),len(text),line_size,data_mode,len(j2),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(j3.encode()),tuple(jW.
  encode()),tuple(b"-----END"))
 fields=(("header",len(j2)),("data_bytes",data_bytes),("lines",
  oM),("encoded_chars",lF),("line_breaks",oO),(
  "entity_count",j9),("text_bytes",len(text)),("ampersand_count"
  ,oq),("hash_count",n2),("first_entity_pos",jM),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",m4),("hex_digit_distribution",o9),(
  "other_body_chars",rU),("x_count",x_count),("semicolon_count",
  mV),("body_chars",lF))
 return{"total":total,"header":j1,"preamble":j1,
  "payload":iD,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oR,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oO,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":j1,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oO,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oO,"archive_pad_bytes":oO,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oM,lF,oO,lF),
  "trailer_hex":(tuple(jV),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(j2),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(j2),"main_block":len
  (j2),"file_block":len(j2),"archive_block_bytes":len(
  j2)+len(jV),"dir_offset":len(j2),
  "dir_length":oM,"offsets":(len(j2),),"header_bytes":
  j2,"hent_text":text,"entity_chars":j9,"hent_data":
  payload,"hent_encoded":sC}
def i4(byte,mode):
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
def f2(data,mode):
 return"".join(i4(byte,mode)for byte in data).encode("ascii")
def hc(mode):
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
def nm(raw,mode):
 dist=[0]*16;ent=0;first= -1;oc=0;nx=0;sS=0;space=0
 pat=hc(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);nx+=token.count(92);space+=token.count(32)
   digits=m.group(1);lead=len(digits)-len(digits.lstrip(b"0"));sS+=lead
   for c in digits:
    oc+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-nx-oc-space
 return(nx,sS,ent,first,oc,tuple(dist),other,space,
  oc-sS)
def ef(data,mode,line_size,eol):
 raw=f2(data,mode)
 (nx,sS,ent,first,oc,dist,other,space,rC)=nm(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 oO=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(nx,sS,ent,first,oO,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oc,
  dist,other,space,rC)
 return body,encoded_chars,stats,lines
def i3(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return ef(data,alphabet_mode,line_size,eol)
def dB(body,mode,line_size,eol,oo):
 if not body:
  return b""if not oo else None
 qg=[];pos=0
 for idx,ln in enumerate(oo):
  so=body[pos:pos+ln]
  if len(so)!=ln:
   return None
  pos+=ln;qg.append(so)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qg:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","minimal","hex4","hex5","hex6space")and row[-
   1:]in(b" ",b"\t"):
   return None
 text=b"".join(qg)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=hc(mode)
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
 back=bytes(out);again,_c,_s,_l=ef(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def qk(seq,line_size=64,alphabet_mode="primary",iB=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hr(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nD(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pd=(data_bits+7)//8;data_bytes=dict_bytes+pd
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pd*8-data_bits)).to_bytes(pd,"big")if pd else b""
  else:
   sym=bytes(pd)
  payload=dictionary+sym;byte_pad=pd*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  j3=(f"-----begin {member_name}-----")
  jW=(f"-----end {member_name}-----")
 else:
  j3=(f"-----BEGIN {member_name}-----")
  jW=(f"-----END {member_name}-----")
 j2=j3.encode()+eol;jV=jW.encode()+eol
 sC,lF,stats,lines=i3(payload,alphabet_mode,
  line_size,eol)
 (oq,n2,j9,jM,oO,kW,
  max_line_len,mean_line_len,m4,o9,rU,x_count,
  mV)=stats
 oM=len(lines)
 rc=container_mode in("no_header_footer","header_footer_excluded")
 l0=b""if rc else j2
 l3=b""if rc else jV;body=sC+(eol if lines else b"")
 text=l0+body+l3
 split={"header":0 if rc else 8*len(j3),"header_crlf":0 if
  rc else 8*len(eol),"backslash_chars":8*oq,
  "leading_zero_hex_digit_chars":8*n2,"other_hex_digit_chars":8*
  mV,"space_chars":8*x_count,"other_body_chars":8*rU,
  "line_crlfs":8*len(eol)*oO,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if rc else 8*len(jW),"footer_crlf":0 if
  rc else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iD=data_bits;j1=total-iD;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rc:
   if not raw.startswith(j2):
    ok=False
   raw=raw[len(j2):]
   if not raw.endswith(jV):
    ok=False
   raw=raw[:len(raw)-len(jV)]if jV else raw
  h9=raw
  if h9!=body:
   ok=False
  iC=dB(h9,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if iC is None:
   ok=False;iC=b""
  lO=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iC)!=lO:
   ok=False
  if alphabet_mode=="check":
   if len(iC)<4:
    ok=False;iC=b""
   else:
    body,chk=(iC[:-4],iC[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iC=body
  if iC!=payload:
   ok=False
  if len(iC)!=data_bytes:
   ok=False
  fork=iC
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fS=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fS-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lE=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lE+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lE))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+j1/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+j1\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oR=((0,n,"css",data_mode,n,8*len(j2),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(j3,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oM,len(j2),lF,oO,byte_pad,len
  (text),lF,oM,j9,len(jV),len(
  jV),len(text),line_size,data_mode,len(j2),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(j3.encode()),tuple(jW.
  encode()),tuple(b"-----END"))
 fields=(("header",len(j2)),("data_bytes",data_bytes),("lines",
  oM),("encoded_chars",lF),("line_breaks",oO),(
  "escape_count",j9),("text_bytes",len(text)),("backslash_count"
  ,oq),("leading_zero_hex_digit_count",n2),(
  "first_escape_pos",jM),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",m4),(
  "hex_digit_distribution",o9),("other_body_chars",rU),(
  "space_count",x_count),("other_hex_digit_count",mV),(
  "body_chars",lF))
 return{"total":total,"header":j1,"preamble":j1,
  "payload":iD,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oR,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oO,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":j1,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oO,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oO,"archive_pad_bytes":oO,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oM,lF,oO,lF),
  "trailer_hex":(tuple(jV),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(j2),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(j2),"main_block":len
  (j2),"file_block":len(j2),"archive_block_bytes":len(
  j2)+len(jV),"dir_offset":len(j2),
  "dir_length":oM,"offsets":(len(j2),),"header_bytes":
  j2,"css_text":text,"escape_chars":j9,"css_data":
  payload,"css_encoded":sC}
def k2(byte,mode):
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
def hh(data,mode):
 return"".join(k2(byte,mode)for byte in data).encode("ascii")
def i7(mode):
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
def pW(raw,mode):
 dist=[0]*16;ent=0;first= -1;oc=0;nx=0;u_count=0;brace=0;n4=0
 pat=i7(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);nx+=token.count(92);u_count+=token.count(117)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    n4+=1
   for c in digits:
    oc+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-nx-u_count-brace-oc
 return(nx,u_count,ent,first,oc,tuple(dist),other,brace,
  n4)
def fn(data,mode,line_size,eol):
 raw=hh(data,mode)
 (nx,u_count,ent,first,oc,dist,other,brace,n4)=pW(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 oO=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(nx,u_count,ent,first,oO,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oc,
  dist,other,brace,n4)
 return body,encoded_chars,stats,lines
def k1(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return fn(data,alphabet_mode,line_size,eol)
def em(body,mode,line_size,eol,oo):
 if not body:
  return b""if not oo else None
 qg=[];pos=0
 for idx,ln in enumerate(oo):
  so=body[pos:pos+ln]
  if len(so)!=ln:
   return None
  pos+=ln;qg.append(so)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qg:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qg)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=i7(mode)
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
 back=bytes(out);again,_c,_s,_l=fn(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def sQ(seq,line_size=64,alphabet_mode="primary",iB=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hr(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nD(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pd=(data_bits+7)//8;data_bytes=dict_bytes+pd
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pd*8-data_bits)).to_bytes(pd,"big")if pd else b""
  else:
   sym=bytes(pd)
  payload=dictionary+sym;byte_pad=pd*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  j3=(f"-----begin {member_name}-----")
  jW=(f"-----end {member_name}-----")
 else:
  j3=(f"-----BEGIN {member_name}-----")
  jW=(f"-----END {member_name}-----")
 j2=j3.encode()+eol;jV=jW.encode()+eol
 sC,lF,stats,lines=k1(payload,alphabet_mode,
  line_size,eol)
 (oq,n2,j9,jM,oO,kW,
  max_line_len,mean_line_len,m4,o9,rU,x_count,
  mV)=stats
 oM=len(lines)
 rc=container_mode in("no_header_footer","header_footer_excluded")
 l0=b""if rc else j2
 l3=b""if rc else jV;body=sC+(eol if lines else b"")
 text=l0+body+l3
 split={"header":0 if rc else 8*len(j3),"header_crlf":0 if
  rc else 8*len(eol),"backslash_chars":8*oq,"u_chars":8*
  n2,"brace_chars":8*x_count,"hex_digit_chars":8*m4,
  "other_body_chars":8*rU,"line_crlfs":8*len(eol)*oO,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if rc else 8*
  len(jW),"footer_crlf":0 if rc else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iD=data_bits;j1=total-iD;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rc:
   if not raw.startswith(j2):
    ok=False
   raw=raw[len(j2):]
   if not raw.endswith(jV):
    ok=False
   raw=raw[:len(raw)-len(jV)]if jV else raw
  h9=raw
  if h9!=body:
   ok=False
  iC=em(h9,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if iC is None:
   ok=False;iC=b""
  lO=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iC)!=lO:
   ok=False
  if alphabet_mode=="check":
   if len(iC)<4:
    ok=False;iC=b""
   else:
    body,chk=(iC[:-4],iC[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iC=body
  if iC!=payload:
   ok=False
  if len(iC)!=data_bytes:
   ok=False
  fork=iC
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fS=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fS-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lE=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lE+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lE))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+j1/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+j1\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oR=((0,n,"js",data_mode,n,8*len(j2),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(j3,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oM,len(j2),lF,oO,byte_pad,len
  (text),lF,oM,j9,len(jV),len(
  jV),len(text),line_size,data_mode,len(j2),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(j3.encode()),tuple(jW.
  encode()),tuple(b"-----END"))
 fields=(("header",len(j2)),("data_bytes",data_bytes),("lines",
  oM),("encoded_chars",lF),("line_breaks",oO),(
  "escape_count",j9),("text_bytes",len(text)),("backslash_count"
  ,oq),("u_count",n2),("first_escape_pos",jM),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",m4),("hex_digit_distribution",o9),(
  "other_body_chars",rU),("brace_count",x_count),(
  "first_hex_digit_one_count",mV),("body_chars",lF))
 return{"total":total,"header":j1,"preamble":j1,
  "payload":iD,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oR,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oO,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":j1,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oO,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oO,"archive_pad_bytes":oO,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oM,lF,oO,lF),
  "trailer_hex":(tuple(jV),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(j2),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(j2),"main_block":len
  (j2),"file_block":len(j2),"archive_block_bytes":len(
  j2)+len(jV),"dir_offset":len(j2),
  "dir_length":oM,"offsets":(len(j2),),"header_bytes":
  j2,"js_text":text,"escape_chars":j9,"js_data":payload
  ,"js_encoded":sC}
def ge(byte,mode):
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
def ev(data,mode):
 return"".join(ge(byte,mode)for byte in data).encode("ascii")
def ft(mode):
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
def jb(raw,mode):
 dist=[0]*16;ent=0;first= -1;oc=0;nx=0;x_count=0;brace=0;n4=0
 pat=ft(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);nx+=token.count(92);x_count+=token.count(120)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    n4+=1
   for c in digits:
    oc+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-nx-x_count-brace-oc
 return(nx,x_count,ent,first,oc,tuple(dist),other,brace,
  n4)
def cW(data,mode,line_size,eol):
 raw=ev(data,mode)
 (nx,x_count,ent,first,oc,dist,other,brace,n4)=jb(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 oO=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(nx,x_count,ent,first,oO,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oc,
  dist,other,brace,n4)
 return body,encoded_chars,stats,lines
def gd(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cW(data,alphabet_mode,line_size,eol)
def cE(body,mode,line_size,eol,oo):
 if not body:
  return b""if not oo else None
 qg=[];pos=0
 for idx,ln in enumerate(oo):
  so=body[pos:pos+ln]
  if len(so)!=ln:
   return None
  pos+=ln;qg.append(so)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qg:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qg)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=ft(mode)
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
 back=bytes(out);again,_c,_s,_l=cW(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def mS(seq,line_size=64,alphabet_mode="primary",iB=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hr(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nD(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pd=(data_bits+7)//8;data_bytes=dict_bytes+pd
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pd*8-data_bits)).to_bytes(pd,"big")if pd else b""
  else:
   sym=bytes(pd)
  payload=dictionary+sym;byte_pad=pd*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  j3=(f"-----begin {member_name}-----")
  jW=(f"-----end {member_name}-----")
 else:
  j3=(f"-----BEGIN {member_name}-----")
  jW=(f"-----END {member_name}-----")
 j2=j3.encode()+eol;jV=jW.encode()+eol
 sC,lF,stats,lines=gd(payload,alphabet_mode,
  line_size,eol)
 (oq,n2,j9,jM,oO,kW,
  max_line_len,mean_line_len,m4,o9,rU,x_count,
  mV)=stats
 oM=len(lines)
 rc=container_mode in("no_header_footer","header_footer_excluded")
 l0=b""if rc else j2
 l3=b""if rc else jV;body=sC+(eol if lines else b"")
 text=l0+body+l3
 split={"header":0 if rc else 8*len(j3),"header_crlf":0 if
  rc else 8*len(eol),"backslash_chars":8*oq,"x_chars":8*
  n2,"brace_chars":8*x_count,"hex_digit_chars":8*m4,
  "other_body_chars":8*rU,"line_crlfs":8*len(eol)*oO,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if rc else 8*
  len(jW),"footer_crlf":0 if rc else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iD=data_bits;j1=total-iD;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rc:
   if not raw.startswith(j2):
    ok=False
   raw=raw[len(j2):]
   if not raw.endswith(jV):
    ok=False
   raw=raw[:len(raw)-len(jV)]if jV else raw
  h9=raw
  if h9!=body:
   ok=False
  iC=cE(h9,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if iC is None:
   ok=False;iC=b""
  lO=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iC)!=lO:
   ok=False
  if alphabet_mode=="check":
   if len(iC)<4:
    ok=False;iC=b""
   else:
    body,chk=(iC[:-4],iC[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iC=body
  if iC!=payload:
   ok=False
  if len(iC)!=data_bytes:
   ok=False
  fork=iC
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fS=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fS-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lE=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lE+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lE))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+j1/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+j1\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oR=((0,n,"regex",data_mode,n,8*len(j2),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(j3,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oM,len(j2),lF,oO,byte_pad,len
  (text),lF,oM,j9,len(jV),len(
  jV),len(text),line_size,data_mode,len(j2),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(j3.encode()),tuple(jW.
  encode()),tuple(b"-----END"))
 fields=(("header",len(j2)),("data_bytes",data_bytes),("lines",
  oM),("encoded_chars",lF),("line_breaks",oO),(
  "escape_count",j9),("text_bytes",len(text)),("backslash_count"
  ,oq),("x_count",n2),("first_escape_pos",jM),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",m4),("hex_digit_distribution",o9),(
  "other_body_chars",rU),("brace_count",x_count),(
  "first_hex_digit_one_count",mV),("body_chars",lF))
 return{"total":total,"header":j1,"preamble":j1,
  "payload":iD,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oR,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oO,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":j1,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oO,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oO,"archive_pad_bytes":oO,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oM,lF,oO,lF),
  "trailer_hex":(tuple(jV),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(j2),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(j2),"main_block":len
  (j2),"file_block":len(j2),"archive_block_bytes":len(
  j2)+len(jV),"dir_offset":len(j2),
  "dir_length":oM,"offsets":(len(j2),),"header_bytes":
  j2,"regex_text":text,"escape_chars":j9,"regex_data":
  payload,"regex_encoded":sC}
e4={}
def r8(n):
 if n<0x80:
  return 1
 if n<0x4000:
  return 2
 if n<0x200000:
  return 3
 if n<0x10000000:
  return 4
 return min(9,5+(max(0,n.bit_length()-28)+7)//8)
def g4(packed_bytes,n,coder="lzma2",oK="identifiers",bcj
 =False,jO=False,files=1,folders=None,gz=None,
 ic=None):
 if folders is None:
  folders=1;gz=[packed_bytes];ic=[n]
 pack=(1+r8(0)+r8(folders)+1+sum(r8(x)for x in
  gz)+1+1+4*folders+1)
 if coder=="lzma1":
  hV=1+3+r8(5)+5
 elif coder=="copy":
  hV=1+1
 else:
  hV=1+1+r8(1)+1
 if bcj:
  hV+=1+4
 unpack=(1+1+r8(folders)+1+folders*(r8(2 if bcj else 1)+
  hV)+1+sum(r8(x)for x in ic)+(r8(n)if bcj
  else 0)+1+1+4*folders+1)
 if oK=="none":
  name_prop=0;name_bytes=0
 elif oK=="x":
  name_bytes=4;name_prop=1+r8(1+4*files)+1+4*files
 else:
  name_bytes=24;name_prop=1+r8(1+24*files)+1+24*files
 lV=(1+r8(files)+name_prop+(32 if jO else 0)+1)
 total=1+1+pack+unpack+1+lV+1
 return{"bytes":total,"pack":pack,"unpack":unpack,"files":lV,
  "name_bytes":name_bytes,"name_prop":name_prop}
def kx(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,kE=False,rz=4,coder="lzma2",
 container_mode="primary",oK="identifiers",solid=None,bcj=False,
 jO=False):
 seq=list(seq);n=len(seq);distinct=hr(set(seq));v=len(distinct)
 wlit=max(1,nD(v))if v else 0
 nV=chunk_size if coder=="lzma2"else max(1,n)
 lx=[seq[i:i+nV]for i in range(0,n,nV)]if n else[];elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;d8=0
 lit_bits=rep_bits=exp_bits=0;uncomp_bits=0;eM=0;iA=0
 packed_bits=0;lE=0;decoded=[];ok=True;gz=[]
 for ci,chunk in enumerate(lx):
  base=ci*nV;m=len(chunk)
  if coder=="copy":
   payload=m*wlit;pad=(-payload)%8;j1=0;counts["uncompressed_chunk"]+=1
   lE+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    lE))
   element_bases.append(payload)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   uncomp_bits+=payload;iA+=pad;packed_bits+=payload+pad
   gz.append((payload+pad)//8)
   per_chunk.append((ci,m,"copy","copy",0,j1,payload,pad,0))
   decoded.extend(chunk)
   continue
  raw=[];i=0
  while i<m:
   ell,d=k4(chunk,i,window,max_len,overlap,kE)
   h7=ell<min_match
   if lazy and not h7 and i+1<m:
    qw,_dn=k4(chunk,i+1,window,max_len,overlap,kE)
    if qw>=ell+1:
     h7=True
   if h7:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[1,1,1,1]if rz>0 else[];tokens=[];m5=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=2+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    qQ=nD(ell)
    if rz>0 and arg in ring:
     slot=ring.index(arg);charge=4+qQ;tkind="rep_match"
    else:
     slot= -1;charge=20+qQ;tkind="explicit_match"
    if rz>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[rz:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   m5+=charge
  if coder=="lzma1":
   choice="lzma";j1=0;payload=m5+32;pad=(-payload)%8;tw=0
   reset="lzma1"
  else:
   ir=m5+32;q2=(-ir)%8;fW=m*wlit
   m8=(-fW)%8
   if 48+ir+q2<=24+fW+m8:
    choice="lzma"
   else:
    choice="uncompressed"
   tw=(24+fW+m8-(48+ir+q2))
   if choice=="lzma":
    j1=48;payload=ir;pad=q2;reset="dict+state+props"
   else:
    j1=24;payload=fW;pad=m8;reset="uncompressed"
    tw= -tw
  chunk_headers+=j1;iA+=pad;packed_bits+=j1+payload+pad
  gz.append((j1+payload+pad+8)//8 if solid==
   "nonsolid"else 0)
  counts[choice+"_chunk"]+=1
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   j1,payload,pad,tw))
  if choice=="lzma":
   d8+=m5;eM+=32
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1
    if tkind=="literal":
     lit_bits+=charge
    elif tkind=="rep_match":
     rep_bits+=charge
    else:
     exp_bits+=charge
    lE+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,lE))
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
   uncomp_bits+=payload;lE+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    lE))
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
 if solid=="nonsolid"and len(lx)>1:
  end_control=8*len(lx)
 packed_bits+=end_control;packed_bytes=packed_bits//8;files=1
 if solid in("solid","nonsolid"):
  files=max(1,-(-n//4096))if n else 1
 if solid=="nonsolid":
  meta=g4(packed_bytes,n,coder=coder,oK=oK,bcj=
   bcj,jO=jO,files=files,folders=len(lx)or 1,
   gz=gz or[0],ic=[len(c)for c in
   lx]or[0])
 else:
  meta=g4(packed_bytes,n,coder=coder,oK=oK,bcj=
   bcj,jO=jO,files=files)
 signature=256;gJ=8*meta["bytes"]
 if container_mode=="encoded_header":
  sK=meta["bytes"];gC=24+8*sK+8
  enc=g4(gC//8,sK);nY=1+enc["pack"]+enc["unpack"]+1
  gJ=8*nY+gC
  meta=dict(meta,bytes=nY,encoded_header_packed=gC)
 elif container_mode=="no_signature":
  signature=0
 elif container_mode=="no_metadata":
  gJ=0
 elif container_mode=="no_container":
  signature=0;gJ=0
 gX=d8+uncomp_bits
 split={"signature":signature,"metadata":gJ,"chunk_headers":
  chunk_headers,"tokens":gX,"end_marker":eM,
  "padding":iA,"end_control":end_control}
 total=sum(split.values());payload=gX+eM;header=total-payload
 fixed=total-gX
 if n:
  per=fixed/n
  for t in range(n):
   allocated[t]+=per
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(lx),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"packed_bits":packed_bits,"packed_bytes":
  packed_bytes,"metadata":meta,"lit_bits":lit_bits,"rep_bits":rep_bits,
  "exp_bits":exp_bits,"uncomp_bits":uncomp_bits,"files":files,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
e4={}
def gg(byte,mode):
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
def ew(data,mode):
 return"".join(gg(byte,mode)for byte in data).encode("ascii")
def fu(mode):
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
def jc(raw,mode):
 dist=[0]*16;ent=0;first= -1;oc=0;dollar=0;quote=0;nx=0;u_count=0
 zero=0;one=0;pat=fu(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);nx+=token.count(92);u_count+=token.count(117)
   rest=token.replace(digits,b"",1);zero+=rest.count(48);one+=rest.count(49)
   for c in digits:
    oc+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-nx-u_count-zero-one-oc
 return(dollar,quote,nx,u_count,zero,one,ent,first,oc,tuple
  (dist),other)
def cX(data,mode,line_size,eol):
 raw=ew(data,mode)
 (dollar,quote,nx,u_count,zero,one,ent,first,oc,dist,other)\
  =jc(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 oO=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,nx,u_count,zero,one,ent,first,oO,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,oc,dist,other)
 return body,encoded_chars,stats,lines
def gf(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cX(data,alphabet_mode,line_size,eol)
def cF(body,mode,line_size,eol,oo):
 if not body:
  return b""if not oo else None
 qg=[];pos=0
 for idx,ln in enumerate(oo):
  so=body[pos:pos+ln]
  if len(so)!=ln:
   return None
  pos+=ln;qg.append(so)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qg:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qg)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=fu(mode)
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
 back=bytes(out);again,_c,_s,_l=cX(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def mX(seq,line_size=64,alphabet_mode="primary",iB=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hr(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nD(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pd=(data_bits+7)//8;data_bytes=dict_bytes+pd
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pd*8-data_bits)).to_bytes(pd,"big")if pd else b""
  else:
   sym=bytes(pd)
  payload=dictionary+sym;byte_pad=pd*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  j3=(f"-----begin {member_name}-----")
  jW=(f"-----end {member_name}-----")
 else:
  j3=(f"-----BEGIN {member_name}-----")
  jW=(f"-----END {member_name}-----")
 j2=j3.encode()+eol;jV=jW.encode()+eol
 sC,lF,stats,lines=gf(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,oq,u_count,zero_count,one_count,
  j9,jM,oO,kW,max_line_len,mean_line_len
  ,m4,o9,rU)=stats
 oM=len(lines)
 rc=container_mode in("no_header_footer","header_footer_excluded")
 l0=b""if rc else j2
 l3=b""if rc else jV;body=sC+(eol if lines else b"")
 text=l0+body+l3
 split={"header":0 if rc else 8*len(j3),"header_crlf":0 if
  rc else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*oq,"u_chars":8*u_count,
  "zero_chars":8*zero_count,"one_chars":8*one_count,"hex_digit_chars":8*
  m4,"other_body_chars":8*rU,"line_crlfs":8*len(eol)*
  oO,"final_crlf":8*len(eol)if lines else 0,"footer":0 if rc
  else 8*len(jW),"footer_crlf":0 if rc else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iD=data_bits;j1=total-iD;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rc:
   if not raw.startswith(j2):
    ok=False
   raw=raw[len(j2):]
   if not raw.endswith(jV):
    ok=False
   raw=raw[:len(raw)-len(jV)]if jV else raw
  h9=raw
  if h9!=body:
   ok=False
  iC=cF(h9,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if iC is None:
   ok=False;iC=b""
  lO=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iC)!=lO:
   ok=False
  if alphabet_mode=="check":
   if len(iC)<4:
    ok=False;iC=b""
   else:
    body,chk=(iC[:-4],iC[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iC=body
  if iC!=payload:
   ok=False
  if len(iC)!=data_bytes:
   ok=False
  fork=iC
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fS=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fS-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lE=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lE+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lE))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+j1/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+j1\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oR=((0,n,"shell",data_mode,n,8*len(j2),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(j3,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oM,len(j2),lF,oO,byte_pad,len
  (text),lF,oM,j9,len(jV),len(
  jV),len(text),line_size,data_mode,len(j2),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(j3.encode()),tuple(jW.
  encode()),tuple(b"-----END"))
 fields=(("header",len(j2)),("data_bytes",data_bytes),("lines",
  oM),("encoded_chars",lF),("line_breaks",oO),(
  "escape_count",j9),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",oq)
  ,("u_count",u_count),("zero_count",zero_count),("one_count",one_count),
  ("first_escape_pos",jM),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",m4),(
  "hex_digit_distribution",o9),("other_body_chars",rU),(
  "body_chars",lF))
 return{"total":total,"header":j1,"preamble":j1,
  "payload":iD,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oR,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oO,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":j1,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oO,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oO,"archive_pad_bytes":oO,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oM,lF,oO,lF),
  "trailer_hex":(tuple(jV),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(j2),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(j2),"main_block":len
  (j2),"file_block":len(j2),"archive_block_bytes":len(
  j2)+len(jV),"dir_offset":len(j2),
  "dir_length":oM,"offsets":(len(j2),),"header_bytes":
  j2,"shell_text":text,"escape_chars":j9,"shell_data":
  payload,"shell_encoded":sC}
g7=("primary","boundary","check","minimal","twodigit",
 "chrprint")
def gb(byte,mode):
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
def en(data,mode):
 return"".join(gb(byte,mode)for byte in data).encode("ascii")
def fo(mode):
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
def i8(raw,mode):
 mM=mode in g7;dist=[0]*(8 if mM else 16);ent=0;first= -1
 dollar=0;quote=0;nx=0;u_count=0;x_count=0;ke=0;oc=0
 pat=fo(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);nx+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if mM:
    ke+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oc+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-nx-u_count-x_count-ke-oc
 return(dollar,quote,nx,u_count,x_count,ke,ent,first,
  oc,tuple(dist),other)
def cT(data,mode,line_size,eol):
 raw=en(data,mode)
 (dollar,quote,nx,u_count,x_count,ke,ent,first,oc,
  dist,other)=i8(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=gb(byte,mode).encode("ascii")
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
 oO=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,nx,u_count,x_count,ke,ent,first,
  oO,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,oc,dist,other)
 return body,encoded_chars,stats,lines
def ga(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cT(data,alphabet_mode,line_size,eol)
def cz(body,mode,line_size,eol,oo):
 if not body:
  return b""if not oo else None
 qg=[];pos=0
 for idx,ln in enumerate(oo):
  so=body[pos:pos+ln]
  if len(so)!=ln:
   return None
  pos+=ln;qg.append(so)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qg:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qg)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=fo(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in g7:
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
 back=bytes(out);again,_c,_s,_l=cT(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def mL(seq,line_size=64,alphabet_mode="primary",iB=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hr(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nD(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pd=(data_bits+7)//8;data_bytes=dict_bytes+pd
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pd*8-data_bits)).to_bytes(pd,"big")if pd else b""
  else:
   sym=bytes(pd)
  payload=dictionary+sym;byte_pad=pd*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  j3=(f"-----begin {member_name}-----")
  jW=(f"-----end {member_name}-----")
 else:
  j3=(f"-----BEGIN {member_name}-----")
  jW=(f"-----END {member_name}-----")
 j2=j3.encode()+eol;jV=jW.encode()+eol
 sC,lF,stats,lines=ga(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,oq,u_count,x_count,octal_digit_count,
  j9,jM,oO,kW,max_line_len,mean_line_len
  ,m4,o9,rU)=stats
 oM=len(lines)
 rc=container_mode in("no_header_footer","header_footer_excluded")
 l0=b""if rc else j2
 l3=b""if rc else jV;body=sC+(eol if lines else b"")
 text=l0+body+l3
 split={"header":0 if rc else 8*len(j3),"header_crlf":0 if
  rc else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*oq,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  m4,"other_body_chars":8*rU,"line_crlfs":8*len(eol)*
  oO,"final_crlf":8*len(eol)if lines else 0,"footer":0 if rc
  else 8*len(jW),"footer_crlf":0 if rc else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iD=data_bits;j1=total-iD;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rc:
   if not raw.startswith(j2):
    ok=False
   raw=raw[len(j2):]
   if not raw.endswith(jV):
    ok=False
   raw=raw[:len(raw)-len(jV)]if jV else raw
  h9=raw
  if h9!=body:
   ok=False
  iC=cz(h9,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if iC is None:
   ok=False;iC=b""
  lO=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iC)!=lO:
   ok=False
  if alphabet_mode=="check":
   if len(iC)<4:
    ok=False;iC=b""
   else:
    body,chk=(iC[:-4],iC[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iC=body
  if iC!=payload:
   ok=False
  if len(iC)!=data_bytes:
   ok=False
  fork=iC
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fS=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fS-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lE=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lE+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lE))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+j1/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+j1\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oR=((0,n,"octal",data_mode,n,8*len(j2),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(j3,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oM,len(j2),lF,oO,byte_pad,len
  (text),lF,oM,j9,len(jV),len(
  jV),len(text),line_size,data_mode,len(j2),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(j3.encode()),tuple(jW.
  encode()),tuple(b"-----END"))
 fields=(("header",len(j2)),("data_bytes",data_bytes),("lines",
  oM),("encoded_chars",lF),("line_breaks",oO),(
  "escape_count",j9),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",oq)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",jM),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  m4),("digit_distribution",o9),("other_body_chars",
  rU),("body_chars",lF))
 return{"total":total,"header":j1,"preamble":j1,
  "payload":iD,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oR,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oO,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":j1,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oO,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oO,"archive_pad_bytes":oO,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oM,lF,oO,lF),
  "trailer_hex":(tuple(jV),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(j2),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(j2),"main_block":len
  (j2),"file_block":len(j2),"archive_block_bytes":len(
  j2)+len(jV),"dir_offset":len(j2),
  "dir_length":oM,"offsets":(len(j2),),"header_bytes":
  j2,"octal_text":text,"escape_chars":j9,"octal_data":
  payload,"octal_encoded":sC}
dx=("octalesc",)
def i6(byte,mode):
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
def f8(data,mode):
 return"".join(i6(byte,mode)for byte in data).encode("ascii")
def hf(mode):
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
def no(raw,mode):
 mM=mode in dx;dist=[0]*(8 if mM else 16);ent=0
 first= -1;dollar=0;quote=0;nx=0;u_count=0;x_count=0;ke=0;oc=0
 pat=hf(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);nx+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if mM:
    ke+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oc+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-nx-u_count-x_count-ke-oc
 return(dollar,quote,nx,u_count,x_count,ke,ent,first,
  oc,tuple(dist),other)
def ek(data,mode,line_size,eol):
 raw=f8(data,mode)
 (dollar,quote,nx,u_count,x_count,ke,ent,first,oc,
  dist,other)=no(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=i6(byte,mode).encode("ascii")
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
 oO=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,nx,u_count,x_count,ke,ent,first,
  oO,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,oc,dist,other)
 return body,encoded_chars,stats,lines
def i5(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return ek(data,alphabet_mode,line_size,eol)
def dF(body,mode,line_size,eol,oo):
 if not body:
  return b""if not oo else None
 qg=[];pos=0
 for idx,ln in enumerate(oo):
  so=body[pos:pos+ln]
  if len(so)!=ln:
   return None
  pos+=ln;qg.append(so)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qg:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qg)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=hf(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in dx:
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
 back=bytes(out);again,_c,_s,_l=ek(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def qH(seq,line_size=64,alphabet_mode="primary",iB=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hr(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nD(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pd=(data_bits+7)//8;data_bytes=dict_bytes+pd
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pd*8-data_bits)).to_bytes(pd,"big")if pd else b""
  else:
   sym=bytes(pd)
  payload=dictionary+sym;byte_pad=pd*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  j3=(f"-----begin {member_name}-----")
  jW=(f"-----end {member_name}-----")
 else:
  j3=(f"-----BEGIN {member_name}-----")
  jW=(f"-----END {member_name}-----")
 j2=j3.encode()+eol;jV=jW.encode()+eol
 sC,lF,stats,lines=i5(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,oq,u_count,x_count,octal_digit_count,
  j9,jM,oO,kW,max_line_len,mean_line_len
  ,m4,o9,rU)=stats
 oM=len(lines)
 rc=container_mode in("no_header_footer","header_footer_excluded")
 l0=b""if rc else j2
 l3=b""if rc else jV;body=sC+(eol if lines else b"")
 text=l0+body+l3
 split={"header":0 if rc else 8*len(j3),"header_crlf":0 if
  rc else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*oq,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  m4,"other_body_chars":8*rU,"line_crlfs":8*len(eol)*
  oO,"final_crlf":8*len(eol)if lines else 0,"footer":0 if rc
  else 8*len(jW),"footer_crlf":0 if rc else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iD=data_bits;j1=total-iD;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rc:
   if not raw.startswith(j2):
    ok=False
   raw=raw[len(j2):]
   if not raw.endswith(jV):
    ok=False
   raw=raw[:len(raw)-len(jV)]if jV else raw
  h9=raw
  if h9!=body:
   ok=False
  iC=dF(h9,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if iC is None:
   ok=False;iC=b""
  lO=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iC)!=lO:
   ok=False
  if alphabet_mode=="check":
   if len(iC)<4:
    ok=False;iC=b""
   else:
    body,chk=(iC[:-4],iC[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iC=body
  if iC!=payload:
   ok=False
  if len(iC)!=data_bytes:
   ok=False
  fork=iC
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fS=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fS-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lE=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lE+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lE))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+j1/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+j1\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oR=((0,n,"hex",data_mode,n,8*len(j2),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(j3,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oM,len(j2),lF,oO,byte_pad,len
  (text),lF,oM,j9,len(jV),len(
  jV),len(text),line_size,data_mode,len(j2),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(j3.encode()),tuple(jW.
  encode()),tuple(b"-----END"))
 fields=(("header",len(j2)),("data_bytes",data_bytes),("lines",
  oM),("encoded_chars",lF),("line_breaks",oO),(
  "escape_count",j9),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",oq)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",jM),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  m4),("digit_distribution",o9),("other_body_chars",
  rU),("body_chars",lF))
 return{"total":total,"header":j1,"preamble":j1,
  "payload":iD,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oR,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oO,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":j1,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oO,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oO,"archive_pad_bytes":oO,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oM,lF,oO,lF),
  "trailer_hex":(tuple(jV),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(j2),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(j2),"main_block":len
  (j2),"file_block":len(j2),"archive_block_bytes":len(
  j2)+len(jV),"dir_offset":len(j2),
  "dir_length":oM,"offsets":(len(j2),),"header_bytes":
  j2,"hex_text":text,"escape_chars":j9,"hex_data":
  payload,"hex_encoded":sC}
fZ=("primary","boundary","check","minimal","prefix0b",
 "grouped","chrprint")
b9=("octalesc",)
def fj(byte,mode):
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
def dA(data,mode):
 return"".join(fj(byte,mode)for byte in data).encode("ascii")
def ed(mode):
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
def fh(m,mode):
 if mode=="grouped":
  return m.group(1)+m.group(2)
 return m.group(1)
def g9(raw,mode):
 jw=mode in fZ;mM=mode in b9
 if jw:
  dist=[0]*2
 elif mM:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;b_count=0;one_count=0;nx=0;zero_count=0;x_count=0
 ke=0;oc=0;hO=0;pat=ed(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=fh(m,mode);b_count+=token.count(98)
   nx+=token.count(92);x_count+=token.count(120)
   if jw:
    hO+=len(digits);zero_count+=digits.count(48)
    one_count+=digits.count(49);dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif mM:
    ke+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oc+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-b_count-one_count-nx-zero_count-x_count-ke\
  -oc
 return(b_count,one_count,nx,zero_count,x_count,ke,ent,
  first,oc,tuple(dist),other,hO)
def cw(data,mode,line_size,eol):
 raw=dA(data,mode)
 (b_count,one_count,nx,zero_count,x_count,ke,ent,first,
  oc,dist,other,hO)=g9(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=fj(byte,mode).encode("ascii")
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
 oO=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(b_count,one_count,nx,zero_count,x_count,ke,ent,
  first,oO,encoded_chars,max(phys)if phys else 0,round(sum(phys)/
  len(phys),12)if phys else 0.0,oc,dist,other,hO)
 return body,encoded_chars,stats,lines
def fi(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cw(data,alphabet_mode,line_size,eol)
def ca(body,mode,line_size,eol,oo):
 if not body:
  return b""if not oo else None
 qg=[];pos=0
 for idx,ln in enumerate(oo):
  so=body[pos:pos+ln]
  if len(so)!=ln:
   return None
  pos+=ln;qg.append(so)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qg:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qg)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=ed(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=fh(m,mode)
   if mode in fZ:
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
def jv(seq,line_size=64,alphabet_mode="primary",iB=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hr(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nD(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pd=(data_bits+7)//8;data_bytes=dict_bytes+pd
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pd*8-data_bits)).to_bytes(pd,"big")if pd else b""
  else:
   sym=bytes(pd)
  payload=dictionary+sym;byte_pad=pd*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  j3=(f"-----begin {member_name}-----")
  jW=(f"-----end {member_name}-----")
 else:
  j3=(f"-----BEGIN {member_name}-----")
  jW=(f"-----END {member_name}-----")
 j2=j3.encode()+eol;jV=jW.encode()+eol
 sC,lF,stats,lines=fi(payload,alphabet_mode,
  line_size,eol)
 (b_count,one_count,oq,zero_count,x_count,octal_digit_count,
  j9,jM,oO,kW,max_line_len,mean_line_len
  ,m4,o9,rU,binary_digit_count)=stats
 oM=len(lines)
 rc=container_mode in("no_header_footer","header_footer_excluded")
 l0=b""if rc else j2
 l3=b""if rc else jV;body=sC+(eol if lines else b"")
 text=l0+body+l3
 split={"header":0 if rc else 8*len(j3),"header_crlf":0 if
  rc else 8*len(eol),"b_chars":8*b_count,"one_bit_chars":8*
  one_count,"backslash_chars":8*oq,"zero_bit_chars":8*zero_count,
  "x_chars":8*x_count,"octal_digit_chars":8*octal_digit_count,
  "hex_digit_chars":8*m4,"other_body_chars":8*rU,
  "line_crlfs":8*len(eol)*oO,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if rc else 8*len(jW),"footer_crlf":0 if
  rc else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iD=data_bits;j1=total-iD;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rc:
   if not raw.startswith(j2):
    ok=False
   raw=raw[len(j2):]
   if not raw.endswith(jV):
    ok=False
   raw=raw[:len(raw)-len(jV)]if jV else raw
  h9=raw
  if h9!=body:
   ok=False
  iC=ca(h9,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if iC is None:
   ok=False;iC=b""
  lO=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iC)!=lO:
   ok=False
  if alphabet_mode=="check":
   if len(iC)<4:
    ok=False;iC=b""
   else:
    body,chk=(iC[:-4],iC[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iC=body
  if iC!=payload:
   ok=False
  if len(iC)!=data_bytes:
   ok=False
  fork=iC
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fS=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fS-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lE=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lE+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lE))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+j1/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+j1\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oR=((0,n,"binary",data_mode,n,8*len(j2),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(j3,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oM,len(j2),lF,oO,byte_pad,len
  (text),lF,oM,j9,len(jV),len(
  jV),len(text),line_size,data_mode,len(j2),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(j3.encode()),tuple(jW.
  encode()),tuple(b"-----END"))
 fields=(("header",len(j2)),("data_bytes",data_bytes),("lines",
  oM),("encoded_chars",lF),("line_breaks",oO),(
  "escape_count",j9),("text_bytes",len(text)),("b_count",b_count
  ),("one_count",one_count),("backslash_count",oq),("zero_count",
  zero_count),("x_count",x_count),("octal_digit_count",octal_digit_count)
  ,("first_escape_pos",jM),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",m4),(
  "digit_distribution",o9),("other_body_chars",rU),(
  "body_chars",lF),("binary_digit_count",binary_digit_count))
 return{"total":total,"header":j1,"preamble":j1,
  "payload":iD,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oR,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oO,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":j1,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oO,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oO,"archive_pad_bytes":oO,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oM,lF,oO,lF),
  "trailer_hex":(tuple(jV),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(j2),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(j2),"main_block":len
  (j2),"file_block":len(j2),"archive_block_bytes":len(
  j2)+len(jV),"dir_offset":len(j2),
  "dir_length":oM,"offsets":(len(j2),),"header_bytes":
  j2,"binary_text":text,"escape_chars":j9,"binary_data"
  :payload,"binary_encoded":sC}
e0=("primary","boundary","check","minimal","chrprint")
bV=("primary","boundary","check","minimal","chrprint",
 "dent")
bP=("binesc",)
bW=("octalesc",)
def ej(byte,mode):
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
def cQ(data,mode):
 return"".join(ej(byte,mode)for byte in data).encode("ascii"
  )
def dC(mode):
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
def eg(m,mode):
 return m.group(1)
def f3(raw,mode):
 h3=mode in bV;jw=mode in bP
 mM=mode in bW
 if h3:
  dist=[0]*10
 elif jw:
  dist=[0]*2
 elif mM:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;d_count=0;decimal_digit_count=0;nx=0;binary_digit_count=0
 x_count=0;ke=0;oc=0;pat=dC(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=eg(m,mode);d_count+=token.count(100)
   nx+=token.count(92);x_count+=token.count(120)
   if h3:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif jw:
    binary_digit_count+=len(digits);dist[0]+=digits.count(48)
    dist[1]+=digits.count(49)
   elif mM:
    ke+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oc+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-d_count-decimal_digit_count-nx-binary_digit_count-x_count\
  -ke-oc
 total_digit_count=decimal_digit_count+binary_digit_count+ke+oc
 return(d_count,decimal_digit_count,nx,binary_digit_count,x_count,
  ke,ent,first,oc,tuple(dist),other,total_digit_count)
def cb(data,mode,line_size,eol):
 raw=cQ(data,mode)
 (d_count,decimal_digit_count,nx,binary_digit_count,x_count,
  ke,ent,first,oc,dist,other,total_digit_count)=f3(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=ej(byte,mode).encode("ascii")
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
 oO=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(d_count,decimal_digit_count,nx,binary_digit_count,x_count,
  ke,ent,first,oO,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,oc,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def eh(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cb(data,alphabet_mode,line_size,eol)
def b1(body,mode,line_size,eol,oo):
 if not body:
  return b""if not oo else None
 qg=[];pos=0
 for idx,ln in enumerate(oo):
  so=body[pos:pos+ln]
  if len(so)!=ln:
   return None
  pos+=ln;qg.append(so)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qg:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qg)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=dC(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=eg(m,mode)
   if mode in e0:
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
 back=bytes(out);again,_c,_s,_l=cb(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def h0(seq,line_size=64,alphabet_mode="primary",iB=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hr(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nD(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pd=(data_bits+7)//8;data_bytes=dict_bytes+pd
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pd*8-data_bits)).to_bytes(pd,"big")if pd else b""
  else:
   sym=bytes(pd)
  payload=dictionary+sym;byte_pad=pd*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  j3=(f"-----begin {member_name}-----")
  jW=(f"-----end {member_name}-----")
 else:
  j3=(f"-----BEGIN {member_name}-----")
  jW=(f"-----END {member_name}-----")
 j2=j3.encode()+eol;jV=jW.encode()+eol
 sC,lF,stats,lines=eh(payload,alphabet_mode,
  line_size,eol)
 (d_count,decimal_digit_count,oq,binary_digit_count,x_count,
  octal_digit_count,j9,jM,oO,kW,
  max_line_len,mean_line_len,m4,o9,rU,
  total_digit_count)=stats
 oM=len(lines)
 rc=container_mode in("no_header_footer","header_footer_excluded")
 l0=b""if rc else j2
 l3=b""if rc else jV;body=sC+(eol if lines else b"")
 text=l0+body+l3
 split={"header":0 if rc else 8*len(j3),"header_crlf":0 if
  rc else 8*len(eol),"d_chars":8*d_count,"decimal_digit_chars":8*
  decimal_digit_count,"backslash_chars":8*oq,"binary_digit_chars":
  8*binary_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*m4,"other_body_chars":8*
  rU,"line_crlfs":8*len(eol)*oO,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if rc else 8*len(jW),
  "footer_crlf":0 if rc else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iD=data_bits;j1=total-iD;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rc:
   if not raw.startswith(j2):
    ok=False
   raw=raw[len(j2):]
   if not raw.endswith(jV):
    ok=False
   raw=raw[:len(raw)-len(jV)]if jV else raw
  h9=raw
  if h9!=body:
   ok=False
  iC=b1(h9,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if iC is None:
   ok=False;iC=b""
  lO=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iC)!=lO:
   ok=False
  if alphabet_mode=="check":
   if len(iC)<4:
    ok=False;iC=b""
   else:
    body,chk=(iC[:-4],iC[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iC=body
  if iC!=payload:
   ok=False
  if len(iC)!=data_bytes:
   ok=False
  fork=iC
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fS=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fS-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lE=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lE+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lE))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+j1/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+j1\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oR=((0,n,"decimal",data_mode,n,8*len(j2),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(j3,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oM,len(j2),lF,oO,byte_pad,len
  (text),lF,oM,j9,len(jV),len(
  jV),len(text),line_size,data_mode,len(j2),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(j3.encode()),tuple(jW.
  encode()),tuple(b"-----END"))
 fields=(("header",len(j2)),("data_bytes",data_bytes),("lines",
  oM),("encoded_chars",lF),("line_breaks",oO),(
  "escape_count",j9),("text_bytes",len(text)),("d_count",d_count
  ),("decimal_digit_count",decimal_digit_count),("backslash_count",
  oq),("binary_digit_count",binary_digit_count),("x_count",x_count
  ),("octal_digit_count",octal_digit_count),("first_escape_pos",
  jM),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",m4),("digit_distribution",
  o9),("other_body_chars",rU),("body_chars",lF),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":j1,"preamble":j1,
  "payload":iD,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oR,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oO,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":j1,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oO,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oO,"archive_pad_bytes":oO,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oM,lF,oO,lF),
  "trailer_hex":(tuple(jV),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(j2),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(j2),"main_block":len
  (j2),"file_block":len(j2),"archive_block_bytes":len(
  j2)+len(jV),"dir_offset":len(j2),
  "dir_length":oM,"offsets":(len(j2),),"header_bytes":
  j2,"decimal_text":text,"escape_chars":j9,
  "decimal_data":payload,"decimal_encoded":sC}
e7=("primary","boundary","check","minimal","chrprint")
bZ=("primary","boundary","check","minimal","chrprint")
bD=("descesc","dent")
bR=("binesc",)
b0=("octalesc",)
def ex(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def dL(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def ez(byte,mode):
 if mode=="minimal":
  return"\\t"+dL(byte)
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
  return"\\t"+ex(byte)
 return"\\t"+ex(byte)
def cY(data,mode):
 return"".join(ez(byte,mode)for byte in data).encode("ascii"
  )
def dM(mode):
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
def cG(m,mode):
 return m.group(1)
def gi(raw,mode):
 iR=mode in bZ
 h3=mode in bD
 jw=mode in bR;mM=mode in b0
 if iR:
  dist=[0]*3
 elif h3:
  dist=[0]*10
 elif jw:
  dist=[0]*2
 elif mM:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;t_count=0;ternary_digit_count=0;nx=0;decimal_digit_count=0
 x_count=0;ke=0;oc=0;pat=dM(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=cG(m,mode)
   t_count+=token.count(116);nx+=token.count(92);x_count+=token.count(120)
   if iR:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif h3:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif jw:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif mM:
    ke+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oc+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-t_count-ternary_digit_count-nx-decimal_digit_count\
  -x_count-ke-oc
 total_digit_count=ternary_digit_count+decimal_digit_count+ke+oc
 return(t_count,ternary_digit_count,nx,decimal_digit_count,x_count
  ,ke,ent,first,oc,tuple(dist),other,total_digit_count)
def cj(data,mode,line_size,eol):
 raw=cY(data,mode)
 (t_count,ternary_digit_count,nx,decimal_digit_count,x_count,
  ke,ent,first,oc,dist,other,total_digit_count)=gi(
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
 oO=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(t_count,ternary_digit_count,nx,decimal_digit_count,x_count
  ,ke,ent,first,oO,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,oc,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def ey(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cj(data,alphabet_mode,line_size,eol)
def b4(body,mode,line_size,eol,oo):
 if not body:
  return b""if not oo else None
 qg=[];pos=0
 for idx,ln in enumerate(oo):
  so=body[pos:pos+ln]
  if len(so)!=ln:
   return None
  pos+=ln;qg.append(so)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qg:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qg)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=dM(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=cG(m,mode)
   if mode in e7:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in bR:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in b0:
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
def iQ(seq,line_size=64,alphabet_mode="primary",iB=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hr(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nD(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pd=(data_bits+7)//8;data_bytes=dict_bytes+pd
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pd*8-data_bits)).to_bytes(pd,"big")if pd else b""
  else:
   sym=bytes(pd)
  payload=dictionary+sym;byte_pad=pd*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  j3=(f"-----begin {member_name}-----")
  jW=(f"-----end {member_name}-----")
 else:
  j3=(f"-----BEGIN {member_name}-----")
  jW=(f"-----END {member_name}-----")
 j2=j3.encode()+eol;jV=jW.encode()+eol
 sC,lF,stats,lines=ey(payload,alphabet_mode,
  line_size,eol)
 (t_count,ternary_digit_count,oq,decimal_digit_count,x_count,
  octal_digit_count,j9,jM,oO,kW,
  max_line_len,mean_line_len,m4,o9,rU,
  total_digit_count)=stats
 oM=len(lines)
 rc=container_mode in("no_header_footer","header_footer_excluded")
 l0=b""if rc else j2
 l3=b""if rc else jV;body=sC+(eol if lines else b"")
 text=l0+body+l3
 split={"header":0 if rc else 8*len(j3),"header_crlf":0 if
  rc else 8*len(eol),"t_chars":8*t_count,"ternary_digit_chars":8*
  ternary_digit_count,"backslash_chars":8*oq,"decimal_digit_chars"
  :8*decimal_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*m4,"other_body_chars":8*
  rU,"line_crlfs":8*len(eol)*oO,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if rc else 8*len(jW),
  "footer_crlf":0 if rc else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iD=data_bits;j1=total-iD;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rc:
   if not raw.startswith(j2):
    ok=False
   raw=raw[len(j2):]
   if not raw.endswith(jV):
    ok=False
   raw=raw[:len(raw)-len(jV)]if jV else raw
  h9=raw
  if h9!=body:
   ok=False
  iC=b4(h9,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if iC is None:
   ok=False;iC=b""
  lO=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iC)!=lO:
   ok=False
  if alphabet_mode=="check":
   if len(iC)<4:
    ok=False;iC=b""
   else:
    body,chk=(iC[:-4],iC[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iC=body
  if iC!=payload:
   ok=False
  if len(iC)!=data_bytes:
   ok=False
  fork=iC
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fS=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fS-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lE=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lE+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lE))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+j1/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+j1\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oR=((0,n,"ternary",data_mode,n,8*len(j2),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(j3,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oM,len(j2),lF,oO,byte_pad,len
  (text),lF,oM,j9,len(jV),len(
  jV),len(text),line_size,data_mode,len(j2),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(j3.encode()),tuple(jW.
  encode()),tuple(b"-----END"))
 fields=(("header",len(j2)),("data_bytes",data_bytes),("lines",
  oM),("encoded_chars",lF),("line_breaks",oO),(
  "escape_count",j9),("text_bytes",len(text)),("t_count",t_count
  ),("ternary_digit_count",ternary_digit_count),("backslash_count",
  oq),("decimal_digit_count",decimal_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  jM),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",m4),("digit_distribution",
  o9),("other_body_chars",rU),("body_chars",lF),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":j1,"preamble":j1,
  "payload":iD,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oR,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oO,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":j1,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oO,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oO,"archive_pad_bytes":oO,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oM,lF,oO,lF),
  "trailer_hex":(tuple(jV),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(j2),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(j2),"main_block":len
  (j2),"file_block":len(j2),"archive_block_bytes":len(
  j2)+len(jV),"dir_offset":len(j2),
  "dir_length":oM,"offsets":(len(j2),),"header_bytes":
  j2,"ternary_text":text,"escape_chars":j9,
  "ternary_data":payload,"ternary_encoded":sC}
cP=("primary","boundary","check","minimal","chrprint")
bw=("primary","boundary","check","minimal",
 "chrprint")
bn=("ternesc",)
bm=("descesc","dent")
br=("binesc",)
bx=("octalesc",)
def cA(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def ce(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def bj(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def cC(byte,mode):
 if mode=="minimal":
  return"\\q"+ce(byte)
 if mode=="ternesc":
  return"\\t"+bj(byte)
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
  return"\\q"+cA(byte)
 return"\\q"+cA(byte)
def b2(data,mode):
 return"".join(cC(byte,mode)for byte in data).encode(
  "ascii")
def cf(mode):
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
def bS(m,mode):
 return m.group(1)
def dI(raw,mode):
 eU=mode in bw
 iR=mode in bn
 h3=mode in bm
 jw=mode in br
 mM=mode in bx
 if eU:
  dist=[0]*4
 elif iR:
  dist=[0]*3
 elif h3:
  dist=[0]*10
 elif jw:
  dist=[0]*2
 elif mM:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;q_count=0;quaternary_digit_count=0;nx=0;ternary_digit_count=0
 x_count=0;ke=0;oc=0;pat=cf(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=bS(m,mode)
   q_count+=token.count(113);nx+=token.count(92);x_count+=token.count(120)
   if eU:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif iR:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif h3:
    for c in digits:
     dist[c-48]+=1
   elif jw:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif mM:
    ke+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oc+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-q_count-quaternary_digit_count-nx-ternary_digit_count\
  -x_count-ke-oc
 total_digit_count=quaternary_digit_count+ternary_digit_count+ke\
  +oc
 return(q_count,quaternary_digit_count,nx,ternary_digit_count,
  x_count,ke,ent,first,oc,tuple(dist),other,
  total_digit_count)
def bM(data,mode,line_size,eol):
 raw=b2(data,mode)
 (q_count,quaternary_digit_count,nx,ternary_digit_count,x_count,
  ke,ent,first,oc,dist,other,total_digit_count)=dI(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=cC(byte,mode).encode("ascii")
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
 oO=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(q_count,quaternary_digit_count,nx,ternary_digit_count,
  x_count,ke,ent,first,oO,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oc,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def cB(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bM(data,alphabet_mode,line_size,eol)
def bz(body,mode,line_size,eol,oo):
 if not body:
  return b""if not oo else None
 qg=[];pos=0
 for idx,ln in enumerate(oo):
  so=body[pos:pos+ln]
  if len(so)!=ln:
   return None
  pos+=ln;qg.append(so)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qg:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qg)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=cf(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=bS(m,mode)
   if mode in cP:
    value=int(digits,4)
   elif mode in bn:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in br:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in bx:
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
 back=bytes(out);again,_c,_s,_l=bM(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def eT(seq,line_size=64,alphabet_mode="primary",iB
 ="primary",line_mode="crlf",label_mode="primary",container_mode=
 "primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hr(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nD(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pd=(data_bits+7)//8;data_bytes=dict_bytes+pd
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pd*8-data_bits)).to_bytes(pd,"big")if pd else b""
  else:
   sym=bytes(pd)
  payload=dictionary+sym;byte_pad=pd*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  j3=(f"-----begin {member_name}-----")
  jW=(f"-----end {member_name}-----")
 else:
  j3=(f"-----BEGIN {member_name}-----")
  jW=(f"-----END {member_name}-----")
 j2=j3.encode()+eol;jV=jW.encode()+eol
 sC,lF,stats,lines=cB(payload,alphabet_mode,
  line_size,eol)
 (q_count,quaternary_digit_count,oq,ternary_digit_count,x_count,
  octal_digit_count,j9,jM,oO,kW,
  max_line_len,mean_line_len,m4,o9,rU,
  total_digit_count)=stats
 oM=len(lines)
 rc=container_mode in("no_header_footer","header_footer_excluded")
 l0=b""if rc else j2
 l3=b""if rc else jV;body=sC+(eol if lines else b"")
 text=l0+body+l3
 split={"header":0 if rc else 8*len(j3),"header_crlf":0 if
  rc else 8*len(eol),"q_chars":8*q_count,"quaternary_digit_chars":8
  *quaternary_digit_count,"backslash_chars":8*oq,
  "ternary_digit_chars":8*ternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*m4,
  "other_body_chars":8*rU,"line_crlfs":8*len(eol)*oO,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if rc else 8*
  len(jW),"footer_crlf":0 if rc else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iD=data_bits;j1=total-iD;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rc:
   if not raw.startswith(j2):
    ok=False
   raw=raw[len(j2):]
   if not raw.endswith(jV):
    ok=False
   raw=raw[:len(raw)-len(jV)]if jV else raw
  h9=raw
  if h9!=body:
   ok=False
  iC=bz(h9,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if iC is None:
   ok=False;iC=b""
  lO=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iC)!=lO:
   ok=False
  if alphabet_mode=="check":
   if len(iC)<4:
    ok=False;iC=b""
   else:
    body,chk=(iC[:-4],iC[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iC=body
  if iC!=payload:
   ok=False
  if len(iC)!=data_bytes:
   ok=False
  fork=iC
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fS=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fS-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lE=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lE+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lE))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+j1/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+j1\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oR=((0,n,"quaternary",data_mode,n,8*len(j2),8*data_bytes
  ,byte_pad,data_bytes),)
 header_vals=(j3,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oM,len(j2),lF,oO,byte_pad,len
  (text),lF,oM,j9,len(jV),len(
  jV),len(text),line_size,data_mode,len(j2),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(j3.encode()),tuple(jW.
  encode()),tuple(b"-----END"))
 fields=(("header",len(j2)),("data_bytes",data_bytes),("lines",
  oM),("encoded_chars",lF),("line_breaks",oO),(
  "escape_count",j9),("text_bytes",len(text)),("q_count",q_count
  ),("quaternary_digit_count",quaternary_digit_count),("backslash_count",
  oq),("ternary_digit_count",ternary_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  jM),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",m4),("digit_distribution",
  o9),("other_body_chars",rU),("body_chars",lF),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":j1,"preamble":j1,
  "payload":iD,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oR,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oO,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":j1,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oO,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oO,"archive_pad_bytes":oO,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oM,lF,oO,lF),
  "trailer_hex":(tuple(jV),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(j2),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(j2),"main_block":len
  (j2),"file_block":len(j2),"archive_block_bytes":len(
  j2)+len(jV),"dir_offset":len(j2),
  "dir_length":oM,"offsets":(len(j2),),"header_bytes":
  j2,"quaternary_text":text,"escape_chars":j9,
  "quaternary_data":payload,"quaternary_encoded":sC}
e5=("primary","boundary","check","minimal","chrprint")
bX=("primary","boundary","check","minimal","chrprint")
bo=("quatesc",)
bC=("ternesc",)
bB=("descesc","dent")
bQ=("binesc",)
bY=("octalesc",)
def eq(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def dJ(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def bk(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def bA(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def es(byte,mode):
 if mode=="minimal":
  return"\\5"+dJ(byte)
 if mode=="quatesc":
  return"\\q"+bk(byte)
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
  return"\\5"+eq(byte)
 return"\\5"+eq(byte)
def cV(data,mode):
 return"".join(es(byte,mode)for byte in data).encode("ascii"
  )
def dK(mode):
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
def cD(m,mode):
 return m.group(1)
def gc(raw,mode):
 iG=mode in bX
 eU=mode in bo
 iR=mode in bC
 h3=mode in bB
 jw=mode in bQ;mM=mode in bY
 if iG:
  dist=[0]*5
 elif eU:
  dist=[0]*4
 elif iR:
  dist=[0]*3
 elif h3:
  dist=[0]*10
 elif jw:
  dist=[0]*2
 elif mM:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;five_count=0;senary_digit_count=0;nx=0
 quaternary_digit_count=0;x_count=0;ke=0;oc=0
 pat=dK(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=cD(m,mode)
   if iG:
    five_count+=token.count(53)
   nx+=token.count(92);x_count+=token.count(120)
   if iG:
    senary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif eU:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif iR:
    for c in digits:
     dist[c-48]+=1
   elif h3:
    for c in digits:
     dist[c-48]+=1
   elif jw:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif mM:
    ke+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    oc+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-five_count-senary_digit_count-nx-quaternary_digit_count\
  -x_count-ke-oc
 total_digit_count=senary_digit_count+quaternary_digit_count+ke+oc
 return(five_count,senary_digit_count,nx,quaternary_digit_count,
  x_count,ke,ent,first,oc,tuple(dist),other,
  total_digit_count)
def cg(data,mode,line_size,eol):
 raw=cV(data,mode)
 (five_count,senary_digit_count,nx,quaternary_digit_count,x_count,
  ke,ent,first,oc,dist,other,total_digit_count)=gc(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=es(byte,mode).encode("ascii")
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
 oO=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(five_count,senary_digit_count,nx,quaternary_digit_count,
  x_count,ke,ent,first,oO,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,oc,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def er(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cg(data,alphabet_mode,line_size,eol)
def b3(body,mode,line_size,eol,oo):
 if not body:
  return b""if not oo else None
 qg=[];pos=0
 for idx,ln in enumerate(oo):
  so=body[pos:pos+ln]
  if len(so)!=ln:
   return None
  pos+=ln;qg.append(so)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in qg:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(qg)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=dK(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=cD(m,mode)
   if mode in e5:
    value=int(digits,5)
   elif mode in bo:
    value=int(digits,4)
   elif mode in bC:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in bQ:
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
 back=bytes(out);again,_c,_s,_l=cg(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def iF(seq,line_size=64,alphabet_mode="primary",iB=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hr(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nD(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pd=(data_bits+7)//8;data_bytes=dict_bytes+pd
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pd*8-data_bits)).to_bytes(pd,"big")if pd else b""
  else:
   sym=bytes(pd)
  payload=dictionary+sym;byte_pad=pd*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  j3=(f"-----begin {member_name}-----")
  jW=(f"-----end {member_name}-----")
 else:
  j3=(f"-----BEGIN {member_name}-----")
  jW=(f"-----END {member_name}-----")
 j2=j3.encode()+eol;jV=jW.encode()+eol
 sC,lF,stats,lines=er(payload,alphabet_mode,
  line_size,eol)
 (five_count,senary_digit_count,oq,quaternary_digit_count,x_count,
  octal_digit_count,j9,jM,oO,kW,
  max_line_len,mean_line_len,m4,o9,rU,
  total_digit_count)=stats
 oM=len(lines)
 rc=container_mode in("no_header_footer","header_footer_excluded")
 l0=b""if rc else j2
 l3=b""if rc else jV;body=sC+(eol if lines else b"")
 text=l0+body+l3
 split={"header":0 if rc else 8*len(j3),"header_crlf":0 if
  rc else 8*len(eol),"five_chars":8*five_count,"senary_digit_chars"
  :8*senary_digit_count,"backslash_chars":8*oq,
  "quaternary_digit_chars":8*quaternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*m4,
  "other_body_chars":8*rU,"line_crlfs":8*len(eol)*oO,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if rc else 8*
  len(jW),"footer_crlf":0 if rc else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iD=data_bits;j1=total-iD;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rc:
   if not raw.startswith(j2):
    ok=False
   raw=raw[len(j2):]
   if not raw.endswith(jV):
    ok=False
   raw=raw[:len(raw)-len(jV)]if jV else raw
  h9=raw
  if h9!=body:
   ok=False
  iC=b3(h9,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if iC is None:
   ok=False;iC=b""
  lO=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iC)!=lO:
   ok=False
  if alphabet_mode=="check":
   if len(iC)<4:
    ok=False;iC=b""
   else:
    body,chk=(iC[:-4],iC[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iC=body
  if iC!=payload:
   ok=False
  if len(iC)!=data_bytes:
   ok=False
  fork=iC
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fS=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fS-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lE=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lE+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lE))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+j1/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+j1\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oR=((0,n,"quinary",data_mode,n,8*len(j2),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(j3,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oM,len(j2),lF,oO,byte_pad,len
  (text),lF,oM,j9,len(jV),len(
  jV),len(text),line_size,data_mode,len(j2),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(j3.encode()),tuple(jW.
  encode()),tuple(b"-----END"))
 fields=(("header",len(j2)),("data_bytes",data_bytes),("lines",
  oM),("encoded_chars",lF),("line_breaks",oO),(
  "escape_count",j9),("text_bytes",len(text)),("five_count",
  five_count),("senary_digit_count",senary_digit_count),(
  "backslash_count",oq),("quaternary_digit_count",
  quaternary_digit_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",jM),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  m4),("digit_distribution",o9),("other_body_chars",
  rU),("body_chars",lF),("total_digit_count",
  total_digit_count))
 return{"total":total,"header":j1,"preamble":j1,
  "payload":iD,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oR,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oO,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":j1,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oO,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oO,"archive_pad_bytes":oO,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oM,lF,oO,lF),
  "trailer_hex":(tuple(jV),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(j2),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(j2),"main_block":len
  (j2),"file_block":len(j2),"archive_block_bytes":len(
  j2)+len(jV),"dir_offset":len(j2),
  "dir_length":oM,"offsets":(len(j2),),"header_bytes":
  j2,"quinary_text":text,"escape_chars":j9,
  "quinary_data":payload,"quinary_encoded":sC}
def bT(seq,line_size=64,alphabet_mode="primary",
 iB="primary",line_mode="crlf",label_mode="primary",
 container_mode="primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=hr(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,nD(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  pd=(data_bits+7)//8;data_bytes=dict_bytes+pd
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(pd*8-data_bits)).to_bytes(pd,"big")if pd else b""
  else:
   sym=bytes(pd)
  payload=dictionary+sym;byte_pad=pd*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  j3=(f"-----begin {member_name}-----")
  jW=(f"-----end {member_name}-----")
 else:
  j3=(f"-----BEGIN {member_name}-----")
  jW=(f"-----END {member_name}-----")
 j2=j3.encode()+eol;jV=jW.encode()+eol
 sC,lF,stats,lines=bt(payload,
  alphabet_mode,line_size,eol)
 (v_count,tetratriacontary_digit_count,oq,
  tritriacontary_digit_count,x_count,octal_digit_count,j9,
  jM,oO,kW,max_line_len,mean_line_len,m4,
  o9,rU,total_digit_count)=stats
 oM=len(lines)
 rc=container_mode in("no_header_footer","header_footer_excluded")
 l0=b""if rc else j2
 l3=b""if rc else jV;body=sC+(eol if lines else b"")
 text=l0+body+l3
 split={"header":0 if rc else 8*len(j3),"header_crlf":0 if
  rc else 8*len(eol),"v_chars":8*v_count,
  "tetratriacontary_digit_chars":8*tetratriacontary_digit_count,
  "backslash_chars":8*oq,"tritriacontary_digit_chars":8*
  tritriacontary_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*m4,"other_body_chars":8*
  rU,"line_crlfs":8*len(eol)*oO,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if rc else 8*len(jW),
  "footer_crlf":0 if rc else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 iD=data_bits;j1=total-iD;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not rc:
   if not raw.startswith(j2):
    ok=False
   raw=raw[len(j2):]
   if not raw.endswith(jV):
    ok=False
   raw=raw[:len(raw)-len(jV)]if jV else raw
  h9=raw
  if h9!=body:
   ok=False
  iC=bf(h9,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if iC is None:
   ok=False;iC=b""
  lO=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(iC)!=lO:
   ok=False
  if alphabet_mode=="check":
   if len(iC)<4:
    ok=False;iC=b""
   else:
    body,chk=(iC[:-4],iC[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    iC=body
  if iC!=payload:
   ok=False
  if len(iC)!=data_bytes:
   ok=False
  fork=iC
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fS=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fS-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];lE=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;lE+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,lE))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+j1/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+j1\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oR=((0,n,"icosididary",data_mode,n,8*len(j2),8*
  data_bytes,byte_pad,data_bytes),)
 header_vals=(j3,member_name,line_size,alphabet_mode,line_size,
  data_bytes,oM,len(j2),lF,oO,byte_pad,len
  (text),lF,oM,j9,len(jV),len(
  jV),len(text),line_size,data_mode,len(j2),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(j3.encode()),tuple(jW.
  encode()),tuple(b"-----END"))
 fields=(("header",len(j2)),("data_bytes",data_bytes),("lines",
  oM),("encoded_chars",lF),("line_breaks",oO),(
  "escape_count",j9),("text_bytes",len(text)),("v_count",v_count
  ),("tetratriacontary_digit_count",tetratriacontary_digit_count),(
  "backslase_count",oq),("tritriacontary_digit_count",
  tritriacontary_digit_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",jM),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  m4),("digit_distribution",o9),("other_body_chars",
  rU),("body_chars",lF),("total_digit_count",
  total_digit_count))
 return{"total":total,"header":j1,"preamble":j1,
  "payload":iD,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oR,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*oO,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":j1,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+oO,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+oO,"archive_pad_bytes":oO,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(oM,lF,oO,lF),
  "trailer_hex":(tuple(jV),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(j2),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(j2),"main_block":len
  (j2),"file_block":len(j2),"archive_block_bytes":len(
  j2)+len(jV),"dir_offset":len(j2),
  "dir_length":oM,"offsets":(len(j2),),"header_bytes":
  j2,"tetratriacontary_text":text,"escape_chars":j9,
  "tetratriacontary_data":payload,"tetratriacontary_encoded":sC}
def bv(ids):
 key=tuple(ids)
 if key in e4:
  return e4[key]
 result=aQ(list(ids));e4[key]=result
 return result
def aQ(ids):
 freq=jX(ids);n,v=len(ids),len(freq);vk=vk_of(freq)
 freqs=list(freq.values());v1,v2=vk.get(1,0),vk.get(2,0)
 h=d5(freq)if n else 0.0;h_bits=h/math.log(2)
 ln_v=math.log(v)if v>1 else 0.0;even=ratio(h,ln_v)
 plugin=(r12(h),r12(h_bits),r12(h/math.log(10)),r12(math.exp(h))if n else
  0.0,r12(even),r12(1-even)if ln_v>0 else 0.0,r12(ln_v-h)if v else 0.0)
 core=bT(ids)
 b8=float(bT(ids,alphabet_mode=
  "tritriacontesc")["total"])
 cn=float(bT(ids,alphabet_mode=
  "dotriacontesc")["total"])
 b6=float(bT(ids,alphabet_mode=
  "hentriacontesc")["total"])
 dv=float(bT(ids,alphabet_mode=
  "triacontesc")["total"])
 cK=float(bT(ids,alphabet_mode=
  "enneaicosesc")["total"])
 dp=float(bT(ids,alphabet_mode=
  "octaicosesc")["total"])
 cM=float(bT(ids,alphabet_mode=
  "heptaicosesc")["total"])
 dk=float(bT(ids,alphabet_mode=
  "hexaicosesc")["total"])
 cO=float(bT(ids,alphabet_mode=
  "pentaicosesc")["total"])
 b7=float(bT(ids,alphabet_mode=
  "icositetresc")["total"])
 cN=float(bT(ids,alphabet_mode=
  "icositriesc")["total"])
 dl=float(bT(ids,alphabet_mode=
  "icosididesc")["total"])
 dm=float(bT(ids,alphabet_mode=
  "icosihenesc")["total"])
 gD=float(bT(ids,alphabet_mode="icosaesc")[
  "total"])
 da=float(bT(ids,alphabet_mode=
  "enneaesc")["total"])
 d0=float(bT(ids,alphabet_mode="octaesc"
  )["total"])
 di=float(bT(ids,alphabet_mode=
  "heptaesc")["total"])
 dT=float(bT(ids,alphabet_mode="hexaesc"
  )["total"])
 dq=float(bT(ids,alphabet_mode=
  "pentaesc")["total"])
 du=float(bT(ids,alphabet_mode=
  "tetraesc")["total"])
 eW=float(bT(ids,alphabet_mode="triesc")[
  "total"])
 eI=float(bT(ids,alphabet_mode="duoesc")[
  "total"])
 fX=float(bT(ids,alphabet_mode="unesc")[
  "total"])
 ix=float(bT(ids,alphabet_mode="nonesc")[
  "total"])
 fK=float(bT(ids,alphabet_mode="octesc")[
  "total"])
 eV=float(bT(ids,alphabet_mode="septesc")
  ["total"])
 iI=float(bT(ids,alphabet_mode="senesc")[
  "total"])
 gO=float(iF(ids)["total"])
 d6=float(eT(ids)["total"])
 gW=float(iQ(ids)["total"])
 gn=float(h0(ids)["total"])
 hP=float(jv(ids)["total"])
 od=float(qH(ids)["total"]);kf=float(mL(ids)["total"])
 kz=float(mX(ids)["total"])
 kj=float(mS(ids)["total"]);qM=float(sQ(ids)["total"])
 nN=float(qk(ids)["total"]);mb=float(ob(ids)["total"])
 m7=float(pm(ids)["total"]);nc=float(po(ids)["total"])
 mQ=float(oU(ids)["total"]);oQ=float(rq(ids)["total"])
 rv=float(tk(ids)["total"]);hM=float(jr(ids)["total"])
 pv=float(r5(ids)["total"])
 hH=float(jm(ids)["total"])
 hJ=float(jo(ids)["total"])
 hI=float(jn(ids)["total"])
 hL=float(jq(ids)["total"])
 hF=float(jk(ids)["total"])
 hG=float(jl(ids)["total"])
 hK=float(jp(ids)["total"])
 ng=float(pu(ids)["total"]);pt=float(r3(ids)["total"])
 pp=float(rZ(ids)["total"]);og=float(qJ(ids)["total"])
 oe=float(qI(ids)["total"]);n9=float(qF(ids)["total"])
 pq=float(r0(ids)["total"]);oP=float(rp(ids)["total"])
 pA=float(r7(ids)["total"]);nu=float(p5(ids)["total"])
 on=float(qS(ids)["total"]);nw=float(p6(ids)["total"])
 nC=float(qc(ids)["total"]);oY=float(rw(ids)["total"])
 p4=float(sg(ids)["total"]);lD=float(nM(ids)["total"])
 pg=float(rT(ids)["total"])
 iJ=float(kx(ids)["total"])
 py=float(r6(ids)["total"]);nh=float(pz(ids)["total"])
 l5=float(oa(ids)["total"]);r4=float(tQ(ids)["total"])
 jB=float(lm(ids)["total"]);oD=float(q5(ids)["total"])
 fx=float(gj(ids,0.5)[0])if n else 0.0
 kb=float(ms(ids)["total"])
 mt=float(oB(ids)["total"]);mq=float(oy(ids)["total"])
 ox=float(q1(ids)["total"]);mr=float(oz(ids)["total"])
 oA=float(q3(ids)["total"])
 iM=float(kC(ids)["total"])
 ow=float(qY(ids)["total"]);ni=float(pB(ids)["total"])
 hR=float(jA(ids)["total"])
 go=float(h4(ids)["total"]);b_lz=float(core["total"])
 per_token=ratio(b_lz,n);occ_lengths=core["allocated"];sA=lI(ids)
 pm_c=tf(ids);gol=jZ(ids);rans_c=oX(ids);tans_c=pf(ids)
 om,_,_=ih(freq)
 mc=float(sum(f*om[x]for x,f in freq.items()))
 gT=float(sum(f*(0 if f==n else math.ceil(-math.log2(f/n)))for
  f in freq.values()))if n else 0.0
 sR=n*h_bits;_,q0=sV(ids);bwt=qb(ids);ppm=rt(ids)
 ctw=ql(ids);rep=fO(ids);dmc=qt(ids)
 mv=float(oC(ids)["total"])
 iz=[("tetratriacontary",b_lz),("tritriacontary",
  b8),("dotriacontary",cn),(
  "hentriacontary",b6),("triacontary",dv
  ),("enneaicosary",cK),("octaicosary",dp)
  ,("heptaicosary",cM),("hexaicosary",dk),
  ("pentaicosary",cO),("icositetradary",
  b7),("icositridary",cN),(
  "icosididary",dl),("icosihenary",dm),(
  "icosary",gD),("enneadecary",da),(
  "octodecary",d0),("heptadecary",di),(
  "hexadecary",dT),("pentadecary",dq),(
  "tetradecary",du),("tridecary",eW),(
  "duodecary",eI),("undecary",fX),("nonary",
  ix),("octonary",fK),("septenary",eV)
  ,("senary",iI),("quinary",gO),("quaternary",
  d6),("ternary",gW),("decimal",gn),(
  "binary",hP),("hex",od),("octal",kf),("shell"
  ,kz),("regex",kj),("js",qM),("css",nN),(
  "hent",mb),("uesc",m7),("utf7",nc),("puny",
  mQ),("pct",oQ),("qp",rv),("base91",hM),(
  "z85",pv),("base45",hH),("base62",hJ),(
  "base58",hI),("base85",hL),("base16",hF),
  ("base32",hG),("base64",hK),("yenc",ng),(
  "xxe",pt),("uue",pp),("hqx",og),("hog",oe),
  ("grp",n9),("wad",pq),("pak",oP),("zoo",pA)
  ,("arc",nu),("lha",on),("arj",nw),("cab",nC
  ),("rar",oY),("ar",p4),("cpio",lD),("tar",
  pg),("7z",iJ),("zip",py),("zlib",nh),(
  "gzip",l5),("xz",r4),("bzip2",jB),("lzx",
  oD),("lznt1",kb),("lzrw",mt),("lzjb",mq
  ),("lzf",ox),("lzma",mr),("lzo",oA),("snappy",
  iM),("lz4",ow),("zstd",ni),("brotli",
  hR),("deflate",go),("lzss",mv),("lzw",
  float(q4(ids)["total"])),("lz77",mv),("adaptive_huffman",
  float(gk(ids))),("elias_delta",float(sA["totals"][
  "delta"])),("elias_gamma",float(sA["totals"]["gamma"])),(
  "elias_omega",float(sA["totals"]["omega"])),("package_merge",float
  (pm_c["total"])),("golomb",float(gol["total"])),("huffman",mc),
  ("shannon_length",gT),("fixed_length",float(n*nD(v))
  if v>1 else 0.0),("byte_8n",float(8*n)),("arithmetic_ideal",sR),(
  "arithmetic_terminated",sR+2 if n else 0.0),("adaptive_arithmetic"
  ,fx),("tans",tans_c["total_bits"]),("rans",rans_c[
  "total_bits"]),("dmc",dmc["total_bits"]),("repair",rep["b_fixed"]),(
  "ctw",ctw["total_bits"]),("ppm",ppm["total_bits"]),("bwt_mtf",bwt[
  "b_mtf"]),("lz78",q0)]
 jE=tuple((label,r12(other),r12(b_lz-other),r12(ratio(b_lz,other
  )),r12(other-b_lz),r12(ratio(other,b_lz)))for label,other in
  iz)
 elems=core["elements"];counts=core["counts"];ot=counts.get("literal",0)
 rep_n=0;lP=0;tD=ot;iq=core["archive_blocks"]
 fV=core["extra_n"];sl=core["chunks"]
 def pb(vals):
  return(r12(s4(vals)),r12(oI(vals)),min(vals)if vals else 0,
   max(vals)if vals else 0,r12(tg(vals)))
 def nR(vals):
  cnts=Counter(vals)
  return tuple((x,cnts[x],r12(ratio(cnts[x],len(vals))))for x in sorted(
   cnts))
 def ly(pairs):
  tot=sum(c for _lab,c in pairs)
  return tuple((lab,c,r12(ratio(c,tot)))for lab,c in pairs)
 lit_freq=core["lit_freq"];qU=[(x,lit_freq.get(x,0))for x in core["distinct"]]
 sT=sorted(qU,key=lambda r:(-r[1],repr(r[0])))[:10]
 mm=sorted(qU,key=lambda r:(r[1],repr(r[0])))[:10]
 width_v=nD(v)if v>1 else 0;header=core["header"];payload=core["payload"]
 split=core["split"]
 mZ=tuple((label,bits,r12(ratio(bits,b_lz)))for label,bits in((
  "header",split["header"]),("header_crlf",split["header_crlf"]),(
  "v_chars",split["v_chars"]),("tetratriacontary_digit_chars",split[
  "tetratriacontary_digit_chars"]),("backslash_chars",split[
  "backslash_chars"]),("tritriacontary_digit_chars",split[
  "tritriacontary_digit_chars"]),("x_chars",split["x_chars"]),(
  "octal_digit_chars",split["octal_digit_chars"]),("hex_digit_chars",
  split["hex_digit_chars"]),("other_body_chars",split["other_body_chars"]
  ),("line_crlfs",split["line_crlfs"]),("final_crlf",split["final_crlf"])
  ,("footer",split["footer"]),("footer_crlf",split["footer_crlf"]),))
 tw=tuple((label,r12(other),r12(other-b_lz),r12(ratio(other,b_lz)))
  for label,other in(("fixed_length",float(n*width_v)),("stored",float(8+
  8*n)),("byte_8n",float(8*n))))
 ml_vals=core["ml_vals"];of_vals=core["of_vals"];jC=[e[6]for e in elems]
 gN=(core["total"],r12(per_token),r12(ratio(payload,n)),r12(
  per_token-h_bits),r12(ratio(per_token,h_bits)),r12(ratio(h_bits,
  per_token)),r12(b_lz-sR),header,payload,r12(ratio(header,b_lz)),
  r12(ratio(payload,b_lz)),tD,ot,rep_n,lP,sl,
  iq,fV,n,r12(ratio(tD,n)),r12(ratio(n,n)),r12
  (ratio(rep_n+lP,tD)),pb(ml_vals),pb(of_vals)
  ,pb(jC),nR(ml_vals),nR(of_vals),nR
  (core["rep_slots"]),nR([e[2]for e in elems]),mZ,(core[
  "wlit"],core["chunk_size"],core["window"]),(sl,iq,
  fV),(tD,sl,n),tuple(sT),tuple(mm),(
  core["decode_ok"],core["covered"],core["consumed"],core["trailing"]),
  tw,ly((("ml_2",sum(1 for x in ml_vals if x==2)),("ml_3",
  sum(1 for x in ml_vals if x==3)),("ml_4_6",sum(1 for x in ml_vals if 4
  <=x<=6)),("ml_7_12",sum(1 for x in ml_vals if 7<=x<=12)),("ml_13_32",
  sum(1 for x in ml_vals if 13<=x<=32)),("ml_33_plus",sum(1 for x in
  ml_vals if x>=33)))),ly((("of_1",sum(1 for x in of_vals if x==1
  )),("of_2",sum(1 for x in of_vals if x==2)),("of_3_4",sum(1 for x in
  of_vals if 3<=x<=4)),("of_5_8",sum(1 for x in of_vals if 5<=x<=8)),(
  "of_9_32",sum(1 for x in of_vals if 9<=x<=32)),("of_33_plus",sum(1 for
  x in of_vals if x>=33)))),tuple((lab,c,r12(ratio(c,tot)))for lab,c,tot
  in(("entry",sl,sl),("header_block",iq,sl),(
  "extra_block",fV,sl),("token",tD,tD),(
  "literal",ot,tD),("rep_match",rep_n,tD),(
  "explicit_match",lP,tD),("match",rep_n+lP,tD)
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
 kF=(list(elems[:10]),list(elems[max(0,len(elems)-10):]))
 ks=sorted({k for k in(1,2,4,8,16,32,64,128,256)if k<=n}|({n}if n else
  set()))
 kh,prev=[],None
 for k in ks:
  pc=bT(ids[:k]);pay_k=pc["total"];elem_k=len(pc["elements"])
  vals=(float(pay_k),ratio(pay_k,k),ratio(pay_k,k))
  if prev is None:
   sv=(0.0,)*6
  else:
   sv=(r12(vals[0]-prev[0]),r12(ratio(vals[0],prev[0])),r12(vals[1]-
    prev[1]),r12(ratio(vals[1],prev[1])),r12(vals[2]-prev[2]),r12(ratio(
    vals[2],prev[2])))
  kh.append((k,elem_k,pay_k,r12(vals[1]),r12(vals[2]))+sv);prev=vals
 bO=(gN,jE,kF,tuple(
  kh))
 primary=per_token
 def kG(label,seq=None,**kw):
  if seq is None:
   seq=ids
  seq=list(seq);c=bT(seq,**kw);bpt=ratio(c["total"],len(seq))
  return(label,c["total"],r12(bpt),c["header"],c["payload"],len(c[
   "elements"]),c["counts"].get("rep_match",0)+c["counts"].get(
   "explicit_match",0),c["counts"].get("uncompressed_chunk",0),r12(bpt-
   per_token),r12(ratio(bpt,per_token)),c["decode_ok"])
 hapax={x for x,f in freq.items()if f==1};dis={x for x,f in freq.items()if f<2}
 def lq(cap_k):
  seen=Counter();out=[]
  for x in ids:
   seen[x]+=1;out.append(x if seen[x]<=cap_k else"__overflow__")
  return out
 iS=[kG("line_76",line_size=76),kG("line_72",
  line_size=72),kG("no_wrapping",line_size=0),kG(
  "escape_boundary_60",alphabet_mode="boundary",line_size=60),kG
  ("minimal_tetratriacontary",alphabet_mode="minimal"),kG(
  "tritriacontary_escape",alphabet_mode="tritriacontesc"),kG(
  "dotriacontary_escape",alphabet_mode="dotriacontesc"),kG(
  "hentriacontary_escape",alphabet_mode="hentriacontesc"),kG(
  "triacontary_escape",alphabet_mode="triacontesc"),kG(
  "enneaicosary_escape",alphabet_mode="enneaicosesc"),kG(
  "octaicosary_escape",alphabet_mode="octaicosesc"),kG(
  "heptaicosary_escape",alphabet_mode="heptaicosesc"),kG(
  "hexaicosary_escape",alphabet_mode="hexaicosesc"),kG(
  "pentaicosary_escape",alphabet_mode="pentaicosesc"),kG(
  "icositetradary_escape",alphabet_mode="icositetresc"),kG(
  "icositridary_escape",alphabet_mode="icositriesc"),kG(
  "icosididary_escape",alphabet_mode="icosididesc"),kG(
  "icosihenary_escape",alphabet_mode="icosihenesc"),kG(
  "icosary_escape",alphabet_mode="icosaesc"),kG(
  "enneadecary_escape",alphabet_mode="enneaesc"),kG(
  "octodecary_escape",alphabet_mode="octaesc"),kG(
  "heptadecary_escape",alphabet_mode="heptaesc"),kG(
  "hexadecary_escape",alphabet_mode="hexaesc"),kG(
  "pentadecary_escape",alphabet_mode="pentaesc"),kG(
  "tetradecary_escape",alphabet_mode="tetraesc"),kG(
  "tridecary_escape",alphabet_mode="triesc"),kG(
  "duodecary_escape",alphabet_mode="duoesc"),kG(
  "undecary_escape",alphabet_mode="unesc"),kG("nonary_escape",
  alphabet_mode="nonesc"),kG("octonary_escape",alphabet_mode=
  "octesc"),kG("septenary_escape",alphabet_mode="septesc"),
  kG("senary_escape",alphabet_mode="senesc"),kG(
  "quinary_escape",alphabet_mode="quinesc"),kG(
  "quaternary_escape",alphabet_mode="quatesc"),kG(
  "ternary_escape",alphabet_mode="ternesc"),kG("decimal_escape",
  alphabet_mode="descesc"),kG("decimal_entity",alphabet_mode=
  "dent"),kG("binary_escape",alphabet_mode="binesc"),kG
  ("hex_escape",alphabet_mode="hexesc"),kG("octal_escape",
  alphabet_mode="octalesc"),kG("shell_escape",alphabet_mode=
  "shellesc"),kG("regex_escape",alphabet_mode="regexesc"),
  kG("js_escape",alphabet_mode="jsesc"),kG("css_escape"
  ,alphabet_mode="cssesc"),kG("html_entity",alphabet_mode="hent"
  ),kG("chr_printable",alphabet_mode="chrprint"),kG(
  "checksum_double_sha256",alphabet_mode="check"),kG("lf",
  line_mode="lf"),kG("longer_label",label_mode="longer"),
  kG("no_header_footer",container_mode="no_header_footer"),
  kG("header_footer_excluded",container_mode=
  "header_footer_excluded"),kG("crlfs_excluded",container_mode=
  "crlfs_excluded"),kG("container_excluded",container_mode=
  "data_only"),kG("data_8bit",data_mode="byte8"),kG(
  "data_utf8_newline",data_mode="utf8"),kG("data_dictionary",
  data_mode="dictionary"),kG("reversed",list(reversed(ids))),
  kG("hapax_merged",["__hapax__"if x in hapax else x for x in
  ids]),kG("hapax_removed",[x for x in ids if x not in hapax]),
  kG("dis_merged",["__dis__"if x in dis else x for x in ids])]
 for cap_k in(2,3,5):
  iS.append(kG(f"cap_{cap_k}_overflow",lq(
   cap_k)))
 half=n//2
 tb=[kG("first_half",ids[:half]),kG("second_half",
  ids[half:]),kG("even_positions",ids[1::2]),kG(
  "odd_positions",ids[0::2])]
 if hapax:
  nU=hr(hapax)[0];qu=[x for x in ids if x!=nU]
 else:
  qu=list(ids)
 sy=[]
 for x in ids:
  sy.append(x)
  if x in hapax:
   sy.append(x)
 kt=[kG("drop_one_hapax_type",qu),kG(
  "duplicate_hapax",sy)]
 variants=(tuple(iS),tuple(tb),tuple(kt))
 sgt=ty(freq)if n else{"h":0.0,"p0":0.0}
 rM=(sgt["h"]-sgt["p0"]*math.log(sgt["p0"]/v1)if sgt["p0"]>0 and v1
  >0 else sgt["h"])
 sb_h=mU(freq)[0];katz_h=ij(freq)[0];jm_h=lL(jm_qs(freqs))
 kn_h,mkn_h,_=mh(freq);wb_h,pr,_=ne(freq)
 sE,rE,sd_b=eD(ids);huff_l=ratio(mc,n)
 o6=ratio(gT,n);sH=float(nD(v))if v>1 else 0.0
 jf=(gj(ids,0.5)[0]/n if n else 0.0);lz_pt=ratio(q0,n)
 lz_c=len(mp(ids)["phrases"]);sX=lz_c*math.log2(n)/n if n>1 else 0.0
 ln2=math.log(2);ppm_pt=ratio(ppm["total_bits"],n)
 th=ratio(sum(ppm["escape_counts"].values()),n)
 sE=[("tetratriacontary",ratio(b_lz,n)*ln2),("tritriacontary",ratio(
  b8,n)*ln2),("dotriacontary",ratio(cn
  ,n)*ln2),("hentriacontary",ratio(b6,n)*ln2),(
  "triacontary",ratio(dv,n)*ln2),("enneaicosary",ratio(
  cK,n)*ln2),("octaicosary",ratio(dp,n)*
  ln2),("heptaicosary",ratio(cM,n)*ln2),("hexaicosary",
  ratio(dk,n)*ln2),("pentaicosary",ratio(
  cO,n)*ln2),("icositetradary",ratio(b7
  ,n)*ln2),("icositridary",ratio(cN,n)*ln2),(
  "icosididary",ratio(dl,n)*ln2),("icosihenary",ratio(
  dm,n)*ln2),("icosary",ratio(gD,n)*ln2),(
  "enneadecary",ratio(da,n)*ln2),("octodecary",ratio(
  d0,n)*ln2),("heptadecary",ratio(di,n)*ln2)
  ,("hexadecary",ratio(dT,n)*ln2),("pentadecary",ratio(
  dq,n)*ln2),("tetradecary",ratio(du,n)*ln2
  ),("tridecary",ratio(eW,n)*ln2),("duodecary",ratio(
  eI,n)*ln2),("undecary",ratio(fX,n)*ln2),(
  "nonary",ratio(ix,n)*ln2),("octonary",ratio(fK,n)
  *ln2),("septenary",ratio(eV,n)*ln2),("senary",ratio(
  iI,n)*ln2),("quinary",ratio(gO,n)*ln2),(
  "quaternary",ratio(d6,n)*ln2),("ternary",ratio(
  gW,n)*ln2),("decimal",ratio(gn,n)*ln2),("binary",
  ratio(hP,n)*ln2),("hex",ratio(od,n)*ln2),("octal",
  ratio(kf,n)*ln2),("shell",ratio(kz,n)*ln2),("regex",
  ratio(kj,n)*ln2),("js",ratio(qM,n)*ln2),("css",ratio(
  nN,n)*ln2),("hent",ratio(mb,n)*ln2),("uesc",ratio(
  m7,n)*ln2),("utf7",ratio(nc,n)*ln2),("puny",ratio(
  mQ,n)*ln2),("pct",ratio(oQ,n)*ln2),("qp",ratio(rv,
  n)*ln2),("base91",ratio(hM,n)*ln2),("z85",ratio(pv,n)*
  ln2),("base45",ratio(hH,n)*ln2),("base62",ratio(hJ,
  n)*ln2),("base58",ratio(hI,n)*ln2),("base85",ratio(
  hL,n)*ln2),("base16",ratio(hF,n)*ln2),("base32",
  ratio(hG,n)*ln2),("base64",ratio(hK,n)*ln2),("yenc"
  ,ratio(ng,n)*ln2),("xxe",ratio(pt,n)*ln2),("uue",ratio(
  pp,n)*ln2),("hqx",ratio(og,n)*ln2),("hog",ratio(oe
  ,n)*ln2),("grp",ratio(n9,n)*ln2),("wad",ratio(pq,n)*ln2),
  ("pak",ratio(oP,n)*ln2),("zoo",ratio(pA,n)*ln2),("arc",
  ratio(nu,n)*ln2),("lha",ratio(on,n)*ln2),("arj",ratio(
  nw,n)*ln2),("cab",ratio(nC,n)*ln2),("rar",ratio(oY
  ,n)*ln2),("ar",ratio(p4,n)*ln2),("cpio",ratio(lD,n)*ln2),
  ("tar",ratio(pg,n)*ln2),("7z",ratio(iJ,n)*ln2),("zip",
  ratio(py,n)*ln2),("zlib",ratio(nh,n)*ln2),("gzip",ratio(
  l5,n)*ln2),("xz",ratio(r4,n)*ln2),("bzip2",ratio(
  jB,n)*ln2),("lzx",ratio(oD,n)*ln2),("lznt1",ratio(
  kb,n)*ln2),("lzrw",ratio(mt,n)*ln2),("lzjb",ratio(
  mq,n)*ln2),("lzf",ratio(ox,n)*ln2),("lzma",ratio(
  mr,n)*ln2),("lzo",ratio(oA,n)*ln2),("snappy",ratio(
  iM,n)*ln2),("lz4",ratio(ow,n)*ln2),("zstd",ratio(
  ni,n)*ln2),("brotli",ratio(hR,n)*ln2),("deflate",
  ratio(go,n)*ln2),("lzss",ratio(mv,n)*ln2),("lzw",
  ratio(q4(ids)["total"],n)*ln2),("lz77",ratio(mv,n)*ln2),(
  "adaptive_huffman",ratio(gk(ids),n)*ln2),("elias_delta",
  ratio(sA["totals"]["delta"],n)*ln2),("elias_gamma",ratio(sA[
  "totals"]["gamma"],n)*ln2),("elias_omega",ratio(sA["totals"][
  "omega"],n)*ln2),("package_merge",ratio(pm_c["total"],n)*ln2),(
  "package_merge_l",10.0 if n else 0.0),("golomb",ratio(gol["total"],n)*
  ln2),("golomb_m",float(gol["m"])if n else 0.0),("tans",ratio(tans_c[
  "total_bits"],n)*ln2),("tans_e",float(tans_c["e"])if n else 0.0),(
  "rans",ratio(rans_c["total_bits"],n)*ln2),("rans_e",float(rans_c["e"])
  if n else 0.0),("dmc",ratio(dmc["total_bits"],n)*ln2),("dmc_states",
  float(len(dmc["states"]))if n else 0.0),("repair",rep["per_token"]*ln2)
  ,("repair_g_over_n",rep["g_over_n"]),("ctw",ratio(ctw["total_bits"],n)*
  ln2),("ppm",ppm_pt*ln2),("ppm_escapes_per_token",th),("bwt_mtf",
  bwt["per_token"]*ln2),("bwt_run_count_share",ratio(bwt["run_count"],bwt
  ["m"])),("lz78",lz_pt*ln2),("lz78_normalized_complexity",sX),(
  "huffman",huff_l*ln2),("shannon_length",o6*ln2),("fixed_length",
  sH*ln2),("arithmetic_ideal",h_bits*ln2),("arithmetic_terminated",
  ratio(sR+2,n)*ln2 if n else 0.0),("adaptive_arithmetic_alpha_0p5",
  jf*ln2),("simple_good_turing",sgt["h"]),(
  "simple_good_turing_full",rM),("stupid_backoff",sb_h),(
  "katz_backoff",katz_h),("jelinek_mercer",jm_h),("kneser_ney",kn_h),(
  "modified_kneser_ney",mkn_h),("witten_bell",wb_h),("witten_bell_full",
  pr),("perks",h5(freqs,ratio(1,v))[0]),("laplace",
  h5(freqs,1.0)[0]),("jeffreys",h5(freqs,0.5)[0]),(
  "wolpert_wolf",h5(freqs,1/math.sqrt(n)if n else 0.0)[0]),(
  "nsb",s9(freqs)["primary"])]+sE
 mR={"package_merge_l","golomb_m","tans_e","rans_e","simpson",
  "gini_simpson","berger_parker","lz78_normalized_complexity",
  "bwt_run_count_share","ppm_escapes_per_token","repair_g_over_n",
  "dmc_states"}
 tx=sd_b/ln2;entropy_comp=[]
 for label,val in sE:
  val_b=val if label in mR else val/ln2
  entropy_comp.append((label,r12(val_b),r12(val_b-h_bits),r12(ratio(val_b
   ,h_bits)),r12(val_b-per_token),r12(ratio(val_b,per_token)),r12(ratio(
   val_b-h_bits,tx)),r12(ratio(val_b-per_token,tx))))
 exp_h=math.exp(h)if n else 0.0;two_lz=2.0**min(per_token,1000.0)if n else 0.0
 richness_comp=[(label,r12(val),r12(val-exp_h),r12(ratio(val,exp_h)),r12(
  val-two_lz),r12(ratio(val,two_lz)))for label,val in rE]
 shares=(r12(ratio(v1,v)),r12(ratio(v2,v)),r12(ratio(v-v1,v)),r12(ratio(
  v1,n)),r12(ratio(2*v2,n)))
 first_pos={}
 for _i,_x in enumerate(ids,1):
  first_pos.setdefault(_x,_i)
 spectrum=[];qm=nO=sr=cum_lz=0.0
 for k in range(1,11):
  group=[x for x in freq if freq[x]==k];count=len(group);qm+=ratio(count,v)
  nO+=ratio(k*count,n)
  n7=(count*(k/n)*(-math.log(k/n))/h if n and h>0 else 0.0);sr+=n7
  idx=[i for i,x in enumerate(ids)if freq[x]==k]
  qZ=ratio(sum(occ_lengths[i]for i in idx),b_lz);cum_lz+=qZ
  spectrum.append((k,count,r12(ratio(count,v)),r12(ratio(k*count,n)),r12(
   qm),r12(nO),r12(n7),r12(sr),r12(qZ),r12
   (cum_lz),r12(s4([occ_lengths[i]for i in idx])),r12(s4([
   first_pos[x]for x in group]))))
 gt=[x for x in freq if freq[x]>10]
 gt_ent=sum((freq[x]/n)*(-math.log(freq[x]/n))/h for x in gt)if n and h>0 else 0.0
 gt_idx=[i for i,x in enumerate(ids)if freq[x]>10]
 gt_lz=ratio(sum(occ_lengths[i]for i in gt_idx),b_lz)
 spectrum.append(("gt10",len(gt),r12(ratio(len(gt),v)),r12(ratio(sum(freq
  [x]for x in gt),n)),r12(ratio(v,v)),r12(ratio(n,n)),r12(gt_ent),r12(
  sr+gt_ent),r12(gt_lz),r12(cum_lz+gt_lz),r12(s4([occ_lengths[i
  ]for i in gt_idx])),r12(s4([first_pos[x]for x in gt]))))
 nL=(h_bits,per_token)
 h6=hr(x for x,f in freq.items()if f>=3);per_id=[]
 tm,tl={},{}
 for ident in h6:
  f=freq[ident];p=ratio(f,n);o4= -math.log2(p)if p>0 else 0.0
  term= -p*math.log(p)if p>0 else 0.0;tc=list(ids);tc.remove(ident)
  rX=[x for x in ids if x!=ident]
  def leave(seq):
   rK=jX(seq)
   hb=(d5(rK)/math.log(2)if seq else 0.0)
   vals=(hb,ratio(bT(seq)["total"],len(seq)))
   out=[r12(x)for x in vals]
   for val,base in zip(vals,nL):
    out.append(r12(val-base));out.append(r12(ratio(val,base)))
   return tuple(out),vals
  occ,rj=leave(tc);typ,rW=leave(rX)
  tm[ident]=rW[1]-nL[1];tl[ident]=rj[1]-nL[1]
  le=sum(occ_lengths[i]for i,x in enumerate(ids)if x==ident)
  per_id.append((ident,f,r12(p),r12(o4),r12(term),r12(ratio(term,h
   )),core["covering_counts"].get(ident,0),core["covered_counts"].get(
   ident,0),r12(le),r12(ratio(le,b_lz)))+occ+typ)
 if h6:
  ny=[lambda d:d< -0.1,lambda d:-0.1<=d< -0.01,lambda d:-0.01<=d<0
   ,lambda d:0<=d<0.01,lambda d:0.01<=d<0.1,lambda d:d>=0.1]
  sh=[hr(x for x in h6 if test(tm[x]))for
   test in ny]
  nX=sorted(h6,key=lambda x:(-freq[x],repr(x)))
  qv=sorted(h6,key=lambda x:(freq[x],repr(x)))
  def entry(x):
   p=ratio(freq[x],n)
   return(x,freq[x],r12(-math.log2(p))if p>0 else 0.0,r12(sum(occ_lengths
    [i]for i,y in enumerate(ids)if y==x)),r12(tm[x]),r12(tl[x])
    )
  eligible=(len(h6),stats4([tm[x]for x in h6]),
   stats4([tl[x]for x in h6]),[(len(bd),bd)for bd in
   sh],[entry(x)for x in nX[:10]],[entry(x)for x in qv[
   :10]],per_id)
 else:
  eligible=(0,(0.0,)*4,(0.0,)*4,[(0,[])]*6,[],[],[])
 if n and v:
  vals=list(freq.values())
  summary=[r12(v/n),r12(n/v),r12(oI(vals)),r12(tg(vals))]
  bands={"above_mean":hr(x for x,f in freq.items()if f*v>n),
   "at_mean":hr(x for x,f in freq.items()if f*v==n),
   "below_mean":hr(x for x,f in freq.items()if f*v<n)}
 else:
  summary=[0.0,0.0,0.0,0.0];bands={"above_mean":[],"at_mean":[],"below_mean":[]}
 return{"plugin":plugin,"tetratriacontary":bO,
  "primary":r12(primary),"variants":variants,"entropy_comp":entropy_comp,
  "richness_comp":richness_comp,"shares":shares,"spectrum":spectrum,
  "eligible":eligible,"summary":summary,"bands":bands}
def m6(ids):
 freq=jX(ids);n=len(ids)
 if not n:
  return[0.0,0.0,0.0]
 desc=sorted(freq.values(),reverse=True)
 return[r12(sum(desc[:min(k,len(desc))])/n)for k in(1,5,10)]
def nS():
 return[p.read_text(errors="replace")for p in sorted(REPO.rglob("*.md"))]
def jI():
 out=[]
 for text in nS():
  out+=re.findall(r"analyze_results identifier-tetratriacontary-escape",
   text,flags=re.IGNORECASE)
 return out
def eH():
 return sum(len(re.findall(r"identifier-tetratriacontary-escape",t,flags=
  re.IGNORECASE))for t in nS())
def test_analyze_results_identifier_tetratriacontary_escape_total():
 ids=do();assert len(ids)==EXPECTED_TOTAL
 assert len(set(ids))==EXPECTED_DISTINCT
def test_analyze_results_identifier_tetratriacontary_escape_maximum():
 ids=do()
 assert max(jX(ids).values())==EXPECTED_MAX_FREQUENCY
 assert hE(ids,EXPECTED_MAX_FREQUENCY)==EXPECTED_MAX_SORTED
def test_analyze_results_identifier_tetratriacontary_escape_minimum():
 ids=do()
 assert min(jX(ids).values())==EXPECTED_MIN_FREQUENCY
 assert hE(ids,EXPECTED_MIN_FREQUENCY)==EXPECTED_MIN_SORTED
def test_analyze_results_identifier_tetratriacontary_escape_plugin():
 tj=bv(do())
 assert tj["plugin"]==EXPECTED_PLUGIN;h=EXPECTED_PLUGIN[0]
 assert abs(EXPECTED_PLUGIN[1]-h/math.log(2))<1e-9
 assert abs(EXPECTED_PLUGIN[3]-math.exp(h))<1e-9
def test_analyze_results_identifier_tetratriacontary_escape_primary():
 tj=bv(do())
 assert tj["tetratriacontary"]==EXPECTED_TETRATRIACONTARY
 assert tj["primary"]==EXPECTED_PRIMARY;prim=EXPECTED_TETRATRIACONTARY[0]
 assert abs(prim[1]-EXPECTED_PRIMARY)<1e-9
 assert abs(prim[1]-prim[0]/EXPECTED_TOTAL)<1e-9;assert prim[7]+prim[8]==prim[0]
 assert abs(prim[9]+prim[10]-1.0)<1e-9
 assert abs(prim[3]-(prim[1]-EXPECTED_PLUGIN[1]))<1e-9
 assert prim[12]+prim[13]+prim[14]==prim[11];assert prim[15]==1 and prim[17]==0
 assert prim[18]==EXPECTED_TOTAL;assert sum(r[1]for r in prim[25])==prim[13]+prim[14]
 assert sum(r[1]for r in prim[26])==prim[13]+prim[14]
 assert sum(r[1]for r in prim[27])==prim[13]
 assert sum(r[1]for r in prim[29])==prim[0]
 assert[r[0]for r in prim[29]]==["header","header_crlf","v_chars",
  "tetratriacontary_digit_chars","backslash_chars",
  "tritriacontary_digit_chars","x_chars","octal_digit_chars",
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
 assert sum(prim[42][22][17][1])==2*prim[42][23];assert len(prim[42][22][17][1])==34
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
 assert prim[42][39]==(0,11,0);assert len(EXPECTED_TETRATRIACONTARY[1])==113
 assert EXPECTED_TETRATRIACONTARY[1][0][0]=="tetratriacontary"
 assert EXPECTED_TETRATRIACONTARY[1][1][0]=="tritriacontary"
 assert EXPECTED_TETRATRIACONTARY[1][2][0]=="dotriacontary"
 assert EXPECTED_TETRATRIACONTARY[1][3][0]=="hentriacontary"
 assert EXPECTED_TETRATRIACONTARY[1][4][0]=="triacontary"
 assert EXPECTED_TETRATRIACONTARY[1][5][0]=="enneaicosary"
 assert EXPECTED_TETRATRIACONTARY[1][6][0]=="octaicosary"
 assert EXPECTED_TETRATRIACONTARY[1][7][0]=="heptaicosary"
 assert EXPECTED_TETRATRIACONTARY[1][8][0]=="hexaicosary"
 assert EXPECTED_TETRATRIACONTARY[1][9][0]=="pentaicosary"
 assert EXPECTED_TETRATRIACONTARY[1][10][0]=="icositetradary"
 assert EXPECTED_TETRATRIACONTARY[1][11][0]=="icositridary"
 assert EXPECTED_TETRATRIACONTARY[1][12][0]=="icosididary"
 assert EXPECTED_TETRATRIACONTARY[1][13][0]=="icosihenary"
 assert EXPECTED_TETRATRIACONTARY[1][14][0]=="icosary"
 assert EXPECTED_TETRATRIACONTARY[1][15][0]=="enneadecary"
 assert EXPECTED_TETRATRIACONTARY[1][16][0]=="octodecary"
 assert EXPECTED_TETRATRIACONTARY[1][17][0]=="heptadecary"
 assert EXPECTED_TETRATRIACONTARY[1][18][0]=="hexadecary"
 assert EXPECTED_TETRATRIACONTARY[1][19][0]=="pentadecary"
 assert EXPECTED_TETRATRIACONTARY[1][20][0]=="tetradecary"
 assert EXPECTED_TETRATRIACONTARY[1][21][0]=="tridecary"
 assert EXPECTED_TETRATRIACONTARY[1][22][0]=="duodecary"
 assert EXPECTED_TETRATRIACONTARY[1][23][0]=="undecary"
 assert EXPECTED_TETRATRIACONTARY[1][24][0]=="nonary"
 assert EXPECTED_TETRATRIACONTARY[1][25][0]=="octonary"
 assert EXPECTED_TETRATRIACONTARY[1][26][0]=="septenary"
 assert EXPECTED_TETRATRIACONTARY[1][27][0]=="senary"
 assert EXPECTED_TETRATRIACONTARY[1][28][0]=="quinary"
 assert EXPECTED_TETRATRIACONTARY[1][29][0]=="quaternary"
 assert EXPECTED_TETRATRIACONTARY[1][30][0]=="ternary"
 assert EXPECTED_TETRATRIACONTARY[1][31][0]=="decimal"
 assert EXPECTED_TETRATRIACONTARY[1][32][0]=="binary"
 assert EXPECTED_TETRATRIACONTARY[1][33][0]=="hex"
 assert EXPECTED_TETRATRIACONTARY[1][34][0]=="octal"
 assert EXPECTED_TETRATRIACONTARY[1][35][0]=="shell"
 assert EXPECTED_TETRATRIACONTARY[1][36][0]=="regex"
 assert EXPECTED_TETRATRIACONTARY[1][37][0]=="js"
 assert EXPECTED_TETRATRIACONTARY[1][38][0]=="css"
 assert EXPECTED_TETRATRIACONTARY[1][39][0]=="hent"
 assert EXPECTED_TETRATRIACONTARY[1][40][0]=="uesc"
 assert EXPECTED_TETRATRIACONTARY[1][41][0]=="utf7"
 assert EXPECTED_TETRATRIACONTARY[1][42][0]=="puny"
 assert EXPECTED_TETRATRIACONTARY[1][43][0]=="pct"
 assert EXPECTED_TETRATRIACONTARY[1][44][0]=="qp"
 assert EXPECTED_TETRATRIACONTARY[1][45][0]=="base91"
 assert EXPECTED_TETRATRIACONTARY[1][46][0]=="z85"
 assert EXPECTED_TETRATRIACONTARY[1][47][0]=="base45"
 assert EXPECTED_TETRATRIACONTARY[1][48][0]=="base62"
 assert EXPECTED_TETRATRIACONTARY[1][49][0]=="base58"
 assert EXPECTED_TETRATRIACONTARY[1][50][0]=="base85"
 assert EXPECTED_TETRATRIACONTARY[1][51][0]=="base16"
 assert EXPECTED_TETRATRIACONTARY[1][52][0]=="base32"
 assert EXPECTED_TETRATRIACONTARY[1][53][0]=="base64"
 assert EXPECTED_TETRATRIACONTARY[1][54][0]=="yenc"
 assert EXPECTED_TETRATRIACONTARY[1][55][0]=="xxe"
 assert EXPECTED_TETRATRIACONTARY[1][56][0]=="uue"
 assert EXPECTED_TETRATRIACONTARY[1][57][0]=="hqx"
 assert EXPECTED_TETRATRIACONTARY[1][58][0]=="hog"
 assert EXPECTED_TETRATRIACONTARY[1][59][0]=="grp"
 assert EXPECTED_TETRATRIACONTARY[1][60][0]=="wad"
 assert EXPECTED_TETRATRIACONTARY[1][61][0]=="pak"
 assert EXPECTED_TETRATRIACONTARY[1][62][0]=="zoo"
 assert EXPECTED_TETRATRIACONTARY[1][63][0]=="arc"
 assert EXPECTED_TETRATRIACONTARY[1][64][0]=="lha"
 assert EXPECTED_TETRATRIACONTARY[1][65][0]=="arj"
 assert EXPECTED_TETRATRIACONTARY[1][66][0]=="cab"
 assert EXPECTED_TETRATRIACONTARY[1][67][0]=="rar"
 assert EXPECTED_TETRATRIACONTARY[1][68][0]=="ar"
 assert EXPECTED_TETRATRIACONTARY[1][69][0]=="cpio"
 assert EXPECTED_TETRATRIACONTARY[1][70][0]=="tar"
 assert EXPECTED_TETRATRIACONTARY[1][71][0]=="7z"
 assert EXPECTED_TETRATRIACONTARY[1][72][0]=="zip"
 assert EXPECTED_TETRATRIACONTARY[1][73][0]=="zlib"
 assert EXPECTED_TETRATRIACONTARY[1][74][0]=="gzip"
 assert prim[42][22][7][0]=="v_count"
 assert prim[42][22][8][0]=="tetratriacontary_digit_count"
 assert prim[42][22][9][0]=="backslase_count"
 assert prim[42][22][10][0]=="tritriacontary_digit_count"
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
 assert EXPECTED_TETRATRIACONTARY[1][75][0]=="xz"
 for row in EXPECTED_TETRATRIACONTARY[1]:
  assert abs(row[2]-(prim[0]-row[1]))<1e-9;assert abs(row[4]-(row[1]-prim[0]))<1e-9
 token=EXPECTED_TETRATRIACONTARY[2];assert len(token[0])==min(10,prim[11]+prim[17])
 assert len(token[1])==min(10,prim[11]+prim[17])
 for elem in token[0]+token[1]:
  assert elem[2]in("literal","rep_match","explicit_match","uncompressed")
  assert elem[6]>0
  if elem[2]=="literal":
   assert elem[4]==1
  elif elem[2]in("rep_match","explicit_match"):
   assert elem[4]>=2;assert elem[5]>=1
def test_analyze_results_identifier_tetratriacontary_escape_prefix():
 rows=EXPECTED_TETRATRIACONTARY[3];prim=EXPECTED_TETRATRIACONTARY[0]
 assert rows[-1][0]==EXPECTED_TOTAL;assert rows[-1][2]==prim[0]
 for row in rows:
  assert abs(row[3]-row[2]/row[0])<1e-9;assert abs(row[4]-row[2]/row[0])<1e-9
def test_analyze_results_identifier_tetratriacontary_escape_variants():
 tj=bv(do())
 assert tj["variants"]==EXPECTED_VARIANTS;rows=EXPECTED_VARIANTS[0]
 assert len(rows)==63
 for row in rows:
  assert row[3]+row[4]==row[1];assert row[5]>=row[7]
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
  assert row[10]is True or(row[0]=="data_8bit"and EXPECTED_DISTINCT>256),row[
   0]
def test_analyze_results_identifier_tetratriacontary_escape_nv_sens():
 nv=EXPECTED_VARIANTS[1]
 assert[r[0]for r in nv]==["first_half","second_half","even_positions",
  "odd_positions"]
 for row in nv:
  assert row[3]+row[4]==row[1];assert row[10]is True
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
 sens=EXPECTED_VARIANTS[2];assert len(sens)==2
 for row in sens:
  assert row[10]is True;assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_tetratriacontary_escape_comp():
 tj=bv(do())
 assert tj["entropy_comp"]==EXPECTED_ENTROPY_COMP
 assert len(EXPECTED_ENTROPY_COMP)==146
 assert[r[0]for r in EXPECTED_ENTROPY_COMP[:6]]==["tetratriacontary",
  "tritriacontary","dotriacontary","hentriacontary","triacontary",
  "enneaicosary"]
 for row in EXPECTED_ENTROPY_COMP:
  assert abs(row[2]-(row[1]-EXPECTED_PLUGIN[1]))<1e-9
  assert abs(row[4]-(row[1]-EXPECTED_PRIMARY))<1e-9
 assert tj["richness_comp"]==EXPECTED_RICHNESS_COMP
 assert len(EXPECTED_RICHNESS_COMP)==14;assert tj["shares"]==EXPECTED_SHARES
 assert abs(EXPECTED_RICHNESS_COMP[-1][1]-EXPECTED_DISTINCT/
  EXPECTED_TOTAL)<1e-9
def test_analyze_results_identifier_tetratriacontary_escape_spectrum():
 tj=bv(do())
 assert tj["spectrum"]==EXPECTED_SPECTRUM
 assert[r[0]for r in EXPECTED_SPECTRUM]==list(range(1,11))+["gt10"]
 assert sum(r[1]for r in EXPECTED_SPECTRUM)==EXPECTED_DISTINCT
 assert EXPECTED_SPECTRUM[-1][4]==1.0;assert EXPECTED_SPECTRUM[-1][5]==1.0
 assert EXPECTED_SPECTRUM[-1][9]==1.0
def test_analyze_results_identifier_tetratriacontary_escape_eligible():
 tj=bv(do())
 assert tj["eligible"]==EXPECTED_ELIGIBLE
def test_analyze_results_identifier_tetratriacontary_escape_elig_ids():
 p8=[]
 for count,band in EXPECTED_ELIGIBLE[3]:
  assert count==len(band);assert band==sorted(band);p8+=band
 assert len(EXPECTED_ELIGIBLE[3])==6;assert len(p8)==EXPECTED_ELIGIBLE[0]
 assert len(set(p8))==len(p8);per_id=EXPECTED_ELIGIBLE[6]
 assert[e[0]for e in per_id]==sorted(p8);assert all(e[1]>=3 for e in per_id)
 for entry in per_id:
  assert len(entry)==22;assert abs(entry[2]-entry[1]/EXPECTED_TOTAL)<1e-9
  assert abs(entry[3]+math.log2(entry[2]))<1e-9;assert entry[6]>=1
  assert entry[7]<=entry[1];assert entry[8]>=0.0;assert 0.0<=entry[9]<=1.0
  assert abs(entry[14]-(entry[11]-EXPECTED_PRIMARY))<1e-9
  assert abs(entry[20]-(entry[17]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_tetratriacontary_escape_elig_order():
 top_f=[e[1]for e in EXPECTED_ELIGIBLE[4]]
 qa=[e[1]for e in EXPECTED_ELIGIBLE[5]]
 assert top_f==sorted(top_f,reverse=True);assert qa==sorted(qa)
 for stats in EXPECTED_ELIGIBLE[1:3]:
  assert stats[2]<=stats[1]<=stats[3];assert stats[2]<=stats[0]<=stats[3]
def test_analyze_results_identifier_tetratriacontary_escape_summary():
 tj=bv(do())
 assert tj["summary"]==EXPECTED_SUMMARY
 assert abs(EXPECTED_SUMMARY[0]-EXPECTED_DISTINCT/EXPECTED_TOTAL)<1e-9
 assert abs(EXPECTED_SUMMARY[1]-EXPECTED_TOTAL/EXPECTED_DISTINCT)<1e-9
def test_analyze_results_identifier_tetratriacontary_escape_bands():
 tj=bv(do())
 assert tj["bands"]==EXPECTED_BANDS
 counts={k:len(v)for k,v in EXPECTED_BANDS.items()}
 assert counts==EXPECTED_BAND_COUNTS;assert sum(counts.values())==EXPECTED_DISTINCT
def test_analyze_results_identifier_tetratriacontary_escape_top_shares():
 ids=do();assert m6(ids)==EXPECTED_TOP_SHARES
 assert EXPECTED_TOP_SHARES[0]<=EXPECTED_TOP_SHARES[1]
 assert EXPECTED_TOP_SHARES[1]<=EXPECTED_TOP_SHARES[2]
def test_analyze_results_identifier_tetratriacontary_escape_top10():
 freq=jX(do())
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_TOP10
def test_analyze_results_identifier_tetratriacontary_escape_bottom10():
 freq=jX(do())
 ranked=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_BOTTOM10
def test_analyze_results_identifier_tetratriacontary_escape_dist():
 freq=jX(do())
 dist=dict(sorted(Counter(freq.values()).items()));assert dist==EXPECTED_FOF
 assert sum(dist.values())==EXPECTED_DISTINCT
 assert sum(f*c for f,c in dist.items())==EXPECTED_TOTAL
def test_analyze_results_identifier_tetratriacontary_escape_probes():
 gamma=0.5772156649015328606;assert abs(sx(1)+gamma)<1e-9
 assert abs(rV(1)-math.pi**2/6)<1e-9;assert fH(5)=="00101"
 assert fD(5)=="01101";assert fL(4)=="101000"
 assert cy(1)==[0];assert cy(2)==[1]
 assert cy(3)==[0,0];assert cy(4)==[1,0]
 assert eA(0)==8
 assert bt(b"","primary",64,b"\r\n")==(b"",0,(0,0,0
  ,0,0,0,0,-1,0,0,0,0.0,0,(0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
  0,0,0,0,0,0,0,0,0,0,0),0,0),[])
 assert bt(b"\x00","primary",64,b"\r\n")[0]==b"\\v00"
 assert bt(b"Hello","primary",64,b"\r\n")[0]==b"\\v24\\v2X\\v36"b"\\v36\\v39"
 assert bt(b"\x00\xff","primary",64,b"\r\n")[0]==b"\\v00\\v7H"
 assert bt(b"\x00\x01\x0a\xff","minimal",64,b"\r\n"
  )[0]==b"\\v0\\v1\\vA\\v7H"
 assert bt(b"\x00\xff","heptaicosesc",64,b"\r\n")[0
  ]==b"\\a00\\a9C"
 assert bf(b"\\a00\\a9C\r\n","heptaicosesc",64
  ,b"\r\n",[8])==b"\x00\xff"
 assert bf(b"\\a9D\r\n","heptaicosesc",64,
  b"\r\n",[4])is None
 assert bt(b"\x00\xff","tritriacontesc",64,b"\r\n")[
  0]==b"\\b00\\b7O"
 assert bf(b"\\b00\\b7O\r\n","tritriacontesc",
  64,b"\r\n",[8])==b"\x00\xff"
 assert bf(b"\\b7P\r\n","tritriacontesc",64,
  b"\r\n",[4])is None
 assert bt(b"\x00\xff","dotriacontesc",64,b"\r\n")[
  0]==b"\\r00\\r7V"
 assert bf(b"\\r00\\r7V\r\n","dotriacontesc",
  64,b"\r\n",[8])==b"\x00\xff"
 assert bf(b"\\r80\r\n","dotriacontesc",64,
  b"\r\n",[4])is None
 assert bt(b"\x00\xff","hentriacontesc",64,b"\r\n")[
  0]==b"\\f00\\f87"
 assert bf(b"\\f00\\f87\r\n","hentriacontesc",
  64,b"\r\n",[8])==b"\x00\xff"
 assert bf(b"\\f88\r\n","hentriacontesc",64,
  b"\r\n",[4])is None
 assert bt(b"\x00\xff","triacontesc",64,b"\r\n")[0]\
  ==b"\\m00\\m8F"
 assert bf(b"\\m00\\m8F\r\n","triacontesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bf(b"\\m8G\r\n","triacontesc",64,
  b"\r\n",[4])is None
 assert bt(b"\x00\xff","enneaicosesc",64,b"\r\n")[0
  ]==b"\\l00\\l8N"
 assert bf(b"\\l00\\l8N\r\n","enneaicosesc",64
  ,b"\r\n",[8])==b"\x00\xff"
 assert bf(b"\\l8O\r\n","enneaicosesc",64,
  b"\r\n",[4])is None
 assert bt(b"\x00\xff","octaicosesc",64,b"\r\n")[0]\
  ==b"\\j00\\j93"
 assert bf(b"\\j00\\j93\r\n","octaicosesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bf(b"\\j94\r\n","octaicosesc",64,
  b"\r\n",[4])is None
 assert bt(b"\x00\xff","hexaicosesc",64,b"\r\n")[0]\
  ==b"\\z00\\z9L"
 assert bf(b"\\z00\\z9L\r\n","hexaicosesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bf(b"\\z9M\r\n","hexaicosesc",64,
  b"\r\n",[4])is None
 assert bt(b"\x00\xff","pentaicosesc",64,b"\r\n")[0
  ]==b"\\y00\\yA5"
 assert bf(b"\\y00\\yA5\r\n","pentaicosesc",64
  ,b"\r\n",[8])==b"\x00\xff"
 assert bf(b"\\yA6\r\n","pentaicosesc",64,
  b"\r\n",[4])is None
 assert bt(b"\x00\xff","icositetresc",64,b"\r\n")[0
  ]==b"\\k00\\kAF"
 assert bf(b"\\k00\\kAF\r\n","icositetresc",64
  ,b"\r\n",[8])==b"\x00\xff"
 assert bf(b"\\kB0\r\n","icositetresc",64,
  b"\r\n",[4])is None
 assert bt(b"\x00\xff","icositriesc",64,b"\r\n")[0]\
  ==b"\\g00\\gB2"
 assert bf(b"\\g00\\gB2\r\n","icositriesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bf(b"\\gB3\r\n","icositriesc",64,
  b"\r\n",[4])is None
 assert bt(b"\x00\xff","icosididesc",64,b"\r\n")[0]\
  ==b"\\v00\\vBD"
 assert bf(b"\\v00\\vBD\r\n","icosididesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bf(b"\\vBE\r\n","icosididesc",64,
  b"\r\n",[4])is None
 assert bt(b"\x00\xff","icosihenesc",64,b"\r\n")[0]\
  ==b"\\w00\\wC3"
 assert bf(b"\\w00\\wC3\r\n","icosihenesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bf(b"\\wC4\r\n","icosihenesc",64,
  b"\r\n",[4])is None
 assert bt(b"\x00\xff","icosaesc",64,b"\r\n")[0]==b"\\i00\\iCF"
 assert bf(b"\\i00\\iCF\r\n","icosaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bf(b"\\iCG\r\n","icosaesc",64,b"\r\n",
  [4])is None
 assert bt(b"\x00\xff","enneaesc",64,b"\r\n")[0]==b"\\n00\\nD8"
 assert bf(b"\\n00\\nD8\r\n","enneaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bf(b"\\nD9\r\n","enneaesc",64,b"\r\n",
  [4])is None
 assert bt(b"\x00\xff","octaesc",64,b"\r\n")[0]==b"\\o00\\oE3"
 assert bf(b"\\o00\\oE3\r\n","octaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bf(b"\\oE4\r\n","octaesc",64,b"\r\n",[
  4])is None
 assert bt(b"\x00\xff","heptaesc",64,b"\r\n")[0]==b"\\e00\\eF0"
 assert bf(b"\\e00\\eF0\r\n","heptaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bf(b"\\eF1\r\n","heptaesc",64,b"\r\n",
  [4])is None
 assert bt(b"\x00\xff","hexaesc",64,b"\r\n")[0]==b"\\h00\\hFF"
 assert bf(b"\\h00\\hFF\r\n","hexaesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert bf(b"\\hff\r\n","hexaesc",64,b"\r\n",[
  4])is None
 assert bt(b"\x00\xff","pentaesc",64,b"\r\n")[0]==b"\\p000\\p120"
 assert bf(b"\\p000\\p120\r\n","pentaesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bf(b"\\p121\r\n","pentaesc",64,b"\r\n"
  ,[5])is None
 assert bt(b"\x00\xff","tetraesc",64,b"\r\n")[0]==b"\\q000\\q143"
 assert bf(b"\\q000\\q143\r\n","tetraesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bf(b"\\q144\r\n","tetraesc",64,b"\r\n"
  ,[5])is None
 assert bt(b"\x00\xff","triesc",64,b"\r\n")[0]==b"\\t000\\t168"
 assert bf(b"\\t000\\t168\r\n","triesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bf(b"\\t169\r\n","triesc",64,b"\r\n",[
  5])is None
 assert bt(b"\x00\xff","duoesc",64,b"\r\n")[0]==b"\\d000\\d193"
 assert bt(b"\x00\xff","unesc",64,b"\r\n")[0]==b"\\u000\\u212"
 assert bt(b"\x00\xff","nonesc",64,b"\r\n")[0]==b"\\9000\\9313"
 assert bt(b"\x00\xff","octesc",64,b"\r\n")[0]==b"\\8000\\8377"
 assert bt(b"\x00\xff","septesc",64,b"\r\n")[0]==b"\\7000\\7513"
 assert bt(b"\x00\xff","ternesc",64,b"\r\n")[0]==b"\\t000000\\t100110"
 assert bt(b"Hi&<>$'\\\x00","chrprint",64,b"\r\n")[
  0]==b"Hi&<>$'\\v2O\\v00"
 assert bf(b"\\v00\r\n","primary",64,b"\r\n",[
  4])==b"\x00"
 assert bf(b"\\v24\\v2X\r\n","primary",64,
  b"\r\n",[8])==b"He"
 assert bf(b"\\v7H\r\n","primary",64,b"\r\n",[
  4])==b"\xff"
 assert bf(b"\\v0a\r\n","primary",64,b"\r\n",[
  4])is None
 assert bf(b"\\v0b\r\n","primary",64,b"\r\n",[
  4])is None
 assert bf(b"\\v0c\r\n","primary",64,b"\r\n",[
  4])is None
 assert bf(b"\\v0d\r\n","primary",64,b"\r\n",[
  4])is None
 assert bf(b"\\v0e\r\n","primary",64,b"\r\n",[
  4])is None
 assert bf(b"\\v0f\r\n","primary",64,b"\r\n",[
  4])is None
 assert bf(b"\\v0g\r\n","primary",64,b"\r\n",[
  4])is None
 assert bf(b"\\v0h\r\n","primary",64,b"\r\n",[
  4])is None
 assert bf(b"\\v0i\r\n","primary",64,b"\r\n",[
  4])is None
 assert bf(b"\\v0j\r\n","primary",64,b"\r\n",[
  4])is None
 assert bf(b"\\v0k\r\n","primary",64,b"\r\n",[
  4])is None
 assert bf(b"\\v0l\r\n","primary",64,b"\r\n",[
  4])is None
 assert bf(b"\\v0m\r\n","primary",64,b"\r\n",[
  4])is None
 assert bf(b"\\v0n\r\n","primary",64,b"\r\n",[
  4])is None
 assert bf(b"\\v0o\r\n","primary",64,b"\r\n",[
  4])is None
 assert bf(b"\\v0p\r\n","primary",64,b"\r\n",[
  4])is None
 assert bf(b"\\v0q\r\n","primary",64,b"\r\n",[
  4])is None
 assert bf(b"\\v0r\r\n","primary",64,b"\r\n",[
  4])is None
 assert bf(b"\\v0s\r\n","primary",64,b"\r\n",[
  4])is None
 assert bf(b"\\v0t\r\n","primary",64,b"\r\n",[
  4])is None
 assert bf(b"\\v0u\r\n","primary",64,b"\r\n",[
  4])is None
 assert bf(b"\\v0v\r\n","primary",64,b"\r\n",[
  4])is None
 assert bf(b"\\v0w\r\n","primary",64,b"\r\n",[
  4])is None
 assert bf(b"\\v0x\r\n","primary",64,b"\r\n",[
  4])is None
 assert bf(b"\\v7I\r\n","primary",64,b"\r\n",[
  4])is None
 assert bf(b"\\vXX\r\n","primary",64,b"\r\n",[
  4])is None
 assert bf(b"\\v0Y\r\n","primary",64,b"\r\n",[
  4])is None
 assert bf(b"\\x00\r\n","primary",64,b"\r\n",[
  4])is None
 assert bf(b"v00\r\n","primary",64,b"\r\n",[3]
  )is None
 assert bf(b"\\v0\r\n","primary",64,b"\r\n",[3
  ])is None
 assert bf(b"\\v0\\v1\\vA\\v7H\r\n","minimal",
  64,b"\r\n",[13])==b"\x00\x01\x0a\xff"
 assert bf(b"\\v00\r\n","minimal",64,b"\r\n",[
  4])is None
 assert bf(b"\\d000\\d193\r\n","duoesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bf(b"\\d194\r\n","duoesc",64,b"\r\n",[
  5])is None
 assert bf(b"\\u000\\u212\r\n","unesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bf(b"\\u213\r\n","unesc",64,b"\r\n",[5
  ])is None
 assert bf(b"\\9000\\9313\r\n","nonesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bf(b"\\9314\r\n","nonesc",64,b"\r\n",[
  5])is None
 assert bf(b"\\8000\\8377\r\n","octesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bf(b"\\8400\r\n","octesc",64,b"\r\n",[
  5])is None
 assert bf(b"\\7000\\7513\r\n","septesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert bf(b"\\7514\r\n","septesc",64,b"\r\n",
  [5])is None
 assert bf(b"\\t000000\\t100110\r\n","ternesc"
  ,64,b"\r\n",[16])==b"\x00\xff"
 assert bf(b"\\t100111\r\n","ternesc",64,
  b"\r\n",[8])is None
 assert bt(b"\x00\xff","quinesc",64,b"\r\n")[0]==b"\\50000\\52010"
 assert bf(b"\\50000\\52010\r\n","quinesc",64,
  b"\r\n",[12])==b"\x00\xff"
 assert bt(b"\x00\xff","quatesc",64,b"\r\n")[0]==b"\\q0000\\q3333"
 assert bf(b"\\q0000\\q3333\r\n","quatesc",64,
  b"\r\n",[12])==b"\x00\xff"
 assert bf(b"Hi&<>$'\\v2O\\v00\r\n","chrprint"
  ,64,b"\r\n",[15])==b"Hi&<>$'\\\x00"
 assert bf(b"\\v00 \r\n","primary",64,b"\r\n",
  [5])is None
 assert bf(b"\\v00\t\r\n","primary",64,b"\r\n"
  ,[5])is None
 assert bf(b"\xff\\n00\r\n","primary",64,
  b"\r\n",[5])is None
 nE=bt(b"foob","check",64,b"\r\n")
 rx=bf(nE[0]+b"\r\n","check",64,
  b"\r\n",[len(r)for r in nE[3]])
 assert rx[:4]==b"foob";assert len(rx)==8
 single=bT(["a","a","a","a","a"])
 assert single["decode_ok"]is True;assert single["chunks"]==1
 assert single["total"]==sum(single["split"].values())
 assert single["header"]+single["payload"]==single["total"]
 assert single["header_vals"][1]=="IDENTIFIERS";assert single["header_vals"][2]==64
 assert single["header_bytes"]==(b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["tetratriacontary_text"].startswith(
  b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["tetratriacontary_text"].endswith(
  b"-----END IDENTIFIERS-----\r\n")
 assert single["fields"][7]==("v_count",single["data_bytes"])
 assert single["fields"][8]==("tetratriacontary_digit_count",2*single[
  "data_bytes"])
 assert single["fields"][9]==("backslase_count",single["data_bytes"])
 assert single["fields"][10]==("tritriacontary_digit_count",0)
 assert single["fields"][11]==("x_count",0)
 assert single["fields"][12]==("octal_digit_count",0)
 assert single["fields"][16]==("hex_digit_count",0)
 assert single["fields"][20]==("total_digit_count",2*single["data_bytes"]
  )
 assert single["fields"][5][1]==single["data_bytes"]
 assert single["fields"][13][1]==0;assert single["fields"][14][1]<=64
 pair=bT(["a","b","a","b","a","b"])
 assert pair["decode_ok"]is True;assert pair["wlit"]==1
 seq=["_a"]*20+["B"]*5+["c","d","e"];core=bT(seq)
 assert core["decode_ok"]is True;assert core["covered"]==len(seq)
 assert core["trailing"]==0;assert core["header"]+core["payload"]==core["total"]
 qW=bT([f"x{i}"for i in range(70)])
 assert qW["chunks"]==1;assert qW["decode_ok"]is True
 for kw in({"line_size":76},{"line_size":72},{"line_size":0},{
  "alphabet_mode":"boundary","line_size":60},{"alphabet_mode":"minimal"},
  {"alphabet_mode":"tritriacontesc"},{"alphabet_mode":"dotriacontesc"},{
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
  assert bT(seq,**kw)["decode_ok"]is True,kw
 assert iF(seq)["decode_ok"]is True
 assert eT(seq)["decode_ok"]is True
 assert iQ(seq)["decode_ok"]is True
 assert mX(seq)["decode_ok"]is True
 assert mS(seq)["decode_ok"]is True;assert sQ(seq)["decode_ok"]is True
 assert qk(seq)["decode_ok"]is True;assert ob(seq)["decode_ok"]is True
 assert oU(seq)["decode_ok"]is True;assert rq(seq)["decode_ok"]is True
 assert jr(seq)["decode_ok"]is True;assert r5(seq)["decode_ok"]is True
 assert jm(seq)["decode_ok"]is True
 assert jm(seq)["decode_ok"]is True
 assert jo(seq)["decode_ok"]is True;assert r0(seq)["decode_ok"]is True
 assert rp(seq)["decode_ok"]is True;assert p5(seq)["decode_ok"]is True
 assert p6(seq)["decode_ok"]is True;assert qc(seq)["decode_ok"]is True
 assert rw(seq)["decode_ok"]is True;assert sg(seq)["decode_ok"]is True
 assert nM(seq)["decode_ok"]is True
 assert kx(seq)["decode_ok"]is True;assert r6(seq)["decode_ok"]is True
 assert pz(seq)["decode_ok"]is True;assert oa(seq)["decode_ok"]is True
 assert tQ(seq)["decode_ok"]is True;assert lm(seq)["decode_ok"]is True
 assert q5(seq)["decode_ok"]is True;assert ms(seq)["decode_ok"]is True
 assert oy(seq)["decode_ok"]is True;assert q1(seq)["decode_ok"]is True
 assert oz(seq)["decode_ok"]is True;assert q3(seq)["decode_ok"]is True
 assert kC(seq)["decode_ok"]is True;assert qY(seq)["decode_ok"]is True
 assert pB(seq)["decode_ok"]is True
 assert jA(seq)["decode_ok"]is True
 assert h4(seq)["decode_ok"]is True
 assert oC(seq)["decode_ok"]is True;assert sf(seq)["decode_ok"]is True
 assert gk(seq)==sf(seq)["total"];empty=bv([])
 assert empty["primary"]==0.0;assert empty["eligible"][0]==0
 assert empty["summary"]==[0.0,0.0,0.0,0.0];assert empty["tetratriacontary"][3]==()
 rA=bv(["a"]*20);assert rA["eligible"][0]==1
 assert rA["plugin"][0]==0.0;assert rA["primary"]>0.0
 oJ=["a","b","a","c","a","b"];mixed=bv(oJ)
 assert mixed["primary"]>0.0
 h_bits= -(0.5*math.log2(0.5)+(1/3)*math.log2(1/3)+(1/6)*math.log2(1/6))
 assert abs(mixed["plugin"][1]-h_bits)<1e-9;assert tf(seq)["decode_ok"]is True
 assert jZ(seq)["decode_ok"]is True
 assert pf(seq)["decode_ok"]is True;assert oX(seq)["decode_ok"]is True
 assert lI(seq)["decode_ok"]is True;assert q4(seq)["decode_ok"]is True
def test_analyze_results_identifier_tetratriacontary_escape_first_last():
 ids=do();assert ids[:10]==EXPECTED_FIRST10
 assert ids[-10:]==EXPECTED_LAST10
 digest=hashlib.sha256(repr(ids).encode()).hexdigest();assert digest==EXPECTED_SHA256
 assert jI()==EXPECTED_DOC_ANCHORS
 assert eH()==EXPECTED_DOC_OCCURRENCES
