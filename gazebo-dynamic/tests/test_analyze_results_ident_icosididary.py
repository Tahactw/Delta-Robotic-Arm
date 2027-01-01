"""Static parity contract (#9194): scripts/analyze_results.py identifier-icosididary-escape
item-sequence codelength profile vs documented
anchors (none invented); assumptions in PR body.
EXPECTED tables live in analyze_results_ident_icosididary_expected.py (split to stay
under the 1048576-byte inventory threshold)."""
import ast;import hashlib;import heapq;import math;import re
from collections import Counter;from pathlib import Path
from analyze_results_ident_icosididary_expected import (
    EXPECTED_TOTAL,
    EXPECTED_DISTINCT,
    EXPECTED_MAX_FREQUENCY,
    EXPECTED_MAX_SORTED,
    EXPECTED_MIN_FREQUENCY,
    EXPECTED_MIN_SORTED,
    EXPECTED_PLUGIN,
    EXPECTED_ICOSIDIDARY,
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
)
ROOT=Path(__file__).resolve().parents[1];REPO=Path(__file__).resolve().parents[2]
SCRIPT=ROOT/"scripts"/"analyze_results.py";pass;pass
pass;pass;pass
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
pass;pass
def r12(x):
 return round(float(x),12)or 0.0
def ratio(a,b):
 return a/b if b>0 else 0.0
def cD():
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
def ja(ids):
 return Counter(ids)
def gP(ids,target):
 return sorted(x for x,f in ja(ids).items()if f==target)
def nT(vals):
 if not vals:
  return 0.0
 vals=sorted(vals);h=(len(vals)-1)*0.5;lo,hi=math.floor(h),math.ceil(h)
 return vals[lo]+(h-lo)*(vals[hi]-vals[lo])
def sf(vals):
 return sum(vals)/len(vals)if vals else 0.0
def sr(vals):
 if not vals:
  return 0.0
 mu=sf(vals)
 return math.sqrt(sum((v-mu)**2 for v in vals)/len(vals))
def stats4(vals):
 if not vals:
  return(0.0,0.0,0.0,0.0)
 return(r12(sf(vals)),r12(nT(vals)),r12(min(vals)),r12(max(
  vals)))
def vk_of(freq):
 return Counter(f for f in freq.values()if f>0)
def dg(freq):
 freq={x:f for x,f in freq.items()if f>0};n=sum(freq.values())
 if not n:
  return 0.0
 return-sum((f/n)*math.log(f/n)for f in freq.values())
def rH(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result-=1.0/x;x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(math.log(x)-0.5*inv-inv2/12.0+inv2**2/120.0-inv2**3/252.0)
 return result
def q6(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result+=1.0/(x*x);x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(inv+0.5*inv2+inv*inv2/6.0-inv2**2*inv/30.0+inv2**3*inv/42.0)
 return result
ALPHAS=[10**(-3+0.25*j)for j in range(17)]
def sk(freqs,n=None,v=None,js=None,nF=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 if js is None:
  js=list(range(17))
 if nF is None:
  nF=[0.0]*len(js)
 rows=[]
 for j,lp in zip(js,nF):
  a=ALPHAS[j];big_a=n+v*a
  if big_a>0 and v>0:
   e_val=rH(big_a+1)-sum(((f+a)/big_a)*rH(f+a+1)for f in freqs)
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
 primary=sum(r["w"]*r["e"]for r in rows);sb=rows[0]if rows else None
 for r in rows:
  if sb is None or r["w"]>sb["w"]:
   sb=r
 return{"rows":rows,"primary":primary,"map":sb,"n":n,"v":v}
h4=0.5772156649015328606
def c6(k):
 pR=sum(1/j for j in range(1,k));psi_k= -h4+pR
 alt=sum(((-1)**(j-1))/j for j in range(1,k))
 pW=(math.log(2)-((-1)**(k-1))*(math.log(2)-alt))
 return-psi_k+((-1)**k)*pW
def c9(freq):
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
def dN(ids):
 freq=ja(ids);n,v=len(ids),len(freq)
 kQ=("miller_madow","panzeri_treves","grassberger",
  "hausser_strimmer","chao_shen","basharin_sd","jackknife_entropy",
  "simpson","gini_simpson","renyi_2","berger_parker")
 jA=("chao1","chao1_bc","zelterman","chao_bunge10","chao_lee",
  "efron_thisted10","good_toulmin10","jackknife1","jackknife2",
  "bootstrap","good_turing_v_over_c","margalef","menhinick","ttr")
 if not n or not v:
  return([(label,0.0)for label in kQ],[(label,0.0)for label in
   jA],0.0)
 vk=vk_of(freq);v1,v2=vk.get(1,0),vk.get(2,0);h=dg(freq)
 corr=(v-1)/(2*n);s_val=sum(n/f for f in freq.values())
 so=h+corr+(s_val-1)/(12*n*n)
 grassberger=sum((f/n)*(math.log(n)+c6(f))for f in freq.
  values())
 pv=1-v1/n;h_cs=0.0
 for f in freq.values():
  ph=pv*f/n;denom=1-(1-ph)**n
  if ph>0 and denom>0:
   h_cs-=ph*math.log(ph)/denom
 m2=sum((f/n)*math.log(f/n)**2 for f in freq.values());q_var=max(m2-h*h,0.0)
 sd_b=math.sqrt(q_var/n+(v-1)/(2*n*n))
 if n>=2:
  p9=0.0
  for ident,f in freq.items():
   sB=dict(freq);sB[ident]-=1;p9+=(f/n)*dg(sB)
  nw=n*h-(n-1)*p9
 else:
  nw=h
 ps=[f/n for f in freq.values()];simpson=sum(p*p for p in ps)
 rP=[("miller_madow",h+corr),("panzeri_treves",so),(
  "grassberger",grassberger),("hausser_strimmer",c9(freq)),
  ("chao_shen",h_cs),("basharin_sd",sd_b),("jackknife_entropy",nw)
  ,("simpson",simpson),("gini_simpson",1-simpson),("renyi_2",-math.log(
  simpson)if simpson>0 else 0.0),("berger_parker",max(ps)),]
 chao1=(v+v1**2/(2*v2)if v2>0 else v+v1*(v1-1)/2);chao1_bc=v+v1*(v1-1)/(2*(v2+1))
 lam_z=2*v2/v1 if v1 else 0.0;q_z=1-math.exp(-lam_z)
 zelterman=v/q_z if q_z>0 else float(v);n_rare=sum(k*vk.get(k,0)for k in range(1,11))
 q_rare=sum(k*k*vk.get(k,0)for k in range(1,11))
 theta=(1-v1*q_rare/n_rare**2 if n_rare else 0.0)
 sI=sum(1 for f in freq.values()if f>10)
 rE=sum(1 for f in freq.values()if 2<=f<=10)
 ky=(sI+rE/theta if theta>0 else float(v))
 if pv>0 and n>1:
  kk=sum(f*(f-1)for f in freq.values());gamma2=max(v/pv*kk/(n*(n-1))-1.0,0.0)
  chao_lee=v/pv+v1/pv*gamma2
 else:
  chao_lee=float(v)
 s10=v+sum(((-1)**(k+1))*vk.get(k,0)for k in range(1,11));jack1=v+v1*(n-1)/n
 jack2=(v+v1*(2*n-3)/n-v2*(n-2)**2/(n*(n-1))if n>=2 else 0.0)
 bootstrap=v+sum((1-f/n)**n for f in freq.values())
 jd=(v/pv if pv>0 else float(v))
 qQ=[("chao1",chao1),("chao1_bc",chao1_bc),("zelterman",zelterman),
  ("chao_bunge10",ky),("chao_lee",chao_lee),("efron_thisted10",
  float(s10)),("good_toulmin10",float(s10)),("jackknife1",jack1),(
  "jackknife2",jack2),("bootstrap",bootstrap),("good_turing_v_over_c",
  jd),("margalef",(v-1)/math.log(n)if n>1 else 0.0),("menhinick"
  ,v/math.sqrt(n)),("ttr",v/n),]
 return rP,qQ,sd_b
def hf(freqs,beta,n=None,v=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 big_a=n+v*beta
 if big_a<=0 or not freqs:
  return 0.0,0.0,big_a
 h_val=rH(big_a+1)-sum(((f+beta)/big_a)*rH(f+beta+1)for f in
  freqs)
 hq= -sum(((f+beta)/big_a)*math.log((f+beta)/big_a)for f in freqs if f+
  beta>0)
 return h_val,hq,big_a
def gf(freqs,sC):
 freqs=[f for f in freqs if f>0];n=sum(freqs)
 if not n or sC>=1:
  return 0.0
 return-sum((1-sC)*(f/n)*math.log((1-sC)*(f/n))for f in freqs)
def s1(freqs,sC,split):
 base=gf(freqs,sC)
 if sC>0 and split>0:
  return base+sC*math.log(split/sC)
 return base
def mm(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values());n=sum(freqs)
 if not n:
  return 0.0,0.0,0.0
 v1=sum(1 for f in freqs if f==1);sC=v1/(n+v1)if n+v1>0 else 0.0
 return(gf(freqs,sC),s1(freqs,sC,v1),sC)
def kR(qs):
 return-sum(q*math.log(q)for q in qs if q>0)
def iU(ps,qs):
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
def kn_qs(freqs,pC=0.75,lam=None,lower=None):
 freqs=[f for f in freqs if f>0];n,v=sum(freqs),len(freqs)
 if not n or not v:
  return[],0.0
 if lam is None:
  lam=pC*v/n
 if lower is None:
  lower=[1/v]*v
 qs=[max(f-pC,0.0)/n+lam*u for f,u in zip(freqs,lower)]
 return qs,lam
def fX(freq):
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
 _,_,_,_,c1,c2,c3=fX(freq)
 def disc(f):
  return c1 if f==1 else c2 if f==2 else c3
 lam=sum(disc(f)for f in freqs)/n;qs=[max(f-disc(f),0.0)/n+lam/v for f in freqs]
 return qs,lam
def lt(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0,0.0
 qs,lam=kn_qs(freqs);qms,_=mkn_qs(freq)
 return kR(qs),kR(qms),lam
def hu(freq):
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
def lr(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0
 return(kR(jm_qs(freqs)),hu(freq))
def pY(freq,ou=5,pC=0.75,lower=None,n_q=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"alpha":0.0,"r":0.0,"qs":[],"seen":[],"sum_seen":0.0}
 seen=[f>ou for f in freqs];rF=n if n_q is None else n_q
 qs=[(f-pC)/rF if s else 0.0 for f,s in zip(freqs,seen)]
 sum_seen=sum(q for q,s in zip(qs,seen)if s);sC=1.0-sum_seen
 if not any(not s for s in seen):
  alpha=0.0
  if sum_seen>0:
   qs=[q/sum_seen if s else 0.0 for q,s in zip(qs,seen)];sum_seen=sum(qs)
 else:
  if lower is None:
   u_val=1.0/(v if v_u is None else v_u)if(v if v_u is None else v_u)else 0.0
   lower=[u_val]*v
  sN=sum(u for u,s in zip(lower,seen)if not s)
  alpha=sC/sN if sN else 0.0
  qs=[q if s else alpha*u for q,s,u in zip(qs,seen,lower)]
 return{"h":kR(qs),"alpha":alpha,"r":sC,"qs":qs,"seen":seen,
  "sum_seen":sum_seen}
def ht(freq):
 raw=pY(freq)
 return raw["h"],raw["alpha"],raw["r"]
def sb_raw(freq,ou=5,alpha=0.4,lower=None,n_s=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"z":0.0,"qs":[],"rs":[],"seen":[]}
 seen=[f>ou for f in freqs];rF=n if n_s is None else n_s
 if lower is None:
  vv=v if v_u is None else v_u;u_val=1.0/vv if vv else 0.0;lower=[u_val]*v
 rs=[f/rF if s and rF else alpha*u if not s else 0.0 for f,s,u
  in zip(freqs,seen,lower)]
 z=sum(rs);qs=[r/z if z else 0.0 for r in rs]
 return{"h":kR(qs),"z":z,"qs":qs,"rs":rs,"seen":seen}
def l3(freq):
 raw=sb_raw(freq)
 return raw["h"],raw["z"]
def e3(freq,kmax=10,rc=False,use_z=True,jL=
 None):
 freq={x:f for x,f in freq.items()if f>0};vk=vk_of(freq)
 qu=sorted(k for k,c in vk.items()if c>0);z_of_k={}
 for idx,k in enumerate(qu):
  q=qu[idx-1]if idx else 0;t=(qu[idx+1]if idx+1<len(qu)else 2*k-q)
  z_of_k[k]=ratio(2*vk[k],t-q)
 ks=[k for k in qu if kmax is None or k<=kmax]
 if not ks:
  return ks,z_of_k,0.0,0.0,0.0,[]
 ys=[math.log(z_of_k[k])if use_z and z_of_k[k]>0 else math.log(vk[k])if
  not use_z else 0.0 for k in ks]
 xs=[math.log(k)for k in ks]
 if jL is not None:
  b=jL;a=sf([y-b*x for x,y in zip(xs,ys)])
 elif len(ks)<2:
  b,a=0.0,ys[0]
 else:
  ws=[vk[k]if rc else 1.0 for k in ks];sw=sum(ws)
  mx=sum(w*x for w,x in zip(ws,xs))/sw;my=sum(w*y for w,y in zip(ws,ys))/sw
  denom=sum(w*(x-mx)**2 for w,x in zip(ws,xs))
  b=(sum(w*(x-mx)*(y-my)for w,x,y in zip(ws,xs,ys))/denom if denom else
   0.0)
  a=my-b*mx
 residuals=[y-(a+b*x)for x,y in zip(xs,ys)];my=sf(ys)
 ss_tot=sum((y-my)**2 for y in ys);ss_res=sum(r*r for r in residuals)
 r2=1-ss_res/ss_tot if ss_tot>0 else 0.0
 return ks,z_of_k,a,b,r2,residuals
def oh(k,b):
 if k<1:
  return 0.0
 return(k+1)*(1+1/k)**b
def sL(freq,kmax=10,rc=False,use_z=True,jL=None,
 sC=None,pC="smoothed"):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 ks,z_of_k,a,b,r2,residuals=e3(freq,kmax=kmax,rc=
  rc,use_z=use_z,jL=jL)
 if not n or not v:
  return{"h":0.0,"p0":0.0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":z_of_k,
   "residuals":residuals,"qs":[],"fstars":[],"sum_fstar":0.0}
 vk=vk_of(freq);v1=vk.get(1,0);p0=ratio(v1,n)if sC is None else sC
 def pO(k):
  if pC=="none":
   return float(k)
  if pC=="raw_turing"and vk.get(k+1,0)>0 and vk.get(k,0):
   return(k+1)*vk[k+1]/vk[k]
  return oh(k,b)
 fstars=[pO(f)for f in freqs];sum_fstar=sum(fstars)
 qs=[(1-p0)*fs/sum_fstar if sum_fstar else 0.0 for fs in fstars]
 return{"h":kR(qs),"p0":p0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":
  z_of_k,"residuals":residuals,"qs":qs,"fstars":fstars,"sum_fstar":
  sum_fstar}
def jI(freq):
 raw=sL(freq)
 return raw["h"],raw["p0"],raw["a"],raw["b"]
def dd(ids):
 left={x:set()for x in set(ids)};right={x:set()for x in set(ids)}
 for prev,cur in zip(ids,ids[1:]):
  left[cur].add(prev);right[prev].add(cur)
 return({x:len(s)for x,s in left.items()},{x:len(s)for x,s in right.items
  ()})
def hr(s3):
 items=sorted(s3.items())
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
def bM(lengths):
 out={};code,prev=0,0
 for ident,length in sorted(lengths.items(),key=lambda kv:(kv[1],kv[0])):
  code<<=(length-prev);out[ident]=format(code,"b").zfill(length);code+=1;prev=length
 return out
def hS(freq):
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
def dZ(freq):
 freq={x:f for x,f in freq.items()if f>0};n,v=sum(freq.values()),len(freq)
 if not n or not v:
  return(0.0,0.0,0.0,0)
 lengths,_,_=hr(freq);h_bits=dg(freq)/math.log(2)
 length=sum(f*lengths[x]for x,f in freq.items())/n
 return(length,h_bits,length-h_bits,max(lengths.values()))
def fx(ids,alpha,ks=()):
 v=len(set(ids));counts={};total=0.0;prefix={};wanted=set(ks)
 for t,ident in enumerate(ids,start=1):
  before=counts.get(ident,0.0)+alpha;denom=(t-1)+alpha*v
  if denom>0 and before>0:
   total-=math.log2(before/denom)
  counts[ident]=counts.get(ident,0.0)+1
  if t in wanted:
   prefix[t]=total
 return total,prefix
def mN(x):
 return math.ceil(math.log2(x))if x>1 else 0
def lz(seq):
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
def r6(seq,mk=None):
 parse=lz(seq);v=(len(set(seq))if mk is None else mk)
 literal=mN(max(v,1))
 bits=sum(mN(max(b,1))+literal for b in parse["bounds"])
 if parse["incomplete"]is not None:
  bits+=mN(max(parse["dict_size"],1))
 return parse,float(bits)
def r7(seq):
 n=len(seq);freq=ja(seq)
 h_bits=(dg(freq)/math.log(2)if n else 0.0);parse,bits=r6(seq)
 c=len(parse["phrases"]);norm=(c*math.log2(n)/n if n>1 else 0.0)
 return(h_bits,c,bits,ratio(bits,n),norm)
def l9(x):
 return(1,x)if isinstance(x,str)else(0,x)
def jG(seq):
 sent="__sentinel__";su=set(seq)
 while sent in su:
  sent+="_"
 return sent
def hX(ranks):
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
def b3(ranks):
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
def lP(seq,alphabet):
 lst=list(alphabet);out=[]
 for x in seq:
  idx=lst.index(x);out.append(idx)
  if idx:
   lst.pop(idx);lst.insert(0,x)
 return out
def sH(seq):
 runs=[]
 for x in seq:
  if runs and runs[-1][0]==x:
   runs[-1]=(x,runs[-1][1]+1)
  else:
   runs.append((x,1))
 return runs
def bN(counts,total):
 if not total:
  return 0.0
 return-sum((c/total)*math.log2(c/total)for c in counts if c)
def pn(seq,f5="first",qm=None):
 seq=list(seq);n=len(seq);alphabet=sorted(set(seq),key=l9)
 if f5=="none":
  sent=None;ext=seq;rank={x:i for i,x in enumerate(alphabet)}
  order=b3([rank[x]for x in ext])
  last=[ext[i-1]for i in order]if n else[];primary_index=order.index(0)if n else 0
 else:
  sent=jG(seq);ext=seq+[sent]
  if f5=="last":
   rank={x:i for i,x in enumerate(alphabet)};rank[sent]=len(alphabet)
  else:
   rank={sent:0};rank.update({x:i+1 for i,x in enumerate(alphabet)})
  order=hX([rank[x]for x in ext]);last=[ext[i-1]for i in order]
  primary_index=order.index(0)
 m=len(ext);runs=sH(last)
 if qm is not None:
  hE=list(qm)
 elif sent is not None:
  hE=[sent]+alphabet
 else:
  hE=alphabet
 mtf=lP(last,hE)
 h_mtf_bits=bN(Counter(mtf).values(),m);b_mtf=m*h_mtf_bits
 h_l_bits=bN(Counter(last).values(),m);starts={}
 for pos,x in enumerate(sorted(last,key=lambda y:rank[y])):
  starts.setdefault(x,pos)
 seen=Counter();lf=[]
 for x in last:
  lf.append(starts[x]+seen[x]);seen[x]+=1
 mT=[];idx=primary_index
 for _ in range(m):
  mT.append(last[idx]);idx=lf[idx]
 sA=mT[::-1]
 return{"n":n,"m":m,"sentinel":sent,"primary_index":primary_index,"last":
  last,"runs":runs,"run_count":len(runs),"mtf":mtf,"zero_share":ratio(mtf
  .count(0),m),"h_mtf_bits":h_mtf_bits,"b_mtf":b_mtf,"per_token":ratio(
  b_mtf,n),"h_l_bits":h_l_bits,"b_bwt0":m*h_l_bits,"lf":lf,"inverse_ok":
  sA==ext,}
def qE(seq,nS=2,method="C",mg=True,qk=None):
 seq=list(seq);n=len(seq);sX=len(set(seq))
 sY=(sX if qk is None else qk)
 contexts={o:{}for o in range(nS+1)};bits=[];probs=[];coded=[]
 escape_counts=Counter()
 for t,x in enumerate(seq):
  prob=1.0;ju=None
  for order in range(nS,-1,-1):
   if order>t:
    escape_counts[order]+=1
    continue
   ctx=tuple(seq[t-order:t])if order else();rB=contexts[order].get(ctx)
   if not rB:
    escape_counts[order]+=1
    continue
   total=sum(rB.values());distinct=len(rB);c=rB.get(x,0)
   if c>0:
    if method=="A":
     factor=c/(total+1)
    elif method=="B":
     factor=(c-0.5)/total
    elif method=="D":
     factor=(2*c-1)/(2*total)
    else:
     factor=c/(total+distinct)
    prob*=factor;ju=order
    break
   if method=="A":
    factor=1/(total+1)
   elif method in("B","D"):
    factor=distinct/(2*total)
   else:
    factor=distinct/(total+distinct)
   prob*=factor;escape_counts[order]+=1
  if ju is None:
   ju= -1;prob*=(1/sY if sY>0 else 1.0)
  probs.append(prob);bits.append(-math.log2(prob)if prob>0 else 0.0)
  coded.append(ju)
  if mg or ju<0:
   top=nS
  else:
   top=ju
  for order in range(min(top,t)+1):
   ctx=tuple(seq[t-order:t])if order else()
   rB=contexts[order].setdefault(ctx,Counter());rB[x]+=1
 return{"bits":bits,"probs":probs,"coded":coded,"escape_counts":
  escape_counts,"contexts":contexts,"total_bits":sum(bits)}
def nG(a,b):
 m=max(a,b)
 return m+math.log(math.exp(a-m)+math.exp(b-m))
def py(seq,nR=2,alpha=0.5,prior=0.5,kp=None):
 seq=list(seq);n=len(seq);sX=len(set(seq))
 sW=(sX if kp is None else kp);nodes={};bits=[];probs=[]
 kt_bits=[[],[],[]]
 def sj(ctx):
  node=nodes.get(ctx)
  if node is None:
   node={"counts":Counter(),"total":0,"log_pe":0.0,"log_pw":0.0,
    "sum_child":0.0}
   nodes[ctx]=node
  return node
 for t,x in enumerate(seq):
  path=[tuple(seq[t-d:t])if d else()for d in range(min(nR,t)+1)]
  for ctx in path:
   sj(ctx)
  for d in range(3):
   ctx=(tuple(seq[t-d:t])if d and t>=d else());node=nodes.get(ctx)
   c=node["counts"].get(x,0)if node else 0;total=node["total"]if node else 0
   q=((c+alpha)/(total+alpha*sW)if sW>0 else 1.0)
   kt_bits[d].append(-math.log2(q)if q>0 else 0.0)
  jB=nodes[()]["log_pw"]
  for ctx in path:
   node=nodes[ctx]
   if sW>0:
    node["log_pe"]+=math.log((node["counts"].get(x,0)+alpha)/(node[
     "total"]+alpha*sW))
  mQ=None;mP=None
  for depth in range(len(path)-1,-1,-1):
   node=nodes[path[depth]];old_pw=node["log_pw"]
   if depth==nR:
    new_pw=node["log_pe"]
   else:
    if mQ is not None:
     node["sum_child"]+=(mP-mQ)
    new_pw=nG(math.log(prior)+node["log_pe"],math.log(1-prior)+
     node["sum_child"])
   node["log_pw"]=new_pw;mQ,mP=old_pw,new_pw
  delta=nodes[()]["log_pw"]-jB;probs.append(math.exp(delta))
  bits.append(-delta/math.log(2))
  for ctx in path:
   node=nodes[ctx];node["counts"][x]+=1;node["total"]+=1
 return{"bits":bits,"probs":probs,"total_bits":sum(bits),"nodes":nodes,
  "kt_bits":kt_bits}
def qp(node,depth,nR=2,prior=0.5):
 if depth==nR:
  return 1.0
 return math.exp(math.log(prior)+node["log_pe"]-node["log_pw"])
def jy(seq,tie="min_repr",kI="overlap",ou=2,cap=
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
  if kI=="nonoverlap":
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
  if best<ou:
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
def fF(sym,rules):
 if sym[0]=="T":
  return[sym[1]]
 a,b=rules[sym[1]]
 return fF(a,rules)+fF(b,rules)
def e0(seq,**kw):
 seq=list(seq);n=len(seq);v=len(set(seq));core=jy(seq,**kw)
 r_count=len(core["rules"]);m=len(core["final"]);g=m+2*r_count;alphabet=v+r_count
 b_fixed=float(g*mN(alphabet))if alphabet>1 else 0.0
 return{"core":core,"n":n,"v":v,"r_count":r_count,"m":m,"g":g,"alphabet":
  alphabet,"b_fixed":b_fixed,"per_token":ratio(b_fixed,n),"g_over_n":
  ratio(g,n)}
def pE(seq,alpha0=0.5,ou=4,beta=0.5,guard=True,reset=True):
 seq=list(seq);v=len(set(seq))
 def nW(b,total):
  return{"b":b,"e":{},"C":total,"next":{},"default":0,"tc":{},"visits":0}
 states=[nW(alpha0,v*alpha0)];current=0;clones=0;bits=[];probs=[];coded_at=[]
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
  b4=states[dest]["visits"]-(1 if dest==current else 0);cloned=False
  if st["tc"][x]>=ou and(not guard or b4>st["tc"][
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
def n6(vals,q):
 if not vals:
  return 0.0
 s=sorted(vals)
 if len(s)==1:
  return float(s[0])
 pos=q*(len(s)-1);lo=math.floor(pos);hi=math.ceil(pos)
 if lo==hi:
  return float(s[int(pos)])
 return s[lo]+(s[hi]-s[lo])*(pos-lo)
def gC(syms):
 try:
  return sorted(syms)
 except TypeError:
  return sorted(syms,key=repr)
def oW(freq,m,alloc="primary"):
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
def n8(seq,m=None,alloc="primary",eK="asc",rT=
 False,lower=1<<23,flush=4):
 seq=list(seq);freq=ja(seq);n,v=len(seq),len(freq)
 if m is None:
  m=4096 if v<=4096 else 1
  while m<2*v:
   m<<=1
 elif m<v:
  m=1
  while m<2*v:
   m<<=1
 mbits=int(math.log2(m))if m>0 else 0
 if eK=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=gC(freq)
 q=oW(freq,m,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/m)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/m)*math.log2(q[x]/m)for x in alphabet)if v else 0.0)
 nY=(list(range(n))if rT else list(range(n-1,-1,-1)));state=lower
 emitted=[];rows=[]
 for pos in nY:
  x=seq[pos];before=state;qq,cc=q[x],cum[x];x_max=((lower>>mbits)<<8)*qq;cnt=0
  while state>=x_max:
   emitted.append(state&255);state>>=8;cnt+=1
  state=((state//qq)<<mbits)+(state%qq)+cc
  rows.append((pos+1,x,qq,cc,before,cnt,state))
 x_final=state;rJ=len(emitted)
 if not n:
  total_bits=0.0
 elif flush is None:
  total_bits=8*rJ+math.log2(x_final)
 else:
  total_bits=float(8*(rJ+flush))
 stack=list(emitted);dstate=x_final;decoded=[];qZ=[None]*m if v else[]
 for x in alphabet:
  for slot in range(cum[x],cum[x]+q[x]):
   qZ[slot]=x
 ok=True
 for _ in range(n):
  slot=dstate&(m-1);x=qZ[slot]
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
 pK=list(reversed(seq))if rT else list(seq)
 decode_ok=bool(ok and decoded==pK)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"m":m,"mbits":
  mbits,"lower":lower,"ideal":ideal,"cross":cross,"h_q":h_q,"x_final":
  x_final,"emitted":emitted,"e":rJ,"total_bits":total_bits,"rows":
  rows,"decode_ok":decode_ok,"decode_final":dstate,"consumed":rJ-len
  (stack),"decoded":decoded}
def gD(slot,table_l,r_bits,spread):
 if spread=="bitrev":
  rank=0;x=slot
  for _ in range(r_bits):
   rank=(rank<<1)|(x&1);x>>=1
  return rank
 return(slot*spread)%table_l
def os(seq,table_l=None,alloc="primary",eK="asc",
 rT=False,end_state=None,hV=None,spread=2654435761):
 seq=list(seq);freq=ja(seq);n,v=len(seq),len(freq)
 if table_l is None:
  table_l=4096 if v<=4096 else 1
  while table_l<2*v:
   table_l<<=1
 elif table_l<v:
  table_l=1
  while table_l<2*v:
   table_l<<=1
 r_bits=int(math.log2(table_l))if table_l>0 else 0
 if eK=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=gC(freq)
 q=oW(freq,table_l,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/table_l)*math.log2(q[x]/table_l)for x in alphabet)if v
  else 0.0)
 ends=[cum[x]+q[x]for x in alphabet];slot_symbol=[];slot_rank=[]
 for slot in range(table_l):
  rank=gD(slot,table_l,r_bits,spread);slot_rank.append(rank)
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
 nY=(list(range(n))if rT else list(range(n-1,-1,-1)));cur=end_state
 emitted=[];rows=[];nb_by_pos=[0]*n
 for pos in nY:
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
 initial=cur;rJ=sum(nb_by_pos)
 if hV is None:
  hV=r_bits
 total_bits=float(hV+rJ)if n else 0.0;stack=list(emitted)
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
 pK=list(reversed(seq))if rT else list(seq)
 decode_ok=bool(ok and decoded==pK and dstate==end_state and not
  stack)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"l":table_l,"r":
  r_bits,"ideal":ideal,"cross":cross,"h_q":h_q,"slot_symbol":slot_symbol,
  "slot_rank":slot_rank,"slots_of":slots_of,"slot_j":slot_j,"slot_t":
  slot_t,"slot_nb":slot_nb,"initial":initial,"end_state":end_state,
  "emitted":emitted,"e":rJ,"total_bits":total_bits,"rows":rows,
  "nb_by_pos":nb_by_pos,"decode_ok":decode_ok,"decode_final":dstate,
  "consumed":rJ if decode_ok else 0,"decoded":decoded,"visits":
  visits,"spread":spread}
def fO(m):
 b=0 if m==1 else(m-1).bit_length()
 return b,(1<<b)-m
def fN(n,m):
 q,rem=divmod(n,m)
 if m==1:
  return q+1
 b,cutoff=fO(m)
 return q+1+(b-1 if rem<cutoff else b)
def dX(n,m,unary="zeros_one"):
 q,rem=divmod(n,m)
 if unary=="ones_zero":
  prefix="1"*q+"0"
 else:
  prefix="0"*q+"1"
 if m==1:
  return prefix
 b,cutoff=fO(m)
 if rem<cutoff:
  return prefix+(format(rem,f"0{b-1}b")if b>1 else"")
 return prefix+format(rem+cutoff,f"0{b}b")
def f2(ids,freq,mode="freq_desc"):
 if mode=="id_asc":
  return gC(freq)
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
def jc(ids,n7="freq_desc",rS=None,unary="zeros_one"):
 ids=list(ids);freq=ja(ids);order=f2(ids,freq,n7)
 ranks={x:i for i,x in enumerate(order)};occ_ranks=[ranks[x]for x in ids]
 if rS is not None:
  m_star=rS
 elif ids:
  m_star=min(range(1,65),key=lambda m:(sum(fN(r,m)for r in
   occ_ranks),m))
 else:
  m_star=1
 lengths=[fN(r,m_star)for r in occ_ranks]
 codewords={x:dX(ranks[x],m_star,unary)for x in order}
 bits="".join(codewords[x]for x in ids);decoded=[];pos=0
 b,cutoff=fO(m_star);ok=True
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
def dU(v):
 return 2*(v.bit_length()-1)+1
def dT(v):
 fl=v.bit_length()-1
 return dU(fl+1)+fl
def dV(v):
 total=1;k=v
 while k>1:
  bits=k.bit_length();total+=bits;k=bits-1
 return total
def fJ(v):
 a,b=1,2;k=2
 while b<=v:
  a,b=b,a+b;k+=1
 return k
def eT(v):
 fl=v.bit_length()-1
 return"0"*fl+format(v,"b")
def eP(v):
 fl=v.bit_length()-1;suffix=(format(v-(1<<fl),f"0{fl}b")if fl else"")
 return eT(fl+1)+suffix
def eX(v):
 groups=[];k=v
 while k>1:
  groups.append(format(k,"b"));k=len(groups[-1])-1
 return"".join(reversed(groups))+"0"
def b5(v):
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
def e6(v):
 return"0"*(v-1)+"1"
h3=(("delta",eP,dT),("gamma",
 eT,dU),("omega",eX,dV)
 ,("fibonacci",b5,fJ),("unary",e6,
 lambda v:v))
def fh(bits,pos):
 z=0
 while pos<len(bits)and bits[pos]=="0":
  z+=1;pos+=1
 if pos+z+1>len(bits):
  return None,pos
 return int(bits[pos:pos+z+1],2),pos+z+1
def fg(bits,pos):
 head,pos=fh(bits,pos)
 if head is None:
  return None,pos
 fl=head-1
 if pos+fl>len(bits):
  return None,pos
 suffix=int(bits[pos:pos+fl],2)if fl else 0
 return(1<<fl)+suffix,pos+fl
def fi(bits,pos):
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
ea={"delta":fg,"gamma":fh,"omega":
 fi}
def kO(ids,n7="freq_desc",offset=0):
 ids=list(ids);freq=ja(ids);order=f2(ids,freq,n7)
 ranks={x:i+1 for i,x in enumerate(order)};coded={x:ranks[x]+offset for x in order}
 totals,codewords,lengths={},{},{}
 for label,cw_fn,len_fn in h3:
  codewords[label]={x:cw_fn(coded[x])for x in order}
  lengths[label]={x:len_fn(coded[x])for x in order}
  totals[label]=sum(lengths[label][x]for x in ids)
 occ_lengths=[lengths["delta"][x]for x in ids];decode={}
 for label in("delta","gamma","omega"):
  bits="".join(codewords[label][x]for x in ids);inv={coded[x]:x for x in order}
  decoded,pos,ok=[],0,True
  for _ in ids:
   value,pos=ea[label](bits,pos)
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
def lW(freq,limit=10,nx=False,q2=False,
 eU=False):
 freq={x:f for x,f in freq.items()if f>0};v=len(freq)
 if not v:
  return{},True,limit
 feasible=v<=(1<<limit);used=limit if feasible else mN(v)
 if v==1:
  return{next(iter(freq)):1},feasible,used
 asc=gC(freq);rank={x:i for i,x in enumerate(asc)}
 def sO(x):
  return-rank[x]if q2 else rank[x]
 sP=[(freq[x],0,sO(x),x)for x in asc]
 sP.sort(key=lambda t:(t[0],t[1],t[2]))
 if eU:
  queue=sorted(sP,key=lambda t:(-t[0],repr(t[3])))
 else:
  queue=list(sP)
 for _level in range(used,1,-1):
  qz=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];qz.append((a[0]+b[0],1,len(qz),(a,b)))
  merged=sP+qz
  merged.sort(key=lambda t:(t[0],-t[1]if nx else t[1],t[2]));queue=merged
 lengths={x:0 for x in freq}
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*v-2]:
  count(item)
 return lengths,feasible,used
def sq(ids,limit=10,**kw):
 ids=list(ids);freq=ja(ids)
 lengths,feasible,used=lW(freq,limit,**kw);codewords={}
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
oM="\uffffNYT"
def oV(counts,distinct,lR,jh,fS):
 rank={x:i for i,x in enumerate(distinct)};heap=[]
 for x in distinct:
  if x in counts or fS is not None:
   weight=counts.get(x,0)+(fS or 0.0)
   heap.append((weight,0,x,rank[x],("leaf",x)))
 if jh:
  heap.append((lR,0,oM,len(distinct),("leaf",oM)))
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
def j2(seq,bitstring,distinct,width,lm,lR,
 l0,fS):
 counts={};pos=0;decoded=[];v=len(distinct)
 for _ in range(len(seq)):
  rY=(l0 or fS is not None or len(counts)<v)
  root,_paths,ro=oV(counts,distinct,lR,rY,
   fS)
  if root is None:
   return False,pos,len(bitstring)-pos
  node=root
  while node[0]!="leaf":
   if pos>=len(bitstring):
    return False,pos,0
   bit=bitstring[pos];pos+=1;node=node[1]if bit=="0"else node[2]
  if node[1]==oM:
   if width:
    chunk=bitstring[pos:pos+width]
    if len(chunk)<width:
     return False,pos,0
    pos+=width;idx=int(chunk,2)
   else:
    idx=0
   if idx>=len(lm):
    return False,pos,len(bitstring)-pos
   symbol=lm[idx]
  else:
   symbol=node[1]
  decoded.append(symbol);counts[symbol]=counts.get(symbol,0)+1
 ok=decoded==list(seq)and pos==len(bitstring)
 return ok,pos,len(bitstring)-pos
def rq(seq,lR=1.0,l0=False,ji="id_asc",
 jR=False,ge=False,fS=None):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct)
 if jR:
  width=mN(v+1)
 else:
  width=mN(v)
 if ji=="first":
  lm=[]
  for x in seq:
   if x not in lm:
    lm.append(x)
 else:
  lm=list(distinct)
 pV={x:i for i,x in enumerate(lm)};counts={};rows=[];mJ=[]
 attributed={};first_pos={};first_bits={};split=[0,0,0];new_count=0;repeat_count=0
 cum=0
 for pos,x in enumerate(seq,1):
  jC=x in counts;g9=counts.get(x,0)
  if ge:
   counts[x]=g9+1
  rY=(l0 or fS is not None or len(counts)<v)
  _root,paths,ro=oV(counts,distinct,lR,rY,
   fS)
  if jC:
   repeat_count+=1
  else:
   new_count+=1;first_pos[x]=pos
  if fS is not None or jC or ge:
   code=paths[x]
   if jC:
    split[2]+=len(code)
   else:
    split[0]+=len(code)
  else:
   qt=paths[oM];fixed=format(pV[x],"b").zfill(width)if width else""
   code=qt+fixed;split[0]+=len(qt);split[1]+=width
  if not jC:
   first_bits[x]=len(code)
  cum+=len(code);mJ.append(code);attributed[x]=attributed.get(x,0)+len(code)
  rows.append((pos,x,jC,g9,code,len(code),cum))
  if not ge:
   counts[x]=g9+1
 bitstring="".join(mJ)
 fR=(l0 or fS is not None or len(counts)<v)
 _root,final_paths,final_depths=oV(counts,distinct,lR,
  fR,fS)
 if ge:
  decode_ok=False;consumed=0;trailing=len(bitstring)
 elif seq:
  decode_ok,consumed,trailing=j2(seq,bitstring,distinct,width,
   lm,lR,l0,fS)
 else:
  decode_ok,consumed,trailing=True,0,0
 return{"total":cum,"rows":rows,"bitstring":bitstring,"occ_lengths":[r[5]
  for r in rows],"attributed":attributed,"first_pos":first_pos,
  "first_bits":first_bits,"split":tuple(split),"new_count":new_count,
  "repeat_count":repeat_count,"final_paths":final_paths,"final_depths":
  final_depths,"decode_ok":decode_ok,"consumed":consumed,"trailing":
  trailing,"width":width,"distinct":distinct}
def fy(seq):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct);width=mN(v)
 rank={x:i for i,x in enumerate(distinct)};counts={};total=0;pop=heapq.heappop
 push=heapq.heappush;rW=heapq.heapify
 for x in seq:
  nyt=x not in counts;leaves=[(c,0,s,rank[s],s==x)for s,c in counts.items()]
  if len(counts)<v:
   leaves.append((1.0,0,oM,v,nyt))
  rW(leaves);seqn=v+1;depth=0
  while len(leaves)>1:
   w1,h1,m1,_a,c1=pop(leaves);w2,h2,m2,_b,c2=pop(leaves);pr=c1 or c2
   if pr:
    depth+=1
   push(leaves,(w1+w2,1+(h1 if h1>h2 else h2),m1 if m1<m2 else m2,seqn,
    pr))
   seqn+=1
  total+=depth+(width if nyt else 0);counts[x]=counts.get(x,0)+1
 return total
def ke(seq,i,window,max_len,overlap,jO):
 n=len(seq);pl,best_d=0,0;sd=min(max_len,n-i)
 for d in range(1,min(window,i)+1):
  ell=0;limit=sd if overlap else min(sd,d)
  while ell<limit and seq[i+ell]==seq[i-d+ell]:
   ell+=1
  if ell>pl or(jO and ell==pl and ell>0):
   pl,best_d=ell,d
   if pl==sd and not jO:
    break
 return pl,best_d
def nN(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,jO=False,hv=True,lM=True,fV=
 "sorted",width_v=None):
 seq=list(seq);n=len(seq);v=len(set(seq))if width_v is None else width_v
 width=mN(v)if v>1 else 0;lx=(1 if hv else 0)+width
 mZ=mN(window)if window>1 else 0
 p1=mN(max_len-min_match+1)if max_len>=min_match else 0;tokens=[]
 allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter();cum=0;i=0
 while i<n:
  ell,d=ke(seq,i,window,max_len,overlap,jO)
  hh=ell<min_match
  if lazy and not hh and i+1<n:
   pH,rn=ke(seq,i+1,window,max_len,overlap,jO
    )
   if pH>=ell+1:
    hh=True
  if hh:
   charge=lx;cum+=charge
   tokens.append((i+1,"literal",seq[i],1,charge,cum,(seq[i],)));allocated[i]+=charge
   lit_counts[seq[i]]+=1;i+=1
  else:
   charge=((1 if lM else 0)+mZ+p1);cum+=charge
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
def gw(seq,order):
 freq=ja(seq)
 if order=="freq_desc":
  return[x for x,_f in sorted(freq.items(),key=lambda kv:(-kv[1],repr(kv[
   0])))]
 if order=="first":
  seen=[]
  for x in seq:
   if x not in seen:
    seen.append(x)
  return seen
 return gC(freq)
def lF(codes,initial,offset=0,cap=None,pp=None,lN=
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
  out.extend(cur);skip=(lN is not None and len(prev)>=lN)
  if not skip:
   if cap is not None and pp=="freeze"and next_code>=cap:
    pass
   else:
    dictionary[next_code]=prev+(cur[0],);next_code+=1
    if cap is not None and pp=="reset"and next_code>=cap and cap>len(
     initial):
     dictionary={offset+i:(x,)for i,x in enumerate(initial)}
     next_code=offset+len(initial)
  prev=cur
 return{"ok":ok,"out":out,"kwkwk":kwkwk,"final_size":len(dictionary),
  "next_code":next_code}
def qg(seq,order="sorted",offset=0,cap=None,pp=None,
 lN=None,mn="primary",width_v=None):
 seq=list(seq);n=len(seq);initial=gw(seq,order);v=len(initial)
 dictionary={(x,):offset+i for i,x in enumerate(initial)};next_code=offset+v;raw=[]
 additions=[]
 if n:
  w=(seq[0],);start=1
  for i in range(1,n):
   c=seq[i]
   if lN is not None and len(w)>=lN:
    raw.append((start,dictionary[w],w,next_code));w=(c,);start=i+1
   elif w+(c,)in dictionary:
    w=w+(c,)
   else:
    raw.append((start,dictionary[w],w,next_code))
    if cap is not None and pp=="freeze"and next_code>=cap:
     pass
    else:
     phrase=w+(c,);dictionary[phrase]=next_code
     additions.append((next_code,phrase,len(phrase),len(raw)));next_code+=1
     if cap is not None and pp=="reset"and next_code>=cap and cap>v:
      dictionary={(x,):offset+j for j,x in enumerate(initial)};next_code=offset+v
    w=(c,);start=i+1
  raw.append((start,dictionary[w],w,next_code))
 final_size=len(dictionary);widths=[]
 for _start,code,rp,si in raw:
  if mn=="fixed_final":
   width=mN(max(2,final_size))
  elif mn=="fixed_initial":
   vv=v if width_v is None else width_v;width=max(1,mN(vv))
  elif mn=="code_value":
   width=max(1,code.bit_length())
  elif v<=1:
   width=1
  elif offset:
   width=max(1,mN(si+1))
  else:
   width=max(1,mN(si))
  widths.append(width)
 emissions=[];allocated=[0.0]*n;contain_counts=Counter();multi_counts=Counter();cum=0
 for idx,((start,code,phrase,si),width)in enumerate(zip(raw,widths),
  1):
  cum+=width;emissions.append((idx,start,code,phrase,len(phrase),width,cum,si))
  for j,x in enumerate(phrase):
   allocated[start-1+j]+=width/len(phrase)
   if len(phrase)>1:
    multi_counts[x]+=1
  for x in set(phrase):
   contain_counts[x]+=1
 dec=lF([e[2]for e in emissions],initial,offset=offset,cap=cap,
  pp=pp,lN=lN)
 return{"total":cum,"emissions":emissions,"additions":additions,
  "allocated":allocated,"contain_counts":contain_counts,"multi_counts":
  multi_counts,"final_size":final_size,"final_next_code":next_code,
  "decode_ok":dec["ok"]and dec["out"]==seq,"covered":len(dec["out"]),
  "trailing":0,"kwkwk":dec["kwkwk"],"decoder_final_size":dec["final_size"
  ]}
def bF(freq,alphabet,limit=15):
 used=[x for x in alphabet if freq.get(x,0)>0];lengths={x:0 for x in alphabet}
 m=len(used)
 if not m:
  return lengths
 if m==1:
  lengths[used[0]]=1
  return lengths
 feasible=m<=(1<<limit);mh=limit if feasible else mN(m)
 order={x:i for i,x in enumerate(alphabet)}
 sP=sorted([(freq[x],0,order[x],x)for x in used],key=lambda t:(t[0],
  t[1],t[2]))
 queue=list(sP)
 for _level in range(mh,1,-1):
  qz=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];qz.append((a[0]+b[0],1,len(qz),(a,b)))
  queue=sorted(sP+qz,key=lambda t:(t[0],t[1],t[2]))
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*m-2]:
  count(item)
 return lengths
def j5(lengths,alphabet):
 codes={};code,prev=0,0
 for x in sorted((x for x in alphabet if lengths.get(x,0)>0),key=lambda x
  :(lengths[x],alphabet.index(x))):
  ln=lengths[x];code<<=(ln-prev);codes[x]=format(code,"b").zfill(ln);code+=1;prev=ln
 return codes
def he(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,jO=False,header_mode="primary",iX=4,qi=15,
 pN=False,k5=False,pq=False,hx=False,
 cy=None):
 seq=list(seq);n=len(seq);distinct=gC(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if hx:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=ke(seq,i,window,max_len,overlap,jO)
  hh=ell<min_match
  if lazy and not hh and i+1<n:
   pH,_dn=ke(seq,i+1,window,max_len,overlap,jO)
   if pH>=ell+1:
    hh=True
  if hh:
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
 if pq:
  alphabet=(distinct+len_syms+[("dist",d)for d in dist_alphabet]+[("eob",
   )])
  freq=Counter(ll_freq)
  for d,c in dist_freq.items():
   freq[("dist",d)]+=c
  lengths=bF(freq,alphabet,qi)
  ll_lengths={x:lengths[x]for x in ll_alphabet}
  dist_lengths={d:lengths[("dist",d)]for d in dist_alphabet}
  codes=j5(lengths,alphabet)
  p7={x:codes[x]for x in ll_alphabet if x in codes}
  kN={d:codes[("dist",d)]for d in dist_alphabet if("dist",d)in
   codes}
 else:
  if pN:
   w_ll=mN(v+16)if v+16>1 else 1;ll_lengths={x:w_ll for x in ll_alphabet}
  else:
   ll_lengths=bF(ll_freq,ll_alphabet,qi)
  if k5:
   dist_lengths={d:6 for d in dist_alphabet}
  else:
   dist_lengths=bF(dist_freq,dist_alphabet,qi)
  p7=j5(ll_lengths,ll_alphabet)
  kN=j5(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 elif header_mode=="three_only":
  header=3
 elif pq:
  header=3+iX*len(alphabet)
 else:
  ly=(len(ll_alphabet)if cy is None else
   cy)
  header=(3+iX*ly+iX*window)
 tokens=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;kq=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   ll_len=ll_lengths[arg];d_len=0;charge=ll_len;shown=arg
   kq.append(p7[arg]);lit_counts[arg]+=1;covering_counts[arg]+=1
  else:
   ll_len=ll_lengths[("len",ell)];d_len=dist_lengths[arg];charge=ll_len+d_len
   shown=(ell,arg);kq.append(p7[("len",ell)])
   kq.append(kN[arg])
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
 kq.append(p7[("eob",)]);bits="".join(kq)
 rev_ll={c:x for x,c in p7.items()}
 qO={c:x for x,c in kN.items()}
 max_ll=max((len(c)for c in rev_ll),default=0)
 max_d=max((len(c)for c in qO),default=0);decoded=[];pos=0;ok=True;trailing=0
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
    if bits[pos:end]in qO:
     hit_d=bits[pos:end]
     break
   if hit_d is None:
    ok=False
    break
   pos+=len(hit_d);d=qO[hit_d]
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
def do(seq,pos,fK,mode):
 if mode=="single":
  return 0
 if fK:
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
  if fK:
   return 0
  return 1 if base in(1,2)else 2
 if mode=="eight":
  return 2*base+(pos%2)
 raise ValueError(mode)
def bT(mode):
 return{"primary":4,"single":1,"two":3,"eight":8}[mode]
def iN(seq,window=128,max_len=24,min_match=2,overlap=True,lazy=
 False,jO=False,g8="primary",oc=4,iX=4
 ,header_mode="primary",qi=15,hx=False):
 seq=list(seq);n=len(seq);distinct=gC(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if hx:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=ke(seq,i,window,max_len,overlap,jO)
  hh=ell<min_match
  if lazy and not hh and i+1<n:
   pH,_dn=ke(seq,i+1,window,max_len,overlap,jO)
   if pH>=ell+1:
    hh=True
  if hh:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 g7=[];sp=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   sp.append((start,arg))
  else:
   ol=sp[0][0]if sp else start
   g7.append((ol,list(sp),ell,arg));sp=[]
 if sp:
  g7.append((sp[0][0],list(sp),0,0))
 n_ctx=bT(g8);lit_freq=[Counter()for _ in range(n_ctx)]
 lit_contexts={};fK=True
 for _start,lits,_ell,_d in g7:
  for pos1,sym in lits:
   ctx=do(seq,pos1-1,fK,g8);fK=False
   lit_contexts[pos1]=ctx;lit_freq[ctx][sym]+=1
 lit_lengths=[bF(lit_freq[c],distinct,64 if qi is
  None else qi)for c in range(n_ctx)]
 nB=[j5(lit_lengths[c],distinct)for c in range(n_ctx)]
 mS=sorted({(len(lits),ell)for _s,lits,ell,_d in g7})
 cmd_alphabet=mS+[("eob",)];cmd_freq=Counter()
 for _s,lits,ell,_d in g7:
  cmd_freq[(len(lits),ell)]+=1
 cmd_freq[("eob",)]+=1
 cmd_lengths=bF(cmd_freq,cmd_alphabet,64 if qi is
  None else qi)
 mR=j5(cmd_lengths,cmd_alphabet)
 dist_alphabet=([("short",k)for k in range(oc)]+[("dist",d)for d
  in range(1,window+1)])
 dist_freq=Counter();ring=[];ring_hits=[0]*oc;explicit=0;g5=[]
 for _s,_lits,ell,d in g7:
  if not ell:
   g5.append(None)
   continue
  if oc and d in ring:
   slot=ring.index(d);sym=("short",slot);ring_hits[slot]+=1
  else:
   sym=("dist",d);explicit+=1
  dist_freq[sym]+=1;g5.append(sym)
  if oc:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:oc]
 dist_lengths=bF(dist_freq,dist_alphabet,64 if qi
  is None else qi)
 kN=j5(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 else:
  header=(6+2+iX*(n_ctx*v+len(cmd_alphabet)+len(dist_alphabet))+
   10*(len(cmd_alphabet)-1))
 commands=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;kq=[]
 for idx,(start,lits,ell,d)in enumerate(g7,1):
  pair=(len(lits),ell);rz=cmd_lengths[pair];kq.append(mR[pair])
  p5=[];contexts=[]
  for pos1,sym in lits:
   ctx=lit_contexts[pos1];contexts.append(ctx);ln=lit_lengths[ctx][sym]
   p5.append(ln);kq.append(nB[ctx][sym]);allocated[pos1-1]+=ln
   lit_counts[sym]+=1
  pD=0
  if ell:
   sym_d=g5[idx-1];pD=dist_lengths[sym_d]
   kq.append(kN[sym_d]);kH=start+len(lits)
   for j in range(ell):
    allocated[kH-1+j]+=(rz+pD)/ell
    covered_counts[seq[kH-1+j]]+=1
  charge=rz+sum(p5)+pD;payload+=charge
  commands.append((idx,start,len(lits),ell,d,tuple(contexts),rz,
   pD,tuple(p5),sum(p5),charge,payload))
  ha=[sym for _p,sym in lits]
  if ell:
   cs=start+len(lits);ha+=seq[cs-1:cs-1+ell]
  for x in set(ha):
   covering_counts[x]+=1
 eob_len=cmd_lengths[("eob",)];payload+=eob_len
 kq.append(mR[("eob",)]);bits="".join(kq)
 sD={c:x for x,c in mR.items()}
 sE=[{c:x for x,c in codes.items()}for codes in nB]
 qO={c:x for x,c in kN.items()}
 sc=max((len(c)for c in sD),default=0)
 se=[max((len(c)for c in rev),default=0)for rev in sE]
 qj=max((len(c)for c in qO),default=0)
 def qJ(rev,pos,maxlen):
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];pos=0;ok=True;trailing=0;pB=[];cr=True
 while True:
  sym,pos2=qJ(sD,pos,sc)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   trailing=len(bits)-pos
   break
  ins,ell=sym
  for _ in range(ins):
   if g8=="single":
    ctx=0
   elif cr:
    base=0;ctx=(2*base+(len(decoded)%2)if g8=="eight"else base)
   else:
    prev=decoded[-1]
    if isinstance(prev,str)and prev.startswith("_"):
     base=1
    elif isinstance(prev,str)and prev[:1].isupper():
     base=2
    else:
     base=3
    if g8=="primary":
     ctx=base
    elif g8=="two":
     ctx=1 if base in(1,2)else 2
    else:
     ctx=2*base+(len(decoded)%2)
   cr=False;lit,pos2=qJ(sE[ctx],pos,se[ctx])
   if lit is None:
    ok=False
    break
   pos=pos2;decoded.append(lit)
  if not ok:
   break
  if ell:
   dsym,pos2=qJ(qO,pos,qj)
   if dsym is None:
    ok=False
    break
   pos=pos2
   if dsym[0]=="short":
    if dsym[1]>=len(pB):
     ok=False
     break
    d=pB[dsym[1]]
   else:
    d=dsym[1]
   if d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
   if oc:
    pB=[d]+[x for x in pB if x!=d];pB=pB[:oc]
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
def j7(s3,alphabet,table_l):
 v=len(alphabet)
 if not v:
  return{}
 q={x:1 for x in alphabet};rest=table_l-v
 sS=sum(s3.get(x,0)for x in alphabet)
 if rest<=0 or sS<=0:
  return q
 raw={x:rest*s3.get(x,0)/sS for x in alphabet}
 base={x:math.floor(raw[x])for x in alphabet}
 for x in alphabet:
  q[x]+=base[x]
 rem=rest-sum(base.values())
 order=sorted(alphabet,key=lambda x:(-(raw[x]-base[x]),-s3.get(x,0),
  repr(x)))
 for x in order[:rem]:
  q[x]+=1
 return q
def oL(seq,window=128,max_len=24,min_match=3,overlap=True,lazy=
 False,jO=False,oc=3,fse_l=4096,hw="fse",
 iX=4,header_mode="primary",qi=15,hx=False):
 seq=list(seq);n=len(seq);distinct=gC(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if hx:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=ke(seq,i,window,max_len,overlap,jO)
  hh=ell<min_match
  if lazy and not hh and i+1<n:
   pH,_dn=ke(seq,i+1,window,max_len,overlap,jO)
   if pH>=ell+1:
    hh=True
  if hh:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 qW=[];sp=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   sp.append((start,arg))
  else:
   on=sp[0][0]if sp else start
   qW.append((on,list(sp),ell,arg));sp=[]
 if sp:
  qW.append((sp[0][0],list(sp),0,0))
 fT=[];jl=[]
 for _s,lits,_ell,_d in qW:
  for pos1,sym in lits:
   fT.append(pos1);jl.append(sym)
 lit_n=len(jl);lit_freq=Counter(jl);table_l=fse_l
 while table_l<max(2,v):
  table_l<<=1
 r_bits=int(math.log2(table_l));q=j7(lit_freq,distinct,table_l);cum={};run=0
 for x in distinct:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in distinct};nb_by_pos={}
 if hw=="huffman":
  lit_lengths=bF(lit_freq,distinct,64 if qi is
   None else qi)
  for pos1,sym in zip(fT,jl):
   nb_by_pos[pos1]=lit_lengths[sym]
  renorm_bits=sum(nb_by_pos.values());final_bits=0;lit_bits=renorm_bits
  jb=list(jl);fse_ok=True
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
   x=jl[idx];found=None
   for nb in range(r_bits+1):
    t=cur>>nb
    if q[x]<=t<2*q[x]and nb==r_bits-(t.bit_length()-1):
     found=(t-q[x],nb,t)
     break
   if found is None:
    raise ValueError("FSE encode state")
   j,nb,t=found;emitted.append(cur-(t<<nb));nb_by_pos[fT[idx]]=nb
   cur=table_l+slots_of[x][j]
  initial=cur;renorm_bits=sum(nb_by_pos.values());final_bits=r_bits if lit_n else 0
  lit_bits=renorm_bits+final_bits;stack=list(emitted);dstate=initial;jb=[]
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
   jb.append(x);t=slot_t[slot];nb=slot_nb[slot]
   value=stack.pop()if stack else 0;dstate=(t<<nb)+value
  fse_ok=bool(fse_ok and jb==jl and dstate==table_l and
   not stack)
 ll_values=sorted({len(lits)for _s,lits,_e,_d in qW})
 ll_alphabet=ll_values+[("eob",)]
 ll_freq=Counter(len(lits)for _s,lits,_e,_d in qW);ll_freq[("eob",)]+=1
 ml_alphabet=sorted({ell for _s,_l,ell,_d in qW if ell})
 ml_freq=Counter(ell for _s,_l,ell,_d in qW if ell);ring=[]
 ring_hits=[0]*oc;explicit=0;repeat_n=0;l5=[]
 for _s,_lits,ell,d in qW:
  if not ell:
   l5.append(None)
   continue
  if oc and d in ring:
   slot=ring.index(d);sym=("R",slot+1);ring_hits[slot]+=1;repeat_n+=1
  else:
   sym=("OF",d);explicit+=1
  l5.append(sym)
  if oc:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:oc]
 lU={s for s in l5 if s}
 of_alphabet=([("R",k+1)for k in range(oc)if("R",k+1)in lU
  ]+sorted((s for s in lU if s[0]=="OF"),key=lambda s:s[1]))
 of_freq=Counter(s for s in l5 if s)
 limit=64 if qi is None else qi
 ll_lengths=bF(ll_freq,ll_alphabet,limit)
 ml_lengths=bF(ml_freq,ml_alphabet,limit)
 of_lengths=bF(of_freq,of_alphabet,limit)
 p7=j5(ll_lengths,ll_alphabet)
 ql=j5(ml_lengths,ml_alphabet)
 qw=j5(of_lengths,of_alphabet)
 cv=sum(1 for s in of_alphabet if s[0]=="OF")
 if header_mode=="excluded":
  header=0
 else:
  header=(8+iX*(v+len(ll_alphabet)+len(ml_alphabet)+len(
   of_alphabet))+6*(len(ll_values)+len(ml_alphabet))+8*cv)
 sequences=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 qU=0;kK=0;kq=[];i3=ratio(final_bits,lit_n)
 for idx,(start,lits,ell,d)in enumerate(qW,1):
  ll=len(lits);ll_len=ll_lengths[ll];ml_len=ml_lengths[ell]if ell else 0
  of_sym=l5[idx-1];of_len=of_lengths[of_sym]if ell else 0
  lit_nb=sum(nb_by_pos[pos1]for pos1,_sym in lits)
  for pos1,_sym in lits:
   allocated[pos1-1]+=nb_by_pos[pos1]+i3
  if ell:
   kH=start+ll
   for j in range(ell):
    allocated[kH-1+j]+=(ll_len+ml_len+of_len)/ell
    covered_counts[seq[kH-1+j]]+=1
  charge=lit_nb+ll_len+ml_len+of_len;kK+=charge
  qU+=ll_len+ml_len+of_len;kq.append(p7[ll])
  if ell:
   kq.append(ql[ell]);kq.append(qw[of_sym])
  kF=(of_sym[0]+str(of_sym[1])if of_sym and of_sym[0]=="R"else d)
  sequences.append((idx,start,ll,ell,d,kF,lit_nb,ll_len,ml_len,
   of_len,charge,kK))
  ha=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;ha+=seq[cs-1:cs-1+ell]
  for x in set(ha):
   covering_counts[x]+=1
 eob_len=ll_lengths[("eob",)];qU+=eob_len;kq.append(p7[("eob",)])
 bits="".join(kq);payload=lit_bits+qU
 rev_ll={c:x for x,c in p7.items()};rev_ml={c:x for x,c in ql.items()}
 rev_of={c:x for x,c in qw.items()}
 def qJ(rev,pos):
  maxlen=max((len(c)for c in rev),default=0)
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];nD=list(jb);pos=0;ok=fse_ok;pB=[]
 while ok:
  sym,pos2=qJ(rev_ll,pos)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   break
  ll=sym
  if ll>len(nD):
   ok=False
   break
  decoded.extend(nD[:ll]);nD=nD[ll:]
  if len(decoded)==n:
   continue
  if len(decoded)>n:
   ok=False
   break
  ml,pos2=qJ(rev_ml,pos)
  if ml is None:
   ok=False
   break
  pos=pos2;of_sym,pos2=qJ(rev_of,pos)
  if of_sym is None:
   ok=False
   break
  pos=pos2
  if of_sym[0]=="R":
   if of_sym[1]-1>=len(pB):
    ok=False
    break
   d=pB[of_sym[1]-1]
  else:
   d=of_sym[1]
  if d>len(decoded)or not d:
   ok=False
   break
  for _ in range(ml):
   decoded.append(decoded[-d])
  if oc:
   pB=[d]+[x for x in pB if x!=d];pB=pB[:oc]
 trailing=len(bits)-pos;consumed=lit_bits+pos
 ok=bool(ok and decoded==seq and not nD and pos==qU==len(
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
def qa(seq,window=256,max_len=64,min_match=4,overlap=True,lazy=
 False,jO=False,hG=16,hw="fixed",mc=
 8,header_mode="primary",hx=False):
 seq=list(seq);n=len(seq);distinct=gC(set(seq));v=len(distinct)
 width_v=max(1,mN(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hx:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=ke(seq,i,window,max_len,overlap,jO)
  hh=ell<min_match
  if lazy and not hh and i+1<n:
   pH,_dn=ke(seq,i+1,window,max_len,overlap,jO)
   if pH>=ell+1:
    hh=True
  if hh:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 qW=[];sp=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   sp.append((start,arg))
  else:
   on=sp[0][0]if sp else start
   qW.append((on,list(sp),ell,arg));sp=[]
 if sp:
  qW.append((sp[0][0],list(sp),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in qW for _p,sym in lits)
 if hw=="huffman":
  lit_lengths=bF(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def ng(x):
  return 0 if x<15 else(x-15)//255+1
 header=0 if header_mode=="excluded"else 64;sequences=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();kK=0
 split={"token":0,"ll_ext":0,"ml_ext":0,"offset":0,"literal":0}
 for idx,(start,lits,ell,d)in enumerate(qW,1):
  ll=len(lits);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
  ll_ext=8*ng(ll);ml_ext=8*ng(ell-4)if ell else 0
  qx=hG if ell else 0
  charge=(mc+ll_ext+ml_ext+qx+lit_bits);kK+=charge
  split["token"]+=mc;split["ll_ext"]+=ll_ext;split["ml_ext"]+=ml_ext
  split["offset"]+=qx;split["literal"]+=lit_bits
  for pos1,sym in lits:
   allocated[pos1-1]+=lit_lengths[sym]
  if ell:
   kH=start+ll;per=(mc+ll_ext+ml_ext+qx)/ell
   for j in range(ell):
    allocated[kH-1+j]+=per;covered_counts[seq[kH-1+j]]+=1
  sequences.append((idx,start,ll,ell,d,mc,lit_bits,ll_ext,ml_ext,
   qx,charge,kK))
  ha=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;ha+=seq[cs-1:cs-1+ell]
  for x in set(ha):
   covering_counts[x]+=1
 payload=kK;decoded=[]
 nD=[sym for _s,lits,_e,_d in qW for _p,sym in lits];ok=True
 for _start,lits,ell,d in qW:
  ll=len(lits)
  if ll>len(nD):
   ok=False
   break
  decoded.extend(nD[:ll]);nD=nD[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=header+payload;ok=bool(ok and decoded==seq and not nD)
 return{"total":total,"header":header,"payload":payload,"sequences":
  sequences,"raw":raw,"allocated":allocated,"lit_freq":lit_freq,
  "lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def jM(seq,window=65536,max_len=64,min_match=4,overlap=True,lazy
 =False,jO=False,mU="cheapest",hw="fixed",
 fZ="primary",q3="primary",hx=False):
 seq=list(seq);n=len(seq);distinct=gC(set(seq));v=len(distinct)
 width_v=max(1,mN(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hx:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=ke(seq,i,window,max_len,overlap,jO)
  hh=ell<min_match
  if lazy and not hh and i+1<n:
   pH,_dn=ke(seq,i+1,window,max_len,overlap,jO)
   if pH>=ell+1:
    hh=True
  if hh:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 m8=[];sp=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   sp.append((start,arg))
  else:
   if sp:
    m8.append((sp[0][0],list(sp),0,0));sp=[]
   m8.append((start,[],ell,arg))
 if sp:
  m8.append((sp[0][0],list(sp),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in m8 for _p,sym in lits)
 if hw=="huffman":
  lit_lengths=bF(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def oq(ll):
  if q3=="extended":
   return 2
  if ll-1<60:
   return 1
  return min(5,1+max(1,(ll-1).bit_length()//8+(1 if(ll-1).bit_length()%8
   else 0)))
 def iS(ell,d):
  if mU=="copy2":
   return 24,"copy_2"
  if mU=="copy4":
   return 40,"copy_4"
  if 4<=ell<=11 and d<2048:
   return 16,"copy_1"
  if d<65536:
   return 24,"copy_2"
  return 40,"copy_4"
 preamble=0
 if fZ!="excluded":
  varint=max(1,(n.bit_length()+6)//7 if n else 1);preamble=8*varint
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 kK=0
 split={"preamble":preamble,"literal_tag":0,"literal_payload":0,"copy_1":
  0,"copy_2":0,"copy_4":0}
 for idx,(start,lits,ell,d)in enumerate(m8,1):
  if lits:
   ll=len(lits);tag=8*oq(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;kK+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    kK))
   ha=[sym for _p,sym in lits]
  else:
   charge,label=iS(ell,d);kK+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,kK))
   ha=seq[start-1:start-1+ell]
  for x in set(ha):
   covering_counts[x]+=1
 payload=kK;decoded=[]
 nD=[sym for _s,lits,_e,_d in m8 for _p,sym in lits];ok=True
 for _start,lits,ell,d in m8:
  ll=len(lits)
  if ll>len(nD):
   ok=False
   break
  decoded.extend(nD[:ll]);nD=nD[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=preamble+payload;ok=bool(ok and decoded==seq and not nD)
 return{"total":total,"header":preamble,"preamble":preamble,"payload":
  payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq":
  lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def qf(seq,window=65536,max_len=64,min_match=3,overlap=True,lazy=
 False,jO=False,mU="cheapest",hw="fixed",
 header_mode="primary",q3="primary",hx=False):
 seq=list(seq);n=len(seq);distinct=gC(set(seq));v=len(distinct)
 width_v=max(1,mN(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hx:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=ke(seq,i,window,max_len,overlap,jO)
  hh=ell<min_match
  if lazy and not hh and i+1<n:
   pH,_dn=ke(seq,i+1,window,max_len,overlap,jO)
   if pH>=ell+1:
    hh=True
  if hh:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 m8=[];sp=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   sp.append((start,arg))
  else:
   if sp:
    m8.append((sp[0][0],list(sp),0,0));sp=[]
   m8.append((start,[],ell,arg))
 if sp:
  m8.append((sp[0][0],list(sp),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in m8 for _p,sym in lits)
 if hw=="huffman":
  lit_lengths=bF(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def oq(ll):
  if q3=="extended":
   return 2
  if ll<=18:
   return 1
  return 1+(ll-18+254)//255
 def iS(ell,d):
  if mU=="medium":
   return 24,"medium_copy"
  if mU=="long":
   extra=(max(0,ell-33)+254)//255
   return 24+8*extra,"long_copy"
  if ell<=8 and d<=16384:
   return 16,"short_copy"
  if ell<=33 and d<=49151:
   return 24,"medium_copy"
  extra=(max(0,ell-33)+254)//255
  return 24+8*extra,"long_copy"
 ld=0
 if header_mode!="excluded":
  ld=48
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 kK=0
 split={"header":ld//2,"literal_tag":0,"literal_payload":0,
  "short_copy":0,"medium_copy":0,"long_copy":0,"eos":ld//2}
 for idx,(start,lits,ell,d)in enumerate(m8,1):
  if lits:
   ll=len(lits);tag=8*oq(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;kK+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    kK))
   ha=[sym for _p,sym in lits]
  else:
   charge,label=iS(ell,d);kK+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,kK))
   ha=seq[start-1:start-1+ell]
  for x in set(ha):
   covering_counts[x]+=1
 payload=kK;decoded=[]
 nD=[sym for _s,lits,_e,_d in m8 for _p,sym in lits];ok=True
 for _start,lits,ell,d in m8:
  ll=len(lits)
  if ll>len(nD):
   ok=False
   break
  decoded.extend(nD[:ll]);nD=nD[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=ld+payload;ok=bool(ok and decoded==seq and not nD)
 return{"total":total,"header":ld,"preamble":ld,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def nK(seq,window=4096,max_len=273,min_match=2,overlap=True,lazy=
 False,jO=False,qK=4,hw="fixed",header_mode=
 "primary",hx=False):
 seq=list(seq);n=len(seq);distinct=gC(set(seq));v=len(distinct)
 width_v=max(1,mN(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hx:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=ke(seq,i,window,max_len,overlap,jO)
  hh=ell<min_match
  if lazy and not hh and i+1<n:
   pH,_dn=ke(seq,i+1,window,max_len,overlap,jO)
   if pH>=ell+1:
    hh=True
  if hh:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 lit_freq=Counter(arg for _s,kind,arg,_e in raw if kind=="literal")
 if hw=="huffman":
  lit_lengths=bF(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 104
 end_marker=0 if header_mode=="excluded"else 32;lc=header+end_marker
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 kK=0
 split={"header":header,"literal":0,"rep_match":0,"explicit_match":0,
  "end_marker":end_marker}
 ring=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   charge=2+lit_lengths[arg];ob= -1;d=0;split["literal"]+=charge
   allocated[start-1]+=charge;ha=[arg]
  else:
   d=arg;p2=mN(ell)
   if qK>0 and d in ring:
    ob=ring.index(d);charge=4+p2;split["rep_match"]+=charge
   else:
    ob= -1;charge=20+p2;split["explicit_match"]+=charge
   if qK>0:
    if d in ring:
     ring.remove(d)
    ring.insert(0,d);del ring[qK:]
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   ha=seq[start-1:start-1+ell]
  kK+=charge
  elements.append((idx,kind,start,ell,d,ob,charge,kK))
  for x in set(ha):
   covering_counts[x]+=1
 payload=kK;decoded=[];ok=True
 for _s,kind,arg,ell in raw:
  if kind=="literal":
   decoded.append(arg)
  else:
   if not arg or arg>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-arg])
 total=lc+payload;ok=bool(ok and decoded==seq)
 return{"total":total,"header":lc,"preamble":lc,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "ring":list(ring),"covered_counts":covered_counts,"covering_counts":
  covering_counts,"distinct":distinct,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0}
def qd(seq,window=8192,max_len=262,min_match=3,overlap=True,lazy=
 False,jO=False,sF=32,hw="fixed",header_mode=
 "primary",ou=8,hx=False):
 seq=list(seq);n=len(seq);distinct=gC(set(seq));v=len(distinct)
 width_v=max(1,mN(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hx:
   raw.append(("literal",i));i+=1
   continue
  ell,d=ke(seq,i,window,max_len,overlap,jO)
  hh=ell<min_match
  if lazy and not hh and i+1<n:
   pH,_dn=ke(seq,i+1,window,max_len,overlap,jO)
   if pH>=ell+1:
    hh=True
  if hh:
   raw.append(("literal",i));i+=1
  else:
   raw.append(("match",i,d,ell));i+=ell
 grouped=[];j=0
 while j<len(raw):
  if raw[j][0]=="match":
   grouped.append(raw[j]);j+=1
   continue
  start=raw[j][1];run=0
  while(j<len(raw)and raw[j][0]=="literal"and run<sF):
   run+=1;j+=1
  grouped.append(("literal",start,run))
 lit_freq=Counter()
 for item in grouped:
  if item[0]=="literal":
   for x in seq[item[1]:item[1]+item[2]]:
    lit_freq[x]+=1
 if hw=="huffman":
  lit_lengths=bF(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;elements=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();kK=0
 split={"control":0,"literal_payload":0,"short_match":0,"long_match":0}
 for idx,item in enumerate(grouped,1):
  if item[0]=="literal":
   _k,start,ll=item;hL=sum(lit_lengths[x]for x in seq[start:start+ll])
   charge=8+hL;split["control"]+=8;split["literal_payload"]+=hL
   per=charge/ll
   for t in range(ll):
    allocated[start+t]+=per
   ha=seq[start:start+ll]
   elements.append((idx,"literal",start+1,ll,0,charge,kK+charge))
  else:
   _k,start,d,ell=item
   if ell<=ou:
    charge=16;split["short_match"]+=charge
   else:
    charge=24;split["long_match"]+=charge
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   ha=seq[start:start+ell]
   elements.append((idx,"match",start+1,ell,d,charge,kK+charge))
  kK+=charge
  for x in set(ha):
   covering_counts[x]+=1
 payload=kK;decoded=[];ok=True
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
def nJ(seq,window=1024,max_len=10,min_match=3,overlap=True,lazy=
 False,jO=False,block=8,hw="fixed",header_mode=
 "primary",match_charge=16,hx=False):
 seq=list(seq);n=len(seq);distinct=gC(set(seq));v=len(distinct)
 width_v=max(1,mN(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hx:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=ke(seq,i,window,max_len,overlap,jO)
  hh=ell<min_match
  if lazy and not hh and i+1<n:
   pH,_dn=ke(seq,i+1,window,max_len,overlap,jO)
   if pH>=ell+1:
    hh=True
  if hh:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if hw=="huffman":
  lit_lengths=bF(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;rZ=len(raw)
 blocks=(rZ+block-1)//block if rZ else 0;full_blocks=rZ//block
 partial_items=rZ%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();kK=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  iL=block if idx<=full_blocks*block else partial_items
  lL=8.0/iL if iL else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+lL
   allocated[start]+=charge;ha=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+lL;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   ha=seq[start:start+ell]
  kK+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),kK if kK!=int(kK)else int(
   kK)))
  for x in set(ha):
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
def nM(seq,window=4096,max_len=18,min_match=3,overlap=True,lazy=
 False,jO=False,block=8,hw="fixed",header_mode=
 "primary",match_charge=16,hx=False):
 seq=list(seq);n=len(seq);distinct=gC(set(seq));v=len(distinct)
 width_v=max(1,mN(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hx:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=ke(seq,i,window,max_len,overlap,jO)
  hh=ell<min_match
  if lazy and not hh and i+1<n:
   pH,_dn=ke(seq,i+1,window,max_len,overlap,jO)
   if pH>=ell+1:
    hh=True
  if hh:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if hw=="huffman":
  lit_lengths=bF(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;rZ=len(raw)
 blocks=(rZ+block-1)//block if rZ else 0;full_blocks=rZ//block
 partial_items=rZ%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();kK=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  iL=block if idx<=full_blocks*block else partial_items
  lL=8.0/iL if iL else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+lL
   allocated[start]+=charge;ha=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+lL;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   ha=seq[start:start+ell]
  kK+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),kK if kK!=int(kK)else int(
   kK)))
  for x in set(ha):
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
def gv(pos):
 for limit,bits in((16,12),(32,11),(64,10),(128,9),(256,8),(512,7),(1024,
  6),(2048,5)):
  if pos<limit:
   return bits
 return 4
def lC(seq,window=4096,chunk_size=4096,min_match=3,overlap=True,
 lazy=False,jO=False,block=8,hw="fixed",header_mode=
 "primary",match_charge=16,hx=False,cw=None):
 seq=list(seq);n=len(seq);distinct=gC(set(seq));v=len(distinct)
 width_v=max(1,mN(v))if v>1 else 1
 chunks=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[];raw=[]
 for ci,chunk in enumerate(chunks):
  base=ci*chunk_size;i=0
  while i<len(chunk):
   if hx:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
    continue
   lb=cw if cw else gv(i);cap=(1<<lb)+2
   eff_w=min(window,i,1<<(16-lb))
   ell,d=ke(chunk,i,eff_w,cap,overlap,jO);hh=ell<min_match
   if lazy and not hh and i+1<len(chunk):
    lb2=cw if cw else gv(i+1)
    pH,_dn=ke(chunk,i+1,min(window,i+1,1<<(16-lb2)),(1<<lb2
     )+2,overlap,jO)
    if pH>=ell+1:
     hh=True
   if hh:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
   else:
    raw.append((ci,"match",base+i,i,ell,d,lb));i+=ell
 lit_freq=Counter()
 for _ci,kind,start,_pos,_ell,_d,_lb in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if hw=="huffman":
  lit_lengths=bF(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 16*len(chunks)
 d5=[0]*len(chunks)
 for item in raw:
  d5[item[0]]+=1
 blocks=sum((c+block-1)//block for c in d5)
 full_blocks=sum(c//block for c in d5)
 partial_blocks=sum(1 for c in d5 if c%block)
 partial_items=d5[-1]%block if d5 else 0;pu=Counter()
 iM=[];lq=[]
 for item in raw:
  ci=item[0];hM=pu[ci];pu[ci]+=1;bi=hM//block
  lq.append((ci,bi))
 iK=Counter(lq);block_starts=[];jD=set()
 for item,key in zip(raw,lq):
  if key not in jD:
   jD.add(key);block_starts.append(item[2]+1)
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 kK=0.0
 split={"chunk_header":header,"flag_mask":8*blocks,"literal":0,"match":0}
 eZ=[0]*len(chunks)
 for idx,(ci,kind,start,pos,ell,d,lb)in enumerate(raw,1):
  lL=8.0/iK[lq[idx-1]]
  hp=(16.0/d5[ci]if header else 0.0)
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base
   charge=base+lL+hp;allocated[start]+=charge
   ha=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+lL+hp
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   ha=seq[start:start+ell]
  eZ[ci]+=base;kK+=charge
  elements.append((idx,ci,kind,start+1,pos,ell,d,lb,charge if charge!=int
   (charge)else int(charge),kK if kK!=int(kK)else
   int(kK)))
  for x in set(ha):
   covering_counts[x]+=1
 for ci in range(len(chunks)):
  ru=(d5[ci]+block-1)//block
  eZ[ci]+=8*ru+(16 if header else 0)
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
 per_chunk=tuple((ci,min(chunk_size,n-ci*chunk_size),d5[ci],
  sum(1 for r in raw if r[0]==ci and r[1]=="literal"),sum(1 for r in raw
  if r[0]==ci and r[1]=="match"),eZ[ci])for ci in range(len(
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
def mA(of,ring,jz):
 if jz and of in ring:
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
 if jz:
  ring[:]=[of,ring[0],ring[1]]
 return slot,extra,value
def qh(seq,window=32768,block_size=32768,min_match=2,max_len=257,
 overlap=True,lazy=False,jO=False,jz=True,hw=
 "huffman",header_mode="primary",kX=0,hx=False):
 seq=list(seq);n=len(seq);distinct=gC(set(seq));v=len(distinct)
 pV={x:i for i,x in enumerate(distinct)}
 width_v=max(1,mN(v))if v>1 else 1
 kt=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 raw=[]
 for bi,block in enumerate(kt):
  base=bi*block_size;ring=[1,1,1];i=0
  while i<len(block):
   if hx:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,pV[block[i]],None
     ))
    i+=1
    continue
   ell,d=ke(block,i,window,max_len,overlap,jO)
   hh=ell<min_match
   if lazy and not hh and i+1<len(block):
    pH,_dn=ke(block,i+1,window,max_len,overlap,jO)
    if pH>=ell+1:
     hh=True
   if hh:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,pV[block[i]],None
     ))
    i+=1
   else:
    slot,extra,value=mA(d,ring,jz);lh=min(ell-2,7)
    ls=ell-10 if ell>=10 else None
    raw.append((bi,"match",base+i,ell,d,slot,lh,extra,value,v+slot*8+lh,
     ls))
    i+=ell
 lit_freq=Counter()
 for item in raw:
  if item[1]=="literal":
   lit_freq[seq[item[2]]]+=1
 d4=[0]*len(kt)
 for item in raw:
  d4[item[0]]+=1
 hB=[];eV=[];block_headers=[]
 for bi in range(len(kt)):
  items=[r for r in raw if r[0]==bi];nQ=Counter(r[9]for r in items)
  p3=Counter(r[10]for r in items if r[10]is not None)
  ml,_,_=hr(nQ);ll,_,_=hr(p3)
  hB.append(ml);eV.append(ll)
  block_headers.append(0 if header_mode=="excluded"else 24+4*len(
   nQ)+4*len(p3))
 header=sum(block_headers);elements=[];element_bases=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();kK=0.0
 split={"block_header":header,"main_tree":0,"length_tree":0,
  "extra_offset":0}
 eY=list(block_headers)
 for idx,(bi,kind,start,ell,d,slot,lh,extra,_value,sym,ls)in enumerate(
  raw,1):
  if kind=="literal"and hw=="fixed":
   nP=width_v
  else:
   nP=hB[bi][sym]
  jj=eV[bi][ls]if ls is not None else 0
  kW=extra+(kX if kind=="match"and slot>=3 else 0)
  split["main_tree"]+=nP;split["length_tree"]+=jj
  split["extra_offset"]+=kW;iG=nP+jj+kW
  element_bases.append(iG)
  hp=(block_headers[bi]/d4[bi]if d4[
   bi]else 0.0)
  charge=iG+hp
  if kind=="literal":
   allocated[start]+=charge;ha=seq[start:start+1]
  else:
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   ha=seq[start:start+ell]
  eY[bi]+=iG;kK+=charge
  elements.append((idx,bi,kind,start+1,ell,d,slot,lh,extra,charge if
   charge!=int(charge)else int(charge),kK if kK!=int(
   kK)else int(kK)))
  for x in set(ha):
   covering_counts[x]+=1
 payload=split["main_tree"]+split["length_tree"]+split["extra_offset"];decoded=[]
 ok=True
 for bi,block in enumerate(kt):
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
     if jz:
      ring[:]=[of,ring[0],ring[1]]
    else:
     e=slot-3;of=(1<<e)+value
     if jz:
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
 per_block=tuple((bi,min(block_size,n-bi*block_size),d4[bi],
  sum(1 for r in raw if r[0]==bi and r[1]=="literal"),sum(1 for r in raw
  if r[0]==bi and r[1]=="match"),eY[bi])for bi in range(len(
  kt)))
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"raw":raw,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"width_v":width_v,"split":
  split,"blocks":len(kt),"block_size":block_size,"window":window,
  "min_match":min_match,"max_len":max_len,"block_headers":block_headers,
  "main_distinct":sum(len(x)for x in hB),"length_distinct":sum(
  len(x)for x in eV),"covered_counts":covered_counts,
  "covering_counts":covering_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "per_block":per_block}
def bU(sG):
 bits=bin(sG+1)[3:]
 return[int(ch)for ch in reversed(bits)]
def ku(seq,block_size=4096,sT=True,sU=True,sV=True
 ,e1=False,group_size=50,header_mode="primary",i6=
 False):
 seq=list(seq);n=len(seq);distinct=gC(set(seq))
 kt=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 elements=[];element_bases=[];element_ends=[];allocated=[0.0]*n
 covering_counts=Counter();covered_counts=Counter()
 split={"block_header":0,"selector":0,"table_header":0,"coded":0};block_headers=[]
 block_overheads=[];per_block=[];sg=[];zero_runs=[];huff_lengths=[]
 counts=Counter();a_sizes=[];ho=0;kK=0.0;decoded=[];ok=True
 for bi,block in enumerate(kt):
  base=bi*block_size;eM=gC(set(block));sent=jG(block)
  if e1:
   alphabet=[sent]+eM
  else:
   alphabet=eM+[sent]
  a_size=len(alphabet);a_sizes.append(a_size)
  rank={x:i for i,x in enumerate(alphabet)}
  if sT:
   ext=block+[sent];order=b3([rank[x]for x in ext])
   last=[ext[i-1]for i in order];primary_index=order.index(0)
   iT=[base+i-1 if i else None for i in order]
  else:
   ext=list(block);last=list(block);primary_index=0
   iT=[base+j for j in range(len(block))]
  if sU:
   mtf=lP(last,alphabet)
  else:
   mtf=[]
  sg.extend(mtf)
  dM=([ln for val,ln in sH(mtf)if val==0]if sU
   else[])
  zero_runs.extend(dM);coded=[]
  if sU:
   j=0
   while j<len(mtf):
    if mtf[j]==0 and sV:
     sG=1
     while j+sG<len(mtf)and mtf[j+sG]==0:
      sG+=1
     cover=tuple(range(j,j+sG))
     for sym in bU(sG):
      coded.append((sym,"runa"if sym==0 else"runb",cover))
     j+=sG
    elif mtf[j]==0:
     coded.append((0,"zero",(j,)));j+=1
    else:
     coded.append((mtf[j]+1,"nonzero",(j,)));j+=1
   eob=a_size+1;iQ=a_size+2
  else:
   for j,x in enumerate(last):
    coded.append((rank[x],"bwt",(j,)))
   eob=a_size;iQ=a_size+1
  coded.append((eob,"eob",()));freq=Counter(sym for sym,_k,_c in coded)
  if i6:
   width=max(1,mN(iQ))if iQ>1 else 1
   lengths={sym:(width if freq.get(sym)else 0)for sym in range(
    iQ)}
   ma=0
  else:
   lengths=bF(freq,list(range(iQ)),20);ma=5
   qF=lengths[0]
   for sym in range(iQ):
    ma+=1+2*abs(lengths[sym]-qF);qF=lengths[sym]
  huff_lengths.extend(lengths[sym]for sym in range(iQ))
  groups= -(-len(coded)//group_size);ho+=groups;f4=3+15+groups
  je=0 if header_mode=="excluded"else 48+16+16*(-(-a_size//16))
  kG=sum(lengths[sym]for sym,_k,_c in coded)
  qy=(je+f4+ma);block_headers.append(je)
  block_overheads.append(qy);split["block_header"]+=je
  split["selector"]+=f4;split["table_header"]+=ma
  split["coded"]+=kG
  per_block.append((bi,len(block),a_size,primary_index,len(
   dM),len(coded),groups,qy+kG))
  spread=(qy+lengths[eob])/len(block)
  for t in range(len(block)):
   allocated[base+t]+=spread
  for sym,kind,cover in coded:
   counts[kind]+=1;element_bases.append(lengths[sym])
   if kind=="eob":
    element_ends.append(len(block))
   else:
    element_ends.append(max(cover)+1)
   charge=lengths[sym]+qy/len(coded);kK+=charge
   elements.append((len(elements)+1,bi,sym,kind,charge if charge!=int(
    charge)else int(charge),kK if kK!=int(kK)else
    int(kK)))
   if kind=="eob":
    continue
   share=lengths[sym]/len(cover);oe=set()
   for j in cover:
    pos=iT[j]
    if pos is None:
     for t in range(len(block)):
      allocated[base+t]+=share/len(block)
    else:
     allocated[pos]+=share;oe.add(seq[pos])
   for x in oe:
    covering_counts[x]+=1
  if sU:
   for j,v in enumerate(mtf):
    if v==0 and iT[j]is not None:
     covered_counts[seq[iT[j]]]+=1
  sP=[sym for sym,_k,_c in coded]
  if i6:
   bitstr="".join(format(sym,"b").zfill(width)for sym in sP)
   got=[int(bitstr[i:i+width],2)for i in range(0,len(bitstr),width)]
   consumed=len(bitstr)
  else:
   codes=j5(lengths,list(range(iQ)))
   bitstr="".join(codes[sym]for sym in sP)
   rev={c:sym for sym,c in codes.items()};got=[];cur=""
   for ch in bitstr:
    cur+=ch
    if cur in rev:
     got.append(rev[cur]);cur=""
   consumed=len(bitstr)-len(cur)
   if cur:
    ok=False
  if got!=sP or consumed!=kG:
   ok=False
  if sU:
   sh=[];sp=[]
   for sym in got:
    if sym==eob:
     break
    if sV and sym in(0,1):
     sp.append(sym)
     continue
    if sp:
     sG=sum((d+1)*(1<<k)for k,d in enumerate(sp))
     sh.extend([0]*sG);sp=[]
    sh.append(0 if sym==0 else sym-1)
   if sp:
    sG=sum((d+1)*(1<<k)for k,d in enumerate(sp))
    sh.extend([0]*sG)
   lst=list(alphabet);pZ=[]
   for idx in sh:
    x=lst[idx];pZ.append(x)
    if idx:
     lst.pop(idx);lst.insert(0,x)
  else:
   pZ=[alphabet[sym]for sym in got if sym!=eob]
  if sT:
   starts={}
   for pos,x in enumerate(sorted(pZ,key=lambda y:rank[y])):
    starts.setdefault(x,pos)
   seen=Counter();lf=[]
   for x in pZ:
    lf.append(starts[x]+seen[x]);seen[x]+=1
   mT=[];idx=primary_index
   for _ in range(len(pZ)):
    mT.append(pZ[idx]);idx=lf[idx]
   sA=mT[::-1];mK=sA[:-1]
   if sA!=ext:
    ok=False
  else:
   mK=pZ
  if mK!=block:
   ok=False
  decoded.extend(mK)
 header=split["block_header"];total=sum(split.values());payload=total-header
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"element_ends":
  element_ends,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"blocks":len(kt),"block_size":block_size,"group_size":
  group_size,"block_headers":block_headers,"block_overheads":
  block_overheads,"per_block":tuple(per_block),"mtf":sg,"zero_runs":
  zero_runs,"huff_lengths":huff_lengths,"counts":counts,"a_sizes":a_sizes
  ,"groups":ho,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def dK(value):
 return 8*(-(-max(1,value.bit_length())//7))
def s4(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,jO=False,qK=4,c4=
 False,cF=True,kB="choice",container_mode=
 "primary",fU=2):
 seq=list(seq);n=len(seq);distinct=gC(set(seq));v=len(distinct)
 wlit=max(1,mN(v))if v else 0
 kD=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[
  ]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;chunk_payloads=0;kK=0;decoded=[]
 ok=True
 for ci,chunk in enumerate(kD):
  base=ci*chunk_size;m=len(chunk);raw=[];i=0
  while i<m:
   ell,d=ke(chunk,i,window,max_len,overlap,jO)
   hh=ell<min_match
   if lazy and not hh and i+1<m:
    pH,_dn=ke(chunk,i+1,window,max_len,overlap,jO)
    if pH>=ell+1:
     hh=True
   if hh:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[];tokens=[];mc=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=fU+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    p2=mN(ell)
    if qK>0 and arg in ring:
     slot=ring.index(arg);charge=4+p2;tkind="rep_match"
    else:
     slot= -1;charge=20+p2;tkind="explicit_match"
    if qK>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[qK:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   mc+=charge
  props=8 if(cF or ci==0)else 0;jn=40+props
  hA=mc+32;gc=24;e8=m*wlit
  if kB=="uncompressed":
   choice="uncompressed"
  elif kB=="lzma":
   choice="lzma"
  else:
   choice=("lzma"if jn+hA<=gc+
    e8 else"uncompressed")
  if c4 or ci==0:
   reset="dict+state+props"
  elif cF:
   reset="state+props"
  else:
   reset="none"
  if choice=="lzma":
   je=jn;hL=hA
  else:
   je=gc;hL=e8;reset="uncompressed"
  chunk_headers+=je;chunk_payloads+=hL
  sJ=(gc+e8-je-hL)
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   je,hL,sJ))
  counts[choice+"_chunk"]+=1;spread=je/m
  for t in range(m):
   allocated[base+t]+=spread
  if choice=="lzma":
   kP=32/m
   for t in range(m):
    allocated[base+t]+=kP
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1;kK+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,kK))
    element_bases.append(charge);ha=chunk[start:start+ell];per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    for x in set(ha):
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
   kK+=hL
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,
    hL,kK))
   element_bases.append(hL)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   out=list(chunk)
  if out!=chunk:
   ok=False
  decoded.extend(out)
 end_control=8;block_padding=(-(64+chunk_headers+chunk_payloads+end_control))%32
 kz=64
 unpadded= -(-(64+chunk_headers+chunk_payloads+end_control+kz)//8
  )
 varints=(dK(1),dK(unpadded),dK(n)
  )
 nu=8+sum(varints);lk=nu+(-nu)%32+32
 split={"stream_header":96,"block_header":64,"chunk_headers":
  chunk_headers,"chunk_payloads":chunk_payloads,"end_control":end_control
  ,"block_padding":block_padding,"check":kz,"index":lk,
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
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(kD),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"unpadded":unpadded,"varints":varints,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
ef=(3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,
 83,99,115,131,163,195,227,258)
dl=(0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,
 0)
dk=(1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,
 769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577)
cH=(0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11
 ,12,12,13,13)
def cO(ml):
 if ml<=3:
  return 257,3,0
 if ml>=258:
  return 285,258,0
 for idx in range(len(ef)-1):
  if ef[idx]<=ml<ef[idx+1]:
   return(257+idx,ef[idx],dl[idx])
 return 285,258,0
def b8(of):
 of=min(max(of,1),32768)
 for idx in range(len(dk)-1):
  if dk[idx]<=of<dk[idx+1]:
   return(idx,dk[idx],cH[idx])
 return(29,dk[29],cH[29])
def mw(lengths):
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
def nn(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,jO=False,kr="dynamic",container_mode="primary",
 jp=None,cx=0):
 seq=list(seq);n=len(seq);distinct=gC(set(seq));v=len(distinct)
 wlit=max(1,mN(v))if v else 0
 if jp:
  chunks=[seq[i:i+jp]for i in range(0,n,jp)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"gzip_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 kK=0;decoded=[];ok=True;pM=tuple(0 for _ in range(286))
 k2=tuple(0 for _ in range(30));pL=tuple(0 for _ in range(19))
 ni=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*jp if jp else 0);m=len(chunk)
  eO=gC(set(chunk))
  sym_of={x:i for i,x in enumerate(eO)};raw=[]
  if kr=="stored":
   raw=[]
  elif kr=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=ke(chunk,i,window,max_len,overlap,jO);emit=ell<min_match
    if lazy and not emit and i+1<m:
     pH,_dn=ke(chunk,i+1,window,max_len,overlap,jO
      )
     if pH>=ell+1:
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
    ll_freq[cO(ell)[0]]+=1;dist_freq[b8(arg)[0]]+=1
  if kr!="stored":
   ll_freq[256]+=1
  if kr in("dynamic","static"):
   hy=bF(ll_freq,list(range(286)),15)
   eQ=bF(dist_freq,list(range(30)),15)
  elif kr=="fixed":
   hy={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   eQ={x:5 for x in range(30)}
  else:
   hy={x:0 for x in range(286)};eQ={x:0 for x in range(30)}
  r5=[hy[x]for x in range(286)]
  m0=[eQ[x]for x in range(30)]
  if kr in("dynamic","static"):
   rle=mw(r5+m0);ry=Counter(sym for sym,_t,_e in rle)
   g4=bF(ry,list(range(19)),7)
   table=sum(g4[sym]+extra for sym,_t,extra in rle);block_header=74
  elif kr=="fixed":
   rle=[];g4={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];g4={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   pM=tuple(r5);k2=tuple(m0)
   pL=tuple(g4[x]for x in range(19));ni=list(rle)
  mc=0;lO=0;hC=0
  if kr=="stored":
   mc=m*wlit;kK+=mc
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,mc,
    kK))
   element_bases.append(mc)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=hy[sym_of[arg]];lO+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=cO(ell);dsym,_db,dextra=b8(arg)
     charge=(hy[lsym]+lextra+eQ[dsym]+dextra);hC+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     ha=chunk[start:start+ell]
     for x in set(ha):
      covering_counts[x]+=1
     for x in ha:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    mc+=charge;kK+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     kK))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  pJ=(0 if kr=="stored"else hy[256])
  if kr!="stored":
   kK+=pJ
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,pJ,
    kK))
   element_bases.append(pJ);counts["eob"]+=1
  if kr=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+mc+pJ))%8
  gzip_header=80+cx;trailer=64;f8=table
  if container_mode=="no_container":
   gzip_header=0;trailer=0
  elif container_mode=="no_header":
   gzip_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   f8=0
  hD=(gzip_header+block_header+f8+mc+
   pJ+padding+trailer)
  split["gzip_header"]+=gzip_header;split["block_header"]+=block_header
  split["table"]+=f8;split["tokens"]+=mc;split["eob"]+=pJ
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,lO+hC,lO,hC
   ,gzip_header,block_header,f8,mc,pJ,padding,
   trailer,hD))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":pM
  ,"dist_lengths":k2,"cl_lengths":pL,"rle":ni,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def oJ(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,jO=False,kr="dynamic",container_mode="primary",
 jp=None,cx=0,cinfo=7,flevel=2,fdict=False):
 seq=list(seq);n=len(seq);distinct=gC(set(seq));v=len(distinct)
 wlit=max(1,mN(v))if v else 0
 if jp:
  chunks=[seq[i:i+jp]for i in range(0,n,jp)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"zlib_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 kK=0;decoded=[];ok=True;pM=tuple(0 for _ in range(286))
 k2=tuple(0 for _ in range(30));pL=tuple(0 for _ in range(19))
 ni=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*jp if jp else 0);m=len(chunk)
  eO=gC(set(chunk))
  sym_of={x:i for i,x in enumerate(eO)};raw=[]
  if kr=="stored":
   raw=[]
  elif kr=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=ke(chunk,i,window,max_len,overlap,jO);emit=ell<min_match
    if lazy and not emit and i+1<m:
     pH,_dn=ke(chunk,i+1,window,max_len,overlap,jO
      )
     if pH>=ell+1:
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
    ll_freq[cO(ell)[0]]+=1;dist_freq[b8(arg)[0]]+=1
  if kr!="stored":
   ll_freq[256]+=1
  if kr in("dynamic","static"):
   hy=bF(ll_freq,list(range(286)),15)
   eQ=bF(dist_freq,list(range(30)),15)
  elif kr=="fixed":
   hy={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   eQ={x:5 for x in range(30)}
  else:
   hy={x:0 for x in range(286)};eQ={x:0 for x in range(30)}
  r5=[hy[x]for x in range(286)]
  m0=[eQ[x]for x in range(30)]
  if kr in("dynamic","static"):
   rle=mw(r5+m0);ry=Counter(sym for sym,_t,_e in rle)
   g4=bF(ry,list(range(19)),7)
   table=sum(g4[sym]+extra for sym,_t,extra in rle);block_header=74
  elif kr=="fixed":
   rle=[];g4={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];g4={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   pM=tuple(r5);k2=tuple(m0)
   pL=tuple(g4[x]for x in range(19));ni=list(rle)
  mc=0;lO=0;hC=0
  if kr=="stored":
   mc=m*wlit;kK+=mc
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,mc,
    kK))
   element_bases.append(mc)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=hy[sym_of[arg]];lO+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=cO(ell);dsym,_db,dextra=b8(arg)
     charge=(hy[lsym]+lextra+eQ[dsym]+dextra);hC+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     ha=chunk[start:start+ell]
     for x in set(ha):
      covering_counts[x]+=1
     for x in ha:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    mc+=charge;kK+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     kK))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  pJ=(0 if kr=="stored"else hy[256])
  if kr!="stored":
   kK+=pJ
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,pJ,
    kK))
   element_bases.append(pJ);counts["eob"]+=1
  if kr=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+mc+pJ))%8
  zlib_header=16+cx;trailer=32;f8=table
  if container_mode=="no_container":
   zlib_header=0;trailer=0
  elif container_mode=="no_header":
   zlib_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   f8=0
  hD=(zlib_header+block_header+f8+mc+
   pJ+padding+trailer)
  split["zlib_header"]+=zlib_header;split["block_header"]+=block_header
  split["table"]+=f8;split["tokens"]+=mc;split["eob"]+=pJ
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,lO+hC,lO,hC
   ,zlib_header,block_header,f8,mc,pJ,padding,
   trailer,hD))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":pM
  ,"dist_lengths":k2,"cl_lengths":pL,"rle":ni,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,"cmf"
  :(cinfo<<4)|8,"flg":((flevel<<6)|(32 if fdict else 0)|((-(((cinfo<<4)|8
  )*256+(flevel<<6)+(32 if fdict else 0)))%31))}
def ri(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,jO=False,kr="dynamic",container_mode="primary",
 jp=None,cx=0):
 seq=list(seq);n=len(seq);distinct=gC(set(seq));v=len(distinct)
 wlit=max(1,mN(v))if v else 0
 if jp:
  chunks=[seq[i:i+jp]for i in range(0,n,jp)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"local_header":0,"central_directory":0,"eocd":0,"extra":0,
  "block_header":0,"table":0,"tokens":0,"eob":0,"padding":0}
 kK=0;decoded=[];ok=True;pM=tuple(0 for _ in range(286))
 k2=tuple(0 for _ in range(30));pL=tuple(0 for _ in range(19))
 ni=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*jp if jp else 0);m=len(chunk)
  eO=gC(set(chunk))
  sym_of={x:i for i,x in enumerate(eO)};raw=[]
  if kr=="stored":
   raw=[]
  elif kr=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=ke(chunk,i,window,max_len,overlap,jO);emit=ell<min_match
    if lazy and not emit and i+1<m:
     pH,_dn=ke(chunk,i+1,window,max_len,overlap,jO
      )
     if pH>=ell+1:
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
    ll_freq[cO(ell)[0]]+=1;dist_freq[b8(arg)[0]]+=1
  if kr!="stored":
   ll_freq[256]+=1
  if kr in("dynamic","static"):
   hy=bF(ll_freq,list(range(286)),15)
   eQ=bF(dist_freq,list(range(30)),15)
  elif kr=="fixed":
   hy={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   eQ={x:5 for x in range(30)}
  else:
   hy={x:0 for x in range(286)};eQ={x:0 for x in range(30)}
  r5=[hy[x]for x in range(286)]
  m0=[eQ[x]for x in range(30)]
  if kr in("dynamic","static"):
   rle=mw(r5+m0);ry=Counter(sym for sym,_t,_e in rle)
   g4=bF(ry,list(range(19)),7)
   table=sum(g4[sym]+extra for sym,_t,extra in rle);block_header=74
  elif kr=="fixed":
   rle=[];g4={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];g4={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   pM=tuple(r5);k2=tuple(m0)
   pL=tuple(g4[x]for x in range(19));ni=list(rle)
  mc=0;lO=0;hC=0
  if kr=="stored":
   mc=m*wlit;kK+=mc
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,mc,
    kK))
   element_bases.append(mc)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=hy[sym_of[arg]];lO+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=cO(ell);dsym,_db,dextra=b8(arg)
     charge=(hy[lsym]+lextra+eQ[dsym]+dextra);hC+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     ha=chunk[start:start+ell]
     for x in set(ha):
      covering_counts[x]+=1
     for x in ha:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    mc+=charge;kK+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     kK))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  pJ=(0 if kr=="stored"else hy[256])
  if kr!="stored":
   kK+=pJ
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,pJ,
    kK))
   element_bases.append(pJ);counts["eob"]+=1
  if kr=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+mc+pJ))%8
  local_header=328;central_directory=456;eocd=176 if mi==0 else 0
  extra=cx if mi==0 else 0;f8=table
  if container_mode=="no_container":
   local_header=0;central_directory=0;eocd=0;extra=0
  elif container_mode=="no_local":
   local_header=0
  elif container_mode=="no_cd":
   central_directory=0
  elif container_mode=="no_eocd":
   eocd=0
  elif container_mode=="no_table":
   f8=0
  hD=(local_header+central_directory+eocd+extra+block_header+
   f8+mc+pJ+padding)
  split["local_header"]+=local_header;split["central_directory"]+=central_directory
  split["eocd"]+=eocd;split["extra"]+=extra;split["block_header"]+=block_header
  split["table"]+=f8;split["tokens"]+=mc;split["eob"]+=pJ
  split["padding"]+=padding;counts["member"]+=1;counts["rle"]+=len(rle)
  per_member.append((mi,m,lO+hC,lO,hC
   ,local_header,block_header,f8,mc,pJ,padding,
   central_directory,eocd,extra,hD))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":pM
  ,"dist_lengths":k2,"cl_lengths":pL,"rle":ni,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "container":(split["local_header"]+split["central_directory"]+split[
  "eocd"]+split["extra"]),"filename_len":11,"entries":len(chunks),
  "method":(0 if kr=="stored"else 8)}
ib=(("name",100),("mode",8),("uid",8),("gid",8),("size",12),(
 "mtime",12),("chksum",8),("typeflag",1),("linkname",100),("magic",6),(
 "version",2),("uname",32),("gname",32),("devmajor",8),("devminor",8),(
 "prefix",155),("padding",12))
def iq(name,size,fmt="ustar",typeflag=b"0",prefix=b""):
 magic=b"ustar "if fmt=="gnu"else b"ustar\x00"
 version=b" \x00"if fmt=="gnu"else b"00"
 parts=[name,b"0000644\x00",b"0000000\x00",b"0000000\x00",("%011o\x00"%
  size).encode(),b"00000000000\x00",b"        ",typeflag,b"",magic,
  version,b"",b"",b"0000000\x00",b"0000000\x00",prefix,b""]
 out=b""
 for(_label,width),val in zip(ib,parts):
  out+=val[:width].ljust(width,b"\x00")
 assert len(out)==512
 return out
def fv(header):
 return sum(header)
def q4(seq,blocking=20,end_blocks=2,record_padding=True,fmt="ustar"
 ,container_mode="primary",data_mode="wlit",kT=None):
 seq=list(seq);n=len(seq);distinct=gC(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mN(v))if v else 0
 if kT:
  chunks=[seq[i:i+kT]for i in range(0,n,kT)]or[[]]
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
 fH=0;i0=0
 if fmt in("pax","longname"):
  fH=1;i0=1024
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();n2=[]
 dP=0;fA=0;eN=0;je=0;dQ=0
 kK=0;decoded=[];ok=True;hl=None;k3=0;qD=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m
  elif data_mode=="utf8":
   data_bytes=sum(len(str(x).encode())+1 for x in chunk);data_bits=8*data_bytes
  elif data_mode=="dictionary":
   q1=m*wlit;data_bytes=dict_bytes+(q1+7)//8;data_bits=q1
  else:
   data_bits=m*wlit;data_bytes=(data_bits+7)//8
  byte_pad=data_bytes*8-data_bits if data_mode in("wlit","dictionary")else 0
  if data_mode=="dictionary":
   byte_pad=(data_bytes-dict_bytes)*8-data_bits
  g1=((data_bytes+511)//512)*512 if data_bytes else 0
  mL=g1-data_bytes
  hdr=iq(name if fmt!="longname"else b"identifiers",data_bytes,
   fmt="gnu"if fmt=="gnu"else"ustar",prefix=prefix)
  if ei==0:
   hl=hdr;k3=data_bytes
  je+=4096;dQ+=8*g1;dP+=data_bits
  fA+=byte_pad;eN+=mL;counts["entry"]+=1
  counts["literal"]+=m;counts["data_block"]+=g1//512
  n2.append((ei,m,fmt,data_mode,m,4096,8*g1,8*mL+
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   kK+=wlit if data_mode in("wlit","dictionary")else 8
   charge=wlit if data_mode in("wlit","dictionary")else 8
   elements.append((len(elements)+1,ei,"literal",qD+t+1,1,(x,index[
    x]),charge,kK))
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
  qD+=m
 pI=8*512*end_blocks
 subtotal_bytes=512*fH+(512 if fH else 0)+sum(512+(
  (r[8]+511)//512)*512 if r[8]else 512 for r in n2)+512*end_blocks
 if record_padding and blocking:
  record_bytes=(-subtotal_bytes)%(512*blocking)
 else:
  record_bytes=0
 jw=8*record_bytes;kW=8*i0;ne=len(chunks)
 split={"header_name":800*ne,"header_rest":3296*ne,
  "extra_entry":kW,"data_bits":dP,"dictionary":8*
  dict_bytes*ne if data_mode=="dictionary"else 0,"byte_padding":
  fA,"block_padding":8*(sum((((r[8]+511)//512)*512-r[8])if r[8
  ]else 0 for r in n2)),"end_blocks":pI,"record_padding":
  jw}
 if data_mode in("byte8","utf8"):
  pass
 total=sum(split.values());payload=dP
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
 checksum=fv(hl)if hl else 0;total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":ne,
  "chunk_size":kT or 0,"window":blocking,"per_chunk":tuple(
  n2),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":dQ,"packed_bytes":
  dQ//8,"metadata":{"bytes":total_bytes,"pack":ne,
  "unpack":end_blocks,"files":ne+fH,"name_bytes":len(
  name)},"lit_bits":dP,"rep_bits":fA,"exp_bits":
  split["block_padding"],"uncomp_bits":jw,"files":ne+
  fH,"fixed":fixed,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"checksum":checksum
  ,"checksum_octal":"%06o"%checksum,"data_bytes":k3,
  "data_blocks_bytes":((k3+511)//512)*512 if k3 else 0,
  "total_bytes":total_bytes,"blocking":blocking,"end_blocks":end_blocks,
  "record_bytes":record_bytes,"subtotal_bytes":subtotal_bytes,
  "dict_bytes":dict_bytes,"decode_ok":ok,"covered":len(decoded),
  "consumed":total if ok else 0,"trailing":0}
gj=(("magic",6),("ino",8),("mode",8),("uid",8),("gid",8),(
 "nlink",8),("mtime",8),("filesize",8),("devMajor",8),("devMinor",8),(
 "rdevMajor",8),("rdevMinor",8),("namesize",8),("check",8))
def gn(name,size,fmt="newc",ino=1,mode=0o100644,nlink=1,check=0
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
def mt(fmt,le,qn):
 total=le+qn+1
 if fmt in("newc","newc_crc"):
  return(-total)%4
 if fmt=="binary":
  return total%2
 return 0
def ey(fmt,data_bytes):
 if fmt in("newc","newc_crc"):
  return(-data_bytes)%4
 if fmt=="binary":
  return data_bytes%2
 return 0
def mW(seq,fmt="newc",trailer=True,archive_block=512,nV=
 "primary",extra_entry=None,container_mode="primary",data_mode="wlit",
 kT=None):
 seq=list(seq);n=len(seq);distinct=gC(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mN(v))if v else 0
 if kT:
  chunks=[seq[i:i+kT]for i in range(0,n,kT)]or[[]]
 else:
  chunks=[seq]
 if nV=="short":
  name=b"x"
 elif nV=="long":
  name=b"a"*101
 else:
  name=b"identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();n2=[]
 dP=0;fA=0;kK=0;decoded=[];ok=True;qD=0
 split={"header_magic":0,"header_fields":0,"name":0,"name_padding":0,
  "extra_entry":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0,"trailer_header":0,"trailer_name":0,"trailer_padding":
  0,"archive_padding":0}
 k4=();k3=0;i4=0;eS=0;subtotal_bytes=0
 def i0(kind):
  if kind=="directory":
   return(b"d",0o040755,b"",2)
  if kind=="symlink":
   return(b"link",0o120777,b"identifiers",2)
  return(name,0o100644,b"",1)
 def mD(kind):
  nonlocal subtotal_bytes;ename,emode,edata,eino=i0(kind)
  hdr,_vals=gn(ename,len(edata),fmt=fmt,ino=eino,mode=emode)
  npad=mt(fmt,len(hdr),len(ename));dpad=ey(fmt,len(edata))
  sR=len(hdr)+len(ename)+1+npad+len(edata)+dpad;split["extra_entry"]+=8*sR
  subtotal_bytes+=sR;counts["extra_entry"]+=1
 if extra_entry in("directory","symlink"):
  mD(extra_entry)
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;op=(data_bits+7)//8;data_bytes=dict_bytes+op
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
  hdr,vals=gn(name,data_bytes,fmt=fmt,check=check)
  npad=mt(fmt,len(hdr),len(name));dpad=ey(fmt,data_bytes)
  if ei==0:
   k4=vals;k3=data_bytes;i4=check;eS=dpad
  r9=6 if fmt!="binary"else 2;split["header_magic"]+=8*r9
  split["header_fields"]+=8*(len(hdr)-r9);split["name"]+=8*(len(name)+1)
  split["name_padding"]+=8*npad;split["data_bits"]+=data_bits
  split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
  split["byte_padding"]+=byte_pad;split["data_padding"]+=8*dpad
  iW=len(hdr)+len(name)+1+npad+data_bytes+dpad;subtotal_bytes+=iW
  dP+=data_bits;fA+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  n2.append((ei,m,fmt,data_mode,m,8*(len(hdr)+len(name)+1+npad),8*
   (data_bytes+dpad),byte_pad+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kK+=charge
   elements.append((len(elements)+1,ei,"literal",qD+t+1,1,(x,index[
    x]),charge,kK))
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
  qD+=m
 if extra_entry=="hardlink":
  mD("hardlink")
 trailer_vals=()
 if trailer:
  thdr,trailer_vals=gn(b"TRAILER!!!",0,fmt=fmt,ino=0,mode=0)
  tpad=mt(fmt,len(thdr),10);split["trailer_header"]=8*len(thdr)
  split["trailer_name"]=8*11;split["trailer_padding"]=8*tpad
  subtotal_bytes+=len(thdr)+11+tpad
 if archive_block:
  iu=(-subtotal_bytes)%archive_block
 else:
  iu=0
 split["archive_padding"]=8*iu;total=sum(split.values())
 hL=dP
 if container_mode=="data_only":
  total=hL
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
 header=total-hL
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);ne=len(chunks)
 extra_n=counts.get("extra_entry",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  hL,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  ne,"chunk_size":kT or 0,"window":archive_block,
  "per_chunk":tuple(n2),"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*(k3+eS),
  "packed_bytes":k3+eS,"metadata":{"bytes":
  total_bytes,"pack":ne,"unpack":1 if trailer else 0,"files":
  ne+extra_n+(1 if trailer else 0),"name_bytes":len(name)},
  "lit_bits":dP,"rep_bits":fA,"exp_bits":split[
  "data_padding"],"uncomp_bits":split["archive_padding"],"files":
  ne+extra_n,"extra_n":extra_n,"archive_blocks":total_bytes//512
  if archive_block==512 else(total_bytes+511)//512,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":i4,"check_hex":"%08x"%i4,
  "data_bytes":k3,"data_padded_bytes":k3+eS,
  "total_bytes":total_bytes,"archive_block":archive_block,"trailer":1 if
  trailer else 0,"archive_pad_bytes":iu,"subtotal_bytes":
  subtotal_bytes,"dict_bytes":dict_bytes,"header_vals":k4,
  "header_hex":tuple("%08x"%x for x in k4),"trailer_vals":
  trailer_vals,"trailer_hex":tuple("%08x"%x for x in trailer_vals),
  "magic":"070702"if fmt=="newc_crc"else"070707"if fmt in("odc","binary")
  else"070701","namesize":len(name)+1,"mode":0o100644,
  "header_name_padded":n2[0][5]//8 if n2 else 0,
  "trailer_padded":(split["trailer_header"]+split["trailer_name"]+split[
  "trailer_padding"])//8,"decode_ok":ok,"covered":len(decoded),"consumed"
  :total if ok else 0,"trailing":0}
jT=(("name",16),("mtime",12),("uid",6),("gid",6),("mode",8),(
 "size",10),("end_magic",2))
mr=b"!<arch>\n";eb=b"!<thin>\n"
def j3(name_field,size,mtime=0,uid=0,gid=0,mode="100644"):
 vals=(name_field,mtime,uid,gid,mode,size,"`\n")
 renders=(name_field.ljust(16),str(mtime).ljust(12),str(uid).ljust(6),str
  (gid).ljust(6),mode.ljust(8),str(size).ljust(10),"`\n")
 hdr="".join(renders).encode();assert len(hdr)==60,renders
 return hdr,vals,renders
def gl(data_bytes):
 return data_bytes%2
def rr(seq,fmt="primary",nV="primary",extra_member=None,
 container_mode="primary",data_mode="wlit",kT=None,nonzero=False):
 seq=list(seq);n=len(seq);distinct=gC(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mN(v))if v else 0
 if kT:
  chunks=[seq[i:i+kT]for i in range(0,n,kT)]or[[]]
 else:
  chunks=[seq]
 if nV=="short":
  member_name="x/"
 elif nV=="no_slash":
  member_name="identifiers"
 elif nV=="long":
  member_name="a"*101
 else:
  member_name="identifiers/"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();n2=[]
 dP=0;fA=0;kK=0;decoded=[];ok=True;qD=0
 split={"global_magic":64,"header_name":0,"header_mtime":0,"header_uid":0
  ,"header_gid":0,"header_mode":0,"header_size":0,"header_end_magic":0,
  "extra_member":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0}
 k4=();fL=();k3=0;eS=0;kY=()
 fI=();mtime,uid,gid=(1,1000,1000)if nonzero else(0,0,0)
 def mE(jN):
  nonlocal kY,fI
  hdr,vals,renders=j3("//",len(jN),mtime=mtime,uid=uid,
   gid=gid)
  dpad=gl(len(jN));sR=60+len(jN)+dpad
  split["extra_member"]+=8*sR;counts["extra_member"]+=1;kY=vals
  fI=renders
 if fmt=="gnu"or nV=="long":
  mE((member_name+"\n").encode())
 if extra_member=="symbol_table":
  hdr,vals,renders=j3("/",4,mtime=mtime,uid=uid,gid=gid)
  split["extra_member"]+=8*(60+4);counts["extra_member"]+=1;kY=vals
  fI=renders
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;op=(data_bits+7)//8;data_bytes=dict_bytes+op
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
   name_field="#1/11";l7=data_bytes+11;split["extra_member"]+=88
   dpad=gl(l7)
  elif fmt=="gnu"or nV=="long":
   name_field="/0";l7=data_bytes;dpad=gl(data_bytes)
  else:
   name_field=member_name;l7=data_bytes;dpad=gl(data_bytes)
  if fmt=="thin":
   dpad=0
  hdr,vals,renders=j3(name_field,l7,mtime=mtime,uid=uid,
   gid=gid)
  if ei==0:
   k4=vals;fL=renders;k3=data_bytes;eS=dpad
  split["header_name"]+=128;split["header_mtime"]+=96;split["header_uid"]+=48
  split["header_gid"]+=48;split["header_mode"]+=64;split["header_size"]+=80
  split["header_end_magic"]+=16
  if fmt=="thin":
   split["data_bits"]+=0;split["byte_padding"]+=0
  else:
   split["data_bits"]+=data_bits
   split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
   split["byte_padding"]+=byte_pad
  split["data_padding"]+=8*dpad;dP+=data_bits
  fA+=byte_pad if fmt!="thin"else 0;counts["entry"]+=1
  counts["literal"]+=m;stored=0 if fmt=="thin"else data_bytes
  n2.append((ei,m,fmt,data_mode,m,480,8*(stored+dpad),(byte_pad if
   fmt!="thin"else 0)+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kK+=charge
   elements.append((len(elements)+1,ei,"literal",qD+t+1,1,(x,index[
    x]),charge,kK))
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
  qD+=m
 total=sum(split.values());hL=0 if fmt=="thin"else dP
 if container_mode=="data_only":
  total=hL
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
 header=total-hL
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);ne=len(chunks)
 extra_n=counts.get("extra_member",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  hL,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  ne,"chunk_size":kT or 0,"window":68,"per_chunk":tuple(
  n2),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*((0 if fmt=="thin"else k3)+
  eS),"packed_bytes":(0 if fmt=="thin"else k3)+
  eS,"metadata":{"bytes":total_bytes,"pack":ne,
  "unpack":extra_n,"files":ne+extra_n,"name_bytes":len(member_name
  )},"lit_bits":dP,"rep_bits":fA,"exp_bits":split
  ["data_padding"],"uncomp_bits":split["extra_member"],"files":ne+
  extra_n,"extra_n":extra_n,"archive_blocks":ne+extra_n,"fixed":
  header,"covering_counts":covering_counts,"covered_counts":
  covered_counts,"distinct":distinct,"check":k3,"check_hex":str(
  k3).ljust(10),"data_bytes":k3,"data_padded_bytes":
  k3+eS,"total_bytes":total_bytes,"archive_block":2,
  "trailer":0,"archive_pad_bytes":eS,"subtotal_bytes":
  total_bytes,"dict_bytes":dict_bytes,"header_vals":k4,
  "header_hex":fL,"trailer_vals":kY,"trailer_hex":
  fI,"magic":"!<thin>"if fmt=="thin"else"!<arch>","namesize":
  len(member_name),"mode":"100644","header_name_padded":60,
  "trailer_padded":8,"member_name":member_name,"end_magic":(0x60,0x0A),
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
ek=(0x52,0x61,0x72,0x21,0x1A,0x07,0x01,0x00)
dm=(0x52,0x61,0x72,0x21,0x1A,0x07,0x00)
def mC(value):
 out=[];value=int(value)
 while True:
  byte=value&0x7F;value>>=7
  if value:
   out.append(byte|0x80)
  else:
   out.append(byte)
   return bytes(out)
def gB(value):
 return len(mC(value))
def ki(data):
 crc=0xFFFFFFFF
 for byte in data:
  crc^=byte
  for _ in range(8):
   crc=(crc>>1)^(0xEDB88320 if crc&1 else 0)
 return crc^0xFFFFFFFF
def kh(fields):
 size=len(fields);body=mC(size)+fields;crc=ki(body)
 return crc.to_bytes(4,"little")+body,crc,size
def dE(solid=False):
 fields=(mC(1)+mC(0)+mC(1 if solid else 0))
 return kh(fields)
def eE():
 fields=(mC(5)+mC(0)+mC(0))
 return kh(fields)
def dD(name,data_bytes,q9=None):
 if q9 is None:
  q9=data_bytes
 name_b=name.encode();vals=(2,2,data_bytes,0,q9,32,0,2,len(name_b))
 fields=b"".join(mC(x)for x in vals)+name_b;block,crc,size=kh(fields)
 renders=tuple(tuple(mC(x))for x in vals)+(tuple(name_b),)
 widths=(("crc32",4),("header_size",gB(size)),("type",1),(
  "header_flags",1),("data_size",gB(data_bytes)),("file_flags",
  1),("unpacked_size",gB(q9)),("attributes",1),(
  "compression_info",1),("host_os",1),("name_length",gB(len(
  name_b))),("name",len(name_b)))
 return block,crc,size,vals,renders,widths
def qH(seq,rar4=False,solid=False,extra_block=None,nV=
 "primary",container_mode="primary",data_mode="wlit",kT=None,
 f7=False):
 seq=list(seq);n=len(seq);distinct=gC(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mN(v))if v else 0
 if kT or f7:
  size=kT or 4096;chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nV=="short":
  member_name="x"
 elif nV=="long":
  member_name="a"*101
 elif nV=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();n2=[]
 dP=0;fA=0;kK=0;decoded=[];ok=True;qD=0
 split={"signature":0,"main_header":0,"file_crc":0,"file_header_size":0,
  "file_type":0,"file_header_flags":0,"file_data_size":0,"file_flags":0,
  "file_unpacked":0,"file_attributes":0,"file_compression":0,"file_host":
  0,"file_name_length":0,"file_name":0,"extra_block":0,"data_bits":0,
  "dictionary":0,"byte_padding":0,"end_header":0}
 i2={"recovery":24,"encryption":32,"comment":16}
 extra_n=1 if extra_block else 0
 if extra_block:
  split["extra_block"]+=8*i2[extra_block];counts["extra_member"]+=1
 first={};s0=len(chunks)if f7 else 1;oj=7 if rar4 else 8
 lI=13 if rar4 else 8;split["signature"]+=8*oj*s0
 split["main_header"]+=8*lI*s0;split["end_header"]+=64*s0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;op=(data_bits+7)//8;data_bytes=dict_bytes+op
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
  directory=nV=="directory";stored=0 if directory else data_bytes
  q9=0 if directory else data_bytes
  block,crc,hsize,vals,renders,widths=dD(member_name,stored,
   q9)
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
  dP+=data_bits;fA+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  n2.append((ei,m,"rar4"if rar4 else"rar5",data_mode,m,8*len(block
   ),8*stored,byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kK+=charge
   elements.append((len(elements)+1,ei,"literal",qD+t+1,1,(x,index[
    x]),charge,kK))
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
  qD+=m
 total=sum(split.values())
 hL=0 if nV=="directory"else dP
 if container_mode=="data_only":
  total=hL
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_signature":
  total-=split["signature"];split["signature"]=0
 elif container_mode=="no_headers":
  m5=("main_header","file_crc","file_header_size","file_type",
   "file_header_flags","file_data_size","file_flags","file_unpacked",
   "file_attributes","file_compression","file_host","file_name_length",
   "file_name","extra_block","end_header")
  total-=sum(split[k]for k in m5)
  for k in m5:
   split[k]=0
 elif container_mode=="no_end":
  total-=split["end_header"];split["end_header"]=0
 header=total-hL
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);ne=len(chunks);total_bytes=total//8
 main_block,main_crc,lK=dE(solid)
 nc,rN,nd=eE()
 return{"total":total,"header":header,"preamble":header,"payload":
  hL,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  ne,"chunk_size":(kT or 4096)if(kT or
  f7)else 0,"window":51,"per_chunk":tuple(n2),"counts":
  counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*first["stored"],"packed_bytes":first["stored"],
  "metadata":{"bytes":total_bytes,"pack":ne,"unpack":extra_n,
  "files":ne+extra_n,"name_bytes":len(member_name)},"lit_bits":
  dP,"rep_bits":fA,"exp_bits":split["extra_block"
  ],"uncomp_bits":split["dictionary"],"files":ne+extra_n,"extra_n"
  :extra_n,"archive_blocks":ne+extra_n,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":first["data_bytes"],"check_hex":tuple(
  mC(first["data_bytes"])),"data_bytes":first["data_bytes"],
  "data_padded_bytes":first["stored"],"total_bytes":total_bytes,
  "archive_block":2+ne+extra_n+(2*(s0-1)if f7 else
  0),"trailer":8,"archive_pad_bytes":0,"subtotal_bytes":total_bytes,
  "dict_bytes":dict_bytes,"header_vals":first["vals"]+(first["hsize"],
  first["crc"],1 if solid else 0,main_crc,lK,rN,nd),
  "header_hex":first["renders"],"trailer_vals":(5,0,0,nd,rN),
  "trailer_hex":tuple(tuple(mC(x))for x in(5,0,0)),"magic":
  dm if rar4 else ek,"namesize":len(member_name)
  ,"mode":32,"header_name_padded":first["block_bytes"],"trailer_padded":8
  ,"member_name":member_name,"end_magic":(5,0,0),"fields":first["widths"]
  ,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
ec=tuple(b"MSCF")
def o2(value):
 return int(value).to_bytes(2,"little")
def o3(value):
 return int(value).to_bytes(4,"little")
def po(seq,gb=0,reserved_area=False,n4=False,
 set_id=0,nt=0,nV="primary",container_mode="primary",
 data_mode="wlit",kT=None,i7=None,block_size=32768):
 seq=list(seq);n=len(seq);distinct=gC(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mN(v))if v else 0
 size=kT or i7
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nV=="short":
  member_name="x"
 elif nV=="long":
  member_name="a"*101
 elif nV=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 directory=nV=="directory";files=len(chunks)
 folders=files if i7 else 1
 i0=12 if reserved_area else 24 if n4 else 0
 extra_n=1 if reserved_area else 2 if n4 else 0
 flags=0x0004 if reserved_area else 0x0003 if n4 else 0
 coff_files=36+i0+8*folders;g3=16+len(member_name)+1
 data_start=coff_files+g3*files;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();n2=[];kC=[];dP=0
 fA=0;kK=0;decoded=[];ok=True;qD=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;op=(data_bits+7)//8;data_bytes=dict_bytes+op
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
  kC.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"blocks":blocks,"byte_pad":byte_pad,"payload":payload}
   )
  dP+=data_bits;fA+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  n2.append((ei,m,"cab",data_mode,m,8*g3,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kK+=charge
   elements.append((len(elements)+1,ei,"literal",qD+t+1,1,(x,index[
    x]),charge,kK))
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
  qD+=m
 total_blocks=sum(r["blocks"]for r in kC)
 hW=sum(r["stored"]for r in kC)
 total_bytes=data_start+hW+8*total_blocks;folder_starts=[]
 cursor=data_start
 if i7:
  for row in kC:
   folder_starts.append(cursor);cursor+=8*row["blocks"]+row["stored"]
 else:
  folder_starts=[data_start]
 bO=[r["blocks"]for r in kC]if i7 else[
  total_blocks]
 split={"cfheader_signature":32,"cfheader_reserved1":32,
  "cfheader_cb_cabinet":32,"cfheader_reserved2":32,"cfheader_coff_files":
  32,"cfheader_reserved3":32,"cfheader_version_minor":8,
  "cfheader_version_major":8,"cfheader_c_folders":16,"cfheader_c_files":
  16,"cfheader_flags":16,"cfheader_set_id":16,"cfheader_i_cabinet":16,
  "reserved_area":8*12 if reserved_area else 0,"prev_next_strings":8*24
  if n4 else 0,"cffolder_coff_cab_start":32*folders,
  "cffolder_c_cf_data":16*folders,"cffolder_type_compress":16*folders,
  "cffile_cb_file":32*files,"cffile_uoff_folder_start":32*files,
  "cffile_i_folder":16*files,"cffile_date":16*files,"cffile_time":16*
  files,"cffile_attribs":16*files,"cffile_name":8*len(member_name)*files,
  "cffile_nul":8*files,"extra_entry":0,"cfdata_headers":64*total_blocks,
  "data_bits":0 if directory else dP,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":fA}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());hL=0 if directory else dP
 if container_mode=="data_only":
  total=hL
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
 header=total-hL
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kC[0]
 i5=min(block_size,first["stored"])
 archive_blocks=1+folders+files+total_blocks
 header_vals=(0,total_bytes,0,coff_files,0,3,1,folders,files,flags,set_id
  ,nt,folder_starts[0],total_blocks,gb,first["stored"],
  0,0,0x0021,0,0x20)
 header_hex=(tuple(b"MSCF"),tuple(o3(total_bytes)),tuple(o3(
  coff_files)),tuple(o3(folder_starts[0])),tuple(o2(
  total_blocks)),tuple(o2(gb)),tuple(o3(first[
  "stored"])),tuple(member_name.encode()),(0,))
 fields=(("cfheader",36),("cffolder",8),("cffile_fixed",16),("name",len(
  member_name)),("nul",1),("cfdata_header",8))
 return{"total":total,"header":header,"preamble":header,"payload":
  hL,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":block_size,"per_chunk":tuple(n2)
  ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hW,"packed_bytes":hW,"metadata":{
  "bytes":total_bytes,"pack":folders,"unpack":total_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dP,"rep_bits":
  fA,"exp_bits":split["reserved_area"]+split[
  "prev_next_strings"],"uncomp_bits":split["dictionary"],"files":files,
  "extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(o3(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  hW,"total_bytes":total//8,"trailer":8,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0,i5,i5,first["blocks"]),
  "trailer_hex":(tuple(o3(0)),tuple(o2(i5)),tuple(
  o2(i5))),"magic":ec,"namesize":len(
  member_name),"mode":0x20,"header_name_padded":g3,
  "trailer_padded":8,"member_name":member_name,"end_magic":(gb
  ,flags,coff_files),"fields":fields,"decode_ok":ok,"covered":len(decoded
  ),"consumed":total if ok else 0,"trailing":0,"folders":folders,
  "folder_starts":tuple(folder_starts),"folder_blocks":tuple(
  bO),"data_start":data_start,"coff_files":coff_files,
  "total_blocks":total_blocks}
rl=(0x60,0xEA)
def o0(value):
 return int(value).to_bytes(2,"little")
def o1(value):
 return int(value).to_bytes(4,"little")
def oZ(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def pg(seq,method=0,nj=None,extended=False,dL=0
 ,file_comment=0,nV="primary",container_mode="primary",data_mode=
 "wlit",kT=None):
 seq=list(seq);n=len(seq);distinct=gC(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mN(v))if v else 0
 size=kT
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nV=="short":
  member_name="x"
 elif nV=="long":
  member_name="a"*101
 elif nV=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 gO="identifiers.arj";directory=nV=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);lJ={"volume":0x04,"chapter":0x08}.get(nj,0)
 file_flags=0x01 if nj=="garble"else 0
 extra_n=((1 if extended else 0)+(1 if dL else 0)+(1 if
  file_comment else 0))
 main_block=(34+len(gO)+1+dL+1+4+2+(16 if extended
  else 0))
 file_block=(34+len(member_name)+1+file_comment+1+4+2);elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();n2=[];kC=[];dP=0
 fA=0;kK=0;decoded=[];ok=True;qD=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;op=(data_bits+7)//8;data_bytes=dict_bytes+op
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
  kC.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  dP+=data_bits;fA+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  n2.append((ei,m,"arj",data_mode,m,8*file_block,8*stored,byte_pad
   if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kK+=charge
   elements.append((len(elements)+1,ei,"literal",qD+t+1,1,(x,index[
    x]),charge,kK))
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
  qD+=m
 hW=sum(r["stored"]for r in kC)
 total_bytes=main_block+files*file_block+hW+4
 split={"main_header_id":16,"main_basic_size":16,"main_first_size":8,
  "main_archiver_version":8,"main_min_version":8,"main_host_os":8,
  "main_arj_flags":8,"main_security_version":8,"main_file_type":8,
  "main_reserved":8,"main_time_created":32,"main_time_modified":32,
  "main_archive_size":32,"main_security_offset":32,"main_filespec_pos":16
  ,"main_security_length":16,"main_encryption_version":8,
  "main_last_chapter":8,"main_name":8*len(gO),"main_name_nul":8
  ,"main_comment":8*dL,"main_comment_nul":8,"main_crc":32,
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
  directory else dP,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":fA,
  "end_marker_id":16,"end_marker_size":16}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());hL=0 if directory else dP
 if container_mode=="data_only":
  total=hL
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
 header=total-hL
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kC[0];archive_blocks=files+2
 lH=(o0(0xEA60)+o0(30)+bytes([30,11,1,2,lJ,0,
  2,0])+o1(0)+o1(0)+o1(total_bytes)+o1(0)+
  o0(0)+o0(0)+bytes([0,0]))
 assert len(lH)==34
 main_crc=oZ(lH+gO.encode()+b"\x00"+b"c"*
  dL+b"\x00")
 k0=(o0(0xEA60)+o0(30)+bytes([30,11,1,2,file_flags,
  method,1 if directory else 0,0])+o1(0)+o1(first["stored"])+
  o1(first["stored"])+o1(oZ(first["payload"]))+o0
  (0)+o0(0x20)+o0(0))
 assert len(k0)==34
 file_crc=oZ(k0+member_name.encode()+b"\x00"+b"c"*
  file_comment+b"\x00")
 header_vals=(0xEA60,30,30,11,1,2,lJ,0,2,0,0,0,total_bytes,0,0,0,
  0,0,main_crc,16 if extended else 0,0xEA60,30,30,11,1,2,file_flags,
  method,1 if directory else 0,0,0,first["stored"],first["stored"],
  oZ(first["payload"]),0,0x20,0,file_crc,0)
 header_hex=(tuple(lH),tuple(gO.encode()),(0,),tuple(
  o1(main_crc)),tuple(k0),tuple(member_name.encode()),(0,),
  tuple(o1(file_crc)),tuple(o0(0xEA60)+o0(0)))
 fields=(("main_header",main_block),("file_header",file_block),(
  "end_marker",4))
 return{"total":total,"header":header,"preamble":header,"payload":
  hL,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":114,"per_chunk":tuple(n2),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hW,"packed_bytes":hW,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dP,"rep_bits":
  fA,"exp_bits":split["main_comment"]+split["file_comment"]+
  split["main_extended_data"],"uncomp_bits":split["dictionary"],"files":
  files,"extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(o1(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  hW,"total_bytes":total//8,"trailer":4,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0xEA60,0,method,lJ,file_flags),"trailer_hex":(
  tuple(o0(0xEA60)),tuple(o0(0)),tuple(o1(main_crc))),
  "magic":rl,"namesize":len(member_name),"mode":0x20,
  "header_name_padded":file_block,"trailer_padded":4,"member_name":
  member_name,"end_magic":(method,lJ,file_flags),"fields":fields,
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0,"main_block":main_block,"file_block":file_block,"main_crc"
  :main_crc,"file_crc":file_crc}
ia="-lh0-"
def o7(value):
 return int(value).to_bytes(2,"little")
def o8(value):
 return int(value).to_bytes(4,"little")
def kd(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def fm(mode):
 if mode=="extended16":
  return bytes(16)
 if mode=="directory":
  return b"\x02identifiers/\x00"
 if mode=="comment16":
  return b"\x3f"+b"c"*16+b"\x00"
 return b""
def p4(seq,method="-lh0-",level=1,fG=None,nV=
 "primary",container_mode="primary",data_mode="wlit",kT=None):
 seq=list(seq);n=len(seq);distinct=gC(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mN(v))if v else 0
 size=kT
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nV=="short":
  member_name="x"
 elif nV=="long":
  member_name="a"*101
 elif nV=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 directory=nV=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extended_data=fm(fG)
 extra_n=1 if fG else 0
 if level==0:
  header_block=22+len(member_name)
 elif level==2:
  header_block=28+len(member_name)
 else:
  header_block=27+len(member_name)
 header_block+=len(extended_data)
 cz=(20+len(member_name)if level==0 else 25+len(
  member_name))
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();n2=[]
 kC=[];dP=0;fA=0;kK=0;decoded=[];ok=True
 qD=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;op=(data_bits+7)//8;data_bytes=dict_bytes+op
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
  kC.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  dP+=data_bits;fA+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  n2.append((ei,m,"lha",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kK+=charge
   elements.append((len(elements)+1,ei,"literal",qD+t+1,1,(x,index[
    x]),charge,kK))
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
  qD+=m
 hW=sum(r["stored"]for r in kC)
 total_bytes=files*header_block+hW+1;rV=0 if level==0 else 1
 split={"header_size":(16 if level==2 else 8)*files,"header_checksum":8*
  files,"method_id":40*files,"compressed_size":32*files,"original_size":
  32*files,"timestamp":32*files,"file_attribute":8*files,"level":8*files,
  "filename_length":8*files,"filename":8*len(member_name)*files,"crc16":
  16*rV*files,"os_id":8*rV*files,"extended_size":16*rV*
  files,"extended_data":8*len(extended_data)*files,"extra_entry":0,
  "data_bits":0 if directory else dP,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":fA,"end_marker":8}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());hL=0 if directory else dP
 if container_mode=="data_only":
  total=hL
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
 header=total-hL
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kC[0];archive_blocks=files+1
 crc16=kd(first["payload"])
 body=(method.encode()+o8(first["stored"])+o8(first["stored"]
  )+o8(0)+bytes([0x20,level,len(member_name)])+member_name.encode()
  )
 if level:
  body+=(o7(crc16)+b"U"+o7(len(extended_data)))
 assert len(body)==cz;checksum=sum(body)%256
 l7=(o7(cz)if level==2 else bytes([
  cz]))
 header_bytes=(l7+bytes([checksum])+body+extended_data)
 assert len(header_bytes)==header_block
 header_vals=(cz,checksum,method,first["stored"],first[
  "stored"],0,0x20,level,len(member_name),crc16 if level else 0,0x55 if
  level else 0,len(extended_data)if level else 0,total_bytes,files,
  header_block,1)
 header_hex=(tuple(l7),(checksum,),tuple(method.encode()),tuple(
  o8(first["stored"])),tuple(member_name.encode()),tuple(o7(
  crc16)),(0x55,)if level else(),tuple(o7(len(extended_data))),(0,)
  )
 fields=(("header",header_block),("end_marker",1))
 return{"total":total,"header":header,"preamble":header,"payload":
  hL,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":39,"per_chunk":tuple(n2),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hW,"packed_bytes":hW,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dP,"rep_bits":
  fA,"exp_bits":split["extended_data"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(method.encode()),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hW,"total_bytes":total//8,"trailer":1,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,level,len(
  extended_data),files),"trailer_hex":((0,),tuple(method.encode()),tuple(
  o7(crc16))),"magic":tuple(method.encode()),"namesize":len(
  member_name),"mode":0x20,"header_name_padded":header_block,
  "trailer_padded":1,"member_name":member_name,"end_magic":(method,level,
  len(extended_data)),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "header_checksum":checksum,"crc16":crc16,"header_bytes":header_bytes}
h6=2;h5=0x1A
def oX(value):
 return int(value).to_bytes(2,"little")
def oY(value):
 return int(value).to_bytes(4,"little")
def j4(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def pf(seq,method=2,nV="primary",container_mode="primary",
 data_mode="wlit",kT=None):
 seq=list(seq);n=len(seq);distinct=gC(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mN(v))if v else 0
 size=kT
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nV=="short":
  member_name="x"
 elif nV=="long13":
  member_name="a"*13
 elif nV=="truncated":
  member_name=("a"*101)[:13]
 elif nV=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 kZ=member_name[:13];sl=13-len(kZ)
 directory=nV=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=29;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();n2=[];kC=[];dP=0
 fA=0;kK=0;decoded=[];ok=True;qD=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;op=(data_bits+7)//8;data_bytes=dict_bytes+op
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
  kC.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  dP+=data_bits;fA+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  n2.append((ei,m,"arc",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kK+=charge
   elements.append((len(elements)+1,ei,"literal",qD+t+1,1,(x,index[
    x]),charge,kK))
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
  qD+=m
 hW=sum(r["stored"]for r in kC)
 total_bytes=files*header_block+hW+2
 split={"marker":8*files,"method":8*files,"filename":8*len(kZ)*
  files,"nul_padding":8*sl*files,"compressed_size":32*files,
  "dos_date":16*files,"dos_time":16*files,"crc16":16*files,
  "original_size":32*files,"extra_entry":0,"data_bits":0 if directory
  else dP,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":fA,
  "end_marker":16}
 total=sum(split.values());hL=0 if directory else dP
 if container_mode=="data_only":
  total=hL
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
 header=total-hL
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kC[0];archive_blocks=files+1
 crc16=j4(first["payload"]);field=kZ.encode()+bytes(sl)
 assert len(field)==13
 header_bytes=(bytes([0x1A,method])+field+oY(first["stored"])+
  oX(0x0021)+oX(0)+oX(crc16)+oY(first["stored"]))
 assert len(header_bytes)==header_block;checksum=crc16
 header_vals=(0x1A,method,kZ,first["stored"],0x0021,0,crc16,first
  ["stored"],total_bytes,files,header_block,2,len(kZ),sl,13,
  method)
 header_hex=((0x1A,),(method,),tuple(field),tuple(oY(first["stored"
  ])),tuple(oX(0x0021)),tuple(oX(crc16)),tuple(oY(first
  ["stored"])),(0x1A,0),(13,))
 fields=(("header",header_block),("end_marker",2))
 return{"total":total,"header":header,"preamble":header,"payload":
  hL,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":31,"per_chunk":tuple(n2),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hW,"packed_bytes":hW,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dP,"rep_bits":
  fA,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hW,"total_bytes":total//8,"trailer":2,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0x1A,0,method,sl,files),
  "trailer_hex":((0x1A,0),tuple(field),tuple(oX(crc16))),"magic":(
  0x1A,method),"namesize":len(kZ),"mode":method,
  "header_name_padded":header_block,"trailer_padded":2,"member_name":
  member_name,"end_magic":(method,len(kZ),sl),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc16":
  crc16,"header_bytes":header_bytes}
ic=0;oU=0xFDC4A7DC
def pb(value):
 return int(value).to_bytes(2,"little")
def pd(value):
 return int(value).to_bytes(4,"little")
def km(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def kn(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def rj(seq,method=0,nV="primary",container_mode="primary",
 data_mode="wlit",kT=None,dL=0,fE=0,
 sZ=0,deleted=0):
 seq=list(seq);n=len(seq);distinct=gC(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mN(v))if v else 0
 size=kT
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nV=="short":
  member_name="x"
 elif nV=="long13":
  member_name="a"*13
 elif nV=="truncated":
  member_name=("a"*101)[:13]
 else:
  member_name="identifiers"
 kZ=member_name[:13];sl=13-len(kZ);directory=False;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks)
 extra_n=((1 if dL else 0)+(1 if fE else 0)+(1 if
  sZ else 0))
 header_block=56;archive_block_bytes=34;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();n2=[];kC=[];dP=0
 fA=0;kK=0;decoded=[];ok=True;qD=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;op=(data_bits+7)//8;data_bytes=dict_bytes+op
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
  kC.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  dP+=data_bits;fA+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  n2.append((ei,m,"zoo",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kK+=charge
   elements.append((len(elements)+1,ei,"literal",qD+t+1,1,(x,index[
    x]),charge,kK))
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
  qD+=m
 hW=sum(r["stored"]for r in kC)
 i0=dL+files*(fE+sZ)
 total_bytes=archive_block_bytes+dL+files*header_block+i0\
  -dL+hW
 split={"archive_tag":32,"first_offset":32,"zero":32,"major_version":8,
  "minor_version":8,"archive_comment_offset":32,"archive_comment_length":
  16,"reserved":96,"archive_padding":16,"entry_tag":32*files,
  "next_offset":32*files,"entry_offset":32*files,"dos_date":16*files,
  "dos_time":16*files,"crc16":16*files,"original_size":32*files,
  "compressed_size":32*files,"entry_major":8*files,"entry_minor":8*files,
  "deleted":8*files,"structure":8*files,"entry_comment_offset":32*files,
  "entry_comment_length":16*files,"filename":8*len(kZ)*files,
  "nul_padding":8*sl*files,"variable_dir_length":8*files,"timezone":
  8*files,"crc32":32*files,"entry_padding":8*files,"extra_entry":8*
  i0,"data_bits":0 if directory else dP,
  "dictionary":8*dict_bytes if data_mode=="dictionary"and not directory
  else 0,"byte_padding":fA}
 total=sum(split.values());hL=0 if directory else dP
 gN=tuple(k for k in split if k in("archive_tag","first_offset"
  ,"zero","major_version","minor_version","archive_comment_offset",
  "archive_comment_length","reserved","archive_padding"))
 kS=tuple(k for k in split if k not in gN and k not in(
  "extra_entry","data_bits","dictionary","byte_padding"))
 if container_mode=="data_only":
  total=hL
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in gN)
  for k in gN:
   split[k]=0
 elif container_mode=="no_entry_header":
  total-=sum(split[k]for k in kS)
  for k in kS:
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
 header=total-hL
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kC[0];archive_blocks=files+1
 crc16=km(first["payload"]);field=kZ.encode()+bytes(sl)
 assert len(field)==13;first_offset=archive_block_bytes+dL;offsets=[]
 pos=first_offset
 for r in kC:
  offsets.append(pos);pos+=header_block+sZ+fE+r["stored"]
 assert pos==total_bytes,(pos,total_bytes);crc16=km(first["payload"])
 crc32=kn(first["payload"])
 bL=archive_block_bytes if dL else 0
 cu=(offsets[0]+header_block+sZ if fE else
  0)
 next_offset=offsets[1]if files>1 else 0
 fz=(pd(oU)+pd(first_offset)+pd(0)+
  bytes([2,10])+pd(bL)+pb(dL)+
  bytes(12)+bytes(2))
 assert len(fz)==34
 iW=(pd(oU)+pd(next_offset)+pd(offsets[0
  ])+pb(0x0021)+pb(0)+pb(crc16)+pd(first["stored"
  ])+pd(first["stored"])+bytes([2,10,deleted,0])+pd(
  cu)+pb(fE)+field+bytes([sZ,0])+
  pd(crc32)+bytes(1))
 assert len(iW)==header_block;header_bytes=fz+iW
 checksum=crc16
 header_vals=(oU,first_offset,0,2,10,bL,
  dL,12,oU,next_offset,offsets[0],0x0021,0,crc16,first
  ["stored"],first["stored"],2,10,deleted,0,cu,
  fE,kZ,sZ,0,crc32,total_bytes,files,
  archive_block_bytes,header_block,len(kZ),sl,13,method)
 header_hex=(tuple(pd(oU)),tuple(pd(first_offset)),
  tuple(pd(0)),(2,),(10,),tuple(pd(bL)),
  tuple(pb(dL)),tuple(bytes(12)),tuple(bytes(2)),tuple
  (pd(oU)),tuple(pd(next_offset)),tuple(pd(
  offsets[0])),tuple(pb(0x0021)),tuple(pb(0)),tuple(pb(
  crc16)),tuple(pd(first["stored"])),tuple(pd(first["stored"]
  )),(2,),(10,),(deleted,),(0,),tuple(pd(cu)),tuple(
  pb(fE)),tuple(field),(sZ,),(0,),tuple(pd(
  crc32)),tuple(bytes(1)))
 fields=(("archive_header",archive_block_bytes),("entry_header",
  header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  hL,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":90,"per_chunk":tuple(n2),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hW,"packed_bytes":hW,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dP,"rep_bits":
  fA,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hW,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,deleted,sl,files)
  ,"trailer_hex":((0,),tuple(field),tuple(pb(crc16))),"magic":(
  oU,),"namesize":len(kZ),"mode":method,
  "header_name_padded":header_block,"trailer_padded":0,"member_name":
  member_name,"end_magic":(method,len(kZ),sl),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc32":
  crc32,"archive_block_bytes":archive_block_bytes,"first_offset":
  first_offset,"offsets":tuple(offsets),"crc16":crc16,"header_bytes":
  header_bytes}
jY=b"PACK"
def o9(value):
 return int(value).to_bytes(4,"little")
def qB(seq,nV="primary",container_mode="primary",data_mode=
 "wlit",kT=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=gC(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mN(v))if v else 0
 size=kT
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nV=="short":
  member_name="x"
 elif nV=="long56":
  member_name="a"*56
 elif nV=="truncated":
  member_name=("a"*101)[:56]
 else:
  member_name="identifiers"
 kZ=member_name[:56];sl=56-len(kZ);dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=64;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();n2=[]
 kC=[];dP=0;fA=0;kK=0;decoded=[];ok=True
 qD=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;op=(data_bits+7)//8;data_bytes=dict_bytes+op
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
  kC.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  dP+=data_bits;fA+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  n2.append((ei,m,"pak",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kK+=charge
   elements.append((len(elements)+1,ei,"literal",qD+t+1,1,(x,index[
    x]),charge,kK))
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
  qD+=m
 hW=sum(r["stored"]for r in kC);i0=0
 total_bytes=archive_block_bytes+hW+files*header_block
 split={"magic":32,"directory_offset":32,"directory_length":32,"filename"
  :8*len(kZ)*files,"nul_padding":8*sl*files,"file_offset":32
  *files,"file_length":32*files,"extra_entry":0,"data_bits":
  dP,"dictionary":8*dict_bytes if data_mode=="dictionary"
  else 0,"byte_padding":fA}
 total=sum(split.values());hL=dP
 gN=("magic","directory_offset","directory_length")
 kS=("filename","nul_padding","file_offset","file_length")
 if container_mode=="data_only":
  total=hL
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in gN)
  for k in gN:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in kS)
  for k in kS:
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
 header=total-hL
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kC[0];archive_blocks=files+1
 field=kZ.encode()+bytes(sl);assert len(field)==56
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in kC:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in kC:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 fz=(jY+o9(dir_offset)+o9(dir_length))
 assert len(fz)==12
 iW=(field+o9(offsets[0])+o9(first["stored"]))
 assert len(iW)==header_block;header_bytes=fz+iW
 header_vals=("PACK",dir_offset,dir_length,kZ,offsets[0],first[
  "stored"],total_bytes,files,archive_block_bytes,header_block,len(
  kZ),sl,56,0,layout,data_mode)
 header_hex=(tuple(jY),tuple(o9(dir_offset)),tuple(o9
  (dir_length)),tuple(field),tuple(o9(offsets[0])),tuple(o9(
  first["stored"])))
 fields=(("archive_header",archive_block_bytes),("directory",header_block
  ))
 return{"total":total,"header":header,"preamble":header,"payload":
  hL,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":76,"per_chunk":tuple(n2),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hW,"packed_bytes":hW,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dP,"rep_bits":
  fA,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hW,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,sl,files),
  "trailer_hex":((0,),tuple(field)),"magic":("PACK",),"namesize":len(
  kZ),"mode":0,"header_name_padded":header_block,"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(kZ),sl),
  "fields":fields,"decode_ok":ok,"covered":len(decoded),"consumed":total
  if ok else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"crc32":0,"archive_block_bytes":
  archive_block_bytes,"dir_offset":dir_offset,"dir_length":dir_length,
  "offsets":tuple(offsets),"header_bytes":header_bytes}
j0=b"PWAD"
def pa(value):
 return int(value).to_bytes(4,"little")
def rb(seq,nV="primary",lG="primary",container_mode=
 "primary",data_mode="wlit",kT=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=gC(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mN(v))if v else 0
 size=kT
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nV=="short":
  member_name="X"
 elif nV=="lower":
  member_name="identifi"
 elif nV=="truncated":
  member_name="identifiers".upper()[:8]
 else:
  member_name="IDENTIFI"
 kZ=member_name[:8];sl=8-len(kZ)
 magic=b"IWAD"if lG=="iwad"else j0;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();n2=[]
 kC=[];dP=0;fA=0;kK=0;decoded=[];ok=True
 qD=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;op=(data_bits+7)//8;data_bytes=dict_bytes+op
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
  kC.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  dP+=data_bits;fA+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  n2.append((ei,m,"wad",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kK+=charge
   elements.append((len(elements)+1,ei,"literal",qD+t+1,1,(x,index[
    x]),charge,kK))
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
  qD+=m
 hW=sum(r["stored"]for r in kC);i0=0
 total_bytes=archive_block_bytes+hW+files*header_block
 split={"magic":32,"numlumps":32,"infotableofs":32,"filepos":32*files,
  "size":32*files,"name_field":8*len(kZ)*files,"nul_padding":8*
  sl*files,"extra_entry":0,"data_bits":dP,"dictionary":
  8*dict_bytes if data_mode=="dictionary"else 0,"byte_padding":
  fA}
 total=sum(split.values());hL=dP
 gN=("magic","numlumps","infotableofs")
 kS=("filepos","size","name_field","nul_padding")
 if container_mode=="data_only":
  total=hL
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in gN)
  for k in gN:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in kS)
  for k in kS:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_filepos_size":
  drop=("filepos","size");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-hL
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kC[0];archive_blocks=files+1
 field=kZ.encode()+bytes(sl);assert len(field)==8
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in kC:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in kC:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 fz=(magic+pa(files)+pa(dir_offset))
 assert len(fz)==12
 iW=(pa(offsets[0])+pa(first["stored"])+field)
 assert len(iW)==header_block;header_bytes=fz+iW
 header_vals=(magic.decode(),files,dir_offset,kZ,offsets[0],first
  ["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  kZ),sl,8,0,layout,data_mode)
 header_hex=(tuple(magic),tuple(pa(files)),tuple(pa(
  dir_offset)),tuple(pa(offsets[0])),tuple(pa(first["stored"]
  )),tuple(field))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  hL,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":28,"per_chunk":tuple(n2),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hW,"packed_bytes":hW,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dP,"rep_bits":
  fA,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hW,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,sl,files),
  "trailer_hex":((0,),tuple(field)),"magic":(magic.decode(),),"namesize":
  len(kZ),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  kZ),sl),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
ee=b"KenSilverman"
def o4(value):
 return int(value).to_bytes(4,"little")
def pQ(seq,nV="primary",qY="primary",container_mode=
 "primary",data_mode="wlit",kT=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=gC(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mN(v))if v else 0
 size=kT
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nV=="short":
  member_name="X.DAT"
 elif nV=="lower":
  member_name="identifi.dat"
 elif nV=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFI.DAT"
 kZ=member_name[:12];sl=12-len(kZ)
 signature=b"kensilverman"if qY=="lower_sig"else ee;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=16;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();n2=[]
 kC=[];dP=0;fA=0;kK=0;decoded=[];ok=True
 qD=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;op=(data_bits+7)//8;data_bytes=dict_bytes+op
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
  kC.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  dP+=data_bits;fA+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  n2.append((ei,m,"grp",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kK+=charge
   elements.append((len(elements)+1,ei,"literal",qD+t+1,1,(x,index[
    x]),charge,kK))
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
  qD+=m
 hW=sum(r["stored"]for r in kC);i0=0
 total_bytes=archive_block_bytes+hW+files*header_block
 split={"signature":96,"numfiles":32,"name_field":8*len(kZ)*files
  ,"nul_padding":8*sl*files,"size":32*files,"extra_entry":0,
  "data_bits":dP,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":fA}
 total=sum(split.values());hL=dP
 gN=("signature","numfiles");kS=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=hL
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in gN)
  for k in gN:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in kS)
  for k in kS:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-hL
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kC[0];archive_blocks=files+1
 field=kZ.encode()+bytes(sl);assert len(field)==12
 if layout=="dir_after":
  offsets=[];pos=16
  for r in kC:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=16;offsets=[];pos=16+files*header_block
  for r in kC:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 fz=(signature+o4(files));assert len(fz)==16
 iW=(field+o4(first["stored"]));assert len(iW)==header_block
 header_bytes=fz+iW
 header_vals=(signature.decode(),files,dir_offset,kZ,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  kZ),sl,12,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(o4(files)),tuple(o4(
  dir_offset)),tuple(field),tuple(o4(first["stored"])),tuple(
  o4(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  hL,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":32,"per_chunk":tuple(n2),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hW,"packed_bytes":hW,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dP,"rep_bits":
  fA,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hW,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,sl,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(kZ),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  kZ),sl),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
eg=b"DHF"
def o5(value):
 return int(value).to_bytes(4,"little")
def pT(seq,nV="primary",qY="primary",container_mode=
 "primary",data_mode="wlit",kT=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=gC(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mN(v))if v else 0
 size=kT
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if nV=="short":
  member_name="X.DAT"
 elif nV=="lower":
  member_name="identifiers.d"
 elif nV=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFIERS.D"
 kZ=member_name[:13];sl=13-len(kZ)
 signature=b"dhf"if qY=="lower_sig"else eg;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=17;archive_block_bytes=7;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();n2=[]
 kC=[];dP=0;fA=0;kK=0;decoded=[];ok=True
 qD=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;op=(data_bits+7)//8;data_bytes=dict_bytes+op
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
  kC.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  dP+=data_bits;fA+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  n2.append((ei,m,"hog",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kK+=charge
   elements.append((len(elements)+1,ei,"literal",qD+t+1,1,(x,index[
    x]),charge,kK))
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
  qD+=m
 hW=sum(r["stored"]for r in kC);i0=0
 total_bytes=archive_block_bytes+hW+files*header_block
 split={"signature":24,"numfiles":32,"name_field":8*len(kZ)*files
  ,"nul_padding":8*sl*files,"size":32*files,"extra_entry":0,
  "data_bits":dP,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":fA}
 total=sum(split.values());hL=dP
 gN=("signature","numfiles");kS=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=hL
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in gN)
  for k in gN:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in kS)
  for k in kS:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-hL
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kC[0];archive_blocks=files+1
 field=kZ.encode()+bytes(sl);assert len(field)==13
 if layout=="dir_after":
  offsets=[];pos=7
  for r in kC:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=7;offsets=[];pos=7+files*header_block
  for r in kC:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 fz=(signature+o5(files));assert len(fz)==7
 iW=(field+o5(first["stored"]));assert len(iW)==header_block
 header_bytes=fz+iW
 header_vals=(signature.decode(),files,dir_offset,kZ,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  kZ),sl,13,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(o5(files)),tuple(o5(
  dir_offset)),tuple(field),tuple(o5(first["stored"])),tuple(
  o5(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  hL,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":24,"per_chunk":tuple(n2),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*hW,"packed_bytes":hW,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":dP,"rep_bits":
  fA,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":hW,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,sl,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(kZ),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  kZ),sl),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
h9=b"(This file must be converted with BinHex 4.0)"
fc=("!\"#$%&'()*+,-012345689@ABCDEFGHIJKLMN"
 "PQRSTUVXYZ[`abcdefhijklmpqr")
assert len(fc)==64;assert len(h9)==45
def j9(data):
 crc=0
 for byte in data:
  crc^=byte<<8
  for _ in range(8):
   crc=((crc<<1)^0x1021)&0xFFFF if crc&0x8000 else(crc<<1)&0xFFFF
 return crc
def dv(data):
 out=bytearray();escaped=0
 for byte in data:
  out.append(byte)
  if byte==0x90:
   out.append(0);escaped+=1
 return bytes(out),escaped
def gs(data):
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
def ka(data,qT):
 out=bytearray();i=0
 while i<len(data):
  byte=data[i]
  if byte==0x90:
   if i+1>=len(data):
    return None
   nxt=data[i+1]
   if nxt==0:
    out.append(0x90);i+=2
   elif qT and out:
    out.extend([out[-1]]*nxt);i+=2
   else:
    return None
  else:
   out.append(byte);i+=1
 return bytes(out)
def pU(seq,iw="primary",line_mode="lf",wrap=64,nV=
 "primary",ow="primary",f3="empty",qS="escape",
 container_mode="primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gC(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mN(v))if v else 0
 if nV=="short":
  member_name="X.DAT"
 elif nV=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 ov="BINA"if ow=="bina_muse"else"TEXT"
 rC="MUSE"if ow=="bina_muse"else"????";dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  op=(data_bits+7)//8;data_bytes=dict_bytes+op
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(op*8-data_bits)).to_bytes(op,"big")if op else b""
  else:
   sym=bytes(op)
  payload=dictionary+sym;byte_pad=op*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 qM=payload if f3=="copy"else b"";name_bytes=member_name.encode()
 lg=(bytes([len(name_bytes)])+name_bytes+bytes([0])+ov.
  encode()+rC.encode()+(0).to_bytes(2,"big")+data_bytes.to_bytes(4,
  "big")+len(qM).to_bytes(4,"big"))
 la=j9(lg);pA=j9(payload)
 hP=j9(qM);header=lg+la.to_bytes(2,"big")
 assert len(header)==22+len(name_bytes)
 if container_mode=="no_header":
  binary=(payload+pA.to_bytes(2,"big")+qM+hP.
   to_bytes(2,"big"))
 elif container_mode=="no_crcs":
  binary=lg+payload+qM
 else:
  binary=(header+payload+pA.to_bytes(2,"big")+qM+hP
   .to_bytes(2,"big"))
 gY=len(binary)
 if qS=="run":
  rle,escaped=gs(binary)
 else:
  rle,escaped=dv(binary)
 od=len(rle);encoded_chars=(8*od+5)//6
 qA=encoded_chars*6-8*od
 acc=int.from_bytes(rle,"big")<<qA if od else 0;chars=[]
 for pos in range(encoded_chars):
  shift=6*(encoded_chars-1-pos);chars.append(fc[(acc>>shift)&63])
 rM="".join(chars).encode();assert len(rM)==encoded_chars
 width=wrap if wrap else max(1,encoded_chars)
 lines=[rM[i:i+width]for i in range(0,encoded_chars,width)]or[b""]
 lu=len(lines)if encoded_chars else 0
 if not encoded_chars:
  lines=[]
 eol=b"\r\n"if line_mode=="crlf"else b"\n";banner=h9
 if iw in("no_banner","banner_excluded"):
  ix=b"";iv=0;eL=0
 elif iw=="banner_no_lf":
  ix=banner;iv=8*len(banner);eL=0
 else:
  ix=banner+eol;iv=8*len(banner);eL=8*len(eol)
 if iw=="colons_lfs_excluded":
  text=banner+rM
  split={"banner":iv,"banner_lf":0,"opening_colon":0,
   "encoded_chars":8*encoded_chars,"line_lfs":0,"closing_colon":0,
   "final_lf":0}
 else:
  body=eol.join(lines)
  if lines:
   body+=eol
  text=(ix+b":"+body+b":"+eol)
  split={"banner":iv,"banner_lf":eL,"opening_colon":
   8,"encoded_chars":8*encoded_chars,"line_lfs":8*len(eol)*lu,
   "closing_colon":8,"final_lf":8*len(eol)}
 total=sum(split.values());assert total==8*len(text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split};split["encoded_chars"]=0
 hL=data_bits;je=total-hL;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if iw not in("no_banner","banner_excluded",
   "colons_lfs_excluded"):
   if iw=="banner_no_lf":
    assert raw.startswith(banner);raw=raw[len(banner):]
   else:
    assert raw.startswith(banner+eol);raw=raw[len(banner)+len(eol):]
  elif iw=="colons_lfs_excluded":
   assert raw.startswith(banner);raw=raw[len(banner):]
  if iw!="colons_lfs_excluded":
   assert raw.startswith(b":");assert raw.endswith(b":"+eol);raw=raw[1:-1-len(eol)]
   raw=raw.replace(eol,b"")
  if raw!=rM:
   ok=False
  rev={c:i for i,c in enumerate(fc)};value=0
  for byte in raw:
   value=(value<<6)|rev[chr(byte)]
  if qA and value&((1<<qA)-1):
   ok=False
  qR=(value>>qA).to_bytes(od,"big")if od else b""
  if qR!=rle:
   ok=False
  iH=ka(qR,qS=="run")
  if iH!=binary:
   ok=False
  if container_mode=="no_header":
   fork=iH[:data_bytes]if iH else b""
   rest=iH[data_bytes:]if iH else b""
   if len(rest)!=4+len(qM):
    ok=False
   elif int.from_bytes(rest[:2],"big")!=pA:
    ok=False
   elif rest[2:2+len(qM)]!=qM:
    ok=False
   elif int.from_bytes(rest[2+len(qM):],"big")!=hP:
    ok=False
  elif container_mode=="no_crcs":
   fork=iH[len(lg):len(lg)+data_bytes]if iH else b""
   if iH[:len(lg)]!=lg:
    ok=False
  else:
   if iH[:len(header)]!=header:
    ok=False
   fork=iH[len(header):len(header)+data_bytes]if iH else b""
   tail=iH[len(header)+data_bytes:]if iH else b""
   if len(tail)!=4+len(qM):
    ok=False
   elif int.from_bytes(tail[:2],"big")!=pA:
    ok=False
   elif tail[2:2+len(qM)]!=qM:
    ok=False
   elif int.from_bytes(tail[2+len(qM):],"big")!=hP:
    ok=False
   if j9(lg)!=la:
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
    packed=int.from_bytes(sym,"big");e4=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e4-wlit*(t+1)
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
 elements=[];element_bases=[];kK=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kK+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kK))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+je/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+je\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 n2=((0,n,"hqx",data_mode,n,8*len(header),8*data_bytes,byte_pad,
  data_bytes),)
 header_vals=(h9.decode(),member_name,0,ov,rC,0,
  data_bytes,len(qM),la,pA,hP,gY,
  od,escaped,encoded_chars,lu,qA,len(text),wrap,
  data_mode,len(header),byte_pad)
 header_hex=(tuple(name_bytes),tuple(ov.encode()),tuple(rC.
  encode()),tuple(la.to_bytes(2,"big")),tuple(pA.to_bytes(2
  ,"big")),tuple(hP.to_bytes(2,"big")))
 fields=(("banner",45),("header",len(header)),("data_fork",data_bytes),(
  "resource_fork",len(qM)),("encoded_chars",encoded_chars),("lines"
  ,lu))
 return{"total":total,"header":je,"preamble":je,
  "payload":hL,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":0,"window":wrap,"per_chunk":n2,
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*od,"packed_bytes":od,"metadata":{"bytes":
  len(text),"pack":1,"unpack":2,"files":1,"name_bytes":len(member_name)},
  "lit_bits":data_bits,"rep_bits":byte_pad,"exp_bits":8*escaped,
  "uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,"archive_blocks":2,
  "fixed":je,"covering_counts":Counter(seq),"covered_counts":
  Counter(),"distinct":distinct,"check":gY,"check_hex":tuple(
  name_bytes),"data_bytes":data_bytes,"data_padded_bytes":data_bytes,
  "total_bytes":total//8 if container_mode!="data_only"else data_bytes,
  "trailer":0,"subtotal_bytes":gY,"archive_pad_bytes":qA,
  "archive_block":2,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(la,pA,
  hP,escaped),"trailer_hex":(tuple(la.to_bytes(2,"big")
  ),tuple(name_bytes)),"magic":(h9.decode(),),"namesize":len(
  member_name),"mode":0,"header_name_padded":len(header),"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(member_name),0),
  "fields":fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,
  "consumed":total if ok else 0,"trailing":0,"header_block":len(header),
  "main_block":len(header),"file_block":len(header),"crc32":0,
  "archive_block_bytes":41,"dir_offset":len(header),"dir_length":
  lu,"offsets":(len(header),),"header_bytes":header,"hqx_text":
  text,"hqx_binary":binary,"hqx_rle":rle,"hqx_encoded":rM}
def cn(data,oH):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];spaces=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    spaces+=1;out.append(96 if oH=="backtick"else 32)
   else:
    out.append(32+group)
 return bytes(out),pad,spaces
def cm(chars,oH):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if byte==32 or byte==96:
    group=0;want=96 if oH=="backtick"else 32
    if byte!=want:
     return None
   else:
    group=byte-32
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def ra(seq,n3="644",nV="primary",line_mode="lf",
 oH="space",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=gC(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mN(v))if v else 0
 if nV=="short":
  member_name="X.DAT"
 elif nV=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=n3;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  op=(data_bits+7)//8;data_bytes=dict_bytes+op
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(op*8-data_bits)).to_bytes(op,"big")if op else b""
  else:
   sym=bytes(op)
  payload=dictionary+sym;byte_pad=op*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
 jg=f"begin {perm} {member_name}";jf=jg.encode()+eol
 oG=b"`"if oH=="backtick"else b" ";zero_line=oG+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 lQ=len(chunks);fD=[];nl=0;space_count=0;kM=[]
 for chunk in chunks:
  enc,pad,spaces=cn(chunk,oH);nl+=pad
  space_count+=spaces;fD.append(enc)
  if container_mode=="length_excluded":
   kM.append(enc)
  else:
   kM.append(bytes([32+len(chunk)])+enc)
 rM=b"".join(fD);encoded_chars=len(rM)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 qo=container_mode in("no_header_end","header_end_excluded")
 k6=b""if qo else jf;k7=b""if qo else end_line
 body=b"".join(line+eol for line in kM)
 text=k6+body+zero_line+k7
 split={"header":0 if qo else 8*len(jg),"header_lf":0 if
  qo else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*lQ,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*lQ,"zero_line":8*len(zero_line),
  "end_line":0 if qo else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hL=data_bits;je=total-hL;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qo:
   if not raw.startswith(jf):
    ok=False
   raw=raw[len(jf):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  hK=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=oG:
    length=raw[0]-32;rL=4*((length+2)//3)
    kA=cm(raw[1:1+rL],oH)
    if kA is None or length<1:
     ok=False
     break
    parts.append(kA[:length]);raw=raw[1+rL:]
   if raw!=oG:
    ok=False
   hK=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=oG:
    ok=False;dO=lines
   else:
    dO=lines[:-1]
   if len(dO)!=lQ:
    ok=False
   parts=[]
   for line in dO:
    if container_mode=="length_excluded":
     kA=cm(line,oH)
     if kA is None:
      ok=False;kA=b""
     parts.append(kA)
    else:
     if not line:
      ok=False
      continue
     length=line[0]-32
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     kA=cm(line[1:],oH)
     if kA is None:
      ok=False;kA=b""
     parts.append(kA[:length])
   hK=b"".join(parts)
   if container_mode=="length_excluded":
    hK=hK[:data_bytes]
  if hK!=payload:
   ok=False
  fork=hK
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e4=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e4-wlit*(t+1)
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
 elements=[];element_bases=[];kK=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kK+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kK))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+je/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+je\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 n2=((0,n,"uue",data_mode,n,8*len(jf),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jg,member_name,int(perm),oH,chunk_size,
  data_bytes,lQ,len(jf),encoded_chars,nl,byte_pad
  ,len(text),lQ,lQ,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(jf),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(jg.encode()),tuple(oG),tuple(b"end"))
 fields=(("header",len(jf)),("data_bytes",data_bytes),("chunks",
  lQ),("encoded_chars",encoded_chars),("length_chars",lQ)
  ,("text_bytes",len(text)))
 return{"total":total,"header":je,"preamble":je,
  "payload":hL,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":n2,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nl,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":je,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nl,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nl,"archive_pad_bytes":nl,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(lQ,encoded_chars,nl,
  space_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode()
  )),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(jf),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jf),"main_block":len
  (jf),"file_block":len(jf),"crc32":0,
  "archive_block_bytes":len(jf)+len(zero_line)+len(end_line),
  "dir_offset":len(jf),"dir_length":lQ,"offsets":(len(
  jf),),"header_bytes":jf,"uue_text":text,"uue_data":
  payload,"uue_encoded":rM}
gg=(b"+-0123456789ABCDEFGHIJKLMNOPQR"
 b"STUVWXYZabcdefghijklmnopqrstuv"b"wxyz")
def cq(data,alphabet_mode):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];jS=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    jS+=1
   if alphabet_mode=="uue":
    out.append(32+group)
   else:
    out.append(gg[group])
 return bytes(out),pad,jS
def co(chars,alphabet_mode):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if alphabet_mode=="uue":
    group=byte-32
   elif byte in gg:
    group=gg.index(byte)
   else:
    return None
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def rf(seq,n3="644",nV="primary",line_mode="lf",
 alphabet_mode="xxe",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=gC(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mN(v))if v else 0
 if nV=="short":
  member_name="X.DAT"
 elif nV=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=n3;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  op=(data_bits+7)//8;data_bytes=dict_bytes+op
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(op*8-data_bits)).to_bytes(op,"big")if op else b""
  else:
   sym=bytes(op)
  payload=dictionary+sym;byte_pad=op*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
 jg=f"begin {perm} {member_name}";jf=jg.encode()+eol
 oG=b" "if alphabet_mode=="uue"else b"+";zero_line=oG+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 lQ=len(chunks);fD=[];nl=0;zero_count=0;kM=[]
 for chunk in chunks:
  enc,pad,zeros=cq(chunk,alphabet_mode);nl+=pad
  zero_count+=zeros;fD.append(enc)
  if container_mode=="length_excluded":
   kM.append(enc)
  else:
   if alphabet_mode=="uue":
    jk=bytes([32+len(chunk)])
   else:
    jk=gg[len(chunk):len(chunk)+1]
   kM.append(jk+enc)
 rM=b"".join(fD);encoded_chars=len(rM)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 qo=container_mode in("no_header_end","header_end_excluded")
 k6=b""if qo else jf;k7=b""if qo else end_line
 body=b"".join(line+eol for line in kM)
 text=k6+body+zero_line+k7
 split={"header":0 if qo else 8*len(jg),"header_lf":0 if
  qo else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*lQ,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*lQ,"zero_line":8*len(zero_line),
  "end_line":0 if qo else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hL=data_bits;je=total-hL;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qo:
   if not raw.startswith(jf):
    ok=False
   raw=raw[len(jf):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  hK=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=oG:
    if alphabet_mode=="uue":
     length=raw[0]-32
    elif raw[0]in gg:
     length=gg.index(raw[0])
    else:
     length= -1
    rL=4*((length+2)//3)
    kA=co(raw[1:1+rL],alphabet_mode)
    if kA is None or length<1:
     ok=False
     break
    parts.append(kA[:length]);raw=raw[1+rL:]
   if raw!=oG:
    ok=False
   hK=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=oG:
    ok=False;dO=lines
   else:
    dO=lines[:-1]
   if len(dO)!=lQ:
    ok=False
   parts=[]
   for line in dO:
    if container_mode=="length_excluded":
     kA=co(line,alphabet_mode)
     if kA is None:
      ok=False;kA=b""
     parts.append(kA)
    else:
     if not line:
      ok=False
      continue
     if alphabet_mode=="uue":
      length=line[0]-32
     elif line[0]in gg:
      length=gg.index(line[0])
     else:
      length= -1
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     kA=co(line[1:],alphabet_mode)
     if kA is None:
      ok=False;kA=b""
     parts.append(kA[:length])
   hK=b"".join(parts)
   if container_mode=="length_excluded":
    hK=hK[:data_bytes]
  if hK!=payload:
   ok=False
  fork=hK
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e4=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e4-wlit*(t+1)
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
 elements=[];element_bases=[];kK=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kK+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kK))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+je/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+je\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 n2=((0,n,"xxe",data_mode,n,8*len(jf),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jg,member_name,int(perm),alphabet_mode,chunk_size,
  data_bytes,lQ,len(jf),encoded_chars,nl,byte_pad
  ,len(text),lQ,lQ,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(jf),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(jg.encode()),tuple(oG),tuple(b"end"))
 fields=(("header",len(jf)),("data_bytes",data_bytes),("chunks",
  lQ),("encoded_chars",encoded_chars),("length_chars",lQ)
  ,("text_bytes",len(text)))
 return{"total":total,"header":je,"preamble":je,
  "payload":hL,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":n2,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nl,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":je,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nl,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nl,"archive_pad_bytes":nl,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(lQ,encoded_chars,nl,
  zero_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode())
  ),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(jf),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jf),"main_block":len
  (jf),"file_block":len(jf),"crc32":0,
  "archive_block_bytes":len(jf)+len(zero_line)+len(end_line),
  "dir_offset":len(jf),"dir_length":lQ,"offsets":(len(
  jf),),"header_bytes":jf,"xxe_text":text,"xxe_data":
  payload,"xxe_encoded":rM,"xxe_alphabet":gg}
def gM(payload,line_size,iY,container_mode):
 pw={0,10,13,61}
 if iY=="tab":
  pw=pw|{9}
 emitted=bytearray();oy=0;rQ=0;line_start_escapes=0
 for byte in payload:
  c=(byte+42)%256;pj=len(emitted)%line_size==0
  lv=(pj and c in(32,46)and iY!="no_line_start")
  if container_mode=="escapes_excluded":
   emitted.append(c);oy+=1
  elif c in pw or lv:
   emitted.append(61);emitted.append((c+64)%256);rQ+=1
   if lv and c not in pw:
    line_start_escapes+=1
  else:
   emitted.append(c);oy+=1
 return(bytes(emitted),oy,rQ,line_start_escapes)
def by(emitted,container_mode):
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
def oE(seq,line_size=128,nV="primary",line_mode="crlf",
 iY="primary",header_mode="primary",container_mode="primary",
 data_mode="wlit"):
 import binascii;seq=list(seq);n=len(seq);distinct=gC(set(seq))
 v=len(distinct);index={x:i for i,x in enumerate(distinct)}
 wlit=max(1,mN(v))if v else 0
 if nV=="short":
  member_name="X.DAT"
 elif nV=="lower":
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
  op=(data_bits+7)//8;data_bytes=dict_bytes+op
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(op*8-data_bits)).to_bytes(op,"big")if op else b""
  else:
   sym=bytes(op)
  payload=dictionary+sym;byte_pad=op*8-data_bits
 else:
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
  jg=(f"=ybegin part=1 total=1 "f"line={line_size} size={
   data_bytes} "f"name={member_name}")
 else:
  jg=(f"=ybegin line={line_size} "f"size={data_bytes} "f"name={
   member_name}")
 i9=(f"=yend size={data_bytes} "f"crc32={crc32:08x}")
 if header_mode=="pcrc32":
  i9+=f" pcrc32={crc32:08x}"
 jf=jg.encode()+eol;i8=i9.encode()+eol
 emitted,oy,rQ,line_start_escapes=gM(payload,
  line_size,iY,container_mode)
 lines=[emitted[i:i+line_size]for i in range(0,len(emitted),line_size)]
 nX=len(lines)
 qo=container_mode in("no_header_footer","header_footer_excluded")
 k6=b""if qo else jf
 k7=b""if qo else i8;body=b"".join(line+eol for line in lines)
 text=k6+body+k7
 split={"header":0 if qo else 8*len(jg),"header_crlf":0 if
  qo else 8*len(eol),"unescaped_bytes":8*oy,
  "escape_introducers":8*(rQ-line_start_escapes),"escaped_bytes":8*(
  rQ-line_start_escapes),"line_start_escapes":16*line_start_escapes,
  "encoded_line_crlfs":8*len(eol)*nX,"footer":0 if qo else 8
  *len(i9),"footer_crlf":0 if qo else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hL=data_bits;je=total-hL;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qo:
   if not raw.startswith(jf):
    ok=False
   if f"size={data_bytes}"not in jg:
    ok=False
   raw=raw[len(jf):]
   if not raw.endswith(i8):
    ok=False
   if f"crc32={crc32:08x}"not in i9:
    ok=False
   raw=raw[:len(raw)-len(i8)]if i8 else raw
  if container_mode=="escapes_excluded":
   parts=[];pos=0;oa=len(emitted)
   while oa>0:
    take=min(line_size,oa);parts.append(raw[pos:pos+take]);pos+=take
    if raw[pos:pos+len(eol)]!=eol:
     ok=False
    pos+=len(eol);oa-=take
   if pos!=len(raw):
    ok=False
   hj=b"".join(parts)
  elif not eol:
   hj=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nX:
    ok=False
   hj=b"".join(rows)
  if hj!=emitted:
   ok=False
  hK=by(hj,container_mode)
  if hK is None:
   ok=False;hK=b""
  if hK!=payload:
   ok=False
  if binascii.crc32(hK)&0xFFFFFFFF!=crc32:
   ok=False
  fork=hK
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e4=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e4-wlit*(t+1)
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
 elements=[];element_bases=[];kK=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kK+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kK))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+je/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+je\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 n2=((0,n,"yenc",data_mode,n,8*len(jf),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jg,member_name,line_size,iY,line_size,
  data_bytes,nX,len(jf),len(emitted),rQ,byte_pad,len
  (text),oy,nX,len(emitted),len(i8),len(
  i8),len(text),line_size,data_mode,len(jf),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"=ybegin"),tuple(str(
  line_size).encode()),tuple(jg.encode()),tuple(i9.
  encode()),tuple(b"=yend"))
 fields=(("header",len(jf)),("data_bytes",data_bytes),("lines",
  nX),("emitted_bytes",len(emitted)),("escape_count",rQ),(
  "text_bytes",len(text)))
 return{"total":total,"header":je,"preamble":je,
  "payload":hL,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  n2,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*rQ,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,
  "archive_blocks":2,"fixed":je,"covering_counts":Counter(seq),
  "covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+rQ,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+rQ,"archive_pad_bytes":rQ,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nX,len(emitted),rQ,
  line_start_escapes),"trailer_hex":(tuple(i8),tuple(member_name
  .encode())),"magic":("=ybegin",),"namesize":len(member_name),"mode":
  line_size,"header_name_padded":len(jf),"trailer_padded":0,
  "member_name":member_name,"end_magic":(0,len(member_name),0),"fields":
  fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":
  total if ok else 0,"trailing":0,"header_block":len(jf),
  "main_block":len(jf),"file_block":len(jf),"crc32":
  crc32,"archive_block_bytes":len(jf)+len(i8),
  "dir_offset":len(jf),"dir_length":nX,"offsets":(len(
  jf),),"header_bytes":jf,"yenc_text":text,"yenc_data":
  payload,"yenc_emitted":emitted,"yenc_crc32":crc32}
oR=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789+/")
oS=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789-_")
def er(payload,alphabet_mode,hJ,container_mode):
 alphabet=oS if alphabet_mode=="urlsafe"else oR;chars=[]
 for i in range(0,len(payload),3):
  group=payload[i:i+3];value=int.from_bytes(group.ljust(3,b"\x00"),"big")
  take=len(group)+1
  for shift in(18,12,6,0)[:take]:
   chars.append(alphabet[(value>>shift)&63])
 kL=len(chars);lV=(-kL)%4
 if hJ=="none"or container_mode=="padding_excluded":
  nZ=0
 else:
  nZ=lV
 rM=("".join(chars)+"="*nZ).encode()
 return rM,kL,nZ
def ba(rM,alphabet_mode):
 alphabet=oS if alphabet_mode=="urlsafe"else oR
 try:
  text=rM.decode("ascii")
 except Exception:
  return None
 q0=text.rstrip("=");nZ=len(text)-len(q0)
 if nZ>2 or"="in q0:
  return None
 if nZ and len(text)%4:
  return None
 if len(q0)%4==1:
  return None
 if any(c not in alphabet for c in q0):
  return None
 padded=q0+"="*((-len(q0))%4);out=bytearray()
 for i in range(0,len(padded),4):
  group=padded[i:i+4];value=0
  for c in group:
   value=(value<<6)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(3,"big");take=3-group.count("=");out+=raw[:take]
 return bytes(out)
def iD(seq,line_size=64,alphabet_mode="primary",hJ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gC(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mN(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  op=(data_bits+7)//8;data_bytes=dict_bytes+op
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(op*8-data_bits)).to_bytes(op,"big")if op else b""
  else:
   sym=bytes(op)
  payload=dictionary+sym;byte_pad=op*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jg=(f"-----begin {member_name}-----")
  i9=(f"-----end {member_name}-----")
 else:
  jg=(f"-----BEGIN {member_name}-----")
  i9=(f"-----END {member_name}-----")
 jf=jg.encode()+eol;i8=i9.encode()+eol
 rM,kL,nZ=er(payload,alphabet_mode,
  hJ,container_mode)
 if line_size:
  lines=[rM[i:i+line_size]for i in range(0,len(rM),line_size)]
 else:
  lines=[rM]if rM else[]
 nX=len(lines)
 qo=container_mode in("no_header_footer","header_footer_excluded")
 k6=b""if qo else jf
 k7=b""if qo else i8;body=b"".join(line+eol for line in lines)
 text=k6+body+k7
 split={"header":0 if qo else 8*len(jg),"header_crlf":0 if
  qo else 8*len(eol),"encoded_data_chars":8*kL,
  "padding_chars":8*nZ,"encoded_line_crlfs":8*len(eol)*nX,
  "footer":0 if qo else 8*len(i9),"footer_crlf":0 if
  qo else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hL=data_bits;je=total-hL;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qo:
   if not raw.startswith(jf):
    ok=False
   raw=raw[len(jf):]
   if not raw.endswith(i8):
    ok=False
   raw=raw[:len(raw)-len(i8)]if i8 else raw
  if not eol:
   hk=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nX:
    ok=False
   hk=b"".join(rows)
  if hk!=rM:
   ok=False
  hK=ba(hk,alphabet_mode)
  if hK is None:
   ok=False;hK=b""
  if hK!=payload:
   ok=False
  if len(hK)!=data_bytes:
   ok=False
  fork=hK
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e4=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e4-wlit*(t+1)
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
 elements=[];element_bases=[];kK=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kK+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kK))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+je/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+je\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 n2=((0,n,"base64",data_mode,n,8*len(jf),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jg,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nX,len(jf),len(rM),nZ,byte_pad,
  len(text),kL,nX,len(rM),len(i8),len(
  i8),len(text),line_size,data_mode,len(jf),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jg.encode()),tuple(i9.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jf)),("data_bytes",data_bytes),("lines",
  nX),("encoded_chars",len(rM)),("padding_count",nZ),(
  "text_bytes",len(text)))
 return{"total":total,"header":je,"preamble":je,
  "payload":hL,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  n2,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nZ,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":je,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nZ,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nZ,"archive_pad_bytes":nZ,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nX,len(rM),nZ,kL)
  ,"trailer_hex":(tuple(i8),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jf),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jf),"main_block":len
  (jf),"file_block":len(jf),"archive_block_bytes":len(
  jf)+len(i8),"dir_offset":len(jf),
  "dir_length":nX,"offsets":(len(jf),),"header_bytes":
  jf,"base64_text":text,"base64_data":payload,"base64_encoded":
  rM}
oP=("ABCDEFGHIJKLMNOPQRSTUVWXYZ234567")
oN=("0123456789ABCDEFGHIJKLMNOPQRSTUV");ms={0:0,1:2,2:4,3:5,4:7,5:8}
oO={0:0,2:6,4:4,5:3,7:1}
def en(payload,alphabet_mode,hJ,container_mode):
 alphabet=oN if alphabet_mode=="hex"else oP;chars=[]
 for i in range(0,len(payload),5):
  group=payload[i:i+5];value=int.from_bytes(group.ljust(5,b"\x00"),"big")
  take=ms[len(group)]
  for shift in(35,30,25,20,15,10,5,0)[:take]:
   chars.append(alphabet[(value>>shift)&31])
 kL=len(chars);lV=(-kL)%8
 if hJ=="none"or container_mode=="padding_excluded":
  nZ=0
 else:
  nZ=lV
 rM=("".join(chars)+"="*nZ).encode()
 return rM,kL,nZ
def a6(rM,alphabet_mode):
 alphabet=oN if alphabet_mode=="hex"else oP
 try:
  text=rM.decode("ascii").upper()
 except Exception:
  return None
 q0=text.rstrip("=");nZ=len(text)-len(q0)
 if"="in q0:
  return None
 rem=len(q0)%8
 if rem not in oO:
  return None
 if nZ and(len(text)%8 or nZ!=oO[rem]):
  return None
 if any(c not in alphabet for c in q0):
  return None
 padded=q0+"="*((-len(q0))%8);out=bytearray()
 for i in range(0,len(padded),8):
  group=padded[i:i+8];value=0
  for c in group:
   value=(value<<5)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(5,"big");take=(8-group.count("="))*5//8;out+=raw[:take]
 return bytes(out)
def iz(seq,line_size=64,alphabet_mode="primary",hJ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gC(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mN(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  op=(data_bits+7)//8;data_bytes=dict_bytes+op
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(op*8-data_bits)).to_bytes(op,"big")if op else b""
  else:
   sym=bytes(op)
  payload=dictionary+sym;byte_pad=op*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jg=(f"-----begin {member_name}-----")
  i9=(f"-----end {member_name}-----")
 else:
  jg=(f"-----BEGIN {member_name}-----")
  i9=(f"-----END {member_name}-----")
 jf=jg.encode()+eol;i8=i9.encode()+eol
 rM,kL,nZ=en(payload,alphabet_mode,
  hJ,container_mode)
 if label_mode=="lower_encoded":
  rM=rM.lower()
 if line_size:
  lines=[rM[i:i+line_size]for i in range(0,len(rM),line_size)]
 else:
  lines=[rM]if rM else[]
 nX=len(lines)
 qo=container_mode in("no_header_footer","header_footer_excluded")
 k6=b""if qo else jf
 k7=b""if qo else i8;body=b"".join(line+eol for line in lines)
 text=k6+body+k7
 split={"header":0 if qo else 8*len(jg),"header_crlf":0 if
  qo else 8*len(eol),"encoded_data_chars":8*kL,
  "padding_chars":8*nZ,"encoded_line_crlfs":8*len(eol)*nX,
  "footer":0 if qo else 8*len(i9),"footer_crlf":0 if
  qo else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hL=data_bits;je=total-hL;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qo:
   if not raw.startswith(jf):
    ok=False
   raw=raw[len(jf):]
   if not raw.endswith(i8):
    ok=False
   raw=raw[:len(raw)-len(i8)]if i8 else raw
  if not eol:
   hk=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nX:
    ok=False
   hk=b"".join(rows)
  if hk!=rM:
   ok=False
  hK=a6(hk,alphabet_mode)
  if hK is None:
   ok=False;hK=b""
  if hK!=payload:
   ok=False
  if len(hK)!=data_bytes:
   ok=False
  fork=hK
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e4=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e4-wlit*(t+1)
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
 elements=[];element_bases=[];kK=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kK+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kK))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+je/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+je\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 n2=((0,n,"base32",data_mode,n,8*len(jf),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jg,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nX,len(jf),len(rM),nZ,byte_pad,
  len(text),kL,nX,len(rM),len(i8),len(
  i8),len(text),line_size,data_mode,len(jf),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jg.encode()),tuple(i9.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jf)),("data_bytes",data_bytes),("lines",
  nX),("encoded_chars",len(rM)),("padding_count",nZ),(
  "text_bytes",len(text)))
 return{"total":total,"header":je,"preamble":je,
  "payload":hL,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  n2,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nZ,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":je,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nZ,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nZ,"archive_pad_bytes":nZ,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nX,len(rM),nZ,kL)
  ,"trailer_hex":(tuple(i8),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jf),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jf),"main_block":len
  (jf),"file_block":len(jf),"archive_block_bytes":len(
  jf)+len(i8),"dir_offset":len(jf),
  "dir_length":nX,"offsets":(len(jf),),"header_bytes":
  jf,"base32_text":text,"base32_data":payload,"base32_encoded":
  rM}
_B16="0123456789ABCDEF";jU="0123456789abcdef"
def em(payload,alphabet_mode,hJ,container_mode):
 pairs=[_B16[b>>4]+_B16[b&15]for b in payload]
 if alphabet_mode=="lower":
  rM="".join(p.lower()for p in pairs)
 elif alphabet_mode=="space":
  rM=" ".join(pairs)
 elif alphabet_mode=="colon":
  rM=":".join(pairs)
 elif alphabet_mode=="0x":
  rM="".join("0x"+p for p in pairs)
 else:
  rM="".join(pairs)
 raw=rM.encode()
 return raw,len(raw),0
def a5(rM,alphabet_mode):
 try:
  text=rM.decode("ascii")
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
 alphabet=jU if alphabet_mode=="lower"else _B16
 if len(text)%2:
  return None
 if any(c not in alphabet for c in text):
  return None
 return bytes(int(text[i:i+2],16)for i in range(0,len(text),2))
def iy(seq,line_size=64,alphabet_mode="primary",hJ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gC(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mN(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  op=(data_bits+7)//8;data_bytes=dict_bytes+op
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(op*8-data_bits)).to_bytes(op,"big")if op else b""
  else:
   sym=bytes(op)
  payload=dictionary+sym;byte_pad=op*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jg=(f"-----begin {member_name}-----")
  i9=(f"-----end {member_name}-----")
 else:
  jg=(f"-----BEGIN {member_name}-----")
  i9=(f"-----END {member_name}-----")
 jf=jg.encode()+eol;i8=i9.encode()+eol
 rM,kL,nZ=em(payload,alphabet_mode,
  hJ,container_mode)
 if line_size:
  lines=[rM[i:i+line_size]for i in range(0,len(rM),line_size)]
 else:
  lines=[rM]if rM else[]
 nX=len(lines)
 qo=container_mode in("no_header_footer","header_footer_excluded")
 k6=b""if qo else jf
 k7=b""if qo else i8;body=b"".join(line+eol for line in lines)
 text=k6+body+k7
 split={"header":0 if qo else 8*len(jg),"header_crlf":0 if
  qo else 8*len(eol),"encoded_data_chars":8*kL,
  "padding_chars":8*nZ,"encoded_line_crlfs":8*len(eol)*nX,
  "footer":0 if qo else 8*len(i9),"footer_crlf":0 if
  qo else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hL=data_bits;je=total-hL;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qo:
   if not raw.startswith(jf):
    ok=False
   raw=raw[len(jf):]
   if not raw.endswith(i8):
    ok=False
   raw=raw[:len(raw)-len(i8)]if i8 else raw
  if not eol:
   hk=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nX:
    ok=False
   hk=b"".join(rows)
  if hk!=rM:
   ok=False
  hK=a5(hk,alphabet_mode)
  if hK is None:
   ok=False;hK=b""
  if hK!=payload:
   ok=False
  if len(hK)!=data_bytes:
   ok=False
  fork=hK
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e4=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e4-wlit*(t+1)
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
 elements=[];element_bases=[];kK=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kK+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kK))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+je/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+je\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 n2=((0,n,"base16",data_mode,n,8*len(jf),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jg,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nX,len(jf),len(rM),nZ,byte_pad,
  len(text),kL,nX,len(rM),len(i8),len(
  i8),len(text),line_size,data_mode,len(jf),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jg.encode()),tuple(i9.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jf)),("data_bytes",data_bytes),("lines",
  nX),("encoded_chars",len(rM)),("padding_count",nZ),(
  "text_bytes",len(text)))
 return{"total":total,"header":je,"preamble":je,
  "payload":hL,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  n2,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nZ,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":je,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nZ,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nZ,"archive_pad_bytes":nZ,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nX,len(rM),nZ,kL)
  ,"trailer_hex":(tuple(i8),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jf),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jf),"main_block":len
  (jf),"file_block":len(jf),"archive_block_bytes":len(
  jf)+len(i8),"dir_offset":len(jf),
  "dir_length":nX,"offsets":(len(jf),),"header_bytes":
  jf,"base16_text":text,"base16_data":payload,"base16_encoded":
  rM}
def et(payload,alphabet_mode):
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
def es(payload,alphabet_mode,hJ,container_mode):
 groups=et(payload,alphabet_mode)
 if alphabet_mode=="space":
  rM=b" ".join(groups)
 else:
  rM=b"".join(groups)
 return rM,len(rM),0
def bb(rM,alphabet_mode):
 try:
  text=rM.decode("ascii")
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
   if et(raw,"primary")[0].decode()!=group:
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
def iE(seq,line_size=64,alphabet_mode="primary",hJ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gC(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mN(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  op=(data_bits+7)//8;data_bytes=dict_bytes+op
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(op*8-data_bits)).to_bytes(op,"big")if op else b""
  else:
   sym=bytes(op)
  payload=dictionary+sym;byte_pad=op*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jg=(f"-----begin {member_name}-----")
  i9=(f"-----end {member_name}-----")
 else:
  jg=(f"-----BEGIN {member_name}-----")
  i9=(f"-----END {member_name}-----")
 if alphabet_mode=="adobe":
  jg="<~";i9="~>"
 jf=jg.encode()+eol;i8=i9.encode()+eol
 rM,kL,nZ=es(payload,alphabet_mode,
  hJ,container_mode)
 if line_size:
  lines=[rM[i:i+line_size]for i in range(0,len(rM),line_size)]
 else:
  lines=[rM]if rM else[]
 nX=len(lines)
 qo=container_mode in("no_header_footer","header_footer_excluded")
 k6=b""if qo else jf
 k7=b""if qo else i8;body=b"".join(line+eol for line in lines)
 text=k6+body+k7
 split={"header":0 if qo else 8*len(jg),"header_crlf":0 if
  qo else 8*len(eol),"encoded_data_chars":8*kL,
  "padding_chars":8*nZ,"encoded_line_crlfs":8*len(eol)*nX,
  "footer":0 if qo else 8*len(i9),"footer_crlf":0 if
  qo else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hL=data_bits;je=total-hL;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qo:
   if not raw.startswith(jf):
    ok=False
   raw=raw[len(jf):]
   if not raw.endswith(i8):
    ok=False
   raw=raw[:len(raw)-len(i8)]if i8 else raw
  if not eol:
   hk=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nX:
    ok=False
   hk=b"".join(rows)
  if hk!=rM:
   ok=False
  hK=bb(hk,alphabet_mode)
  if hK is None:
   ok=False;hK=b""
  if hK!=payload:
   ok=False
  if len(hK)!=data_bytes:
   ok=False
  fork=hK
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e4=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e4-wlit*(t+1)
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
 elements=[];element_bases=[];kK=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kK+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kK))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+je/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+je\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 n2=((0,n,"base85",data_mode,n,8*len(jf),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jg,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nX,len(jf),len(rM),nZ,byte_pad,
  len(text),kL,nX,len(rM),len(i8),len(
  i8),len(text),line_size,data_mode,len(jf),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jg.encode()),tuple(i9.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jf)),("data_bytes",data_bytes),("lines",
  nX),("encoded_chars",len(rM)),("padding_count",nZ),(
  "text_bytes",len(text)))
 return{"total":total,"header":je,"preamble":je,
  "payload":hL,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  n2,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nZ,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":je,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nZ,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nZ,"archive_pad_bytes":nZ,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nX,len(rM),nZ,kL)
  ,"trailer_hex":(tuple(i8),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jf),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jf),"main_block":len
  (jf),"file_block":len(jf),"archive_block_bytes":len(
  jf)+len(i8),"dir_offset":len(jf),
  "dir_length":nX,"offsets":(len(jf),),"header_bytes":
  jf,"base85_text":text,"base85_data":payload,"base85_encoded":
  rM}
oQ=("123456789ABCDEFGHJKLMNPQRSTUVWXYZ""abcdefghijkmnopqrstuvwxyz")
h7=("123456789abcdefghijkmnopqrstuvwxyz"
 "ABCDEFGHJKLMNPQRSTUVWXYZ")
h8=("rpshnaf39wBUDNEGHJKLM4PQRST7VWXYZ2bcde"
 "Cg65jkm8oFqi1tuvAxyz")
def cJ(alphabet_mode):
 if alphabet_mode=="flickr":
  return h7
 if alphabet_mode=="ripple":
  return h8
 return oQ
def ep(payload,alphabet_mode,hJ,container_mode):
 alpha=cJ(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,58);digits.append(alpha[rem])
 jK="".join(reversed(digits));rM=alpha[0]*zeros+jK
 if alphabet_mode=="space":
  groups=[rM[i:i+8]for i in range(0,len(rM),8)];rM=" ".join(groups)
 raw=rM.encode()
 return raw,len(raw)-zeros,zeros
def a8(rM,alphabet_mode):
 try:
  text=rM.decode("ascii")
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
 alpha=cJ(alphabet_mode)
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
def iB(seq,line_size=64,alphabet_mode="primary",hJ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gC(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mN(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  op=(data_bits+7)//8;data_bytes=dict_bytes+op
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(op*8-data_bits)).to_bytes(op,"big")if op else b""
  else:
   sym=bytes(op)
  payload=dictionary+sym;byte_pad=op*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jg=(f"-----begin {member_name}-----")
  i9=(f"-----end {member_name}-----")
 else:
  jg=(f"-----BEGIN {member_name}-----")
  i9=(f"-----END {member_name}-----")
 jf=jg.encode()+eol;i8=i9.encode()+eol
 rM,kL,nZ=ep(payload,alphabet_mode,
  hJ,container_mode)
 if line_size:
  lines=[rM[i:i+line_size]for i in range(0,len(rM),line_size)]
 else:
  lines=[rM]if rM else[]
 nX=len(lines)
 qo=container_mode in("no_header_footer","header_footer_excluded")
 k6=b""if qo else jf
 k7=b""if qo else i8;body=b"".join(line+eol for line in lines)
 text=k6+body+k7
 split={"header":0 if qo else 8*len(jg),"header_crlf":0 if
  qo else 8*len(eol),"encoded_data_chars":8*kL,
  "padding_chars":8*nZ,"encoded_line_crlfs":8*len(eol)*nX,
  "footer":0 if qo else 8*len(i9),"footer_crlf":0 if
  qo else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hL=data_bits;je=total-hL;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qo:
   if not raw.startswith(jf):
    ok=False
   raw=raw[len(jf):]
   if not raw.endswith(i8):
    ok=False
   raw=raw[:len(raw)-len(i8)]if i8 else raw
  if not eol:
   hk=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nX:
    ok=False
   hk=b"".join(rows)
  if hk!=rM:
   ok=False
  hK=a8(hk,alphabet_mode)
  if hK is None:
   ok=False;hK=b""
  if hK!=payload:
   ok=False
  if len(hK)!=data_bytes:
   ok=False
  fork=hK
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e4=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e4-wlit*(t+1)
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
 elements=[];element_bases=[];kK=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kK+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kK))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+je/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+je\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 n2=((0,n,"base58",data_mode,n,8*len(jf),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jg,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nX,len(jf),len(rM),nZ,byte_pad,
  len(text),kL,nX,len(rM),len(i8),len(
  i8),len(text),line_size,data_mode,len(jf),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jg.encode()),tuple(i9.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jf)),("data_bytes",data_bytes),("lines",
  nX),("encoded_chars",len(rM)),("padding_count",nZ),(
  "text_bytes",len(text)))
 return{"total":total,"header":je,"preamble":je,
  "payload":hL,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  n2,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nZ,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":je,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nZ,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nZ,"archive_pad_bytes":nZ,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nX,len(rM),nZ,kL)
  ,"trailer_hex":(tuple(i8),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jf),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jf),"main_block":len
  (jf),"file_block":len(jf),"archive_block_bytes":len(
  jf)+len(i8),"dir_offset":len(jf),
  "dir_length":nX,"offsets":(len(jf),),"header_bytes":
  jf,"base58_text":text,"base58_data":payload,"base58_encoded":
  rM}
gi=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz")
jX=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789")
jW=("abcdefghijklmnopqrstuvwxyz"
 "ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789")
def cK(alphabet_mode):
 if alphabet_mode=="upper":
  return jX
 if alphabet_mode=="lower":
  return jW
 return gi
def eq(payload,alphabet_mode,hJ,container_mode):
 alpha=cK(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,62);digits.append(alpha[rem])
 jK="".join(reversed(digits));rM=alpha[0]*zeros+jK
 if alphabet_mode=="space":
  groups=[rM[i:i+8]for i in range(0,len(rM),8)];rM=" ".join(groups)
 raw=rM.encode()
 return raw,len(raw)-zeros,zeros
def a9(rM,alphabet_mode):
 try:
  text=rM.decode("ascii")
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
 alpha=cK(alphabet_mode)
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
def iC(seq,line_size=64,alphabet_mode="primary",hJ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gC(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mN(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  op=(data_bits+7)//8;data_bytes=dict_bytes+op
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(op*8-data_bits)).to_bytes(op,"big")if op else b""
  else:
   sym=bytes(op)
  payload=dictionary+sym;byte_pad=op*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jg=(f"-----begin {member_name}-----")
  i9=(f"-----end {member_name}-----")
 else:
  jg=(f"-----BEGIN {member_name}-----")
  i9=(f"-----END {member_name}-----")
 jf=jg.encode()+eol;i8=i9.encode()+eol
 rM,kL,nZ=eq(payload,alphabet_mode,
  hJ,container_mode)
 if line_size:
  lines=[rM[i:i+line_size]for i in range(0,len(rM),line_size)]
 else:
  lines=[rM]if rM else[]
 nX=len(lines)
 qo=container_mode in("no_header_footer","header_footer_excluded")
 k6=b""if qo else jf
 k7=b""if qo else i8;body=b"".join(line+eol for line in lines)
 text=k6+body+k7
 split={"header":0 if qo else 8*len(jg),"header_crlf":0 if
  qo else 8*len(eol),"encoded_data_chars":8*kL,
  "padding_chars":8*nZ,"encoded_line_crlfs":8*len(eol)*nX,
  "footer":0 if qo else 8*len(i9),"footer_crlf":0 if
  qo else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hL=data_bits;je=total-hL;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qo:
   if not raw.startswith(jf):
    ok=False
   raw=raw[len(jf):]
   if not raw.endswith(i8):
    ok=False
   raw=raw[:len(raw)-len(i8)]if i8 else raw
  if not eol:
   hk=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nX:
    ok=False
   hk=b"".join(rows)
  if hk!=rM:
   ok=False
  hK=a9(hk,alphabet_mode)
  if hK is None:
   ok=False;hK=b""
  if hK!=payload:
   ok=False
  if len(hK)!=data_bytes:
   ok=False
  fork=hK
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e4=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e4-wlit*(t+1)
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
 elements=[];element_bases=[];kK=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kK+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kK))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+je/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+je\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 n2=((0,n,"base62",data_mode,n,8*len(jf),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jg,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nX,len(jf),len(rM),nZ,byte_pad,
  len(text),kL,nX,len(rM),len(i8),len(
  i8),len(text),line_size,data_mode,len(jf),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jg.encode()),tuple(i9.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jf)),("data_bytes",data_bytes),("lines",
  nX),("encoded_chars",len(rM)),("padding_count",nZ),(
  "text_bytes",len(text)))
 return{"total":total,"header":je,"preamble":je,
  "payload":hL,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  n2,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nZ,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":je,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nZ,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nZ,"archive_pad_bytes":nZ,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nX,len(rM),nZ,kL)
  ,"trailer_hex":(tuple(i8),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jf),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jf),"main_block":len
  (jf),"file_block":len(jf),"archive_block_bytes":len(
  jf)+len(i8),"dir_offset":len(jf),
  "dir_length":nX,"offsets":(len(jf),),"header_bytes":
  jf,"base62_text":text,"base62_data":payload,"base62_encoded":
  rM}
jV=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"" $%*+-./:")
def eo(payload,alphabet_mode,hJ,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 chars=[];i=0
 while i+1<len(data):
  value=data[i]*256+data[i+1];digits=[value%45,(value//45)%45,value//2025]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(jV[d]for d in digits);i+=2
 k8=len(chars);hT=0
 if i<len(data):
  digits=[data[i]%45,data[i]//45]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(jV[d]for d in digits);hT=2
 rM="".join(chars)
 if alphabet_mode=="space":
  groups=[rM[j:j+8]for j in range(0,len(rM),8)];rM=" ".join(groups)
  if groups:
   k8+=len(groups)-1
 raw=rM.encode()
 return raw,k8,hT
def a7(rM,alphabet_mode):
 try:
  text=rM.decode("ascii")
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
 if any(c not in jV for c in text):
  return None
 if len(text)%3==1:
  return None
 idx=[jV.index(c)for c in text];raw=bytearray()
 pP=len(idx)-(2 if len(idx)%3==2 else 0)
 for j in range(0,pP,3):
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
def iA(seq,line_size=64,alphabet_mode="primary",hJ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gC(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mN(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  op=(data_bits+7)//8;data_bytes=dict_bytes+op
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(op*8-data_bits)).to_bytes(op,"big")if op else b""
  else:
   sym=bytes(op)
  payload=dictionary+sym;byte_pad=op*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jg=(f"-----begin {member_name}-----")
  i9=(f"-----end {member_name}-----")
 else:
  jg=(f"-----BEGIN {member_name}-----")
  i9=(f"-----END {member_name}-----")
 jf=jg.encode()+eol;i8=i9.encode()+eol
 rM,kL,nZ=eo(payload,alphabet_mode,
  hJ,container_mode)
 if line_size:
  lines=[rM[i:i+line_size]for i in range(0,len(rM),line_size)]
 else:
  lines=[rM]if rM else[]
 nX=len(lines)
 qo=container_mode in("no_header_footer","header_footer_excluded")
 k6=b""if qo else jf
 k7=b""if qo else i8;body=b"".join(line+eol for line in lines)
 text=k6+body+k7
 split={"header":0 if qo else 8*len(jg),"header_crlf":0 if
  qo else 8*len(eol),"full_pair_chars":8*kL,
  "final_single_byte_chars":8*nZ,"encoded_line_crlfs":8*len(eol)*
  nX,"footer":0 if qo else 8*len(i9),"footer_crlf":
  0 if qo else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hL=data_bits;je=total-hL;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qo:
   if not raw.startswith(jf):
    ok=False
   raw=raw[len(jf):]
   if not raw.endswith(i8):
    ok=False
   raw=raw[:len(raw)-len(i8)]if i8 else raw
  if not eol:
   hk=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nX:
    ok=False
   hk=b"".join(rows)
  if hk!=rM:
   ok=False
  hK=a7(hk,alphabet_mode)
  if hK is None:
   ok=False;hK=b""
  if hK!=payload:
   ok=False
  if len(hK)!=data_bytes:
   ok=False
  fork=hK
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e4=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e4-wlit*(t+1)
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
 elements=[];element_bases=[];kK=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kK+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kK))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+je/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+je\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 n2=((0,n,"base45",data_mode,n,8*len(jf),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jg,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nX,len(jf),len(rM),nZ,byte_pad,
  len(text),kL,nX,rM.count(b" "),len(i8),len
  (i8),len(text),line_size,data_mode,len(jf),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jg.encode()),tuple(i9.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jf)),("data_bytes",data_bytes),("lines",
  nX),("encoded_chars",len(rM)),("final_single_byte_chars",
  nZ),("space_chars",rM.count(b" ")),("text_bytes",len(text))
  )
 return{"total":total,"header":je,"preamble":je,
  "payload":hL,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  n2,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nZ,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":je,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nZ,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nZ,"archive_pad_bytes":nZ,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nX,len(rM),nZ,kL)
  ,"trailer_hex":(tuple(i8),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jf),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jf),"main_block":len
  (jf),"file_block":len(jf),"archive_block_bytes":len(
  jf)+len(i8),"dir_offset":len(jf),
  "dir_length":nX,"offsets":(len(jf),),"header_bytes":
  jf,"base45_text":text,"space_chars":rM.count(b" "),
  "base45_data":payload,"base45_encoded":rM}
j1=("0123456789abcdefghijklmnopqrstu"
 "vwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ"".-:+=^!/*?&<>()[]{}@%$#")
def ir(payload,alphabet_mode,hJ,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 nZ=(-len(data))%4;padded=data+bytes(nZ);chars=[]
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
  chars.extend(j1[d]for d in digits)
 rM="".join(chars)
 if alphabet_mode=="space":
  groups=[rM[j:j+8]for j in range(0,len(rM),8)];rM=" ".join(groups)
 raw=rM.encode()
 return raw,len(raw),nZ
def bK(rM,alphabet_mode):
 try:
  text=rM.decode("ascii")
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
 if any(c not in j1 for c in text):
  return None
 if len(text)%5!=0:
  return None
 idx=[j1.index(c)for c in text];raw=bytearray()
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
def rh(seq,line_size=64,alphabet_mode="primary",hJ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gC(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mN(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  op=(data_bits+7)//8;data_bytes=dict_bytes+op
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(op*8-data_bits)).to_bytes(op,"big")if op else b""
  else:
   sym=bytes(op)
  payload=dictionary+sym;byte_pad=op*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jg=(f"-----begin {member_name}-----")
  i9=(f"-----end {member_name}-----")
 else:
  jg=(f"-----BEGIN {member_name}-----")
  i9=(f"-----END {member_name}-----")
 jf=jg.encode()+eol;i8=i9.encode()+eol
 rM,kL,nZ=ir(payload,alphabet_mode,
  hJ,container_mode)
 if line_size:
  lines=[rM[i:i+line_size]for i in range(0,len(rM),line_size)]
 else:
  lines=[rM]if rM else[]
 nX=len(lines)
 qo=container_mode in("no_header_footer","header_footer_excluded")
 k6=b""if qo else jf
 k7=b""if qo else i8;body=b"".join(line+eol for line in lines)
 text=k6+body+k7
 split={"header":0 if qo else 8*len(jg),"header_crlf":0 if
  qo else 8*len(eol),"encoded_chars":8*kL,
  "encoded_line_crlfs":8*len(eol)*nX,"footer":0 if qo else 8
  *len(i9),"footer_crlf":0 if qo else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hL=data_bits;je=total-hL;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qo:
   if not raw.startswith(jf):
    ok=False
   raw=raw[len(jf):]
   if not raw.endswith(i8):
    ok=False
   raw=raw[:len(raw)-len(i8)]if i8 else raw
  if not eol:
   hk=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nX:
    ok=False
   hk=b"".join(rows)
  if hk!=rM:
   ok=False
  hK=bK(hk,alphabet_mode)
  if hK is None:
   ok=False;hK=b""
  kU=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hK)<kU:
   ok=False
  if any(hK[kU:]):
   ok=False
  hK=hK[:kU]
  if alphabet_mode=="check":
   if len(hK)<4:
    ok=False;hK=b""
   else:
    body,chk=(hK[:-4],hK[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hK=body
  if hK!=payload:
   ok=False
  if len(hK)!=data_bytes:
   ok=False
  fork=hK
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e4=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e4-wlit*(t+1)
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
 elements=[];element_bases=[];kK=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kK+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kK))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+je/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+je\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 n2=((0,n,"z85",data_mode,n,8*len(jf),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jg,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nX,len(jf),len(rM),nZ,byte_pad,
  len(text),kL,nX,rM.count(b" "),len(i8),len
  (i8),len(text),line_size,data_mode,len(jf),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jg.encode()),tuple(i9.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jf)),("data_bytes",data_bytes),("lines",
  nX),("encoded_chars",len(rM)),("zero_pad_bytes",nZ),
  ("space_chars",rM.count(b" ")),("text_bytes",len(text)))
 return{"total":total,"header":je,"preamble":je,
  "payload":hL,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  n2,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nZ,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":je,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nZ,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nZ,"archive_pad_bytes":nZ,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nX,len(rM),nZ,kL)
  ,"trailer_hex":(tuple(i8),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jf),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jf),"main_block":len
  (jf),"file_block":len(jf),"archive_block_bytes":len(
  jf)+len(i8),"dir_offset":len(jf),
  "dir_length":nX,"offsets":(len(jf),),"header_bytes":
  jf,"z85_text":text,"space_chars":rM.count(b" "),
  "z85_data":payload,"z85_encoded":rM}
fa=("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789!#$%&()*+,./:;<=>?""@[]^_`{|}~\"")
def fd(mode):
 if mode=="rev_alpha":
  return fa[::-1]
 return fa
def bR(data,mode):
 alpha=fd(mode);b=0;n=0;c13=0;c14=0;pairs=0;chars=[]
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
def eu(payload,alphabet_mode,hJ,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 rM,stats=bR(data,alphabet_mode)
 if alphabet_mode=="space":
  groups=[rM[j:j+8]for j in range(0,len(rM),8)];rM=" ".join(groups)
 raw=rM.encode()
 return raw,len(raw),stats
def bc(rM,alphabet_mode):
 try:
  text=rM.decode("ascii")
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
 alpha=fd(alphabet_mode)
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
 back=bytes(raw);again,_stats=bR(back,alphabet_mode)
 if again!=text:
  return None
 return back
def iF(seq,line_size=64,alphabet_mode="primary",hJ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gC(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mN(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  op=(data_bits+7)//8;data_bytes=dict_bytes+op
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(op*8-data_bits)).to_bytes(op,"big")if op else b""
  else:
   sym=bytes(op)
  payload=dictionary+sym;byte_pad=op*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jg=(f"-----begin {member_name}-----")
  i9=(f"-----end {member_name}-----")
 else:
  jg=(f"-----BEGIN {member_name}-----")
  i9=(f"-----END {member_name}-----")
 jf=jg.encode()+eol;i8=i9.encode()+eol
 rM,kL,stats=eu(payload,alphabet_mode,
  hJ,container_mode)
 (rv,rw,pair_count,final_n,final_b,nZ)=stats
 if line_size:
  lines=[rM[i:i+line_size]for i in range(0,len(rM),line_size)]
 else:
  lines=[rM]if rM else[]
 nX=len(lines)
 qo=container_mode in("no_header_footer","header_footer_excluded")
 k6=b""if qo else jf
 k7=b""if qo else i8;body=b"".join(line+eol for line in lines)
 text=k6+body+k7
 split={"header":0 if qo else 8*len(jg),"header_crlf":0 if
  qo else 8*len(eol),"encoded_chars":8*kL,
  "encoded_line_crlfs":8*len(eol)*nX,"footer":0 if qo else 8
  *len(i9),"footer_crlf":0 if qo else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hL=data_bits;je=total-hL;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qo:
   if not raw.startswith(jf):
    ok=False
   raw=raw[len(jf):]
   if not raw.endswith(i8):
    ok=False
   raw=raw[:len(raw)-len(i8)]if i8 else raw
  if not eol:
   hk=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=nX:
    ok=False
   hk=b"".join(rows)
  if hk!=rM:
   ok=False
  hK=bc(hk,alphabet_mode)
  if hK is None:
   ok=False;hK=b""
  kU=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hK)!=kU:
   ok=False
  if alphabet_mode=="check":
   if len(hK)<4:
    ok=False;hK=b""
   else:
    body,chk=(hK[:-4],hK[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hK=body
  if hK!=payload:
   ok=False
  if len(hK)!=data_bytes:
   ok=False
  fork=hK
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e4=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e4-wlit*(t+1)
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
 elements=[];element_bases=[];kK=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kK+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kK))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+je/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+je\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 n2=((0,n,"base91",data_mode,n,8*len(jf),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jg,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nX,len(jf),len(rM),nZ,byte_pad,
  len(text),kL,nX,rM.count(b" "),len(i8),len
  (i8),len(text),line_size,data_mode,len(jf),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jg.encode()),tuple(i9.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jf)),("data_bytes",data_bytes),("lines",
  nX),("encoded_chars",len(rM)),("final_flush_chars",
  nZ),("space_chars",rM.count(b" ")),("text_bytes",len(text))
  ,("chunk13_count",rv),("chunk14_count",rw),("pair_count",
  pair_count),("final_n",final_n),("final_b",final_b))
 return{"total":total,"header":je,"preamble":je,
  "payload":hL,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  n2,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nZ,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":je,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nZ,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nZ,"archive_pad_bytes":nZ,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nX,len(rM),nZ,kL)
  ,"trailer_hex":(tuple(i8),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jf),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jf),"main_block":len
  (jf),"file_block":len(jf),"archive_block_bytes":len(
  jf)+len(i8),"dir_offset":len(jf),
  "dir_length":nX,"offsets":(len(jf),),"header_bytes":
  jf,"base91_text":text,"space_chars":rM.count(b" "),
  "base91_data":payload,"base91_encoded":rM}
def im(data,i,cur,limit,mode):
 b=data[i]
 if b in(32,9):
  if mode=="escape_ws"or i==len(data)-1:
   return 3
  nxt=im(data,i+1,cur+1,limit,mode)
  return 3 if cur+1+nxt>limit else 1
 if(33<=b<=60 or 62<=b<=126)and not(mode=="escape_dot_dash"and b in(46,45
  )):
  return 1
 return 3
def mB(data,i,cur,limit,mode):
 b=data[i];ln=im(data,i,cur,limit,mode)
 if ln==1:
  kind="litws"if b in(32,9)else"literal"
  return bytes([b]),kind
 fmt="=%02x"if mode=="lower_hex"else"=%02X";kind="escws"if b in(32,9)else"escaped"
 return(fmt%b).encode(),kind
def eD(data,mode,line_size,eol):
 limit=line_size-1 if line_size else 10**9;lines=[];cur=bytearray()
 counts={"literal":0,"escaped":0,"litws":0,"escws":0}
 for i in range(len(data)):
  while True:
   tok,kind=mB(data,i,len(cur),limit,mode)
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
def kg(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return eD(data,alphabet_mode,line_size,eol)
def dz(body,mode,line_size,eol,nA):
 if not body:
  return b""if not nA else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(nA):
   return None
  pt=[]
  for j,row in enumerate(rows):
   if line_size and len(row)>line_size:
    return None
   if j<len(rows)-1:
    if not row.endswith(b"="):
     return None
    rA=row[:-1]
   else:
    rA=row
   if rA[-1:]in(b" ",b"\t"):
    return None
   pt.append(rA)
 else:
  pt=[];pos=0
  for j,ln in enumerate(nA):
   rA=body[pos:pos+ln]
   if len(rA)!=ln:
    return None
   pos+=ln
   if j<len(nA)-1:
    if body[pos:pos+1]!=b"=":
     return None
    pos+=1
   if rA[-1:]in(b" ",b"\t"):
    return None
   pt.append(rA)
  if pos!=len(body):
   return None
 if[len(c)for c in pt]!=nA:
  return None
 text=b"".join(pt)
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
 back=bytes(out);again,_c,_s,_l=eD(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def sx(seq,line_size=76,alphabet_mode="primary",hJ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gC(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mN(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  op=(data_bits+7)//8;data_bytes=dict_bytes+op
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(op*8-data_bits)).to_bytes(op,"big")if op else b""
  else:
   sym=bytes(op)
  payload=dictionary+sym;byte_pad=op*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jg=(f"-----begin {member_name}-----")
  i9=(f"-----end {member_name}-----")
 else:
  jg=(f"-----BEGIN {member_name}-----")
  i9=(f"-----END {member_name}-----")
 jf=jg.encode()+eol;i8=i9.encode()+eol
 rM,kL,stats,lines=kg(payload,alphabet_mode,
  line_size,eol)
 (nC,nf,jm,iZ,nZ,j6,
  max_line_len,mean_line_len)=stats
 nX=len(lines)
 qo=container_mode in("no_header_footer","header_footer_excluded")
 k6=b""if qo else jf
 k7=b""if qo else i8;body=rM+(eol if lines else b"")
 text=k6+body+k7
 split={"header":0 if qo else 8*len(jg),"header_crlf":0 if
  qo else 8*len(eol),"literal_chars":8*nC,"escaped_triplets"
  :24*nf,"literal_space_tab":8*jm,"escaped_space_tab":24*
  iZ,"soft_breaks":8*nZ,"soft_break_crlfs":8*len(eol)*
  nZ,"final_crlf":8*len(eol)if lines else 0,"footer":0 if qo
  else 8*len(i9),"footer_crlf":0 if qo else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hL=data_bits;je=total-hL;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qo:
   if not raw.startswith(jf):
    ok=False
   raw=raw[len(jf):]
   if not raw.endswith(i8):
    ok=False
   raw=raw[:len(raw)-len(i8)]if i8 else raw
  hk=raw
  if hk!=body:
   ok=False
  hK=dz(hk,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if hK is None:
   ok=False;hK=b""
  kU=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hK)!=kU:
   ok=False
  if alphabet_mode=="check":
   if len(hK)<4:
    ok=False;hK=b""
   else:
    body,chk=(hK[:-4],hK[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hK=body
  if hK!=payload:
   ok=False
  if len(hK)!=data_bytes:
   ok=False
  fork=hK
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e4=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e4-wlit*(t+1)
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
 elements=[];element_bases=[];kK=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kK+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kK))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+je/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+je\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 n2=((0,n,"qp",data_mode,n,8*len(jf),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jg,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nX,len(jf),kL,nZ,byte_pad,len
  (text),kL,nX,jm,len(i8),len(
  i8),len(text),line_size,data_mode,len(jf),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jg.encode()),tuple(i9.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jf)),("data_bytes",data_bytes),("lines",
  nX),("encoded_chars",kL),("soft_breaks",nZ),(
  "literal_space_tab",jm),("text_bytes",len(text)),(
  "literal_count",nC),("escaped_count",nf),(
  "escaped_space_tab",iZ),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":je,"preamble":je,
  "payload":hL,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  n2,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nZ,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":je,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nZ,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nZ,"archive_pad_bytes":nZ,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nX,kL,nZ,kL),
  "trailer_hex":(tuple(i8),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jf),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jf),"main_block":len
  (jf),"file_block":len(jf),"archive_block_bytes":len(
  jf)+len(i8),"dir_offset":len(jf),
  "dir_length":nX,"offsets":(len(jf),),"header_bytes":
  jf,"qp_text":text,"space_chars":jm,"qp_data":payload,
  "qp_encoded":rM}
jZ=set(b"ABCDEFGHIJKLMNOPQRSTUVWXYZ"b"abcdefghijklmnopqrstuvwxyz"
 b"0123456789-._~")
oT=set(b"!$&'()*+,;=")
def gx(byte,mode):
 if mode=="escape_tilde"and byte==126:
  return False
 if byte in jZ:
  return True
 if mode=="subdelims"and byte in oT:
  return True
 if mode=="path"and byte in(47,58):
  return True
 return False
def kf(byte,mode):
 if mode=="form_plus"and byte==32:
  return b"+","plus"
 if gx(byte,mode):
  return bytes([byte]),"literal"
 fmt="%%%02x"if mode=="lower_hex"else"%%%02X"
 return(fmt%byte).encode(),"escaped"
def dy(data,mode,line_size,eol):
 lines=[];cur=bytearray();counts={"literal":0,"escaped":0,"space":0,"plus":0}
 for byte in data:
  tok,kind=kf(byte,mode)
  if line_size and cur and len(cur)+len(tok)>line_size:
   lines.append(bytes(cur));cur=bytearray()
  cur+=tok;counts[kind]+=1
  if kind=="plus":
   counts["literal"]+=1
  if byte==32:
   counts["space"]+=1
 if cur:
  lines.append(bytes(cur))
 nZ=len(lines)-1 if lines else 0;body=eol.join(lines)
 encoded_chars=sum(len(r)for r in lines);phys=[len(r)for r in lines]
 stats=(counts["literal"],counts["escaped"],counts["space"],counts["plus"
  ],nZ,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def il(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dy(data,alphabet_mode,line_size,eol)
def cR(body,mode,line_size,eol,nA):
 if not body:
  return b""if not nA else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(nA):
   return None
  pt=rows
 else:
  pt=[];pos=0
  for ln in nA:
   rA=body[pos:pos+ln]
   if len(rA)!=ln:
    return None
   pos+=ln;pt.append(rA)
  if pos!=len(body):
   return None
 if[len(c)for c in pt]!=nA:
  return None
 for row in pt:
  if line_size and len(row)>line_size:
   return None
  if row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pt)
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
  elif gx(c,mode):
   out.append(c);i+=1
  else:
   return None
 back=bytes(out);again,_c,_s,_l=dy(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def qC(seq,line_size=64,alphabet_mode="primary",hJ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gC(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mN(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  op=(data_bits+7)//8;data_bytes=dict_bytes+op
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(op*8-data_bits)).to_bytes(op,"big")if op else b""
  else:
   sym=bytes(op)
  payload=dictionary+sym;byte_pad=op*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jg=(f"-----begin {member_name}-----")
  i9=(f"-----end {member_name}-----")
 else:
  jg=(f"-----BEGIN {member_name}-----")
  i9=(f"-----END {member_name}-----")
 jf=jg.encode()+eol;i8=i9.encode()+eol
 rM,kL,stats,lines=il(payload,alphabet_mode,
  line_size,eol)
 (nC,nf,jm,iZ,nZ,j6,
  max_line_len,mean_line_len)=stats
 nX=len(lines)
 qo=container_mode in("no_header_footer","header_footer_excluded")
 k6=b""if qo else jf
 k7=b""if qo else i8;body=rM+(eol if lines else b"")
 text=k6+body+k7
 split={"header":0 if qo else 8*len(jg),"header_crlf":0 if
  qo else 8*len(eol),"literal_chars":8*nC,"percent_triplets"
  :24*nf,"line_crlfs":8*len(eol)*nZ,"final_crlf":8*len(eol)
  if lines else 0,"footer":0 if qo else 8*len(i9),
  "footer_crlf":0 if qo else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hL=data_bits;je=total-hL;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qo:
   if not raw.startswith(jf):
    ok=False
   raw=raw[len(jf):]
   if not raw.endswith(i8):
    ok=False
   raw=raw[:len(raw)-len(i8)]if i8 else raw
  hk=raw
  if hk!=body:
   ok=False
  hK=cR(hk,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if hK is None:
   ok=False;hK=b""
  kU=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hK)!=kU:
   ok=False
  if alphabet_mode=="check":
   if len(hK)<4:
    ok=False;hK=b""
   else:
    body,chk=(hK[:-4],hK[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hK=body
  if hK!=payload:
   ok=False
  if len(hK)!=data_bytes:
   ok=False
  fork=hK
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e4=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e4-wlit*(t+1)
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
 elements=[];element_bases=[];kK=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kK+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kK))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+je/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+je\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 n2=((0,n,"pct",data_mode,n,8*len(jf),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jg,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nX,len(jf),kL,nZ,byte_pad,len
  (text),kL,nX,jm,len(i8),len(
  i8),len(text),line_size,data_mode,len(jf),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jg.encode()),tuple(i9.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jf)),("data_bytes",data_bytes),("lines",
  nX),("encoded_chars",kL),("line_breaks",nZ),(
  "space_count",jm),("text_bytes",len(text)),("literal_count",
  nC),("escaped_count",nf),("plus_count",iZ),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len))
 return{"total":total,"header":je,"preamble":je,
  "payload":hL,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  n2,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nZ,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":je,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nZ,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nZ,"archive_pad_bytes":nZ,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nX,kL,nZ,kL),
  "trailer_hex":(tuple(i8),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jf),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jf),"main_block":len
  (jf),"file_block":len(jf),"archive_block_bytes":len(
  jf)+len(i8),"dir_offset":len(jf),
  "dir_length":nX,"offsets":(len(jf),),"header_bytes":
  jf,"pct_text":text,"space_chars":jm,"pct_data":
  payload,"pct_encoded":rM}
def gA(mode):
 if mode=="offset0200":
  return 0x200
 if mode=="basic":
  return 0
 return 0x100
def gz(data,mode):
 offset=gA(mode)
 return"".join(chr(offset+byte)for byte in data)
def eC(data,mode):
 mapped=gz(data,mode)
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
def cS(data,mode,line_size,eol):
 raw=eC(data,mode);mapped=gz(data,mode)
 basic=sum(1 for ch in mapped if ord(ch)<128);qr=len(mapped)-basic
 rX=raw.count(b"-");hm=raw.find(b"-")
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nZ=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(basic,qr,rX,hm,nZ,encoded_chars,max(
  phys)if phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def gy(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cS(data,alphabet_mode,line_size,eol)
def cd(body,mode,line_size,eol,nA):
 if not body:
  return b""if not nA else None
 pt=[];pos=0
 for idx,ln in enumerate(nA):
  rA=body[pos:pos+ln]
  if len(rA)!=ln:
   return None
  pos+=ln;pt.append(rA)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pt:
  if line_size and len(row)>line_size:
   return None
  if mode!="basic"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pt)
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
 offset=gA(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=cS(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def n5(seq,line_size=64,alphabet_mode="primary",hJ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gC(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mN(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  op=(data_bits+7)//8;data_bytes=dict_bytes+op
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(op*8-data_bits)).to_bytes(op,"big")if op else b""
  else:
   sym=bytes(op)
  payload=dictionary+sym;byte_pad=op*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jg=(f"-----begin {member_name}-----")
  i9=(f"-----end {member_name}-----")
 else:
  jg=(f"-----BEGIN {member_name}-----")
  i9=(f"-----END {member_name}-----")
 jf=jg.encode()+eol;i8=i9.encode()+eol
 rM,kL,stats,lines=gy(payload,alphabet_mode,
  line_size,eol)
 (nC,nf,jm,iZ,nZ,j6,
  max_line_len,mean_line_len)=stats
 nX=len(lines)
 qo=container_mode in("no_header_footer","header_footer_excluded")
 k6=b""if qo else jf
 k7=b""if qo else i8;body=rM+(eol if lines else b"")
 text=k6+body+k7
 split={"header":0 if qo else 8*len(jg),"header_crlf":0 if
  qo else 8*len(eol),"punycode_body_chars":8*(kL-
  jm),"delimiter_hyphens":8*jm,"line_crlfs":8*len(eol)*
  nZ,"final_crlf":8*len(eol)if lines else 0,"footer":0 if qo
  else 8*len(i9),"footer_crlf":0 if qo else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hL=data_bits;je=total-hL;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qo:
   if not raw.startswith(jf):
    ok=False
   raw=raw[len(jf):]
   if not raw.endswith(i8):
    ok=False
   raw=raw[:len(raw)-len(i8)]if i8 else raw
  hk=raw
  if hk!=body:
   ok=False
  hK=cd(hk,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if hK is None:
   ok=False;hK=b""
  kU=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hK)!=kU:
   ok=False
  if alphabet_mode=="check":
   if len(hK)<4:
    ok=False;hK=b""
   else:
    body,chk=(hK[:-4],hK[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hK=body
  if hK!=payload:
   ok=False
  if len(hK)!=data_bytes:
   ok=False
  fork=hK
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e4=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e4-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kK=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kK+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kK))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+je/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+je\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 n2=((0,n,"puny",data_mode,n,8*len(jf),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jg,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nX,len(jf),kL,nZ,byte_pad,len
  (text),kL,nX,jm,len(i8),len(
  i8),len(text),line_size,data_mode,len(jf),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jg.encode()),tuple(i9.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jf)),("data_bytes",data_bytes),("lines",
  nX),("encoded_chars",kL),("line_breaks",nZ),(
  "delimiter_hyphens",jm),("text_bytes",len(text)),(
  "basic_count",nC),("nonbasic_count",nf),(
  "first_hyphen_pos",iZ),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":je,"preamble":je,
  "payload":hL,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  n2,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nZ,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":je,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nZ,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nZ,"archive_pad_bytes":nZ,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nX,kL,nZ,kL),
  "trailer_hex":(tuple(i8),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jf),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jf),"main_block":len
  (jf),"file_block":len(jf),"archive_block_bytes":len(
  jf)+len(i8),"dir_offset":len(jf),
  "dir_length":nX,"offsets":(len(jf),),"header_bytes":
  jf,"puny_text":text,"hyphen_chars":jm,"puny_data":
  payload,"puny_encoded":rM}
def gL(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("basic","optional"):
  return 0
 return 0x100
def gK(data,mode):
 offset=gL(mode)
 return"".join(chr(offset+byte)for byte in data)
rm=set("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789'(),-./:? \t\r\n")
def gH(ch,mode):
 if mode=="optional":
  return ch in rm
 return ch.encode("utf-7")==ch.encode("ascii","ignore")and ord(ch)<128
def gJ(mapped):
 import base64 as _b64;out=bytearray();i=0
 while i<len(mapped):
  ch=mapped[i]
  if ch=="+":
   out+=b"+-";i+=1
  elif ch in rm:
   out+=ch.encode();i+=1
  else:
   j=i
   while j<len(mapped)and mapped[j]not in rm and mapped[j]!="+":
    j+=1
   raw=mapped[i:j].encode("utf-16-be")
   out+=b"+"+_b64.b64encode(raw).rstrip(b"=")+b"-";i=j
 return bytes(out)
def eI(data,mode):
 mapped=gK(data,mode)
 if mode=="optional":
  return gJ(mapped)
 raw=mapped.encode("utf-7")
 if mode=="imap":
  raw=raw.replace(b"/",b",")
 return raw
def kl(raw,mode):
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
def cZ(data,mode,line_size,eol):
 raw=eI(data,mode);mapped=gK(data,mode)
 direct=sum(1 for ch in mapped if gH(ch,mode));sM=len(mapped)-direct
 starts,terms=kl(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nZ=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(direct,sM,len(starts),starts[0]if starts else-1,nZ,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,len(terms),tuple(starts),tuple(terms))
 return body,encoded_chars,stats,lines
def gI(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cZ(data,alphabet_mode,line_size,eol)
def cl(body,mode,line_size,eol,nA):
 if not body:
  return b""if not nA else None
 pt=[];pos=0
 for idx,ln in enumerate(nA):
  rA=body[pos:pos+ln]
  if len(rA)!=ln:
   return None
  pos+=ln;pt.append(rA)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pt:
  if line_size and len(row)>line_size:
   return None
  if mode not in("basic","optional")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pt)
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
 offset=gL(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=cZ(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def oz(seq,line_size=64,alphabet_mode="primary",hJ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gC(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mN(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  op=(data_bits+7)//8;data_bytes=dict_bytes+op
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(op*8-data_bits)).to_bytes(op,"big")if op else b""
  else:
   sym=bytes(op)
  payload=dictionary+sym;byte_pad=op*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jg=(f"-----begin {member_name}-----")
  i9=(f"-----end {member_name}-----")
 else:
  jg=(f"-----BEGIN {member_name}-----")
  i9=(f"-----END {member_name}-----")
 jf=jg.encode()+eol;i8=i9.encode()+eol
 rM,kL,stats,lines=gI(payload,alphabet_mode,
  line_size,eol)
 (nC,nf,jm,iZ,nZ,j6,
  max_line_len,mean_line_len,mb,om,q5)=stats
 nX=len(lines)
 qo=container_mode in("no_header_footer","header_footer_excluded")
 k6=b""if qo else jf
 k7=b""if qo else i8;body=rM+(eol if lines else b"")
 text=k6+body+k7
 split={"header":0 if qo else 8*len(jg),"header_crlf":0 if
  qo else 8*len(eol),"utf7_body_chars":8*(kL-jm-
  mb),"shift_starts":8*jm,"shift_terminators":8*
  mb,"line_crlfs":8*len(eol)*nZ,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if qo else 8*len(i9),
  "footer_crlf":0 if qo else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hL=data_bits;je=total-hL;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qo:
   if not raw.startswith(jf):
    ok=False
   raw=raw[len(jf):]
   if not raw.endswith(i8):
    ok=False
   raw=raw[:len(raw)-len(i8)]if i8 else raw
  hk=raw
  if hk!=body:
   ok=False
  hK=cl(hk,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if hK is None:
   ok=False;hK=b""
  kU=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hK)!=kU:
   ok=False
  if alphabet_mode=="check":
   if len(hK)<4:
    ok=False;hK=b""
   else:
    body,chk=(hK[:-4],hK[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hK=body
  if hK!=payload:
   ok=False
  if len(hK)!=data_bytes:
   ok=False
  fork=hK
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e4=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e4-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kK=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kK+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kK))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+je/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+je\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 n2=((0,n,"utf7",data_mode,n,8*len(jf),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jg,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nX,len(jf),kL,nZ,byte_pad,len
  (text),kL,nX,jm,len(i8),len(
  i8),len(text),line_size,data_mode,len(jf),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jg.encode()),tuple(i9.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jf)),("data_bytes",data_bytes),("lines",
  nX),("encoded_chars",kL),("line_breaks",nZ),(
  "shift_starts",jm),("text_bytes",len(text)),("direct_count",
  nC),("shifted_count",nf),("first_shift_pos",iZ),
  ("max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "shift_terminators",mb),("shift_start_positions",om),(
  "shift_terminator_positions",q5))
 return{"total":total,"header":je,"preamble":je,
  "payload":hL,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  n2,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nZ,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":je,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nZ,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nZ,"archive_pad_bytes":nZ,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nX,kL,nZ,kL),
  "trailer_hex":(tuple(i8),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jf),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jf),"main_block":len
  (jf),"file_block":len(jf),"archive_block_bytes":len(
  jf)+len(i8),"dir_offset":len(jf),
  "dir_length":nX,"offsets":(len(jf),),"header_bytes":
  jf,"utf7_text":text,"shift_chars":jm,"utf7_data":
  payload,"utf7_encoded":rM}
def gG(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("xesc","chrprint"):
  return 0
 return 0x100
def gF(byte,mode):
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
def eH(data,mode):
 return"".join(gF(byte,mode)for byte in data).encode("ascii")
def kj(raw,mode):
 hexset=set(b"0123456789ABCDEFabcdef");dist=[0]*16;esc=0;first= -1;np=0;i=0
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
    np+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 mH=raw.count(92);u_count=raw.count(117)+raw.count(85)
 if mode=="chrprint":
  u_count=esc
 elif mode in("xesc","html"):
  u_count=0
 other=len(raw)-mH-u_count-np
 return(mH,u_count,esc,first,np,tuple(dist),other)
def cY(data,mode,line_size,eol):
 raw=eH(data,mode)
 (mH,u_count,esc,first,np,dist,other)=kj(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nZ=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(mH,u_count,esc,first,nZ,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,np,
  dist,other)
 return body,encoded_chars,stats,lines
def gE(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cY(data,alphabet_mode,line_size,eol)
def ck(body,mode,line_size,eol,nA):
 if not body:
  return b""if not nA else None
 pt=[];pos=0
 for idx,ln in enumerate(nA):
  rA=body[pos:pos+ln]
  if len(rA)!=ln:
   return None
  pos+=ln;pt.append(rA)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pt:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pt)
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
 back=bytes(out);again,_c,_s,_l=cY(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def ox(seq,line_size=64,alphabet_mode="primary",hJ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gC(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mN(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  op=(data_bits+7)//8;data_bytes=dict_bytes+op
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(op*8-data_bits)).to_bytes(op,"big")if op else b""
  else:
   sym=bytes(op)
  payload=dictionary+sym;byte_pad=op*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jg=(f"-----begin {member_name}-----")
  i9=(f"-----end {member_name}-----")
 else:
  jg=(f"-----BEGIN {member_name}-----")
  i9=(f"-----END {member_name}-----")
 jf=jg.encode()+eol;i8=i9.encode()+eol
 rM,kL,stats,lines=gE(payload,alphabet_mode,
  line_size,eol)
 (nC,nf,jm,iZ,nZ,j6,
  max_line_len,mean_line_len,mb,om,q5)=stats
 nX=len(lines)
 qo=container_mode in("no_header_footer","header_footer_excluded")
 k6=b""if qo else jf
 k7=b""if qo else i8;body=rM+(eol if lines else b"")
 text=k6+body+k7
 split={"header":0 if qo else 8*len(jg),"header_crlf":0 if
  qo else 8*len(eol),"backslash_chars":8*nC,"u_chars":8*
  nf,"hex_digit_chars":8*mb,"other_body_chars":8*q5,
  "line_crlfs":8*len(eol)*nZ,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if qo else 8*len(i9),"footer_crlf":0 if
  qo else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hL=data_bits;je=total-hL;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qo:
   if not raw.startswith(jf):
    ok=False
   raw=raw[len(jf):]
   if not raw.endswith(i8):
    ok=False
   raw=raw[:len(raw)-len(i8)]if i8 else raw
  hk=raw
  if hk!=body:
   ok=False
  hK=ck(hk,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if hK is None:
   ok=False;hK=b""
  kU=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hK)!=kU:
   ok=False
  if alphabet_mode=="check":
   if len(hK)<4:
    ok=False;hK=b""
   else:
    body,chk=(hK[:-4],hK[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hK=body
  if hK!=payload:
   ok=False
  if len(hK)!=data_bytes:
   ok=False
  fork=hK
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e4=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e4-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kK=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kK+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kK))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+je/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+je\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 n2=((0,n,"uesc",data_mode,n,8*len(jf),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jg,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nX,len(jf),kL,nZ,byte_pad,len
  (text),kL,nX,jm,len(i8),len(
  i8),len(text),line_size,data_mode,len(jf),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jg.encode()),tuple(i9.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jf)),("data_bytes",data_bytes),("lines",
  nX),("encoded_chars",kL),("line_breaks",nZ),(
  "escape_count",jm),("text_bytes",len(text)),("backslash_count"
  ,nC),("u_count",nf),("first_escape_pos",iZ),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",mb),("hex_digit_distribution",om),(
  "other_body_chars",q5))
 return{"total":total,"header":je,"preamble":je,
  "payload":hL,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  n2,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nZ,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":je,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nZ,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nZ,"archive_pad_bytes":nZ,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nX,kL,nZ,kL),
  "trailer_hex":(tuple(i8),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jf),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jf),"main_block":len
  (jf),"file_block":len(jf),"archive_block_bytes":len(
  jf)+len(i8),"dir_offset":len(jf),
  "dir_length":nX,"offsets":(len(jf),),"header_bytes":
  jf,"uesc_text":text,"escape_chars":jm,"uesc_data":
  payload,"uesc_encoded":rM}
def gq(byte,mode):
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
def ez(data,mode):
 return"".join(gq(byte,mode)for byte in data).encode("ascii")
def fj(mode):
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
def j8(raw,mode):
 dist=[0]*16;ent=0;first= -1;np=0;amp=0;hash_count=0;x_count=0;semi=0
 pat=fj(mode);i=0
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
     np+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-amp-hash_count-x_count-np-semi
 return(amp,hash_count,ent,first,np,tuple(dist),other,x_count,semi
  )
def cP(data,mode,line_size,eol):
 raw=ez(data,mode)
 (amp,hash_count,ent,first,np,dist,other,x_count,semi)=j8(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nZ=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(amp,hash_count,ent,first,nZ,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,np,dist,
  other,x_count,semi)
 return body,encoded_chars,stats,lines
def gp(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cP(data,alphabet_mode,line_size,eol)
def b9(body,mode,line_size,eol,nA):
 if not body:
  return b""if not nA else None
 pt=[];pos=0
 for idx,ln in enumerate(nA):
  rA=body[pos:pos+ln]
  if len(rA)!=ln:
   return None
  pos+=ln;pt.append(rA)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pt:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","css")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pt)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=fj(mode)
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
 back=bytes(out);again,_c,_s,_l=cP(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def no(seq,line_size=64,alphabet_mode="primary",hJ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gC(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mN(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  op=(data_bits+7)//8;data_bytes=dict_bytes+op
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(op*8-data_bits)).to_bytes(op,"big")if op else b""
  else:
   sym=bytes(op)
  payload=dictionary+sym;byte_pad=op*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jg=(f"-----begin {member_name}-----")
  i9=(f"-----end {member_name}-----")
 else:
  jg=(f"-----BEGIN {member_name}-----")
  i9=(f"-----END {member_name}-----")
 jf=jg.encode()+eol;i8=i9.encode()+eol
 rM,kL,stats,lines=gp(payload,alphabet_mode,
  line_size,eol)
 (nC,nf,jm,iZ,nZ,j6,
  max_line_len,mean_line_len,mb,om,q5,x_count,
  l4)=stats
 nX=len(lines)
 qo=container_mode in("no_header_footer","header_footer_excluded")
 k6=b""if qo else jf
 k7=b""if qo else i8;body=rM+(eol if lines else b"")
 text=k6+body+k7
 split={"header":0 if qo else 8*len(jg),"header_crlf":0 if
  qo else 8*len(eol),"ampersand_chars":8*nC,"hash_chars":8*
  nf,"x_chars":8*x_count,"hex_digit_chars":8*mb,
  "semicolon_chars":8*l4,"other_body_chars":8*q5,
  "line_crlfs":8*len(eol)*nZ,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if qo else 8*len(i9),"footer_crlf":0 if
  qo else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hL=data_bits;je=total-hL;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qo:
   if not raw.startswith(jf):
    ok=False
   raw=raw[len(jf):]
   if not raw.endswith(i8):
    ok=False
   raw=raw[:len(raw)-len(i8)]if i8 else raw
  hk=raw
  if hk!=body:
   ok=False
  hK=b9(hk,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if hK is None:
   ok=False;hK=b""
  kU=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hK)!=kU:
   ok=False
  if alphabet_mode=="check":
   if len(hK)<4:
    ok=False;hK=b""
   else:
    body,chk=(hK[:-4],hK[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hK=body
  if hK!=payload:
   ok=False
  if len(hK)!=data_bytes:
   ok=False
  fork=hK
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e4=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e4-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kK=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kK+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kK))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+je/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+je\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 n2=((0,n,"hent",data_mode,n,8*len(jf),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jg,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nX,len(jf),kL,nZ,byte_pad,len
  (text),kL,nX,jm,len(i8),len(
  i8),len(text),line_size,data_mode,len(jf),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jg.encode()),tuple(i9.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jf)),("data_bytes",data_bytes),("lines",
  nX),("encoded_chars",kL),("line_breaks",nZ),(
  "entity_count",jm),("text_bytes",len(text)),("ampersand_count"
  ,nC),("hash_count",nf),("first_entity_pos",iZ),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",mb),("hex_digit_distribution",om),(
  "other_body_chars",q5),("x_count",x_count),("semicolon_count",
  l4),("body_chars",kL))
 return{"total":total,"header":je,"preamble":je,
  "payload":hL,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  n2,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nZ,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":je,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nZ,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nZ,"archive_pad_bytes":nZ,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nX,kL,nZ,kL),
  "trailer_hex":(tuple(i8),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jf),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jf),"main_block":len
  (jf),"file_block":len(jf),"archive_block_bytes":len(
  jf)+len(i8),"dir_offset":len(jf),
  "dir_length":nX,"offsets":(len(jf),),"header_bytes":
  jf,"hent_text":text,"entity_chars":jm,"hent_data":
  payload,"hent_encoded":rM}
def ig(byte,mode):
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
def fe(data,mode):
 return"".join(ig(byte,mode)for byte in data).encode("ascii")
def go(mode):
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
def mv(raw,mode):
 dist=[0]*16;ent=0;first= -1;np=0;mH=0;r3=0;space=0
 pat=go(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);mH+=token.count(92);space+=token.count(32)
   digits=m.group(1);lead=len(digits)-len(digits.lstrip(b"0"));r3+=lead
   for c in digits:
    np+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-mH-np-space
 return(mH,r3,ent,first,np,tuple(dist),other,space,
  np-r3)
def dp(data,mode,line_size,eol):
 raw=fe(data,mode)
 (mH,r3,ent,first,np,dist,other,space,qN)=mv(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nZ=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(mH,r3,ent,first,nZ,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,np,
  dist,other,space,qN)
 return body,encoded_chars,stats,lines
def ie(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dp(data,alphabet_mode,line_size,eol)
def cM(body,mode,line_size,eol,nA):
 if not body:
  return b""if not nA else None
 pt=[];pos=0
 for idx,ln in enumerate(nA):
  rA=body[pos:pos+ln]
  if len(rA)!=ln:
   return None
  pos+=ln;pt.append(rA)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pt:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","minimal","hex4","hex5","hex6space")and row[-
   1:]in(b" ",b"\t"):
   return None
 text=b"".join(pt)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=go(mode)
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
 back=bytes(out);again,_c,_s,_l=dp(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def px(seq,line_size=64,alphabet_mode="primary",hJ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gC(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mN(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  op=(data_bits+7)//8;data_bytes=dict_bytes+op
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(op*8-data_bits)).to_bytes(op,"big")if op else b""
  else:
   sym=bytes(op)
  payload=dictionary+sym;byte_pad=op*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jg=(f"-----begin {member_name}-----")
  i9=(f"-----end {member_name}-----")
 else:
  jg=(f"-----BEGIN {member_name}-----")
  i9=(f"-----END {member_name}-----")
 jf=jg.encode()+eol;i8=i9.encode()+eol
 rM,kL,stats,lines=ie(payload,alphabet_mode,
  line_size,eol)
 (nC,nf,jm,iZ,nZ,j6,
  max_line_len,mean_line_len,mb,om,q5,x_count,
  l4)=stats
 nX=len(lines)
 qo=container_mode in("no_header_footer","header_footer_excluded")
 k6=b""if qo else jf
 k7=b""if qo else i8;body=rM+(eol if lines else b"")
 text=k6+body+k7
 split={"header":0 if qo else 8*len(jg),"header_crlf":0 if
  qo else 8*len(eol),"backslash_chars":8*nC,
  "leading_zero_hex_digit_chars":8*nf,"other_hex_digit_chars":8*
  l4,"space_chars":8*x_count,"other_body_chars":8*q5,
  "line_crlfs":8*len(eol)*nZ,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if qo else 8*len(i9),"footer_crlf":0 if
  qo else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hL=data_bits;je=total-hL;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qo:
   if not raw.startswith(jf):
    ok=False
   raw=raw[len(jf):]
   if not raw.endswith(i8):
    ok=False
   raw=raw[:len(raw)-len(i8)]if i8 else raw
  hk=raw
  if hk!=body:
   ok=False
  hK=cM(hk,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if hK is None:
   ok=False;hK=b""
  kU=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hK)!=kU:
   ok=False
  if alphabet_mode=="check":
   if len(hK)<4:
    ok=False;hK=b""
   else:
    body,chk=(hK[:-4],hK[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hK=body
  if hK!=payload:
   ok=False
  if len(hK)!=data_bytes:
   ok=False
  fork=hK
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e4=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e4-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kK=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kK+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kK))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+je/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+je\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 n2=((0,n,"css",data_mode,n,8*len(jf),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jg,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nX,len(jf),kL,nZ,byte_pad,len
  (text),kL,nX,jm,len(i8),len(
  i8),len(text),line_size,data_mode,len(jf),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jg.encode()),tuple(i9.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jf)),("data_bytes",data_bytes),("lines",
  nX),("encoded_chars",kL),("line_breaks",nZ),(
  "escape_count",jm),("text_bytes",len(text)),("backslash_count"
  ,nC),("leading_zero_hex_digit_count",nf),(
  "first_escape_pos",iZ),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",mb),(
  "hex_digit_distribution",om),("other_body_chars",q5),(
  "space_count",x_count),("other_hex_digit_count",l4),(
  "body_chars",kL))
 return{"total":total,"header":je,"preamble":je,
  "payload":hL,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  n2,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nZ,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":je,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nZ,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nZ,"archive_pad_bytes":nZ,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nX,kL,nZ,kL),
  "trailer_hex":(tuple(i8),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jf),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jf),"main_block":len
  (jf),"file_block":len(jf),"archive_block_bytes":len(
  jf)+len(i8),"dir_offset":len(jf),
  "dir_length":nX,"offsets":(len(jf),),"header_bytes":
  jf,"css_text":text,"escape_chars":jm,"css_data":
  payload,"css_encoded":rM}
def kc(byte,mode):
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
def gu(data,mode):
 return"".join(kc(byte,mode)for byte in data).encode("ascii")
def ij(mode):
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
def o6(raw,mode):
 dist=[0]*16;ent=0;first= -1;np=0;mH=0;u_count=0;brace=0;nh=0
 pat=ij(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);mH+=token.count(92);u_count+=token.count(117)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    nh+=1
   for c in digits:
    np+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-mH-u_count-brace-np
 return(mH,u_count,ent,first,np,tuple(dist),other,brace,
  nh)
def eA(data,mode,line_size,eol):
 raw=gu(data,mode)
 (mH,u_count,ent,first,np,dist,other,brace,nh)=o6(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nZ=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(mH,u_count,ent,first,nZ,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,np,
  dist,other,brace,nh)
 return body,encoded_chars,stats,lines
def kb(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return eA(data,alphabet_mode,line_size,eol)
def dw(body,mode,line_size,eol,nA):
 if not body:
  return b""if not nA else None
 pt=[];pos=0
 for idx,ln in enumerate(nA):
  rA=body[pos:pos+ln]
  if len(rA)!=ln:
   return None
  pos+=ln;pt.append(rA)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pt:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pt)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=ij(mode)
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
 back=bytes(out);again,_c,_s,_l=eA(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def r0(seq,line_size=64,alphabet_mode="primary",hJ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gC(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mN(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  op=(data_bits+7)//8;data_bytes=dict_bytes+op
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(op*8-data_bits)).to_bytes(op,"big")if op else b""
  else:
   sym=bytes(op)
  payload=dictionary+sym;byte_pad=op*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jg=(f"-----begin {member_name}-----")
  i9=(f"-----end {member_name}-----")
 else:
  jg=(f"-----BEGIN {member_name}-----")
  i9=(f"-----END {member_name}-----")
 jf=jg.encode()+eol;i8=i9.encode()+eol
 rM,kL,stats,lines=kb(payload,alphabet_mode,
  line_size,eol)
 (nC,nf,jm,iZ,nZ,j6,
  max_line_len,mean_line_len,mb,om,q5,x_count,
  l4)=stats
 nX=len(lines)
 qo=container_mode in("no_header_footer","header_footer_excluded")
 k6=b""if qo else jf
 k7=b""if qo else i8;body=rM+(eol if lines else b"")
 text=k6+body+k7
 split={"header":0 if qo else 8*len(jg),"header_crlf":0 if
  qo else 8*len(eol),"backslash_chars":8*nC,"u_chars":8*
  nf,"brace_chars":8*x_count,"hex_digit_chars":8*mb,
  "other_body_chars":8*q5,"line_crlfs":8*len(eol)*nZ,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if qo else 8*
  len(i9),"footer_crlf":0 if qo else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hL=data_bits;je=total-hL;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qo:
   if not raw.startswith(jf):
    ok=False
   raw=raw[len(jf):]
   if not raw.endswith(i8):
    ok=False
   raw=raw[:len(raw)-len(i8)]if i8 else raw
  hk=raw
  if hk!=body:
   ok=False
  hK=dw(hk,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if hK is None:
   ok=False;hK=b""
  kU=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hK)!=kU:
   ok=False
  if alphabet_mode=="check":
   if len(hK)<4:
    ok=False;hK=b""
   else:
    body,chk=(hK[:-4],hK[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hK=body
  if hK!=payload:
   ok=False
  if len(hK)!=data_bytes:
   ok=False
  fork=hK
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e4=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e4-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kK=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kK+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kK))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+je/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+je\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 n2=((0,n,"js",data_mode,n,8*len(jf),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jg,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nX,len(jf),kL,nZ,byte_pad,len
  (text),kL,nX,jm,len(i8),len(
  i8),len(text),line_size,data_mode,len(jf),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jg.encode()),tuple(i9.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jf)),("data_bytes",data_bytes),("lines",
  nX),("encoded_chars",kL),("line_breaks",nZ),(
  "escape_count",jm),("text_bytes",len(text)),("backslash_count"
  ,nC),("u_count",nf),("first_escape_pos",iZ),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",mb),("hex_digit_distribution",om),(
  "other_body_chars",q5),("brace_count",x_count),(
  "first_hex_digit_one_count",l4),("body_chars",kL))
 return{"total":total,"header":je,"preamble":je,
  "payload":hL,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  n2,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nZ,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":je,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nZ,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nZ,"archive_pad_bytes":nZ,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nX,kL,nZ,kL),
  "trailer_hex":(tuple(i8),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jf),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jf),"main_block":len
  (jf),"file_block":len(jf),"archive_block_bytes":len(
  jf)+len(i8),"dir_offset":len(jf),
  "dir_length":nX,"offsets":(len(jf),),"header_bytes":
  jf,"js_text":text,"escape_chars":jm,"js_data":payload
  ,"js_encoded":rM}
def fr(byte,mode):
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
def dF(data,mode):
 return"".join(fr(byte,mode)for byte in data).encode("ascii")
def eF(mode):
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
def io(raw,mode):
 dist=[0]*16;ent=0;first= -1;np=0;mH=0;x_count=0;brace=0;nh=0
 pat=eF(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);mH+=token.count(92);x_count+=token.count(120)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    nh+=1
   for c in digits:
    np+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-mH-x_count-brace-np
 return(mH,x_count,ent,first,np,tuple(dist),other,brace,
  nh)
def cf(data,mode,line_size,eol):
 raw=dF(data,mode)
 (mH,x_count,ent,first,np,dist,other,brace,nh)=io(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nZ=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(mH,x_count,ent,first,nZ,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,np,
  dist,other,brace,nh)
 return body,encoded_chars,stats,lines
def fq(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cf(data,alphabet_mode,line_size,eol)
def b0(body,mode,line_size,eol,nA):
 if not body:
  return b""if not nA else None
 pt=[];pos=0
 for idx,ln in enumerate(nA):
  rA=body[pos:pos+ln]
  if len(rA)!=ln:
   return None
  pos+=ln;pt.append(rA)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pt:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pt)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=eF(mode)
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
 back=bytes(out);again,_c,_s,_l=cf(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def lZ(seq,line_size=64,alphabet_mode="primary",hJ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gC(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mN(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  op=(data_bits+7)//8;data_bytes=dict_bytes+op
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(op*8-data_bits)).to_bytes(op,"big")if op else b""
  else:
   sym=bytes(op)
  payload=dictionary+sym;byte_pad=op*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jg=(f"-----begin {member_name}-----")
  i9=(f"-----end {member_name}-----")
 else:
  jg=(f"-----BEGIN {member_name}-----")
  i9=(f"-----END {member_name}-----")
 jf=jg.encode()+eol;i8=i9.encode()+eol
 rM,kL,stats,lines=fq(payload,alphabet_mode,
  line_size,eol)
 (nC,nf,jm,iZ,nZ,j6,
  max_line_len,mean_line_len,mb,om,q5,x_count,
  l4)=stats
 nX=len(lines)
 qo=container_mode in("no_header_footer","header_footer_excluded")
 k6=b""if qo else jf
 k7=b""if qo else i8;body=rM+(eol if lines else b"")
 text=k6+body+k7
 split={"header":0 if qo else 8*len(jg),"header_crlf":0 if
  qo else 8*len(eol),"backslash_chars":8*nC,"x_chars":8*
  nf,"brace_chars":8*x_count,"hex_digit_chars":8*mb,
  "other_body_chars":8*q5,"line_crlfs":8*len(eol)*nZ,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if qo else 8*
  len(i9),"footer_crlf":0 if qo else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hL=data_bits;je=total-hL;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qo:
   if not raw.startswith(jf):
    ok=False
   raw=raw[len(jf):]
   if not raw.endswith(i8):
    ok=False
   raw=raw[:len(raw)-len(i8)]if i8 else raw
  hk=raw
  if hk!=body:
   ok=False
  hK=b0(hk,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hK is None:
   ok=False;hK=b""
  kU=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hK)!=kU:
   ok=False
  if alphabet_mode=="check":
   if len(hK)<4:
    ok=False;hK=b""
   else:
    body,chk=(hK[:-4],hK[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hK=body
  if hK!=payload:
   ok=False
  if len(hK)!=data_bytes:
   ok=False
  fork=hK
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e4=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e4-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kK=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kK+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kK))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+je/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+je\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 n2=((0,n,"regex",data_mode,n,8*len(jf),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jg,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nX,len(jf),kL,nZ,byte_pad,len
  (text),kL,nX,jm,len(i8),len(
  i8),len(text),line_size,data_mode,len(jf),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jg.encode()),tuple(i9.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jf)),("data_bytes",data_bytes),("lines",
  nX),("encoded_chars",kL),("line_breaks",nZ),(
  "escape_count",jm),("text_bytes",len(text)),("backslash_count"
  ,nC),("x_count",nf),("first_escape_pos",iZ),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",mb),("hex_digit_distribution",om),(
  "other_body_chars",q5),("brace_count",x_count),(
  "first_hex_digit_one_count",l4),("body_chars",kL))
 return{"total":total,"header":je,"preamble":je,
  "payload":hL,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  n2,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nZ,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":je,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nZ,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nZ,"archive_pad_bytes":nZ,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nX,kL,nZ,kL),
  "trailer_hex":(tuple(i8),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jf),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jf),"main_block":len
  (jf),"file_block":len(jf),"archive_block_bytes":len(
  jf)+len(i8),"dir_offset":len(jf),
  "dir_length":nX,"offsets":(len(jf),),"header_bytes":
  jf,"regex_text":text,"escape_chars":jm,"regex_data":
  payload,"regex_encoded":rM}
eh={}
def rk(n):
 if n<0x80:
  return 1
 if n<0x4000:
  return 2
 if n<0x200000:
  return 3
 if n<0x10000000:
  return 4
 return min(9,5+(max(0,n.bit_length()-28)+7)//8)
def gh(packed_bytes,n,coder="lzma2",nV="identifiers",bcj
 =False,i1=False,files=1,folders=None,fM=None,
 hn=None):
 if folders is None:
  folders=1;fM=[packed_bytes];hn=[n]
 pack=(1+rk(0)+rk(folders)+1+sum(rk(x)for x in
  fM)+1+1+4*folders+1)
 if coder=="lzma1":
  g6=1+3+rk(5)+5
 elif coder=="copy":
  g6=1+1
 else:
  g6=1+1+rk(1)+1
 if bcj:
  g6+=1+4
 unpack=(1+1+rk(folders)+1+folders*(rk(2 if bcj else 1)+
  g6)+1+sum(rk(x)for x in hn)+(rk(n)if bcj
  else 0)+1+1+4*folders+1)
 if nV=="none":
  name_prop=0;name_bytes=0
 elif nV=="x":
  name_bytes=4;name_prop=1+rk(1+4*files)+1+4*files
 else:
  name_bytes=24;name_prop=1+rk(1+24*files)+1+24*files
 k1=(1+rk(files)+name_prop+(32 if i1 else 0)+1)
 total=1+1+pack+unpack+1+k1+1
 return{"bytes":total,"pack":pack,"unpack":unpack,"files":k1,
  "name_bytes":name_bytes,"name_prop":name_prop}
def jH(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,jO=False,qK=4,coder="lzma2",
 container_mode="primary",nV="identifiers",solid=None,bcj=False,
 i1=False):
 seq=list(seq);n=len(seq);distinct=gC(set(seq));v=len(distinct)
 wlit=max(1,mN(v))if v else 0
 m7=chunk_size if coder=="lzma2"else max(1,n)
 kD=[seq[i:i+m7]for i in range(0,n,m7)]if n else[];elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;dj=0
 lit_bits=rep_bits=exp_bits=0;uncomp_bits=0;dW=0;hI=0
 packed_bits=0;kK=0;decoded=[];ok=True;fM=[]
 for ci,chunk in enumerate(kD):
  base=ci*m7;m=len(chunk)
  if coder=="copy":
   payload=m*wlit;pad=(-payload)%8;je=0;counts["uncompressed_chunk"]+=1
   kK+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    kK))
   element_bases.append(payload)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   uncomp_bits+=payload;hI+=pad;packed_bits+=payload+pad
   fM.append((payload+pad)//8)
   per_chunk.append((ci,m,"copy","copy",0,je,payload,pad,0))
   decoded.extend(chunk)
   continue
  raw=[];i=0
  while i<m:
   ell,d=ke(chunk,i,window,max_len,overlap,jO)
   hh=ell<min_match
   if lazy and not hh and i+1<m:
    pH,_dn=ke(chunk,i+1,window,max_len,overlap,jO)
    if pH>=ell+1:
     hh=True
   if hh:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[1,1,1,1]if qK>0 else[];tokens=[];mc=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=2+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    p2=mN(ell)
    if qK>0 and arg in ring:
     slot=ring.index(arg);charge=4+p2;tkind="rep_match"
    else:
     slot= -1;charge=20+p2;tkind="explicit_match"
    if qK>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[qK:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   mc+=charge
  if coder=="lzma1":
   choice="lzma";je=0;payload=mc+32;pad=(-payload)%8;sJ=0
   reset="lzma1"
  else:
   hA=mc+32;qe=(-hA)%8;e8=m*wlit
   mf=(-e8)%8
   if 48+hA+qe<=24+e8+mf:
    choice="lzma"
   else:
    choice="uncompressed"
   sJ=(24+e8+mf-(48+hA+qe))
   if choice=="lzma":
    je=48;payload=hA;pad=qe;reset="dict+state+props"
   else:
    je=24;payload=e8;pad=mf;reset="uncompressed"
    sJ= -sJ
  chunk_headers+=je;hI+=pad;packed_bits+=je+payload+pad
  fM.append((je+payload+pad+8)//8 if solid==
   "nonsolid"else 0)
  counts[choice+"_chunk"]+=1
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   je,payload,pad,sJ))
  if choice=="lzma":
   dj+=mc;dW+=32
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1
    if tkind=="literal":
     lit_bits+=charge
    elif tkind=="rep_match":
     rep_bits+=charge
    else:
     exp_bits+=charge
    kK+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,kK))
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
   uncomp_bits+=payload;kK+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    kK))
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
 if solid=="nonsolid"and len(kD)>1:
  end_control=8*len(kD)
 packed_bits+=end_control;packed_bytes=packed_bits//8;files=1
 if solid in("solid","nonsolid"):
  files=max(1,-(-n//4096))if n else 1
 if solid=="nonsolid":
  meta=gh(packed_bytes,n,coder=coder,nV=nV,bcj=
   bcj,i1=i1,files=files,folders=len(kD)or 1,
   fM=fM or[0],hn=[len(c)for c in
   kD]or[0])
 else:
  meta=gh(packed_bytes,n,coder=coder,nV=nV,bcj=
   bcj,i1=i1,files=files)
 signature=256;fW=8*meta["bytes"]
 if container_mode=="encoded_header":
  rU=meta["bytes"];fP=24+8*rU+8
  enc=gh(fP//8,rU);na=1+enc["pack"]+enc["unpack"]+1
  fW=8*na+fP
  meta=dict(meta,bytes=na,encoded_header_packed=fP)
 elif container_mode=="no_signature":
  signature=0
 elif container_mode=="no_metadata":
  fW=0
 elif container_mode=="no_container":
  signature=0;fW=0
 ga=dj+uncomp_bits
 split={"signature":signature,"metadata":fW,"chunk_headers":
  chunk_headers,"tokens":ga,"end_marker":dW,
  "padding":hI,"end_control":end_control}
 total=sum(split.values());payload=ga+dW;header=total-payload
 fixed=total-ga
 if n:
  per=fixed/n
  for t in range(n):
   allocated[t]+=per
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(kD),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"packed_bits":packed_bits,"packed_bytes":
  packed_bytes,"metadata":meta,"lit_bits":lit_bits,"rep_bits":rep_bits,
  "exp_bits":exp_bits,"uncomp_bits":uncomp_bits,"files":files,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
eh={}
def fu(byte,mode):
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
def dG(data,mode):
 return"".join(fu(byte,mode)for byte in data).encode("ascii")
def eG(mode):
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
def ip(raw,mode):
 dist=[0]*16;ent=0;first= -1;np=0;dollar=0;quote=0;mH=0;u_count=0
 zero=0;one=0;pat=eG(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);mH+=token.count(92);u_count+=token.count(117)
   rest=token.replace(digits,b"",1);zero+=rest.count(48);one+=rest.count(49)
   for c in digits:
    np+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-mH-u_count-zero-one-np
 return(dollar,quote,mH,u_count,zero,one,ent,first,np,tuple
  (dist),other)
def cg(data,mode,line_size,eol):
 raw=dG(data,mode)
 (dollar,quote,mH,u_count,zero,one,ent,first,np,dist,other)\
  =ip(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 nZ=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,mH,u_count,zero,one,ent,first,nZ,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,np,dist,other)
 return body,encoded_chars,stats,lines
def ft(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cg(data,alphabet_mode,line_size,eol)
def b1(body,mode,line_size,eol,nA):
 if not body:
  return b""if not nA else None
 pt=[];pos=0
 for idx,ln in enumerate(nA):
  rA=body[pos:pos+ln]
  if len(rA)!=ln:
   return None
  pos+=ln;pt.append(rA)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pt:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pt)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=eG(mode)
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
 back=bytes(out);again,_c,_s,_l=cg(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def l6(seq,line_size=64,alphabet_mode="primary",hJ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gC(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mN(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  op=(data_bits+7)//8;data_bytes=dict_bytes+op
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(op*8-data_bits)).to_bytes(op,"big")if op else b""
  else:
   sym=bytes(op)
  payload=dictionary+sym;byte_pad=op*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jg=(f"-----begin {member_name}-----")
  i9=(f"-----end {member_name}-----")
 else:
  jg=(f"-----BEGIN {member_name}-----")
  i9=(f"-----END {member_name}-----")
 jf=jg.encode()+eol;i8=i9.encode()+eol
 rM,kL,stats,lines=ft(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,nC,u_count,zero_count,one_count,
  jm,iZ,nZ,j6,max_line_len,mean_line_len
  ,mb,om,q5)=stats
 nX=len(lines)
 qo=container_mode in("no_header_footer","header_footer_excluded")
 k6=b""if qo else jf
 k7=b""if qo else i8;body=rM+(eol if lines else b"")
 text=k6+body+k7
 split={"header":0 if qo else 8*len(jg),"header_crlf":0 if
  qo else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*nC,"u_chars":8*u_count,
  "zero_chars":8*zero_count,"one_chars":8*one_count,"hex_digit_chars":8*
  mb,"other_body_chars":8*q5,"line_crlfs":8*len(eol)*
  nZ,"final_crlf":8*len(eol)if lines else 0,"footer":0 if qo
  else 8*len(i9),"footer_crlf":0 if qo else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hL=data_bits;je=total-hL;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qo:
   if not raw.startswith(jf):
    ok=False
   raw=raw[len(jf):]
   if not raw.endswith(i8):
    ok=False
   raw=raw[:len(raw)-len(i8)]if i8 else raw
  hk=raw
  if hk!=body:
   ok=False
  hK=b1(hk,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hK is None:
   ok=False;hK=b""
  kU=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hK)!=kU:
   ok=False
  if alphabet_mode=="check":
   if len(hK)<4:
    ok=False;hK=b""
   else:
    body,chk=(hK[:-4],hK[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hK=body
  if hK!=payload:
   ok=False
  if len(hK)!=data_bytes:
   ok=False
  fork=hK
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e4=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e4-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kK=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kK+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kK))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+je/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+je\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 n2=((0,n,"shell",data_mode,n,8*len(jf),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jg,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nX,len(jf),kL,nZ,byte_pad,len
  (text),kL,nX,jm,len(i8),len(
  i8),len(text),line_size,data_mode,len(jf),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jg.encode()),tuple(i9.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jf)),("data_bytes",data_bytes),("lines",
  nX),("encoded_chars",kL),("line_breaks",nZ),(
  "escape_count",jm),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",nC)
  ,("u_count",u_count),("zero_count",zero_count),("one_count",one_count),
  ("first_escape_pos",iZ),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",mb),(
  "hex_digit_distribution",om),("other_body_chars",q5),(
  "body_chars",kL))
 return{"total":total,"header":je,"preamble":je,
  "payload":hL,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  n2,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nZ,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":je,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nZ,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nZ,"archive_pad_bytes":nZ,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nX,kL,nZ,kL),
  "trailer_hex":(tuple(i8),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jf),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jf),"main_block":len
  (jf),"file_block":len(jf),"archive_block_bytes":len(
  jf)+len(i8),"dir_offset":len(jf),
  "dir_length":nX,"offsets":(len(jf),),"header_bytes":
  jf,"shell_text":text,"escape_chars":jm,"shell_data":
  payload,"shell_encoded":rM}
gk=("primary","boundary","check","minimal","twodigit",
 "chrprint")
def fo(byte,mode):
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
def dx(data,mode):
 return"".join(fo(byte,mode)for byte in data).encode("ascii")
def eB(mode):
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
def ik(raw,mode):
 lT=mode in gk;dist=[0]*(8 if lT else 16);ent=0;first= -1
 dollar=0;quote=0;mH=0;u_count=0;x_count=0;jr=0;np=0
 pat=eB(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);mH+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if lT:
    jr+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    np+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-mH-u_count-x_count-jr-np
 return(dollar,quote,mH,u_count,x_count,jr,ent,first,
  np,tuple(dist),other)
def cb(data,mode,line_size,eol):
 raw=dx(data,mode)
 (dollar,quote,mH,u_count,x_count,jr,ent,first,np,
  dist,other)=ik(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=fo(byte,mode).encode("ascii")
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
 nZ=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,mH,u_count,x_count,jr,ent,first,
  nZ,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,np,dist,other)
 return body,encoded_chars,stats,lines
def fn(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cb(data,alphabet_mode,line_size,eol)
def bV(body,mode,line_size,eol,nA):
 if not body:
  return b""if not nA else None
 pt=[];pos=0
 for idx,ln in enumerate(nA):
  rA=body[pos:pos+ln]
  if len(rA)!=ln:
   return None
  pos+=ln;pt.append(rA)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pt:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pt)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=eB(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in gk:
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
 back=bytes(out);again,_c,_s,_l=cb(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def lS(seq,line_size=64,alphabet_mode="primary",hJ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gC(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mN(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  op=(data_bits+7)//8;data_bytes=dict_bytes+op
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(op*8-data_bits)).to_bytes(op,"big")if op else b""
  else:
   sym=bytes(op)
  payload=dictionary+sym;byte_pad=op*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jg=(f"-----begin {member_name}-----")
  i9=(f"-----end {member_name}-----")
 else:
  jg=(f"-----BEGIN {member_name}-----")
  i9=(f"-----END {member_name}-----")
 jf=jg.encode()+eol;i8=i9.encode()+eol
 rM,kL,stats,lines=fn(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,nC,u_count,x_count,octal_digit_count,
  jm,iZ,nZ,j6,max_line_len,mean_line_len
  ,mb,om,q5)=stats
 nX=len(lines)
 qo=container_mode in("no_header_footer","header_footer_excluded")
 k6=b""if qo else jf
 k7=b""if qo else i8;body=rM+(eol if lines else b"")
 text=k6+body+k7
 split={"header":0 if qo else 8*len(jg),"header_crlf":0 if
  qo else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*nC,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  mb,"other_body_chars":8*q5,"line_crlfs":8*len(eol)*
  nZ,"final_crlf":8*len(eol)if lines else 0,"footer":0 if qo
  else 8*len(i9),"footer_crlf":0 if qo else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hL=data_bits;je=total-hL;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qo:
   if not raw.startswith(jf):
    ok=False
   raw=raw[len(jf):]
   if not raw.endswith(i8):
    ok=False
   raw=raw[:len(raw)-len(i8)]if i8 else raw
  hk=raw
  if hk!=body:
   ok=False
  hK=bV(hk,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hK is None:
   ok=False;hK=b""
  kU=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hK)!=kU:
   ok=False
  if alphabet_mode=="check":
   if len(hK)<4:
    ok=False;hK=b""
   else:
    body,chk=(hK[:-4],hK[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hK=body
  if hK!=payload:
   ok=False
  if len(hK)!=data_bytes:
   ok=False
  fork=hK
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e4=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e4-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kK=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kK+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kK))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+je/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+je\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 n2=((0,n,"octal",data_mode,n,8*len(jf),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jg,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nX,len(jf),kL,nZ,byte_pad,len
  (text),kL,nX,jm,len(i8),len(
  i8),len(text),line_size,data_mode,len(jf),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jg.encode()),tuple(i9.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jf)),("data_bytes",data_bytes),("lines",
  nX),("encoded_chars",kL),("line_breaks",nZ),(
  "escape_count",jm),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",nC)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",iZ),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  mb),("digit_distribution",om),("other_body_chars",
  q5),("body_chars",kL))
 return{"total":total,"header":je,"preamble":je,
  "payload":hL,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  n2,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nZ,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":je,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nZ,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nZ,"archive_pad_bytes":nZ,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nX,kL,nZ,kL),
  "trailer_hex":(tuple(i8),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jf),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jf),"main_block":len
  (jf),"file_block":len(jf),"archive_block_bytes":len(
  jf)+len(i8),"dir_offset":len(jf),
  "dir_length":nX,"offsets":(len(jf),),"header_bytes":
  jf,"octal_text":text,"escape_chars":jm,"octal_data":
  payload,"octal_encoded":rM}
cI=("octalesc",)
def ii(byte,mode):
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
def fk(data,mode):
 return"".join(ii(byte,mode)for byte in data).encode("ascii")
def gr(mode):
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
def mz(raw,mode):
 lT=mode in cI;dist=[0]*(8 if lT else 16);ent=0
 first= -1;dollar=0;quote=0;mH=0;u_count=0;x_count=0;jr=0;np=0
 pat=gr(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);mH+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if lT:
    jr+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    np+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-mH-u_count-x_count-jr-np
 return(dollar,quote,mH,u_count,x_count,jr,ent,first,
  np,tuple(dist),other)
def du(data,mode,line_size,eol):
 raw=fk(data,mode)
 (dollar,quote,mH,u_count,x_count,jr,ent,first,np,
  dist,other)=mz(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=ii(byte,mode).encode("ascii")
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
 nZ=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,mH,u_count,x_count,jr,ent,first,
  nZ,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,np,dist,other)
 return body,encoded_chars,stats,lines
def ih(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return du(data,alphabet_mode,line_size,eol)
def cQ(body,mode,line_size,eol,nA):
 if not body:
  return b""if not nA else None
 pt=[];pos=0
 for idx,ln in enumerate(nA):
  rA=body[pos:pos+ln]
  if len(rA)!=ln:
   return None
  pos+=ln;pt.append(rA)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pt:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pt)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=gr(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in cI:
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
 back=bytes(out);again,_c,_s,_l=du(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def pS(seq,line_size=64,alphabet_mode="primary",hJ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gC(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mN(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  op=(data_bits+7)//8;data_bytes=dict_bytes+op
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(op*8-data_bits)).to_bytes(op,"big")if op else b""
  else:
   sym=bytes(op)
  payload=dictionary+sym;byte_pad=op*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jg=(f"-----begin {member_name}-----")
  i9=(f"-----end {member_name}-----")
 else:
  jg=(f"-----BEGIN {member_name}-----")
  i9=(f"-----END {member_name}-----")
 jf=jg.encode()+eol;i8=i9.encode()+eol
 rM,kL,stats,lines=ih(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,nC,u_count,x_count,octal_digit_count,
  jm,iZ,nZ,j6,max_line_len,mean_line_len
  ,mb,om,q5)=stats
 nX=len(lines)
 qo=container_mode in("no_header_footer","header_footer_excluded")
 k6=b""if qo else jf
 k7=b""if qo else i8;body=rM+(eol if lines else b"")
 text=k6+body+k7
 split={"header":0 if qo else 8*len(jg),"header_crlf":0 if
  qo else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*nC,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  mb,"other_body_chars":8*q5,"line_crlfs":8*len(eol)*
  nZ,"final_crlf":8*len(eol)if lines else 0,"footer":0 if qo
  else 8*len(i9),"footer_crlf":0 if qo else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hL=data_bits;je=total-hL;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qo:
   if not raw.startswith(jf):
    ok=False
   raw=raw[len(jf):]
   if not raw.endswith(i8):
    ok=False
   raw=raw[:len(raw)-len(i8)]if i8 else raw
  hk=raw
  if hk!=body:
   ok=False
  hK=cQ(hk,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if hK is None:
   ok=False;hK=b""
  kU=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hK)!=kU:
   ok=False
  if alphabet_mode=="check":
   if len(hK)<4:
    ok=False;hK=b""
   else:
    body,chk=(hK[:-4],hK[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hK=body
  if hK!=payload:
   ok=False
  if len(hK)!=data_bytes:
   ok=False
  fork=hK
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e4=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e4-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kK=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kK+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kK))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+je/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+je\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 n2=((0,n,"hex",data_mode,n,8*len(jf),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jg,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nX,len(jf),kL,nZ,byte_pad,len
  (text),kL,nX,jm,len(i8),len(
  i8),len(text),line_size,data_mode,len(jf),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jg.encode()),tuple(i9.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jf)),("data_bytes",data_bytes),("lines",
  nX),("encoded_chars",kL),("line_breaks",nZ),(
  "escape_count",jm),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",nC)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",iZ),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  mb),("digit_distribution",om),("other_body_chars",
  q5),("body_chars",kL))
 return{"total":total,"header":je,"preamble":je,
  "payload":hL,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  n2,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nZ,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":je,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nZ,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nZ,"archive_pad_bytes":nZ,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nX,kL,nZ,kL),
  "trailer_hex":(tuple(i8),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jf),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jf),"main_block":len
  (jf),"file_block":len(jf),"archive_block_bytes":len(
  jf)+len(i8),"dir_offset":len(jf),
  "dir_length":nX,"offsets":(len(jf),),"header_bytes":
  jf,"hex_text":text,"escape_chars":jm,"hex_data":
  payload,"hex_encoded":rM}
fb=("primary","boundary","check","minimal","prefix0b",
 "grouped","chrprint")
bz=("octalesc",)
def ex(byte,mode):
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
def cL(data,mode):
 return"".join(ex(byte,mode)for byte in data).encode("ascii")
def dn(mode):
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
def ev(m,mode):
 if mode=="grouped":
  return m.group(1)+m.group(2)
 return m.group(1)
def gm(raw,mode):
 iJ=mode in fb;lT=mode in bz
 if iJ:
  dist=[0]*2
 elif lT:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;b_count=0;one_count=0;mH=0;zero_count=0;x_count=0
 jr=0;np=0;gZ=0;pat=dn(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=ev(m,mode);b_count+=token.count(98)
   mH+=token.count(92);x_count+=token.count(120)
   if iJ:
    gZ+=len(digits);zero_count+=digits.count(48)
    one_count+=digits.count(49);dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif lT:
    jr+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    np+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-b_count-one_count-mH-zero_count-x_count-jr\
  -np
 return(b_count,one_count,mH,zero_count,x_count,jr,ent,
  first,np,tuple(dist),other,gZ)
def bS(data,mode,line_size,eol):
 raw=cL(data,mode)
 (b_count,one_count,mH,zero_count,x_count,jr,ent,first,
  np,dist,other,gZ)=gm(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=ex(byte,mode).encode("ascii")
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
 nZ=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(b_count,one_count,mH,zero_count,x_count,jr,ent,
  first,nZ,encoded_chars,max(phys)if phys else 0,round(sum(phys)/
  len(phys),12)if phys else 0.0,np,dist,other,gZ)
 return body,encoded_chars,stats,lines
def ew(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bS(data,alphabet_mode,line_size,eol)
def bA(body,mode,line_size,eol,nA):
 if not body:
  return b""if not nA else None
 pt=[];pos=0
 for idx,ln in enumerate(nA):
  rA=body[pos:pos+ln]
  if len(rA)!=ln:
   return None
  pos+=ln;pt.append(rA)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pt:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pt)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=dn(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=ev(m,mode)
   if mode in fb:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in bz:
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
 back=bytes(out);again,_c,_s,_l=bS(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def iI(seq,line_size=64,alphabet_mode="primary",hJ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gC(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mN(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  op=(data_bits+7)//8;data_bytes=dict_bytes+op
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(op*8-data_bits)).to_bytes(op,"big")if op else b""
  else:
   sym=bytes(op)
  payload=dictionary+sym;byte_pad=op*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jg=(f"-----begin {member_name}-----")
  i9=(f"-----end {member_name}-----")
 else:
  jg=(f"-----BEGIN {member_name}-----")
  i9=(f"-----END {member_name}-----")
 jf=jg.encode()+eol;i8=i9.encode()+eol
 rM,kL,stats,lines=ew(payload,alphabet_mode,
  line_size,eol)
 (b_count,one_count,nC,zero_count,x_count,octal_digit_count,
  jm,iZ,nZ,j6,max_line_len,mean_line_len
  ,mb,om,q5,binary_digit_count)=stats
 nX=len(lines)
 qo=container_mode in("no_header_footer","header_footer_excluded")
 k6=b""if qo else jf
 k7=b""if qo else i8;body=rM+(eol if lines else b"")
 text=k6+body+k7
 split={"header":0 if qo else 8*len(jg),"header_crlf":0 if
  qo else 8*len(eol),"b_chars":8*b_count,"one_bit_chars":8*
  one_count,"backslash_chars":8*nC,"zero_bit_chars":8*zero_count,
  "x_chars":8*x_count,"octal_digit_chars":8*octal_digit_count,
  "hex_digit_chars":8*mb,"other_body_chars":8*q5,
  "line_crlfs":8*len(eol)*nZ,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if qo else 8*len(i9),"footer_crlf":0 if
  qo else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hL=data_bits;je=total-hL;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qo:
   if not raw.startswith(jf):
    ok=False
   raw=raw[len(jf):]
   if not raw.endswith(i8):
    ok=False
   raw=raw[:len(raw)-len(i8)]if i8 else raw
  hk=raw
  if hk!=body:
   ok=False
  hK=bA(hk,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hK is None:
   ok=False;hK=b""
  kU=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hK)!=kU:
   ok=False
  if alphabet_mode=="check":
   if len(hK)<4:
    ok=False;hK=b""
   else:
    body,chk=(hK[:-4],hK[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hK=body
  if hK!=payload:
   ok=False
  if len(hK)!=data_bytes:
   ok=False
  fork=hK
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e4=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e4-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kK=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kK+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kK))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+je/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+je\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 n2=((0,n,"binary",data_mode,n,8*len(jf),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jg,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nX,len(jf),kL,nZ,byte_pad,len
  (text),kL,nX,jm,len(i8),len(
  i8),len(text),line_size,data_mode,len(jf),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jg.encode()),tuple(i9.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jf)),("data_bytes",data_bytes),("lines",
  nX),("encoded_chars",kL),("line_breaks",nZ),(
  "escape_count",jm),("text_bytes",len(text)),("b_count",b_count
  ),("one_count",one_count),("backslash_count",nC),("zero_count",
  zero_count),("x_count",x_count),("octal_digit_count",octal_digit_count)
  ,("first_escape_pos",iZ),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",mb),(
  "digit_distribution",om),("other_body_chars",q5),(
  "body_chars",kL),("binary_digit_count",binary_digit_count))
 return{"total":total,"header":je,"preamble":je,
  "payload":hL,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  n2,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nZ,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":je,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nZ,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nZ,"archive_pad_bytes":nZ,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nX,kL,nZ,kL),
  "trailer_hex":(tuple(i8),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jf),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jf),"main_block":len
  (jf),"file_block":len(jf),"archive_block_bytes":len(
  jf)+len(i8),"dir_offset":len(jf),
  "dir_length":nX,"offsets":(len(jf),),"header_bytes":
  jf,"binary_text":text,"escape_chars":jm,"binary_data"
  :payload,"binary_encoded":rM}
ed=("primary","boundary","check","minimal","chrprint")
bm=("primary","boundary","check","minimal","chrprint",
 "dent")
bg=("binesc",);bn=("octalesc",)
def dt(byte,mode):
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
def b7(data,mode):
 return"".join(dt(byte,mode)for byte in data).encode("ascii"
  )
def cN(mode):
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
def dq(m,mode):
 return m.group(1)
def ff(raw,mode):
 hd=mode in bm;iJ=mode in bg
 lT=mode in bn
 if hd:
  dist=[0]*10
 elif iJ:
  dist=[0]*2
 elif lT:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;d_count=0;decimal_digit_count=0;mH=0;binary_digit_count=0
 x_count=0;jr=0;np=0;pat=cN(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=dq(m,mode);d_count+=token.count(100)
   mH+=token.count(92);x_count+=token.count(120)
   if hd:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif iJ:
    binary_digit_count+=len(digits);dist[0]+=digits.count(48)
    dist[1]+=digits.count(49)
   elif lT:
    jr+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    np+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-d_count-decimal_digit_count-mH-binary_digit_count-x_count\
  -jr-np
 total_digit_count=decimal_digit_count+binary_digit_count+jr+np
 return(d_count,decimal_digit_count,mH,binary_digit_count,x_count,
  jr,ent,first,np,tuple(dist),other,total_digit_count)
def bB(data,mode,line_size,eol):
 raw=b7(data,mode)
 (d_count,decimal_digit_count,mH,binary_digit_count,x_count,
  jr,ent,first,np,dist,other,total_digit_count)=ff(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=dt(byte,mode).encode("ascii")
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
 nZ=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(d_count,decimal_digit_count,mH,binary_digit_count,x_count,
  jr,ent,first,nZ,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,np,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def dr(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bB(data,alphabet_mode,line_size,eol)
def bs(body,mode,line_size,eol,nA):
 if not body:
  return b""if not nA else None
 pt=[];pos=0
 for idx,ln in enumerate(nA):
  rA=body[pos:pos+ln]
  if len(rA)!=ln:
   return None
  pos+=ln;pt.append(rA)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pt:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pt)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=cN(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=dq(m,mode)
   if mode in ed:
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in bg:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in bn:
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
 back=bytes(out);again,_c,_s,_l=bB(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def hc(seq,line_size=64,alphabet_mode="primary",hJ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gC(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mN(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  op=(data_bits+7)//8;data_bytes=dict_bytes+op
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(op*8-data_bits)).to_bytes(op,"big")if op else b""
  else:
   sym=bytes(op)
  payload=dictionary+sym;byte_pad=op*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jg=(f"-----begin {member_name}-----")
  i9=(f"-----end {member_name}-----")
 else:
  jg=(f"-----BEGIN {member_name}-----")
  i9=(f"-----END {member_name}-----")
 jf=jg.encode()+eol;i8=i9.encode()+eol
 rM,kL,stats,lines=dr(payload,alphabet_mode,
  line_size,eol)
 (d_count,decimal_digit_count,nC,binary_digit_count,x_count,
  octal_digit_count,jm,iZ,nZ,j6,
  max_line_len,mean_line_len,mb,om,q5,
  total_digit_count)=stats
 nX=len(lines)
 qo=container_mode in("no_header_footer","header_footer_excluded")
 k6=b""if qo else jf
 k7=b""if qo else i8;body=rM+(eol if lines else b"")
 text=k6+body+k7
 split={"header":0 if qo else 8*len(jg),"header_crlf":0 if
  qo else 8*len(eol),"d_chars":8*d_count,"decimal_digit_chars":8*
  decimal_digit_count,"backslash_chars":8*nC,"binary_digit_chars":
  8*binary_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*mb,"other_body_chars":8*
  q5,"line_crlfs":8*len(eol)*nZ,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if qo else 8*len(i9),
  "footer_crlf":0 if qo else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hL=data_bits;je=total-hL;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qo:
   if not raw.startswith(jf):
    ok=False
   raw=raw[len(jf):]
   if not raw.endswith(i8):
    ok=False
   raw=raw[:len(raw)-len(i8)]if i8 else raw
  hk=raw
  if hk!=body:
   ok=False
  hK=bs(hk,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hK is None:
   ok=False;hK=b""
  kU=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hK)!=kU:
   ok=False
  if alphabet_mode=="check":
   if len(hK)<4:
    ok=False;hK=b""
   else:
    body,chk=(hK[:-4],hK[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hK=body
  if hK!=payload:
   ok=False
  if len(hK)!=data_bytes:
   ok=False
  fork=hK
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e4=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e4-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kK=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kK+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kK))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+je/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+je\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 n2=((0,n,"decimal",data_mode,n,8*len(jf),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jg,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nX,len(jf),kL,nZ,byte_pad,len
  (text),kL,nX,jm,len(i8),len(
  i8),len(text),line_size,data_mode,len(jf),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jg.encode()),tuple(i9.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jf)),("data_bytes",data_bytes),("lines",
  nX),("encoded_chars",kL),("line_breaks",nZ),(
  "escape_count",jm),("text_bytes",len(text)),("d_count",d_count
  ),("decimal_digit_count",decimal_digit_count),("backslash_count",
  nC),("binary_digit_count",binary_digit_count),("x_count",x_count
  ),("octal_digit_count",octal_digit_count),("first_escape_pos",
  iZ),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",mb),("digit_distribution",
  om),("other_body_chars",q5),("body_chars",kL),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":je,"preamble":je,
  "payload":hL,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  n2,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nZ,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":je,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nZ,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nZ,"archive_pad_bytes":nZ,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nX,kL,nZ,kL),
  "trailer_hex":(tuple(i8),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jf),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jf),"main_block":len
  (jf),"file_block":len(jf),"archive_block_bytes":len(
  jf)+len(i8),"dir_offset":len(jf),
  "dir_length":nX,"offsets":(len(jf),),"header_bytes":
  jf,"decimal_text":text,"escape_chars":jm,
  "decimal_data":payload,"decimal_encoded":rM}
el=("primary","boundary","check","minimal","chrprint")
bq=("primary","boundary","check","minimal","chrprint")
a4=("descesc","dent");bj=("binesc",)
br=("octalesc",)
def dH(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def cW(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def dJ(byte,mode):
 if mode=="minimal":
  return"\\t"+cW(byte)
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
  return"\\t"+dH(byte)
 return"\\t"+dH(byte)
def cj(data,mode):
 return"".join(dJ(byte,mode)for byte in data).encode("ascii"
  )
def cX(mode):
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
def b2(m,mode):
 return m.group(1)
def fw(raw,mode):
 hZ=mode in bq
 hd=mode in a4
 iJ=mode in bj;lT=mode in br
 if hZ:
  dist=[0]*3
 elif hd:
  dist=[0]*10
 elif iJ:
  dist=[0]*2
 elif lT:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;t_count=0;ternary_digit_count=0;mH=0;decimal_digit_count=0
 x_count=0;jr=0;np=0;pat=cX(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=b2(m,mode)
   t_count+=token.count(116);mH+=token.count(92);x_count+=token.count(120)
   if hZ:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif hd:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif iJ:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif lT:
    jr+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    np+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-t_count-ternary_digit_count-mH-decimal_digit_count\
  -x_count-jr-np
 total_digit_count=ternary_digit_count+decimal_digit_count+jr+np
 return(t_count,ternary_digit_count,mH,decimal_digit_count,x_count
  ,jr,ent,first,np,tuple(dist),other,total_digit_count)
def bJ(data,mode,line_size,eol):
 raw=cj(data,mode)
 (t_count,ternary_digit_count,mH,decimal_digit_count,x_count,
  jr,ent,first,np,dist,other,total_digit_count)=fw(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=dJ(byte,mode).encode("ascii")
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
 nZ=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(t_count,ternary_digit_count,mH,decimal_digit_count,x_count
  ,jr,ent,first,nZ,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,np,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def dI(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bJ(data,alphabet_mode,line_size,eol)
def bx(body,mode,line_size,eol,nA):
 if not body:
  return b""if not nA else None
 pt=[];pos=0
 for idx,ln in enumerate(nA):
  rA=body[pos:pos+ln]
  if len(rA)!=ln:
   return None
  pos+=ln;pt.append(rA)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pt:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pt)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=cX(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=b2(m,mode)
   if mode in el:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in bj:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in br:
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
 back=bytes(out);again,_c,_s,_l=bJ(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def hY(seq,line_size=64,alphabet_mode="primary",hJ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gC(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mN(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  op=(data_bits+7)//8;data_bytes=dict_bytes+op
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(op*8-data_bits)).to_bytes(op,"big")if op else b""
  else:
   sym=bytes(op)
  payload=dictionary+sym;byte_pad=op*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jg=(f"-----begin {member_name}-----")
  i9=(f"-----end {member_name}-----")
 else:
  jg=(f"-----BEGIN {member_name}-----")
  i9=(f"-----END {member_name}-----")
 jf=jg.encode()+eol;i8=i9.encode()+eol
 rM,kL,stats,lines=dI(payload,alphabet_mode,
  line_size,eol)
 (t_count,ternary_digit_count,nC,decimal_digit_count,x_count,
  octal_digit_count,jm,iZ,nZ,j6,
  max_line_len,mean_line_len,mb,om,q5,
  total_digit_count)=stats
 nX=len(lines)
 qo=container_mode in("no_header_footer","header_footer_excluded")
 k6=b""if qo else jf
 k7=b""if qo else i8;body=rM+(eol if lines else b"")
 text=k6+body+k7
 split={"header":0 if qo else 8*len(jg),"header_crlf":0 if
  qo else 8*len(eol),"t_chars":8*t_count,"ternary_digit_chars":8*
  ternary_digit_count,"backslash_chars":8*nC,"decimal_digit_chars"
  :8*decimal_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*mb,"other_body_chars":8*
  q5,"line_crlfs":8*len(eol)*nZ,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if qo else 8*len(i9),
  "footer_crlf":0 if qo else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hL=data_bits;je=total-hL;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qo:
   if not raw.startswith(jf):
    ok=False
   raw=raw[len(jf):]
   if not raw.endswith(i8):
    ok=False
   raw=raw[:len(raw)-len(i8)]if i8 else raw
  hk=raw
  if hk!=body:
   ok=False
  hK=bx(hk,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hK is None:
   ok=False;hK=b""
  kU=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hK)!=kU:
   ok=False
  if alphabet_mode=="check":
   if len(hK)<4:
    ok=False;hK=b""
   else:
    body,chk=(hK[:-4],hK[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hK=body
  if hK!=payload:
   ok=False
  if len(hK)!=data_bytes:
   ok=False
  fork=hK
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e4=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e4-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kK=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kK+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kK))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+je/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+je\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 n2=((0,n,"ternary",data_mode,n,8*len(jf),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jg,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nX,len(jf),kL,nZ,byte_pad,len
  (text),kL,nX,jm,len(i8),len(
  i8),len(text),line_size,data_mode,len(jf),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jg.encode()),tuple(i9.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jf)),("data_bytes",data_bytes),("lines",
  nX),("encoded_chars",kL),("line_breaks",nZ),(
  "escape_count",jm),("text_bytes",len(text)),("t_count",t_count
  ),("ternary_digit_count",ternary_digit_count),("backslash_count",
  nC),("decimal_digit_count",decimal_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  iZ),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",mb),("digit_distribution",
  om),("other_body_chars",q5),("body_chars",kL),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":je,"preamble":je,
  "payload":hL,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  n2,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nZ,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":je,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nZ,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nZ,"archive_pad_bytes":nZ,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nX,kL,nZ,kL),
  "trailer_hex":(tuple(i8),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jf),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jf),"main_block":len
  (jf),"file_block":len(jf),"archive_block_bytes":len(
  jf)+len(i8),"dir_offset":len(jf),
  "dir_length":nX,"offsets":(len(jf),),"header_bytes":
  jf,"ternary_text":text,"escape_chars":jm,
  "ternary_data":payload,"ternary_encoded":rM}
b6=("primary","boundary","check","minimal","chrprint")
aX=("primary","boundary","check","minimal",
 "chrprint")
aR=("ternesc",);aQ=("descesc","dent")
aV=("binesc",);aY=("octalesc",)
def bW(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def bG(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def aL(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def bY(byte,mode):
 if mode=="minimal":
  return"\\q"+bG(byte)
 if mode=="ternesc":
  return"\\t"+aL(byte)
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
  return"\\q"+bW(byte)
 return"\\q"+bW(byte)
def bv(data,mode):
 return"".join(bY(byte,mode)for byte in data).encode(
  "ascii")
def bH(mode):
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
def bl(m,mode):
 return m.group(1)
def cT(raw,mode):
 d7=mode in aX
 hZ=mode in aR
 hd=mode in aQ
 iJ=mode in aV
 lT=mode in aY
 if d7:
  dist=[0]*4
 elif hZ:
  dist=[0]*3
 elif hd:
  dist=[0]*10
 elif iJ:
  dist=[0]*2
 elif lT:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;q_count=0;quaternary_digit_count=0;mH=0;ternary_digit_count=0
 x_count=0;jr=0;np=0;pat=bH(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=bl(m,mode)
   q_count+=token.count(113);mH+=token.count(92);x_count+=token.count(120)
   if d7:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif hZ:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif hd:
    for c in digits:
     dist[c-48]+=1
   elif iJ:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif lT:
    jr+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    np+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-q_count-quaternary_digit_count-mH-ternary_digit_count\
  -x_count-jr-np
 total_digit_count=quaternary_digit_count+ternary_digit_count+jr\
  +np
 return(q_count,quaternary_digit_count,mH,ternary_digit_count,
  x_count,jr,ent,first,np,tuple(dist),other,
  total_digit_count)
def bf(data,mode,line_size,eol):
 raw=bv(data,mode)
 (q_count,quaternary_digit_count,mH,ternary_digit_count,x_count,
  jr,ent,first,np,dist,other,total_digit_count)=cT(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=bY(byte,mode).encode("ascii")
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
 nZ=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(q_count,quaternary_digit_count,mH,ternary_digit_count,
  x_count,jr,ent,first,nZ,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,np,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def bX(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bf(data,alphabet_mode,line_size,eol)
def a0(body,mode,line_size,eol,nA):
 if not body:
  return b""if not nA else None
 pt=[];pos=0
 for idx,ln in enumerate(nA):
  rA=body[pos:pos+ln]
  if len(rA)!=ln:
   return None
  pos+=ln;pt.append(rA)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pt:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pt)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=bH(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=bl(m,mode)
   if mode in b6:
    value=int(digits,4)
   elif mode in aR:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in aV:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in aY:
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
 back=bytes(out);again,_c,_s,_l=bf(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def d6(seq,line_size=64,alphabet_mode="primary",hJ
 ="primary",line_mode="crlf",label_mode="primary",container_mode=
 "primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gC(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mN(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  op=(data_bits+7)//8;data_bytes=dict_bytes+op
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(op*8-data_bits)).to_bytes(op,"big")if op else b""
  else:
   sym=bytes(op)
  payload=dictionary+sym;byte_pad=op*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jg=(f"-----begin {member_name}-----")
  i9=(f"-----end {member_name}-----")
 else:
  jg=(f"-----BEGIN {member_name}-----")
  i9=(f"-----END {member_name}-----")
 jf=jg.encode()+eol;i8=i9.encode()+eol
 rM,kL,stats,lines=bX(payload,alphabet_mode,
  line_size,eol)
 (q_count,quaternary_digit_count,nC,ternary_digit_count,x_count,
  octal_digit_count,jm,iZ,nZ,j6,
  max_line_len,mean_line_len,mb,om,q5,
  total_digit_count)=stats
 nX=len(lines)
 qo=container_mode in("no_header_footer","header_footer_excluded")
 k6=b""if qo else jf
 k7=b""if qo else i8;body=rM+(eol if lines else b"")
 text=k6+body+k7
 split={"header":0 if qo else 8*len(jg),"header_crlf":0 if
  qo else 8*len(eol),"q_chars":8*q_count,"quaternary_digit_chars":8
  *quaternary_digit_count,"backslash_chars":8*nC,
  "ternary_digit_chars":8*ternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*mb,
  "other_body_chars":8*q5,"line_crlfs":8*len(eol)*nZ,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if qo else 8*
  len(i9),"footer_crlf":0 if qo else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hL=data_bits;je=total-hL;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qo:
   if not raw.startswith(jf):
    ok=False
   raw=raw[len(jf):]
   if not raw.endswith(i8):
    ok=False
   raw=raw[:len(raw)-len(i8)]if i8 else raw
  hk=raw
  if hk!=body:
   ok=False
  hK=a0(hk,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if hK is None:
   ok=False;hK=b""
  kU=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hK)!=kU:
   ok=False
  if alphabet_mode=="check":
   if len(hK)<4:
    ok=False;hK=b""
   else:
    body,chk=(hK[:-4],hK[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hK=body
  if hK!=payload:
   ok=False
  if len(hK)!=data_bytes:
   ok=False
  fork=hK
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e4=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e4-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kK=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kK+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kK))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+je/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+je\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 n2=((0,n,"quaternary",data_mode,n,8*len(jf),8*data_bytes
  ,byte_pad,data_bytes),)
 header_vals=(jg,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nX,len(jf),kL,nZ,byte_pad,len
  (text),kL,nX,jm,len(i8),len(
  i8),len(text),line_size,data_mode,len(jf),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jg.encode()),tuple(i9.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jf)),("data_bytes",data_bytes),("lines",
  nX),("encoded_chars",kL),("line_breaks",nZ),(
  "escape_count",jm),("text_bytes",len(text)),("q_count",q_count
  ),("quaternary_digit_count",quaternary_digit_count),("backslash_count",
  nC),("ternary_digit_count",ternary_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  iZ),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",mb),("digit_distribution",
  om),("other_body_chars",q5),("body_chars",kL),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":je,"preamble":je,
  "payload":hL,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  n2,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nZ,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":je,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nZ,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nZ,"archive_pad_bytes":nZ,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nX,kL,nZ,kL),
  "trailer_hex":(tuple(i8),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jf),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jf),"main_block":len
  (jf),"file_block":len(jf),"archive_block_bytes":len(
  jf)+len(i8),"dir_offset":len(jf),
  "dir_length":nX,"offsets":(len(jf),),"header_bytes":
  jf,"quaternary_text":text,"escape_chars":jm,
  "quaternary_data":payload,"quaternary_encoded":rM}
ej=("primary","boundary","check","minimal","chrprint")
bo=("primary","boundary","check","minimal","chrprint")
aS=("quatesc",);a3=("ternesc",)
a2=("descesc","dent");bh=("binesc",)
bp=("octalesc",)
def dA(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def cU(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def aM(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def a1(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def dC(byte,mode):
 if mode=="minimal":
  return"\\5"+cU(byte)
 if mode=="quatesc":
  return"\\q"+aM(byte)
 if mode=="ternesc":
  return"\\t"+a1(byte)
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
  return"\\5"+dA(byte)
 return"\\5"+dA(byte)
def ce(data,mode):
 return"".join(dC(byte,mode)for byte in data).encode("ascii"
  )
def cV(mode):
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
def bZ(m,mode):
 return m.group(1)
def fp(raw,mode):
 hO=mode in bo
 d7=mode in aS
 hZ=mode in a3
 hd=mode in a2
 iJ=mode in bh;lT=mode in bp
 if hO:
  dist=[0]*5
 elif d7:
  dist=[0]*4
 elif hZ:
  dist=[0]*3
 elif hd:
  dist=[0]*10
 elif iJ:
  dist=[0]*2
 elif lT:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;five_count=0;senary_digit_count=0;mH=0
 quaternary_digit_count=0;x_count=0;jr=0;np=0
 pat=cV(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=bZ(m,mode)
   if hO:
    five_count+=token.count(53)
   mH+=token.count(92);x_count+=token.count(120)
   if hO:
    senary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif d7:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif hZ:
    for c in digits:
     dist[c-48]+=1
   elif hd:
    for c in digits:
     dist[c-48]+=1
   elif iJ:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif lT:
    jr+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    np+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-five_count-senary_digit_count-mH-quaternary_digit_count\
  -x_count-jr-np
 total_digit_count=senary_digit_count+quaternary_digit_count+jr+np
 return(five_count,senary_digit_count,mH,quaternary_digit_count,
  x_count,jr,ent,first,np,tuple(dist),other,
  total_digit_count)
def bI(data,mode,line_size,eol):
 raw=ce(data,mode)
 (five_count,senary_digit_count,mH,quaternary_digit_count,x_count,
  jr,ent,first,np,dist,other,total_digit_count)=fp(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=dC(byte,mode).encode("ascii")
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
 nZ=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(five_count,senary_digit_count,mH,quaternary_digit_count,
  x_count,jr,ent,first,nZ,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,np,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def dB(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bI(data,alphabet_mode,line_size,eol)
def bw(body,mode,line_size,eol,nA):
 if not body:
  return b""if not nA else None
 pt=[];pos=0
 for idx,ln in enumerate(nA):
  rA=body[pos:pos+ln]
  if len(rA)!=ln:
   return None
  pos+=ln;pt.append(rA)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pt:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pt)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=cV(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=bZ(m,mode)
   if mode in ej:
    value=int(digits,5)
   elif mode in aS:
    value=int(digits,4)
   elif mode in a3:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in bh:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in bp:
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
 back=bytes(out);again,_c,_s,_l=bI(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def hN(seq,line_size=64,alphabet_mode="primary",hJ=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gC(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mN(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  op=(data_bits+7)//8;data_bytes=dict_bytes+op
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(op*8-data_bits)).to_bytes(op,"big")if op else b""
  else:
   sym=bytes(op)
  payload=dictionary+sym;byte_pad=op*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jg=(f"-----begin {member_name}-----")
  i9=(f"-----end {member_name}-----")
 else:
  jg=(f"-----BEGIN {member_name}-----")
  i9=(f"-----END {member_name}-----")
 jf=jg.encode()+eol;i8=i9.encode()+eol
 rM,kL,stats,lines=dB(payload,alphabet_mode,
  line_size,eol)
 (five_count,senary_digit_count,nC,quaternary_digit_count,x_count,
  octal_digit_count,jm,iZ,nZ,j6,
  max_line_len,mean_line_len,mb,om,q5,
  total_digit_count)=stats
 nX=len(lines)
 qo=container_mode in("no_header_footer","header_footer_excluded")
 k6=b""if qo else jf
 k7=b""if qo else i8;body=rM+(eol if lines else b"")
 text=k6+body+k7
 split={"header":0 if qo else 8*len(jg),"header_crlf":0 if
  qo else 8*len(eol),"five_chars":8*five_count,"senary_digit_chars"
  :8*senary_digit_count,"backslash_chars":8*nC,
  "quaternary_digit_chars":8*quaternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*mb,
  "other_body_chars":8*q5,"line_crlfs":8*len(eol)*nZ,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if qo else 8*
  len(i9),"footer_crlf":0 if qo else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hL=data_bits;je=total-hL;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qo:
   if not raw.startswith(jf):
    ok=False
   raw=raw[len(jf):]
   if not raw.endswith(i8):
    ok=False
   raw=raw[:len(raw)-len(i8)]if i8 else raw
  hk=raw
  if hk!=body:
   ok=False
  hK=bw(hk,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hK is None:
   ok=False;hK=b""
  kU=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hK)!=kU:
   ok=False
  if alphabet_mode=="check":
   if len(hK)<4:
    ok=False;hK=b""
   else:
    body,chk=(hK[:-4],hK[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hK=body
  if hK!=payload:
   ok=False
  if len(hK)!=data_bytes:
   ok=False
  fork=hK
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e4=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e4-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kK=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kK+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kK))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+je/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+je\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 n2=((0,n,"quinary",data_mode,n,8*len(jf),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jg,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nX,len(jf),kL,nZ,byte_pad,len
  (text),kL,nX,jm,len(i8),len(
  i8),len(text),line_size,data_mode,len(jf),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jg.encode()),tuple(i9.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jf)),("data_bytes",data_bytes),("lines",
  nX),("encoded_chars",kL),("line_breaks",nZ),(
  "escape_count",jm),("text_bytes",len(text)),("five_count",
  five_count),("senary_digit_count",senary_digit_count),(
  "backslash_count",nC),("quaternary_digit_count",
  quaternary_digit_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",iZ),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  mb),("digit_distribution",om),("other_body_chars",
  q5),("body_chars",kL),("total_digit_count",
  total_digit_count))
 return{"total":total,"header":je,"preamble":je,
  "payload":hL,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  n2,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nZ,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":je,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nZ,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nZ,"archive_pad_bytes":nZ,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nX,kL,nZ,kL),
  "trailer_hex":(tuple(i8),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jf),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jf),"main_block":len
  (jf),"file_block":len(jf),"archive_block_bytes":len(
  jf)+len(i8),"dir_offset":len(jf),
  "dir_length":nX,"offsets":(len(jf),),"header_bytes":
  jf,"quinary_text":text,"escape_chars":jm,
  "quinary_data":payload,"quinary_encoded":rM}
bQ=("primary","boundary","check","minimal","chrprint")
aT=("primary","boundary","check","minimal",
 "chrprint")
ah=("icosihenesc",)
aG=("icosaesc",);af=("enneaesc",)
ao=("octaesc",)
ag=("heptaesc",)
an=("hexaesc",)
ai=("pentaesc",)
aj=("tetraesc",);ax=("triesc",)
av=("duoesc",);aB=("unesc",)
aO=("nonesc",);aA=("octesc",)
aw=("septesc",);aP=("senesc",)
aH=("quinesc",);ap=("quatesc",)
aI=("ternesc",);aF=("descesc","dent")
aN=("binesc",);aU=("octalesc",)
def bC(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJKL"[v%22]);v//=22
 return"".join(reversed(out))
def bt(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append("0123456789ABCDEFGHIJKL"[v%22]);v//=22
 return"".join(reversed(out))
def ac(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJK"[v%21]);v//=21
 return"".join(reversed(out))
def aC(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJ"[v%20]);v//=20
 return"".join(reversed(out))
def aa(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHI"[v%19]);v//=19
 return"".join(reversed(out))
def al(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGH"[v%18]);v//=18
 return"".join(reversed(out))
def ab(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFG"[v%17]);v//=17
 return"".join(reversed(out))
def ak(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEF"[v%16]);v//=16
 return"".join(reversed(out))
def ad(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789ABCDE"[v%15]);v//=15
 return"".join(reversed(out))
def ae(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789ABCD"[v%14]);v//=14
 return"".join(reversed(out))
def au(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789ABC"[v%13]);v//=13
 return"".join(reversed(out))
def aq(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789AB"[v%12]);v//=12
 return"".join(reversed(out))
def az(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789A"[v%11]);v//=11
 return"".join(reversed(out))
def aJ(byte):
 out=[];v=byte
 for _ in range(3):
  out.append(str(v%9));v//=9
 return"".join(reversed(out))
def ay(byte):
 out=[];v=byte
 for _ in range(3):
  out.append(str(v%8));v//=8
 return"".join(reversed(out))
def at(byte):
 out=[];v=byte
 for _ in range(3):
  out.append(str(v%7));v//=7
 return"".join(reversed(out))
def aK(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%6));v//=6
 return"".join(reversed(out))
def aD(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def am(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def aE(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def bE(byte,mode):
 if mode=="minimal":
  return"\\v"+bt(byte)
 if mode=="icosihenesc":
  return"\\w"+ac(byte)
 if mode=="icosaesc":
  return"\\i"+aC(byte)
 if mode=="enneaesc":
  return"\\n"+aa(byte)
 if mode=="octaesc":
  return"\\o"+al(byte)
 if mode=="heptaesc":
  return"\\e"+ab(byte)
 if mode=="hexaesc":
  return"\\h"+ak(byte)
 if mode=="pentaesc":
  return"\\p"+ad(byte)
 if mode=="tetraesc":
  return"\\q"+ae(byte)
 if mode=="triesc":
  return"\\t"+au(byte)
 if mode=="duoesc":
  return"\\d"+aq(byte)
 if mode=="unesc":
  return"\\u"+az(byte)
 if mode=="nonesc":
  return"\\9"+aJ(byte)
 if mode=="octesc":
  return"\\8"+ay(byte)
 if mode=="septesc":
  return"\\7"+at(byte)
 if mode=="senesc":
  return"\\6"+aK(byte)
 if mode=="quinesc":
  return"\\5"+aD(byte)
 if mode=="quatesc":
  return"\\q"+am(byte)
 if mode=="ternesc":
  return"\\t"+aE(byte)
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
  return"\\v"+bC(byte)
 return"\\v"+bC(byte)
def bk(data,mode):
 return"".join(bE(byte,mode)for byte in data).encode(
  "ascii")
def bu(mode):
 if mode=="minimal":
  return re.compile(rb"\\v(0|[1-9ABCDEFGHIJKL][0-9ABCDEFGHIJKL]{0,1})")
 if mode=="icosihenesc":
  return re.compile(rb"\\w([0-9ABCDEFGHIJK]{2})")
 if mode=="icosaesc":
  return re.compile(rb"\\i([0-9ABCDEFGHIJ]{2})")
 if mode=="enneaesc":
  return re.compile(rb"\\n([0-9ABCDEFGHI]{2})")
 if mode=="octaesc":
  return re.compile(rb"\\o([0-9ABCDEFGH]{2})")
 if mode=="heptaesc":
  return re.compile(rb"\\e([0-9ABCDEFG]{2})")
 if mode=="hexaesc":
  return re.compile(rb"\\h([0-9ABCDEF]{2})")
 if mode=="pentaesc":
  return re.compile(rb"\\p([0-9ABCDE]{3})")
 if mode=="tetraesc":
  return re.compile(rb"\\q([0-9ABCD]{3})")
 if mode=="triesc":
  return re.compile(rb"\\t([0-9ABC]{3})")
 if mode=="duoesc":
  return re.compile(rb"\\d([0-9AB]{3})")
 if mode=="unesc":
  return re.compile(rb"\\u([0-9A]{3})")
 if mode=="nonesc":
  return re.compile(rb"\\9([0-8]{3})")
 if mode=="octesc":
  return re.compile(rb"\\8([0-7]{3})")
 if mode=="septesc":
  return re.compile(rb"\\7([0-6]{3})")
 if mode=="senesc":
  return re.compile(rb"\\6([0-5]{4})")
 if mode=="quinesc":
  return re.compile(rb"\\5([0-4]{4})")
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
 return re.compile(rb"\\v([0-9ABCDEFGHIJKL]{2})")
def be(m,mode):
 return m.group(1)
def ca(raw,mode):
 db=mode in aT
 dc=mode in ah
 hs=mode in aG
 c5=mode in af
 d0=mode in ao
 c7=mode in ag
 dY=mode in an
 df=mode in ai
 di=mode in aj
 e5=mode in ax
 eR=mode in av
 gd=mode in aB
 jq=mode in aO
 fY=mode in aA
 e2=mode in aw
 jE=mode in aP
 hO=mode in aH
 d7=mode in ap
 hZ=mode in aI
 hd=mode in aF
 iJ=mode in aN
 lT=mode in aU
 if db:
  dist=[0]*22
 elif dc:
  dist=[0]*21
 elif hs:
  dist=[0]*20
 elif c5:
  dist=[0]*19
 elif d0:
  dist=[0]*18
 elif c7:
  dist=[0]*17
 elif dY:
  dist=[0]*16
 elif df:
  dist=[0]*15
 elif di:
  dist=[0]*14
 elif e5:
  dist=[0]*13
 elif eR:
  dist=[0]*12
 elif gd:
  dist=[0]*11
 elif jq:
  dist=[0]*9
 elif fY:
  dist=[0]*8
 elif e2:
  dist=[0]*7
 elif jE:
  dist=[0]*6
 elif hO:
  dist=[0]*5
 elif d7:
  dist=[0]*4
 elif hZ:
  dist=[0]*3
 elif hd:
  dist=[0]*10
 elif iJ:
  dist=[0]*2
 elif lT:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;v_count=0;icosididary_digit_count=0;mH=0
 icosihenary_digit_count=0;x_count=0;jr=0;np=0
 pat=bu(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=be(m,mode)
   if db:
    v_count+=token.count(118)
   mH+=token.count(92);x_count+=token.count(120)
   if db:
    icosididary_digit_count+=len(digits)
    for c in digits:
     dist[21 if c==76 else 20 if c==75 else 19 if c==74 else 18 if c==73
      else 17 if c==72 else 16 if c==71 else 15 if c==70 else 14 if c==69
      else 13 if c==68 else 12 if c==67 else 11 if c==66 else 10 if c==65
      else c-48]+=1
   elif dc:
    icosihenary_digit_count+=len(digits)
    for c in digits:
     dist[20 if c==75 else 19 if c==74 else 18 if c==73 else 17 if c==72
      else 16 if c==71 else 15 if c==70 else 14 if c==69 else 13 if c==68
      else 12 if c==67 else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif hs:
    for c in digits:
     dist[19 if c==74 else 18 if c==73 else 17 if c==72 else 16 if c==71
      else 15 if c==70 else 14 if c==69 else 13 if c==68 else 12 if c==67
      else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif c5:
    for c in digits:
     dist[18 if c==73 else 17 if c==72 else 16 if c==71 else 15 if c==70
      else 14 if c==69 else 13 if c==68 else 12 if c==67 else 11 if c==66
      else 10 if c==65 else c-48]+=1
   elif d0:
    for c in digits:
     dist[17 if c==72 else 16 if c==71 else 15 if c==70 else 14 if c==69
      else 13 if c==68 else 12 if c==67 else 11 if c==66 else 10 if c==65
      else c-48]+=1
   elif c7:
    for c in digits:
     dist[16 if c==71 else 15 if c==70 else 14 if c==69 else 13 if c==68
      else 12 if c==67 else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif dY:
    for c in digits:
     dist[15 if c==70 else 14 if c==69 else 13 if c==68 else 12 if c==67
      else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif df:
    for c in digits:
     dist[14 if c==69 else 13 if c==68 else 12 if c==67 else 11 if c==66
      else 10 if c==65 else c-48]+=1
   elif di:
    for c in digits:
     dist[13 if c==68 else 12 if c==67 else 11 if c==66 else 10 if c==65
      else c-48]+=1
   elif e5:
    for c in digits:
     dist[12 if c==67 else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif eR:
    for c in digits:
     dist[11 if c==66 else 10 if c==65 else c-48]+=1
   elif gd:
    for c in digits:
     dist[10 if c==65 else c-48]+=1
   elif jq:
    for c in digits:
     dist[c-48]+=1
   elif fY:
    for c in digits:
     dist[c-48]+=1
   elif e2:
    for c in digits:
     dist[c-48]+=1
   elif jE:
    for c in digits:
     dist[c-48]+=1
   elif hO:
    for c in digits:
     dist[c-48]+=1
   elif d7:
    for c in digits:
     dist[c-48]+=1
   elif hZ:
    for c in digits:
     dist[c-48]+=1
   elif hd:
    for c in digits:
     dist[c-48]+=1
   elif iJ:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif lT:
    jr+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    np+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-v_count-icosididary_digit_count-mH-icosihenary_digit_count\
  -x_count-jr-np
 total_digit_count=icosididary_digit_count+icosihenary_digit_count+jr\
  +np
 return(v_count,icosididary_digit_count,mH,icosihenary_digit_count
  ,x_count,jr,ent,first,np,tuple(dist),other,
  total_digit_count)
def aZ(data,mode,line_size,eol):
 raw=bk(data,mode)
 (v_count,icosididary_digit_count,mH,icosihenary_digit_count,
  x_count,jr,ent,first,np,dist,other,total_digit_count)=ca(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=bE(byte,mode).encode("ascii")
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
 nZ=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(v_count,icosididary_digit_count,mH,icosihenary_digit_count
  ,x_count,jr,ent,first,nZ,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,np,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def bD(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return aZ(data,alphabet_mode,line_size,eol)
def aW(body,mode,line_size,eol,nA):
 if not body:
  return b""if not nA else None
 pt=[];pos=0
 for idx,ln in enumerate(nA):
  rA=body[pos:pos+ln]
  if len(rA)!=ln:
   return None
  pos+=ln;pt.append(rA)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pt:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pt)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=bu(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=be(m,mode)
   if mode in bQ:
    value=int(digits,22)
   elif mode in ah:
    value=int(digits,21)
   elif mode in aG:
    value=int(digits,20)
   elif mode in af:
    value=int(digits,19)
   elif mode in ao:
    value=int(digits,18)
   elif mode in ag:
    value=int(digits,17)
   elif mode in an:
    value=int(digits,16)
   elif mode in ai:
    value=int(digits,15)
   elif mode in aj:
    value=int(digits,14)
   elif mode in ax:
    value=int(digits,13)
   elif mode in av:
    value=int(digits,12)
   elif mode in aB:
    value=int(digits,11)
   elif mode in aO:
    value=int(digits,9)
   elif mode in aA:
    value=int(digits,8)
   elif mode in aw:
    value=int(digits,7)
   elif mode in aP:
    value=int(digits,6)
   elif mode in aH:
    value=int(digits,5)
   elif mode in ap:
    value=int(digits,4)
   elif mode in aI:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in aN:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in aU:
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
 back=bytes(out);again,_c,_s,_l=aZ(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def da(seq,line_size=64,alphabet_mode="primary",
 hJ="primary",line_mode="crlf",label_mode="primary",
 container_mode="primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gC(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mN(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  op=(data_bits+7)//8;data_bytes=dict_bytes+op
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(op*8-data_bits)).to_bytes(op,"big")if op else b""
  else:
   sym=bytes(op)
  payload=dictionary+sym;byte_pad=op*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jg=(f"-----begin {member_name}-----")
  i9=(f"-----end {member_name}-----")
 else:
  jg=(f"-----BEGIN {member_name}-----")
  i9=(f"-----END {member_name}-----")
 jf=jg.encode()+eol;i8=i9.encode()+eol
 rM,kL,stats,lines=bD(payload,alphabet_mode
  ,line_size,eol)
 (v_count,icosididary_digit_count,nC,icosihenary_digit_count,
  x_count,octal_digit_count,jm,iZ,nZ,j6,
  max_line_len,mean_line_len,mb,om,q5,
  total_digit_count)=stats
 nX=len(lines)
 qo=container_mode in("no_header_footer","header_footer_excluded")
 k6=b""if qo else jf
 k7=b""if qo else i8;body=rM+(eol if lines else b"")
 text=k6+body+k7
 split={"header":0 if qo else 8*len(jg),"header_crlf":0 if
  qo else 8*len(eol),"v_chars":8*v_count,"icosididary_digit_chars":
  8*icosididary_digit_count,"backslash_chars":8*nC,
  "icosihenary_digit_chars":8*icosihenary_digit_count,"x_chars":8*x_count
  ,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*mb
  ,"other_body_chars":8*q5,"line_crlfs":8*len(eol)*nZ,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if qo else 8*
  len(i9),"footer_crlf":0 if qo else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hL=data_bits;je=total-hL;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qo:
   if not raw.startswith(jf):
    ok=False
   raw=raw[len(jf):]
   if not raw.endswith(i8):
    ok=False
   raw=raw[:len(raw)-len(i8)]if i8 else raw
  hk=raw
  if hk!=body:
   ok=False
  hK=aW(hk,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if hK is None:
   ok=False;hK=b""
  kU=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hK)!=kU:
   ok=False
  if alphabet_mode=="check":
   if len(hK)<4:
    ok=False;hK=b""
   else:
    body,chk=(hK[:-4],hK[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hK=body
  if hK!=payload:
   ok=False
  if len(hK)!=data_bytes:
   ok=False
  fork=hK
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");e4=len(sym)*8;decoded=[]
    for t in range(n):
     shift=e4-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kK=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kK+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kK))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+je/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+je\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 n2=((0,n,"icosididary",data_mode,n,8*len(jf),8*
  data_bytes,byte_pad,data_bytes),)
 header_vals=(jg,member_name,line_size,alphabet_mode,line_size,
  data_bytes,nX,len(jf),kL,nZ,byte_pad,len
  (text),kL,nX,jm,len(i8),len(
  i8),len(text),line_size,data_mode,len(jf),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jg.encode()),tuple(i9.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jf)),("data_bytes",data_bytes),("lines",
  nX),("encoded_chars",kL),("line_breaks",nZ),(
  "escape_count",jm),("text_bytes",len(text)),("v_count",v_count
  ),("icosididary_digit_count",icosididary_digit_count),(
  "backslase_count",nC),("icosihenary_digit_count",
  icosihenary_digit_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",iZ),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  mb),("digit_distribution",om),("other_body_chars",
  q5),("body_chars",kL),("total_digit_count",
  total_digit_count))
 return{"total":total,"header":je,"preamble":je,
  "payload":hL,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  n2,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*nZ,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":je,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+nZ,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+nZ,"archive_pad_bytes":nZ,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(nX,kL,nZ,kL),
  "trailer_hex":(tuple(i8),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jf),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jf),"main_block":len
  (jf),"file_block":len(jf),"archive_block_bytes":len(
  jf)+len(i8),"dir_offset":len(jf),
  "dir_length":nX,"offsets":(len(jf),),"header_bytes":
  jf,"icosididary_text":text,"escape_chars":jm,
  "icosididary_data":payload,"icosididary_encoded":rM}
def bP(ids):
 key=tuple(ids)
 if key in eh:
  return eh[key]
 result=ar(list(ids));eh[key]=result
 return result
def ar(ids):
 freq=ja(ids);n,v=len(ids),len(freq);vk=vk_of(freq)
 freqs=list(freq.values());v1,v2=vk.get(1,0),vk.get(2,0)
 h=dg(freq)if n else 0.0;h_bits=h/math.log(2)
 ln_v=math.log(v)if v>1 else 0.0;even=ratio(h,ln_v)
 plugin=(r12(h),r12(h_bits),r12(h/math.log(10)),r12(math.exp(h))if n else
  0.0,r12(even),r12(1-even)if ln_v>0 else 0.0,r12(ln_v-h)if v else 0.0)
 core=da(ids)
 cC=float(da(ids,alphabet_mode="icosihenesc"
  )["total"])
 fQ=float(da(ids,alphabet_mode="icosaesc")[
  "total"])
 ct=float(da(ids,alphabet_mode="enneaesc")[
  "total"])
 de=float(da(ids,alphabet_mode="octaesc")[
  "total"])
 cA=float(da(ids,alphabet_mode="heptaesc")[
  "total"])
 c8=float(da(ids,alphabet_mode="hexaesc")[
  "total"])
 cE=float(da(ids,alphabet_mode="pentaesc")[
  "total"])
 cG=float(da(ids,alphabet_mode="tetraesc")[
  "total"])
 d9=float(da(ids,alphabet_mode="triesc")[
  "total"])
 dS=float(da(ids,alphabet_mode="duoesc")[
  "total"])
 e9=float(da(ids,alphabet_mode="unesc")["total"
  ])
 hF=float(da(ids,alphabet_mode="nonesc")["total"]
  )
 eW=float(da(ids,alphabet_mode="octesc")[
  "total"])
 d8=float(da(ids,alphabet_mode="septesc")[
  "total"])
 hQ=float(da(ids,alphabet_mode="senesc")["total"]
  )
 f1=float(hN(ids)["total"])
 dh=float(d6(ids)["total"])
 f9=float(hY(ids)["total"])
 fB=float(hc(ids)["total"])
 g0=float(iI(ids)["total"])
 nq=float(pS(ids)["total"]);jt=float(lS(ids)["total"])
 jJ=float(l6(ids)["total"])
 jx=float(lZ(ids)["total"]);pX=float(r0(ids)["total"])
 mX=float(px(ids)["total"]);li=float(no(ids)["total"])
 me=float(ox(ids)["total"]);mj=float(oz(ids)["total"])
 lX=float(n5(ids)["total"]);n1=float(qC(ids)["total"])
 qG=float(sx(ids)["total"]);gX=float(iF(ids)["total"])
 oF=float(rh(ids)["total"])
 gS=float(iA(ids)["total"])
 gU=float(iC(ids)["total"])
 gT=float(iB(ids)["total"])
 gW=float(iE(ids)["total"])
 gQ=float(iy(ids)["total"])
 gR=float(iz(ids)["total"])
 gV=float(iD(ids)["total"])
 mo=float(oE(ids)["total"]);oD=float(rf(ids)["total"])
 oA=float(ra(ids)["total"]);ns=float(pU(ids)["total"])
 nr=float(pT(ids)["total"]);nm=float(pQ(ids)["total"])
 oB=float(rb(ids)["total"]);n0=float(qB(ids)["total"])
 oK=float(rj(ids)["total"]);mF=float(pf(ids)["total"])
 nz=float(p4(ids)["total"]);mG=float(pg(ids)["total"])
 mM=float(po(ids)["total"]);n9=float(qH(ids)["total"])
 pe=float(rr(ids)["total"]);kJ=float(mW(ids)["total"])
 ot=float(q4(ids)["total"])
 hR=float(jH(ids)["total"])
 oI=float(ri(ids)["total"]);mp=float(oJ(ids)["total"])
 k9=float(nn(ids)["total"]);rg=float(s4(ids)["total"])
 iO=float(ku(ids)["total"]);nO=float(qh(ids)["total"])
 eJ=float(fx(ids,0.5)[0])if n else 0.0
 jo=float(lC(ids)["total"])
 lD=float(nM(ids)["total"]);lA=float(nJ(ids)["total"])
 nI=float(qd(ids)["total"]);lB=float(nK(ids)["total"])
 nL=float(qf(ids)["total"])
 hU=float(jM(ids)["total"])
 nH=float(qa(ids)["total"]);mq=float(oL(ids)["total"])
 g2=float(iN(ids)["total"])
 fC=float(he(ids)["total"]);b_lz=float(core["total"])
 per_token=ratio(b_lz,n);occ_lengths=core["allocated"];rK=kO(ids)
 pm_c=sq(ids);gol=jc(ids);rans_c=n8(ids);tans_c=os(ids)
 ny,_,_=hr(freq)
 lj=float(sum(f*ny[x]for x,f in freq.items()))
 f6=float(sum(f*(0 if f==n else math.ceil(-math.log2(f/n)))for
  f in freq.values()))if n else 0.0
 r1=n*h_bits;_,qc=r6(ids);bwt=pn(ids);ppm=qE(ids)
 ctw=py(ids);rep=e0(ids);dmc=pE(ids)
 lE=float(nN(ids)["total"])
 hH=[("icosididary",b_lz),("icosihenary",cC),(
  "icosary",fQ),("enneadecary",ct),(
  "octodecary",de),("heptadecary",cA),(
  "hexadecary",c8),("pentadecary",cE),(
  "tetradecary",cG),("tridecary",d9),(
  "duodecary",dS),("undecary",e9),("nonary",
  hF),("octonary",eW),("septenary",d8)
  ,("senary",hQ),("quinary",f1),("quaternary",
  dh),("ternary",f9),("decimal",fB),(
  "binary",g0),("hex",nq),("octal",jt),("shell"
  ,jJ),("regex",jx),("js",pX),("css",mX),(
  "hent",li),("uesc",me),("utf7",mj),("puny",
  lX),("pct",n1),("qp",qG),("base91",gX),(
  "z85",oF),("base45",gS),("base62",gU),(
  "base58",gT),("base85",gW),("base16",gQ),
  ("base32",gR),("base64",gV),("yenc",mo),(
  "xxe",oD),("uue",oA),("hqx",ns),("hog",nr),
  ("grp",nm),("wad",oB),("pak",n0),("zoo",oK)
  ,("arc",mF),("lha",nz),("arj",mG),("cab",mM
  ),("rar",n9),("ar",pe),("cpio",kJ),("tar",
  ot),("7z",hR),("zip",oI),("zlib",mp),(
  "gzip",k9),("xz",rg),("bzip2",iO),("lzx",
  nO),("lznt1",jo),("lzrw",lD),("lzjb",lA
  ),("lzf",nI),("lzma",lB),("lzo",nL),("snappy",
  hU),("lz4",nH),("zstd",mq),("brotli",
  g2),("deflate",fC),("lzss",lE),("lzw",
  float(qg(ids)["total"])),("lz77",lE),("adaptive_huffman",
  float(fy(ids))),("elias_delta",float(rK["totals"][
  "delta"])),("elias_gamma",float(rK["totals"]["gamma"])),(
  "elias_omega",float(rK["totals"]["omega"])),("package_merge",float
  (pm_c["total"])),("golomb",float(gol["total"])),("huffman",lj),
  ("shannon_length",f6),("fixed_length",float(n*mN(v))
  if v>1 else 0.0),("byte_8n",float(8*n)),("arithmetic_ideal",r1),(
  "arithmetic_terminated",r1+2 if n else 0.0),("adaptive_arithmetic"
  ,eJ),("tans",tans_c["total_bits"]),("rans",rans_c[
  "total_bits"]),("dmc",dmc["total_bits"]),("repair",rep["b_fixed"]),(
  "ctw",ctw["total_bits"]),("ppm",ppm["total_bits"]),("bwt_mtf",bwt[
  "b_mtf"]),("lz78",qc)]
 iR=tuple((label,r12(other),r12(b_lz-other),r12(ratio(b_lz,other
  )),r12(other-b_lz),r12(ratio(other,b_lz)))for label,other in
  hH)
 elems=core["elements"];counts=core["counts"];nE=counts.get("literal",0)
 rep_n=0;kV=0;sQ=nE;hz=core["archive_blocks"]
 e7=core["extra_n"];rx=core["chunks"]
 def oo(vals):
  return(r12(sf(vals)),r12(nT(vals)),min(vals)if vals else 0,
   max(vals)if vals else 0,r12(sr(vals)))
 def m3(vals):
  cnts=Counter(vals)
  return tuple((x,cnts[x],r12(ratio(cnts[x],len(vals))))for x in sorted(
   cnts))
 def kE(pairs):
  tot=sum(c for _lab,c in pairs)
  return tuple((lab,c,r12(ratio(c,tot)))for lab,c in pairs)
 lit_freq=core["lit_freq"];p6=[(x,lit_freq.get(x,0))for x in core["distinct"]]
 r4=sorted(p6,key=lambda r:(-r[1],repr(r[0])))[:10]
 lw=sorted(p6,key=lambda r:(r[1],repr(r[0])))[:10]
 width_v=mN(v)if v>1 else 0;header=core["header"];payload=core["payload"]
 split=core["split"]
 l8=tuple((label,bits,r12(ratio(bits,b_lz)))for label,bits in((
  "header",split["header"]),("header_crlf",split["header_crlf"]),(
  "v_chars",split["v_chars"]),("icosididary_digit_chars",split[
  "icosididary_digit_chars"]),("backslash_chars",split["backslash_chars"]
  ),("icosihenary_digit_chars",split["icosihenary_digit_chars"]),(
  "x_chars",split["x_chars"]),("octal_digit_chars",split[
  "octal_digit_chars"]),("hex_digit_chars",split["hex_digit_chars"]),(
  "other_body_chars",split["other_body_chars"]),("line_crlfs",split[
  "line_crlfs"]),("final_crlf",split["final_crlf"]),("footer",split[
  "footer"]),("footer_crlf",split["footer_crlf"]),))
 sJ=tuple((label,r12(other),r12(other-b_lz),r12(ratio(other,b_lz)))
  for label,other in(("fixed_length",float(n*width_v)),("stored",float(8+
  8*n)),("byte_8n",float(8*n))))
 ml_vals=core["ml_vals"];of_vals=core["of_vals"];iP=[e[6]for e in elems]
 f0=(core["total"],r12(per_token),r12(ratio(payload,n)),r12(
  per_token-h_bits),r12(ratio(per_token,h_bits)),r12(ratio(h_bits,
  per_token)),r12(b_lz-r1),header,payload,r12(ratio(header,b_lz)),
  r12(ratio(payload,b_lz)),sQ,nE,rep_n,kV,rx,
  hz,e7,n,r12(ratio(sQ,n)),r12(ratio(n,n)),r12
  (ratio(rep_n+kV,sQ)),oo(ml_vals),oo(of_vals)
  ,oo(iP),m3(ml_vals),m3(of_vals),m3
  (core["rep_slots"]),m3([e[2]for e in elems]),l8,(core[
  "wlit"],core["chunk_size"],core["window"]),(rx,hz,
  e7),(sQ,rx,n),tuple(r4),tuple(lw),(
  core["decode_ok"],core["covered"],core["consumed"],core["trailing"]),
  sJ,kE((("ml_2",sum(1 for x in ml_vals if x==2)),("ml_3",
  sum(1 for x in ml_vals if x==3)),("ml_4_6",sum(1 for x in ml_vals if 4
  <=x<=6)),("ml_7_12",sum(1 for x in ml_vals if 7<=x<=12)),("ml_13_32",
  sum(1 for x in ml_vals if 13<=x<=32)),("ml_33_plus",sum(1 for x in
  ml_vals if x>=33)))),kE((("of_1",sum(1 for x in of_vals if x==1
  )),("of_2",sum(1 for x in of_vals if x==2)),("of_3_4",sum(1 for x in
  of_vals if 3<=x<=4)),("of_5_8",sum(1 for x in of_vals if 5<=x<=8)),(
  "of_9_32",sum(1 for x in of_vals if 9<=x<=32)),("of_33_plus",sum(1 for
  x in of_vals if x>=33)))),tuple((lab,c,r12(ratio(c,tot)))for lab,c,tot
  in(("entry",rx,rx),("header_block",hz,rx),(
  "extra_block",e7,rx),("token",sQ,sQ),(
  "literal",nE,sQ),("rep_match",rep_n,sQ),(
  "explicit_match",kV,sQ),("match",rep_n+kV,sQ)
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
 jP=(list(elems[:10]),list(elems[max(0,len(elems)-10):]))
 ks=sorted({k for k in(1,2,4,8,16,32,64,128,256)if k<=n}|({n}if n else
  set()))
 jv,prev=[],None
 for k in ks:
  pc=da(ids[:k]);pay_k=pc["total"];elem_k=len(pc["elements"])
  vals=(float(pay_k),ratio(pay_k,k),ratio(pay_k,k))
  if prev is None:
   rG=(0.0,)*6
  else:
   rG=(r12(vals[0]-prev[0]),r12(ratio(vals[0],prev[0])),r12(vals[1]-
    prev[1]),r12(ratio(vals[1],prev[1])),r12(vals[2]-prev[2]),r12(ratio(
    vals[2],prev[2])))
  jv.append((k,elem_k,pay_k,r12(vals[1]),r12(vals[2]))+rG);prev=vals
 cB=(f0,iR,jP,tuple(
  jv))
 primary=per_token
 def jQ(label,seq=None,**kw):
  if seq is None:
   seq=ids
  seq=list(seq);c=da(seq,**kw);bpt=ratio(c["total"],len(seq))
  return(label,c["total"],r12(bpt),c["header"],c["payload"],len(c[
   "elements"]),c["counts"].get("rep_match",0)+c["counts"].get(
   "explicit_match",0),c["counts"].get("uncompressed_chunk",0),r12(bpt-
   per_token),r12(ratio(bpt,per_token)),c["decode_ok"])
 hapax={x for x,f in freq.items()if f==1};dis={x for x,f in freq.items()if f<2}
 def kx(cap_k):
  seen=Counter();out=[]
  for x in ids:
   seen[x]+=1;out.append(x if seen[x]<=cap_k else"__overflow__")
  return out
 h0=[jQ("line_76",line_size=76),jQ("line_72",
  line_size=72),jQ("no_wrapping",line_size=0),jQ(
  "escape_boundary_60",alphabet_mode="boundary",line_size=60),jQ
  ("minimal_icosididary",alphabet_mode="minimal"),jQ(
  "icosihenary_escape",alphabet_mode="icosihenesc"),jQ(
  "icosary_escape",alphabet_mode="icosaesc"),jQ(
  "enneadecary_escape",alphabet_mode="enneaesc"),jQ(
  "octodecary_escape",alphabet_mode="octaesc"),jQ(
  "heptadecary_escape",alphabet_mode="heptaesc"),jQ(
  "hexadecary_escape",alphabet_mode="hexaesc"),jQ(
  "pentadecary_escape",alphabet_mode="pentaesc"),jQ(
  "tetradecary_escape",alphabet_mode="tetraesc"),jQ(
  "tridecary_escape",alphabet_mode="triesc"),jQ(
  "duodecary_escape",alphabet_mode="duoesc"),jQ(
  "undecary_escape",alphabet_mode="unesc"),jQ("nonary_escape",
  alphabet_mode="nonesc"),jQ("octonary_escape",alphabet_mode=
  "octesc"),jQ("septenary_escape",alphabet_mode="septesc"),
  jQ("senary_escape",alphabet_mode="senesc"),jQ(
  "quinary_escape",alphabet_mode="quinesc"),jQ(
  "quaternary_escape",alphabet_mode="quatesc"),jQ(
  "ternary_escape",alphabet_mode="ternesc"),jQ("decimal_escape",
  alphabet_mode="descesc"),jQ("decimal_entity",alphabet_mode=
  "dent"),jQ("binary_escape",alphabet_mode="binesc"),jQ
  ("hex_escape",alphabet_mode="hexesc"),jQ("octal_escape",
  alphabet_mode="octalesc"),jQ("shell_escape",alphabet_mode=
  "shellesc"),jQ("regex_escape",alphabet_mode="regexesc"),
  jQ("js_escape",alphabet_mode="jsesc"),jQ("css_escape"
  ,alphabet_mode="cssesc"),jQ("html_entity",alphabet_mode="hent"
  ),jQ("chr_printable",alphabet_mode="chrprint"),jQ(
  "checksum_double_sha256",alphabet_mode="check"),jQ("lf",
  line_mode="lf"),jQ("longer_label",label_mode="longer"),
  jQ("no_header_footer",container_mode="no_header_footer"),
  jQ("header_footer_excluded",container_mode=
  "header_footer_excluded"),jQ("crlfs_excluded",container_mode=
  "crlfs_excluded"),jQ("container_excluded",container_mode=
  "data_only"),jQ("data_8bit",data_mode="byte8"),jQ(
  "data_utf8_newline",data_mode="utf8"),jQ("data_dictionary",
  data_mode="dictionary"),jQ("reversed",list(reversed(ids))),
  jQ("hapax_merged",["__hapax__"if x in hapax else x for x in
  ids]),jQ("hapax_removed",[x for x in ids if x not in hapax]),
  jQ("dis_merged",["__dis__"if x in dis else x for x in ids])]
 for cap_k in(2,3,5):
  h0.append(jQ(f"cap_{cap_k}_overflow",kx(
   cap_k)))
 half=n//2
 sm=[jQ("first_half",ids[:half]),jQ("second_half",
  ids[half:]),jQ("even_positions",ids[1::2]),jQ(
  "odd_positions",ids[0::2])]
 if hapax:
  m6=gC(hapax)[0];pF=[x for x in ids if x!=m6]
 else:
  pF=list(ids)
 rI=[]
 for x in ids:
  rI.append(x)
  if x in hapax:
   rI.append(x)
 jF=[jQ("drop_one_hapax_type",pF),jQ(
  "duplicate_hapax",rI)]
 variants=(tuple(h0),tuple(sm),tuple(jF))
 sgt=sL(freq)if n else{"h":0.0,"p0":0.0}
 qX=(sgt["h"]-sgt["p0"]*math.log(sgt["p0"]/v1)if sgt["p0"]>0 and v1
  >0 else sgt["h"])
 sb_h=l3(freq)[0];katz_h=ht(freq)[0];jm_h=kR(jm_qs(freqs))
 kn_h,mkn_h,_=lt(freq);wb_h,oC,_=mm(freq)
 rO,qP,sd_b=dN(ids);huff_l=ratio(lj,n)
 oi=ratio(f6,n);rR=float(mN(v))if v>1 else 0.0
 it=(fx(ids,0.5)[0]/n if n else 0.0);lz_pt=ratio(qc,n)
 lz_c=len(lz(ids)["phrases"]);r8=lz_c*math.log2(n)/n if n>1 else 0.0
 ln2=math.log(2);ppm_pt=ratio(ppm["total_bits"],n)
 ss=ratio(sum(ppm["escape_counts"].values()),n)
 rO=[("icosididary",ratio(b_lz,n)*ln2),("icosihenary",ratio(
  cC,n)*ln2),("icosary",ratio(fQ,n)*ln2),(
  "enneadecary",ratio(ct,n)*ln2),("octodecary",ratio(
  de,n)*ln2),("heptadecary",ratio(cA,n)*ln2)
  ,("hexadecary",ratio(c8,n)*ln2),("pentadecary",ratio(
  cE,n)*ln2),("tetradecary",ratio(cG,n)*ln2
  ),("tridecary",ratio(d9,n)*ln2),("duodecary",ratio(
  dS,n)*ln2),("undecary",ratio(e9,n)*ln2),(
  "nonary",ratio(hF,n)*ln2),("octonary",ratio(eW,n)
  *ln2),("septenary",ratio(d8,n)*ln2),("senary",ratio(
  hQ,n)*ln2),("quinary",ratio(f1,n)*ln2),(
  "quaternary",ratio(dh,n)*ln2),("ternary",ratio(
  f9,n)*ln2),("decimal",ratio(fB,n)*ln2),("binary",
  ratio(g0,n)*ln2),("hex",ratio(nq,n)*ln2),("octal",
  ratio(jt,n)*ln2),("shell",ratio(jJ,n)*ln2),("regex",
  ratio(jx,n)*ln2),("js",ratio(pX,n)*ln2),("css",ratio(
  mX,n)*ln2),("hent",ratio(li,n)*ln2),("uesc",ratio(
  me,n)*ln2),("utf7",ratio(mj,n)*ln2),("puny",ratio(
  lX,n)*ln2),("pct",ratio(n1,n)*ln2),("qp",ratio(qG,
  n)*ln2),("base91",ratio(gX,n)*ln2),("z85",ratio(oF,n)*
  ln2),("base45",ratio(gS,n)*ln2),("base62",ratio(gU,
  n)*ln2),("base58",ratio(gT,n)*ln2),("base85",ratio(
  gW,n)*ln2),("base16",ratio(gQ,n)*ln2),("base32",
  ratio(gR,n)*ln2),("base64",ratio(gV,n)*ln2),("yenc"
  ,ratio(mo,n)*ln2),("xxe",ratio(oD,n)*ln2),("uue",ratio(
  oA,n)*ln2),("hqx",ratio(ns,n)*ln2),("hog",ratio(nr
  ,n)*ln2),("grp",ratio(nm,n)*ln2),("wad",ratio(oB,n)*ln2),
  ("pak",ratio(n0,n)*ln2),("zoo",ratio(oK,n)*ln2),("arc",
  ratio(mF,n)*ln2),("lha",ratio(nz,n)*ln2),("arj",ratio(
  mG,n)*ln2),("cab",ratio(mM,n)*ln2),("rar",ratio(n9
  ,n)*ln2),("ar",ratio(pe,n)*ln2),("cpio",ratio(kJ,n)*ln2),
  ("tar",ratio(ot,n)*ln2),("7z",ratio(hR,n)*ln2),("zip",
  ratio(oI,n)*ln2),("zlib",ratio(mp,n)*ln2),("gzip",ratio(
  k9,n)*ln2),("xz",ratio(rg,n)*ln2),("bzip2",ratio(
  iO,n)*ln2),("lzx",ratio(nO,n)*ln2),("lznt1",ratio(
  jo,n)*ln2),("lzrw",ratio(lD,n)*ln2),("lzjb",ratio(
  lA,n)*ln2),("lzf",ratio(nI,n)*ln2),("lzma",ratio(
  lB,n)*ln2),("lzo",ratio(nL,n)*ln2),("snappy",ratio(
  hU,n)*ln2),("lz4",ratio(nH,n)*ln2),("zstd",ratio(
  mq,n)*ln2),("brotli",ratio(g2,n)*ln2),("deflate",
  ratio(fC,n)*ln2),("lzss",ratio(lE,n)*ln2),("lzw",
  ratio(qg(ids)["total"],n)*ln2),("lz77",ratio(lE,n)*ln2),(
  "adaptive_huffman",ratio(fy(ids),n)*ln2),("elias_delta",
  ratio(rK["totals"]["delta"],n)*ln2),("elias_gamma",ratio(rK[
  "totals"]["gamma"],n)*ln2),("elias_omega",ratio(rK["totals"][
  "omega"],n)*ln2),("package_merge",ratio(pm_c["total"],n)*ln2),(
  "package_merge_l",10.0 if n else 0.0),("golomb",ratio(gol["total"],n)*
  ln2),("golomb_m",float(gol["m"])if n else 0.0),("tans",ratio(tans_c[
  "total_bits"],n)*ln2),("tans_e",float(tans_c["e"])if n else 0.0),(
  "rans",ratio(rans_c["total_bits"],n)*ln2),("rans_e",float(rans_c["e"])
  if n else 0.0),("dmc",ratio(dmc["total_bits"],n)*ln2),("dmc_states",
  float(len(dmc["states"]))if n else 0.0),("repair",rep["per_token"]*ln2)
  ,("repair_g_over_n",rep["g_over_n"]),("ctw",ratio(ctw["total_bits"],n)*
  ln2),("ppm",ppm_pt*ln2),("ppm_escapes_per_token",ss),("bwt_mtf",
  bwt["per_token"]*ln2),("bwt_run_count_share",ratio(bwt["run_count"],bwt
  ["m"])),("lz78",lz_pt*ln2),("lz78_normalized_complexity",r8),(
  "huffman",huff_l*ln2),("shannon_length",oi*ln2),("fixed_length",
  rR*ln2),("arithmetic_ideal",h_bits*ln2),("arithmetic_terminated",
  ratio(r1+2,n)*ln2 if n else 0.0),("adaptive_arithmetic_alpha_0p5",
  it*ln2),("simple_good_turing",sgt["h"]),(
  "simple_good_turing_full",qX),("stupid_backoff",sb_h),(
  "katz_backoff",katz_h),("jelinek_mercer",jm_h),("kneser_ney",kn_h),(
  "modified_kneser_ney",mkn_h),("witten_bell",wb_h),("witten_bell_full",
  oC),("perks",hf(freqs,ratio(1,v))[0]),("laplace",
  hf(freqs,1.0)[0]),("jeffreys",hf(freqs,0.5)[0]),(
  "wolpert_wolf",hf(freqs,1/math.sqrt(n)if n else 0.0)[0]),(
  "nsb",sk(freqs)["primary"])]+rO
 lY={"package_merge_l","golomb_m","tans_e","rans_e","simpson",
  "gini_simpson","berger_parker","lz78_normalized_complexity",
  "bwt_run_count_share","ppm_escapes_per_token","repair_g_over_n",
  "dmc_states"}
 sK=sd_b/ln2;entropy_comp=[]
 for label,val in rO:
  val_b=val if label in lY else val/ln2
  entropy_comp.append((label,r12(val_b),r12(val_b-h_bits),r12(ratio(val_b
   ,h_bits)),r12(val_b-per_token),r12(ratio(val_b,per_token)),r12(ratio(
   val_b-h_bits,sK)),r12(ratio(val_b-per_token,sK))))
 exp_h=math.exp(h)if n else 0.0;two_lz=2.0**min(per_token,1000.0)if n else 0.0
 richness_comp=[(label,r12(val),r12(val-exp_h),r12(ratio(val,exp_h)),r12(
  val-two_lz),r12(ratio(val,two_lz)))for label,val in qP]
 shares=(r12(ratio(v1,v)),r12(ratio(v2,v)),r12(ratio(v-v1,v)),r12(ratio(
  v1,n)),r12(ratio(2*v2,n)))
 first_pos={}
 for _i,_x in enumerate(ids,1):
  first_pos.setdefault(_x,_i)
 spectrum=[];pz=mY=rD=cum_lz=0.0
 for k in range(1,11):
  group=[x for x in freq if freq[x]==k];count=len(group);pz+=ratio(count,v)
  mY+=ratio(k*count,n)
  nk=(count*(k/n)*(-math.log(k/n))/h if n and h>0 else 0.0);rD+=nk
  idx=[i for i,x in enumerate(ids)if freq[x]==k]
  qb=ratio(sum(occ_lengths[i]for i in idx),b_lz);cum_lz+=qb
  spectrum.append((k,count,r12(ratio(count,v)),r12(ratio(k*count,n)),r12(
   pz),r12(mY),r12(nk),r12(rD),r12(qb),r12
   (cum_lz),r12(sf([occ_lengths[i]for i in idx])),r12(sf([
   first_pos[x]for x in group]))))
 gt=[x for x in freq if freq[x]>10]
 gt_ent=sum((freq[x]/n)*(-math.log(freq[x]/n))/h for x in gt)if n and h>0 else 0.0
 gt_idx=[i for i,x in enumerate(ids)if freq[x]>10]
 gt_lz=ratio(sum(occ_lengths[i]for i in gt_idx),b_lz)
 spectrum.append(("gt10",len(gt),r12(ratio(len(gt),v)),r12(ratio(sum(freq
  [x]for x in gt),n)),r12(ratio(v,v)),r12(ratio(n,n)),r12(gt_ent),r12(
  rD+gt_ent),r12(gt_lz),r12(cum_lz+gt_lz),r12(sf([occ_lengths[i
  ]for i in gt_idx])),r12(sf([first_pos[x]for x in gt]))))
 mV=(h_bits,per_token)
 hg=gC(x for x,f in freq.items()if f>=3);per_id=[]
 sz,sy={},{}
 for ident in hg:
  f=freq[ident];p=ratio(f,n);og= -math.log2(p)if p>0 else 0.0
  term= -p*math.log(p)if p>0 else 0.0;sn=list(ids);sn.remove(ident)
  q8=[x for x in ids if x!=ident]
  def leave(seq):
   qV=ja(seq)
   hb=(dg(qV)/math.log(2)if seq else 0.0)
   vals=(hb,ratio(da(seq)["total"],len(seq)));out=[r12(x)for x in vals]
   for val,base in zip(vals,mV):
    out.append(r12(val-base));out.append(r12(ratio(val,base)))
   return tuple(out),vals
  occ,qv=leave(sn);typ,q7=leave(q8)
  sz[ident]=q7[1]-mV[1];sy[ident]=qv[1]-mV[1]
  ko=sum(occ_lengths[i]for i,x in enumerate(ids)if x==ident)
  per_id.append((ident,f,r12(p),r12(og),r12(term),r12(ratio(term,h
   )),core["covering_counts"].get(ident,0),core["covered_counts"].get(
   ident,0),r12(ko),r12(ratio(ko,b_lz)))+occ+typ)
 if hg:
  mI=[lambda d:d< -0.1,lambda d:-0.1<=d< -0.01,lambda d:-0.01<=d<0
   ,lambda d:0<=d<0.01,lambda d:0.01<=d<0.1,lambda d:d>=0.1]
  rt=[gC(x for x in hg if test(sz[x]))for
   test in mI]
  m9=sorted(hg,key=lambda x:(-freq[x],repr(x)))
  pG=sorted(hg,key=lambda x:(freq[x],repr(x)))
  def entry(x):
   p=ratio(freq[x],n)
   return(x,freq[x],r12(-math.log2(p))if p>0 else 0.0,r12(sum(occ_lengths
    [i]for i,y in enumerate(ids)if y==x)),r12(sz[x]),r12(sy[x])
    )
  eligible=(len(hg),stats4([sz[x]for x in hg]),
   stats4([sy[x]for x in hg]),[(len(bd),bd)for bd in
   rt],[entry(x)for x in m9[:10]],[entry(x)for x in pG[
   :10]],per_id)
 else:
  eligible=(0,(0.0,)*4,(0.0,)*4,[(0,[])]*6,[],[],[])
 if n and v:
  vals=list(freq.values())
  summary=[r12(v/n),r12(n/v),r12(nT(vals)),r12(sr(vals))]
  bands={"above_mean":gC(x for x,f in freq.items()if f*v>n),
   "at_mean":gC(x for x,f in freq.items()if f*v==n),
   "below_mean":gC(x for x,f in freq.items()if f*v<n)}
 else:
  summary=[0.0,0.0,0.0,0.0];bands={"above_mean":[],"at_mean":[],"below_mean":[]}
 return{"plugin":plugin,"icosididary":cB,"primary":r12(
  primary),"variants":variants,"entropy_comp":entropy_comp,
  "richness_comp":richness_comp,"shares":shares,"spectrum":spectrum,
  "eligible":eligible,"summary":summary,"bands":bands}
def md(ids):
 freq=ja(ids);n=len(ids)
 if not n:
  return[0.0,0.0,0.0]
 desc=sorted(freq.values(),reverse=True)
 return[r12(sum(desc[:min(k,len(desc))])/n)for k in(1,5,10)]
def m4():
 return[p.read_text(errors="replace")for p in sorted(REPO.rglob("*.md"))]
def iV():
 out=[]
 for text in m4():
  out+=re.findall(r"analyze_results identifier-icosididary-escape",text,
   flags=re.IGNORECASE)
 return out
def dR():
 return sum(len(re.findall(r"identifier-icosididary-escape",t,flags=re.
  IGNORECASE))for t in m4())
def test_analyze_results_identifier_icosididary_escape_total():
 ids=cD();assert len(ids)==EXPECTED_TOTAL
 assert len(set(ids))==EXPECTED_DISTINCT
def test_analyze_results_identifier_icosididary_escape_maximum():
 ids=cD()
 assert max(ja(ids).values())==EXPECTED_MAX_FREQUENCY
 assert gP(ids,EXPECTED_MAX_FREQUENCY)==EXPECTED_MAX_SORTED
def test_analyze_results_identifier_icosididary_escape_minimum():
 ids=cD()
 assert min(ja(ids).values())==EXPECTED_MIN_FREQUENCY
 assert gP(ids,EXPECTED_MIN_FREQUENCY)==EXPECTED_MIN_SORTED
def test_analyze_results_identifier_icosididary_escape_plugin():
 sv=bP(cD())
 assert sv["plugin"]==EXPECTED_PLUGIN;h=EXPECTED_PLUGIN[0]
 assert abs(EXPECTED_PLUGIN[1]-h/math.log(2))<1e-9
 assert abs(EXPECTED_PLUGIN[3]-math.exp(h))<1e-9
def test_analyze_results_identifier_icosididary_escape_primary():
 sv=bP(cD())
 assert sv["icosididary"]==EXPECTED_ICOSIDIDARY
 assert sv["primary"]==EXPECTED_PRIMARY;prim=EXPECTED_ICOSIDIDARY[0]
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
  "icosididary_digit_chars","backslash_chars","icosihenary_digit_chars",
  "x_chars","octal_digit_chars","hex_digit_chars","other_body_chars",
  "line_crlfs","final_crlf","footer","footer_crlf",]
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
 assert sum(prim[42][22][17][1])==2*prim[42][23];assert len(prim[42][22][17][1])==22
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
 assert prim[42][39]==(0,11,0);assert len(EXPECTED_ICOSIDIDARY[1])==101
 assert EXPECTED_ICOSIDIDARY[1][0][0]=="icosididary"
 assert EXPECTED_ICOSIDIDARY[1][1][0]=="icosihenary"
 assert EXPECTED_ICOSIDIDARY[1][2][0]=="icosary"
 assert EXPECTED_ICOSIDIDARY[1][3][0]=="enneadecary"
 assert EXPECTED_ICOSIDIDARY[1][4][0]=="octodecary"
 assert EXPECTED_ICOSIDIDARY[1][5][0]=="heptadecary"
 assert EXPECTED_ICOSIDIDARY[1][6][0]=="hexadecary"
 assert EXPECTED_ICOSIDIDARY[1][7][0]=="pentadecary"
 assert EXPECTED_ICOSIDIDARY[1][8][0]=="tetradecary"
 assert EXPECTED_ICOSIDIDARY[1][9][0]=="tridecary"
 assert EXPECTED_ICOSIDIDARY[1][10][0]=="duodecary"
 assert EXPECTED_ICOSIDIDARY[1][11][0]=="undecary"
 assert EXPECTED_ICOSIDIDARY[1][12][0]=="nonary"
 assert EXPECTED_ICOSIDIDARY[1][13][0]=="octonary"
 assert EXPECTED_ICOSIDIDARY[1][14][0]=="septenary"
 assert EXPECTED_ICOSIDIDARY[1][15][0]=="senary"
 assert EXPECTED_ICOSIDIDARY[1][16][0]=="quinary"
 assert EXPECTED_ICOSIDIDARY[1][17][0]=="quaternary"
 assert EXPECTED_ICOSIDIDARY[1][18][0]=="ternary"
 assert EXPECTED_ICOSIDIDARY[1][19][0]=="decimal"
 assert EXPECTED_ICOSIDIDARY[1][20][0]=="binary"
 assert EXPECTED_ICOSIDIDARY[1][21][0]=="hex"
 assert EXPECTED_ICOSIDIDARY[1][22][0]=="octal"
 assert EXPECTED_ICOSIDIDARY[1][23][0]=="shell"
 assert EXPECTED_ICOSIDIDARY[1][24][0]=="regex"
 assert EXPECTED_ICOSIDIDARY[1][25][0]=="js"
 assert EXPECTED_ICOSIDIDARY[1][26][0]=="css"
 assert EXPECTED_ICOSIDIDARY[1][27][0]=="hent"
 assert EXPECTED_ICOSIDIDARY[1][28][0]=="uesc"
 assert EXPECTED_ICOSIDIDARY[1][29][0]=="utf7"
 assert EXPECTED_ICOSIDIDARY[1][30][0]=="puny"
 assert EXPECTED_ICOSIDIDARY[1][31][0]=="pct"
 assert EXPECTED_ICOSIDIDARY[1][32][0]=="qp"
 assert EXPECTED_ICOSIDIDARY[1][33][0]=="base91"
 assert EXPECTED_ICOSIDIDARY[1][34][0]=="z85"
 assert EXPECTED_ICOSIDIDARY[1][35][0]=="base45"
 assert EXPECTED_ICOSIDIDARY[1][36][0]=="base62"
 assert EXPECTED_ICOSIDIDARY[1][37][0]=="base58"
 assert EXPECTED_ICOSIDIDARY[1][38][0]=="base85"
 assert EXPECTED_ICOSIDIDARY[1][39][0]=="base16"
 assert EXPECTED_ICOSIDIDARY[1][40][0]=="base32"
 assert EXPECTED_ICOSIDIDARY[1][41][0]=="base64"
 assert EXPECTED_ICOSIDIDARY[1][42][0]=="yenc"
 assert EXPECTED_ICOSIDIDARY[1][43][0]=="xxe"
 assert EXPECTED_ICOSIDIDARY[1][44][0]=="uue"
 assert EXPECTED_ICOSIDIDARY[1][45][0]=="hqx"
 assert EXPECTED_ICOSIDIDARY[1][46][0]=="hog"
 assert EXPECTED_ICOSIDIDARY[1][47][0]=="grp"
 assert EXPECTED_ICOSIDIDARY[1][48][0]=="wad"
 assert EXPECTED_ICOSIDIDARY[1][49][0]=="pak"
 assert EXPECTED_ICOSIDIDARY[1][50][0]=="zoo"
 assert EXPECTED_ICOSIDIDARY[1][51][0]=="arc"
 assert EXPECTED_ICOSIDIDARY[1][52][0]=="lha"
 assert EXPECTED_ICOSIDIDARY[1][53][0]=="arj"
 assert EXPECTED_ICOSIDIDARY[1][54][0]=="cab"
 assert EXPECTED_ICOSIDIDARY[1][55][0]=="rar"
 assert EXPECTED_ICOSIDIDARY[1][56][0]=="ar"
 assert EXPECTED_ICOSIDIDARY[1][57][0]=="cpio"
 assert EXPECTED_ICOSIDIDARY[1][58][0]=="tar"
 assert EXPECTED_ICOSIDIDARY[1][59][0]=="7z"
 assert EXPECTED_ICOSIDIDARY[1][60][0]=="zip"
 assert EXPECTED_ICOSIDIDARY[1][61][0]=="zlib"
 assert EXPECTED_ICOSIDIDARY[1][62][0]=="gzip";assert prim[42][22][7][0]=="v_count"
 assert prim[42][22][8][0]=="icosididary_digit_count"
 assert prim[42][22][9][0]=="backslase_count"
 assert prim[42][22][10][0]=="icosihenary_digit_count"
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
 assert EXPECTED_ICOSIDIDARY[1][63][0]=="xz"
 for row in EXPECTED_ICOSIDIDARY[1]:
  assert abs(row[2]-(prim[0]-row[1]))<1e-9;assert abs(row[4]-(row[1]-prim[0]))<1e-9
 token=EXPECTED_ICOSIDIDARY[2];assert len(token[0])==min(10,prim[11]+prim[17])
 assert len(token[1])==min(10,prim[11]+prim[17])
 for elem in token[0]+token[1]:
  assert elem[2]in("literal","rep_match","explicit_match","uncompressed")
  assert elem[6]>0
  if elem[2]=="literal":
   assert elem[4]==1
  elif elem[2]in("rep_match","explicit_match"):
   assert elem[4]>=2;assert elem[5]>=1
def test_analyze_results_identifier_icosididary_escape_prefix():
 rows=EXPECTED_ICOSIDIDARY[3];prim=EXPECTED_ICOSIDIDARY[0]
 assert rows[-1][0]==EXPECTED_TOTAL;assert rows[-1][2]==prim[0]
 for row in rows:
  assert abs(row[3]-row[2]/row[0])<1e-9;assert abs(row[4]-row[2]/row[0])<1e-9
def test_analyze_results_identifier_icosididary_escape_variants():
 sv=bP(cD())
 assert sv["variants"]==EXPECTED_VARIANTS;rows=EXPECTED_VARIANTS[0]
 assert len(rows)==51
 for row in rows:
  assert row[3]+row[4]==row[1];assert row[5]>=row[7]
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
  assert row[10]is True or(row[0]=="data_8bit"and EXPECTED_DISTINCT>256),row[
   0]
def test_analyze_results_identifier_icosididary_escape_nv_sens():
 nv=EXPECTED_VARIANTS[1]
 assert[r[0]for r in nv]==["first_half","second_half","even_positions",
  "odd_positions"]
 for row in nv:
  assert row[3]+row[4]==row[1];assert row[10]is True
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
 sens=EXPECTED_VARIANTS[2];assert len(sens)==2
 for row in sens:
  assert row[10]is True;assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_icosididary_escape_comp():
 sv=bP(cD())
 assert sv["entropy_comp"]==EXPECTED_ENTROPY_COMP
 assert len(EXPECTED_ENTROPY_COMP)==134
 assert[r[0]for r in EXPECTED_ENTROPY_COMP[:6]]==["icosididary",
  "icosihenary","icosary","enneadecary","octodecary","heptadecary"]
 for row in EXPECTED_ENTROPY_COMP:
  assert abs(row[2]-(row[1]-EXPECTED_PLUGIN[1]))<1e-9
  assert abs(row[4]-(row[1]-EXPECTED_PRIMARY))<1e-9
 assert sv["richness_comp"]==EXPECTED_RICHNESS_COMP
 assert len(EXPECTED_RICHNESS_COMP)==14;assert sv["shares"]==EXPECTED_SHARES
 assert abs(EXPECTED_RICHNESS_COMP[-1][1]-EXPECTED_DISTINCT/
  EXPECTED_TOTAL)<1e-9
def test_analyze_results_identifier_icosididary_escape_spectrum():
 sv=bP(cD())
 assert sv["spectrum"]==EXPECTED_SPECTRUM
 assert[r[0]for r in EXPECTED_SPECTRUM]==list(range(1,11))+["gt10"]
 assert sum(r[1]for r in EXPECTED_SPECTRUM)==EXPECTED_DISTINCT
 assert EXPECTED_SPECTRUM[-1][4]==1.0;assert EXPECTED_SPECTRUM[-1][5]==1.0
 assert EXPECTED_SPECTRUM[-1][9]==1.0
def test_analyze_results_identifier_icosididary_escape_eligible():
 sv=bP(cD())
 assert sv["eligible"]==EXPECTED_ELIGIBLE
def test_analyze_results_identifier_icosididary_escape_elig_ids():
 pk=[]
 for count,band in EXPECTED_ELIGIBLE[3]:
  assert count==len(band);assert band==sorted(band);pk+=band
 assert len(EXPECTED_ELIGIBLE[3])==6;assert len(pk)==EXPECTED_ELIGIBLE[0]
 assert len(set(pk))==len(pk);per_id=EXPECTED_ELIGIBLE[6]
 assert[e[0]for e in per_id]==sorted(pk);assert all(e[1]>=3 for e in per_id)
 for entry in per_id:
  assert len(entry)==22;assert abs(entry[2]-entry[1]/EXPECTED_TOTAL)<1e-9
  assert abs(entry[3]+math.log2(entry[2]))<1e-9;assert entry[6]>=1
  assert entry[7]<=entry[1];assert entry[8]>=0.0;assert 0.0<=entry[9]<=1.0
  assert abs(entry[14]-(entry[11]-EXPECTED_PRIMARY))<1e-9
  assert abs(entry[20]-(entry[17]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_icosididary_escape_elig_order():
 top_f=[e[1]for e in EXPECTED_ELIGIBLE[4]]
 pm=[e[1]for e in EXPECTED_ELIGIBLE[5]]
 assert top_f==sorted(top_f,reverse=True);assert pm==sorted(pm)
 for stats in EXPECTED_ELIGIBLE[1:3]:
  assert stats[2]<=stats[1]<=stats[3];assert stats[2]<=stats[0]<=stats[3]
def test_analyze_results_identifier_icosididary_escape_summary():
 sv=bP(cD())
 assert sv["summary"]==EXPECTED_SUMMARY
 assert abs(EXPECTED_SUMMARY[0]-EXPECTED_DISTINCT/EXPECTED_TOTAL)<1e-9
 assert abs(EXPECTED_SUMMARY[1]-EXPECTED_TOTAL/EXPECTED_DISTINCT)<1e-9
def test_analyze_results_identifier_icosididary_escape_bands():
 sv=bP(cD())
 assert sv["bands"]==EXPECTED_BANDS
 counts={k:len(v)for k,v in EXPECTED_BANDS.items()}
 assert counts==EXPECTED_BAND_COUNTS;assert sum(counts.values())==EXPECTED_DISTINCT
def test_analyze_results_identifier_icosididary_escape_top_shares():
 ids=cD();assert md(ids)==EXPECTED_TOP_SHARES
 assert EXPECTED_TOP_SHARES[0]<=EXPECTED_TOP_SHARES[1]
 assert EXPECTED_TOP_SHARES[1]<=EXPECTED_TOP_SHARES[2]
def test_analyze_results_identifier_icosididary_escape_top10():
 freq=ja(cD())
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_TOP10
def test_analyze_results_identifier_icosididary_escape_bottom10():
 freq=ja(cD())
 ranked=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_BOTTOM10
def test_analyze_results_identifier_icosididary_escape_dist():
 freq=ja(cD())
 dist=dict(sorted(Counter(freq.values()).items()));assert dist==EXPECTED_FOF
 assert sum(dist.values())==EXPECTED_DISTINCT
 assert sum(f*c for f,c in dist.items())==EXPECTED_TOTAL
def test_analyze_results_identifier_icosididary_escape_probes():
 gamma=0.5772156649015328606;assert abs(rH(1)+gamma)<1e-9
 assert abs(q6(1)-math.pi**2/6)<1e-9;assert eT(5)=="00101"
 assert eP(5)=="01101";assert eX(4)=="101000"
 assert bU(1)==[0];assert bU(2)==[1]
 assert bU(3)==[0,0];assert bU(4)==[1,0]
 assert dK(0)==8
 assert bD(b"","primary",64,b"\r\n")==(b"",0,(0,0,0,0,0,
  0,0,-1,0,0,0,0.0,0,(0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0),0,0),[
  ])
 assert bD(b"\x00","primary",64,b"\r\n")[0]==b"\\v00"
 assert bD(b"Hello","primary",64,b"\r\n")[0]==b"\\v36\\v4D\\v4K"b"\\v4K\\v51"
 assert bD(b"\x00\xff","primary",64,b"\r\n")[0]==b"\\v00\\vBD"
 assert bD(b"\x00\x01\x0a\xff","minimal",64,b"\r\n")[0]\
  ==b"\\v0\\v1\\vA\\vBD"
 assert bD(b"\x00\xff","icosihenesc",64,b"\r\n")[0]==b"\\w00\\wC3"
 assert aW(b"\\w00\\wC3\r\n","icosihenesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert aW(b"\\wC4\r\n","icosihenesc",64,b"\r\n",[4
  ])is None
 assert bD(b"\x00\xff","icosaesc",64,b"\r\n")[0]==b"\\i00\\iCF"
 assert aW(b"\\i00\\iCF\r\n","icosaesc",64,b"\r\n",
  [8])==b"\x00\xff"
 assert aW(b"\\iCG\r\n","icosaesc",64,b"\r\n",[4])is None
 assert bD(b"\x00\xff","enneaesc",64,b"\r\n")[0]==b"\\n00\\nD8"
 assert aW(b"\\n00\\nD8\r\n","enneaesc",64,b"\r\n",
  [8])==b"\x00\xff"
 assert aW(b"\\nD9\r\n","enneaesc",64,b"\r\n",[4])is None
 assert bD(b"\x00\xff","octaesc",64,b"\r\n")[0]==b"\\o00\\oE3"
 assert aW(b"\\o00\\oE3\r\n","octaesc",64,b"\r\n",[
  8])==b"\x00\xff"
 assert aW(b"\\oE4\r\n","octaesc",64,b"\r\n",[4])is None
 assert bD(b"\x00\xff","heptaesc",64,b"\r\n")[0]==b"\\e00\\eF0"
 assert aW(b"\\e00\\eF0\r\n","heptaesc",64,b"\r\n",
  [8])==b"\x00\xff"
 assert aW(b"\\eF1\r\n","heptaesc",64,b"\r\n",[4])is None
 assert bD(b"\x00\xff","hexaesc",64,b"\r\n")[0]==b"\\h00\\hFF"
 assert aW(b"\\h00\\hFF\r\n","hexaesc",64,b"\r\n",[
  8])==b"\x00\xff"
 assert aW(b"\\hff\r\n","hexaesc",64,b"\r\n",[4])is None
 assert bD(b"\x00\xff","pentaesc",64,b"\r\n")[0]==b"\\p000\\p120"
 assert aW(b"\\p000\\p120\r\n","pentaesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert aW(b"\\p121\r\n","pentaesc",64,b"\r\n",[5])is None
 assert bD(b"\x00\xff","tetraesc",64,b"\r\n")[0]==b"\\q000\\q143"
 assert aW(b"\\q000\\q143\r\n","tetraesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert aW(b"\\q144\r\n","tetraesc",64,b"\r\n",[5])is None
 assert bD(b"\x00\xff","triesc",64,b"\r\n")[0]==b"\\t000\\t168"
 assert aW(b"\\t000\\t168\r\n","triesc",64,b"\r\n",
  [10])==b"\x00\xff"
 assert aW(b"\\t169\r\n","triesc",64,b"\r\n",[5])is None
 assert bD(b"\x00\xff","duoesc",64,b"\r\n")[0]==b"\\d000\\d193"
 assert bD(b"\x00\xff","unesc",64,b"\r\n")[0]==b"\\u000\\u212"
 assert bD(b"\x00\xff","nonesc",64,b"\r\n")[0]==b"\\9000\\9313"
 assert bD(b"\x00\xff","octesc",64,b"\r\n")[0]==b"\\8000\\8377"
 assert bD(b"\x00\xff","septesc",64,b"\r\n")[0]==b"\\7000\\7513"
 assert bD(b"\x00\xff","ternesc",64,b"\r\n")[0]==b"\\t000000\\t100110"
 assert bD(b"Hi&<>$'\\\x00","chrprint",64,b"\r\n")[0]==b"Hi&<>$'\\v44\\v00"
 assert aW(b"\\v00\r\n","primary",64,b"\r\n",[4])==b"\x00"
 assert aW(b"\\v36\\v4D\r\n","primary",64,b"\r\n",[
  8])==b"He"
 assert aW(b"\\vBD\r\n","primary",64,b"\r\n",[4])==b"\xff"
 assert aW(b"\\v0a\r\n","primary",64,b"\r\n",[4])is None
 assert aW(b"\\v0b\r\n","primary",64,b"\r\n",[4])is None
 assert aW(b"\\v0c\r\n","primary",64,b"\r\n",[4])is None
 assert aW(b"\\v0d\r\n","primary",64,b"\r\n",[4])is None
 assert aW(b"\\v0e\r\n","primary",64,b"\r\n",[4])is None
 assert aW(b"\\v0f\r\n","primary",64,b"\r\n",[4])is None
 assert aW(b"\\v0g\r\n","primary",64,b"\r\n",[4])is None
 assert aW(b"\\v0h\r\n","primary",64,b"\r\n",[4])is None
 assert aW(b"\\v0i\r\n","primary",64,b"\r\n",[4])is None
 assert aW(b"\\v0j\r\n","primary",64,b"\r\n",[4])is None
 assert aW(b"\\v0k\r\n","primary",64,b"\r\n",[4])is None
 assert aW(b"\\v0l\r\n","primary",64,b"\r\n",[4])is None
 assert aW(b"\\vBE\r\n","primary",64,b"\r\n",[4])is None
 assert aW(b"\\vLL\r\n","primary",64,b"\r\n",[4])is None
 assert aW(b"\\v0M\r\n","primary",64,b"\r\n",[4])is None
 assert aW(b"\\x00\r\n","primary",64,b"\r\n",[4])is None
 assert aW(b"v00\r\n","primary",64,b"\r\n",[3])is None
 assert aW(b"\\v0\r\n","primary",64,b"\r\n",[3])is None
 assert aW(b"\\v0\\v1\\vA\\vBD\r\n","minimal",64,
  b"\r\n",[13])==b"\x00\x01\x0a\xff"
 assert aW(b"\\v00\r\n","minimal",64,b"\r\n",[4])is None
 assert aW(b"\\d000\\d193\r\n","duoesc",64,b"\r\n",
  [10])==b"\x00\xff"
 assert aW(b"\\d194\r\n","duoesc",64,b"\r\n",[5])is None
 assert aW(b"\\u000\\u212\r\n","unesc",64,b"\r\n",[
  10])==b"\x00\xff"
 assert aW(b"\\u213\r\n","unesc",64,b"\r\n",[5])is None
 assert aW(b"\\9000\\9313\r\n","nonesc",64,b"\r\n",
  [10])==b"\x00\xff"
 assert aW(b"\\9314\r\n","nonesc",64,b"\r\n",[5])is None
 assert aW(b"\\8000\\8377\r\n","octesc",64,b"\r\n",
  [10])==b"\x00\xff"
 assert aW(b"\\8400\r\n","octesc",64,b"\r\n",[5])is None
 assert aW(b"\\7000\\7513\r\n","septesc",64,b"\r\n"
  ,[10])==b"\x00\xff"
 assert aW(b"\\7514\r\n","septesc",64,b"\r\n",[5])is None
 assert aW(b"\\t000000\\t100110\r\n","ternesc",64,
  b"\r\n",[16])==b"\x00\xff"
 assert aW(b"\\t100111\r\n","ternesc",64,b"\r\n",[8
  ])is None
 assert bD(b"\x00\xff","quinesc",64,b"\r\n")[0]==b"\\50000\\52010"
 assert aW(b"\\50000\\52010\r\n","quinesc",64,
  b"\r\n",[12])==b"\x00\xff"
 assert bD(b"\x00\xff","quatesc",64,b"\r\n")[0]==b"\\q0000\\q3333"
 assert aW(b"\\q0000\\q3333\r\n","quatesc",64,
  b"\r\n",[12])==b"\x00\xff"
 assert aW(b"Hi&<>$'\\v44\\v00\r\n","chrprint",64,
  b"\r\n",[15])==b"Hi&<>$'\\\x00"
 assert aW(b"\\v00 \r\n","primary",64,b"\r\n",[5])is None
 assert aW(b"\\v00\t\r\n","primary",64,b"\r\n",[5])is None
 assert aW(b"\xff\\n00\r\n","primary",64,b"\r\n",[5
  ])is None
 mO=bD(b"foob","check",64,b"\r\n")
 qI=aW(mO[0]+b"\r\n","check",64,
  b"\r\n",[len(r)for r in mO[3]])
 assert qI[:4]==b"foob";assert len(qI)==8
 single=da(["a","a","a","a","a"]);assert single["decode_ok"]is True
 assert single["chunks"]==1;assert single["total"]==sum(single["split"].values())
 assert single["header"]+single["payload"]==single["total"]
 assert single["header_vals"][1]=="IDENTIFIERS";assert single["header_vals"][2]==64
 assert single["header_bytes"]==(b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["icosididary_text"].startswith(
  b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["icosididary_text"].endswith(
  b"-----END IDENTIFIERS-----\r\n")
 assert single["fields"][7]==("v_count",single["data_bytes"])
 assert single["fields"][8]==("icosididary_digit_count",2*single[
  "data_bytes"])
 assert single["fields"][9]==("backslase_count",single["data_bytes"])
 assert single["fields"][10]==("icosihenary_digit_count",0)
 assert single["fields"][11]==("x_count",0)
 assert single["fields"][12]==("octal_digit_count",0)
 assert single["fields"][16]==("hex_digit_count",0)
 assert single["fields"][20]==("total_digit_count",2*single["data_bytes"]
  )
 assert single["fields"][5][1]==single["data_bytes"]
 assert single["fields"][13][1]==0;assert single["fields"][14][1]<=64
 pair=da(["a","b","a","b","a","b"]);assert pair["decode_ok"]is True
 assert pair["wlit"]==1;seq=["_a"]*20+["B"]*5+["c","d","e"]
 core=da(seq);assert core["decode_ok"]is True
 assert core["covered"]==len(seq);assert core["trailing"]==0
 assert core["header"]+core["payload"]==core["total"]
 p8=da([f"x{i}"for i in range(70)]);assert p8["chunks"]==1
 assert p8["decode_ok"]is True
 for kw in({"line_size":76},{"line_size":72},{"line_size":0},{
  "alphabet_mode":"boundary","line_size":60},{"alphabet_mode":"minimal"},
  {"alphabet_mode":"icosihenesc"},{"alphabet_mode":"icosaesc"},{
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
  assert da(seq,**kw)["decode_ok"]is True,kw
 assert hN(seq)["decode_ok"]is True
 assert d6(seq)["decode_ok"]is True
 assert hY(seq)["decode_ok"]is True
 assert l6(seq)["decode_ok"]is True
 assert lZ(seq)["decode_ok"]is True;assert r0(seq)["decode_ok"]is True
 assert px(seq)["decode_ok"]is True;assert no(seq)["decode_ok"]is True
 assert n5(seq)["decode_ok"]is True;assert qC(seq)["decode_ok"]is True
 assert iF(seq)["decode_ok"]is True;assert rh(seq)["decode_ok"]is True
 assert iA(seq)["decode_ok"]is True
 assert iA(seq)["decode_ok"]is True
 assert iC(seq)["decode_ok"]is True;assert rb(seq)["decode_ok"]is True
 assert qB(seq)["decode_ok"]is True;assert pf(seq)["decode_ok"]is True
 assert pg(seq)["decode_ok"]is True;assert po(seq)["decode_ok"]is True
 assert qH(seq)["decode_ok"]is True;assert rr(seq)["decode_ok"]is True
 assert mW(seq)["decode_ok"]is True
 assert jH(seq)["decode_ok"]is True;assert ri(seq)["decode_ok"]is True
 assert oJ(seq)["decode_ok"]is True;assert nn(seq)["decode_ok"]is True
 assert s4(seq)["decode_ok"]is True;assert ku(seq)["decode_ok"]is True
 assert qh(seq)["decode_ok"]is True;assert lC(seq)["decode_ok"]is True
 assert nJ(seq)["decode_ok"]is True;assert qd(seq)["decode_ok"]is True
 assert nK(seq)["decode_ok"]is True;assert qf(seq)["decode_ok"]is True
 assert jM(seq)["decode_ok"]is True;assert qa(seq)["decode_ok"]is True
 assert oL(seq)["decode_ok"]is True
 assert iN(seq)["decode_ok"]is True
 assert he(seq)["decode_ok"]is True
 assert nN(seq)["decode_ok"]is True;assert rq(seq)["decode_ok"]is True
 assert fy(seq)==rq(seq)["total"];empty=bP([])
 assert empty["primary"]==0.0;assert empty["eligible"][0]==0
 assert empty["summary"]==[0.0,0.0,0.0,0.0];assert empty["icosididary"][3]==()
 qL=bP(["a"]*20);assert qL["eligible"][0]==1
 assert qL["plugin"][0]==0.0;assert qL["primary"]>0.0
 nU=["a","b","a","c","a","b"];mixed=bP(nU)
 assert mixed["primary"]>0.0
 h_bits= -(0.5*math.log2(0.5)+(1/3)*math.log2(1/3)+(1/6)*math.log2(1/6))
 assert abs(mixed["plugin"][1]-h_bits)<1e-9;assert sq(seq)["decode_ok"]is True
 assert jc(seq)["decode_ok"]is True
 assert os(seq)["decode_ok"]is True;assert n8(seq)["decode_ok"]is True
 assert kO(seq)["decode_ok"]is True;assert qg(seq)["decode_ok"]is True
def test_analyze_results_identifier_icosididary_escape_first_last():
 ids=cD();assert ids[:10]==EXPECTED_FIRST10
 assert ids[-10:]==EXPECTED_LAST10
 digest=hashlib.sha256(repr(ids).encode()).hexdigest();assert digest==EXPECTED_SHA256
 assert iV()==EXPECTED_DOC_ANCHORS
 assert dR()==EXPECTED_DOC_OCCURRENCES
