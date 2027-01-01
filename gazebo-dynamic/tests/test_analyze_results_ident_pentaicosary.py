"""Static parity contract (#9284): scripts/analyze_results.py identifier-pentaicosary-escape
item-sequence codelength profile vs documented
anchors (none invented); assumptions in PR body.
EXPECTED tables live in analyze_results_ident_pentaicosary_expected.py (split to stay
under the 1048576-byte inventory threshold)."""
import ast;import hashlib;import heapq;import math;import re
from collections import Counter;from pathlib import Path
from analyze_results_ident_pentaicosary_expected import (
    EXPECTED_TOTAL,
    EXPECTED_DISTINCT,
    EXPECTED_MAX_FREQUENCY,
    EXPECTED_MAX_SORTED,
    EXPECTED_MIN_FREQUENCY,
    EXPECTED_MIN_SORTED,
    EXPECTED_PLUGIN,
    EXPECTED_PENTAICOSARY,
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
def cO():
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
def jm(ids):
 return Counter(ids)
def g1(ids,target):
 return sorted(x for x,f in jm(ids).items()if f==target)
def n5(vals):
 if not vals:
  return 0.0
 vals=sorted(vals);h=(len(vals)-1)*0.5;lo,hi=math.floor(h),math.ceil(h)
 return vals[lo]+(h-lo)*(vals[hi]-vals[lo])
def sr(vals):
 return sum(vals)/len(vals)if vals else 0.0
def sF(vals):
 if not vals:
  return 0.0
 mu=sr(vals)
 return math.sqrt(sum((v-mu)**2 for v in vals)/len(vals))
def stats4(vals):
 if not vals:
  return(0.0,0.0,0.0,0.0)
 return(r12(sr(vals)),r12(n5(vals)),r12(min(vals)),r12(max(
  vals)))
def vk_of(freq):
 return Counter(f for f in freq.values()if f>0)
def dt(freq):
 freq={x:f for x,f in freq.items()if f>0};n=sum(freq.values())
 if not n:
  return 0.0
 return-sum((f/n)*math.log(f/n)for f in freq.values())
def rT(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result-=1.0/x;x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(math.log(x)-0.5*inv-inv2/12.0+inv2**2/120.0-inv2**3/252.0)
 return result
def rk(x):
 if x<=0:
  return 0.0
 result=0.0
 while x<10:
  result+=1.0/(x*x);x+=1.0
 inv=1.0/x;inv2=inv*inv
 result+=(inv+0.5*inv2+inv*inv2/6.0-inv2**2*inv/30.0+inv2**3*inv/42.0)
 return result
ALPHAS=[10**(-3+0.25*j)for j in range(17)]
def sy(freqs,n=None,v=None,js=None,nR=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 if js is None:
  js=list(range(17))
 if nR is None:
  nR=[0.0]*len(js)
 rows=[]
 for j,lp in zip(js,nR):
  a=ALPHAS[j];big_a=n+v*a
  if big_a>0 and v>0:
   e_val=rT(big_a+1)-sum(((f+a)/big_a)*rT(f+a+1)for f in freqs)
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
 primary=sum(r["w"]*r["e"]for r in rows);sn=rows[0]if rows else None
 for r in rows:
  if sn is None or r["w"]>sn["w"]:
   sn=r
 return{"rows":rows,"primary":primary,"map":sn,"n":n,"v":v}
ii=0.5772156649015328606
def dj(k):
 p4=sum(1/j for j in range(1,k));psi_k= -ii+p4
 alt=sum(((-1)**(j-1))/j for j in range(1,k))
 p9=(math.log(2)-((-1)**(k-1))*(math.log(2)-alt))
 return-psi_k+((-1)**k)*p9
def dm(freq):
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
def dZ(ids):
 freq=jm(ids);n,v=len(ids),len(freq)
 k2=("miller_madow","panzeri_treves","grassberger",
  "hausser_strimmer","chao_shen","basharin_sd","jackknife_entropy",
  "simpson","gini_simpson","renyi_2","berger_parker")
 jM=("chao1","chao1_bc","zelterman","chao_bunge10","chao_lee",
  "efron_thisted10","good_toulmin10","jackknife1","jackknife2",
  "bootstrap","good_turing_v_over_c","margalef","menhinick","ttr")
 if not n or not v:
  return([(label,0.0)for label in k2],[(label,0.0)for label in
   jM],0.0)
 vk=vk_of(freq);v1,v2=vk.get(1,0),vk.get(2,0);h=dt(freq)
 corr=(v-1)/(2*n);s_val=sum(n/f for f in freq.values())
 sC=h+corr+(s_val-1)/(12*n*n)
 grassberger=sum((f/n)*(math.log(n)+dj(f))for f in freq.
  values())
 pH=1-v1/n;h_cs=0.0
 for f in freq.values():
  ph=pH*f/n;denom=1-(1-ph)**n
  if ph>0 and denom>0:
   h_cs-=ph*math.log(ph)/denom
 m2=sum((f/n)*math.log(f/n)**2 for f in freq.values());q_var=max(m2-h*h,0.0)
 sd_b=math.sqrt(q_var/n+(v-1)/(2*n*n))
 if n>=2:
  ql=0.0
  for ident,f in freq.items():
   sN=dict(freq);sN[ident]-=1;ql+=(f/n)*dt(sN)
  nI=n*h-(n-1)*ql
 else:
  nI=h
 ps=[f/n for f in freq.values()];simpson=sum(p*p for p in ps)
 r1=[("miller_madow",h+corr),("panzeri_treves",sC),(
  "grassberger",grassberger),("hausser_strimmer",dm(freq)),
  ("chao_shen",h_cs),("basharin_sd",sd_b),("jackknife_entropy",nI)
  ,("simpson",simpson),("gini_simpson",1-simpson),("renyi_2",-math.log(
  simpson)if simpson>0 else 0.0),("berger_parker",max(ps)),]
 chao1=(v+v1**2/(2*v2)if v2>0 else v+v1*(v1-1)/2);chao1_bc=v+v1*(v1-1)/(2*(v2+1))
 lam_z=2*v2/v1 if v1 else 0.0;q_z=1-math.exp(-lam_z)
 zelterman=v/q_z if q_z>0 else float(v);n_rare=sum(k*vk.get(k,0)for k in range(1,11))
 q_rare=sum(k*k*vk.get(k,0)for k in range(1,11))
 theta=(1-v1*q_rare/n_rare**2 if n_rare else 0.0)
 sU=sum(1 for f in freq.values()if f>10)
 rQ=sum(1 for f in freq.values()if 2<=f<=10)
 kK=(sU+rQ/theta if theta>0 else float(v))
 if pH>0 and n>1:
  kk=sum(f*(f-1)for f in freq.values());gamma2=max(v/pH*kk/(n*(n-1))-1.0,0.0)
  chao_lee=v/pH+v1/pH*gamma2
 else:
  chao_lee=float(v)
 s10=v+sum(((-1)**(k+1))*vk.get(k,0)for k in range(1,11));jack1=v+v1*(n-1)/n
 jack2=(v+v1*(2*n-3)/n-v2*(n-2)**2/(n*(n-1))if n>=2 else 0.0)
 bootstrap=v+sum((1-f/n)**n for f in freq.values())
 jp=(v/pH if pH>0 else float(v))
 q2=[("chao1",chao1),("chao1_bc",chao1_bc),("zelterman",zelterman),
  ("chao_bunge10",kK),("chao_lee",chao_lee),("efron_thisted10",
  float(s10)),("good_toulmin10",float(s10)),("jackknife1",jack1),(
  "jackknife2",jack2),("bootstrap",bootstrap),("good_turing_v_over_c",
  jp),("margalef",(v-1)/math.log(n)if n>1 else 0.0),("menhinick"
  ,v/math.sqrt(n)),("ttr",v/n),]
 return r1,q2,sd_b
def ht(freqs,beta,n=None,v=None):
 freqs=[f for f in freqs if f>0]
 if n is None:
  n=sum(freqs)
 if v is None:
  v=len(freqs)
 big_a=n+v*beta
 if big_a<=0 or not freqs:
  return 0.0,0.0,big_a
 h_val=rT(big_a+1)-sum(((f+beta)/big_a)*rT(f+beta+1)for f in
  freqs)
 hq= -sum(((f+beta)/big_a)*math.log((f+beta)/big_a)for f in freqs if f+
  beta>0)
 return h_val,hq,big_a
def gr(freqs,sO):
 freqs=[f for f in freqs if f>0];n=sum(freqs)
 if not n or sO>=1:
  return 0.0
 return-sum((1-sO)*(f/n)*math.log((1-sO)*(f/n))for f in freqs)
def te(freqs,sO,split):
 base=gr(freqs,sO)
 if sO>0 and split>0:
  return base+sO*math.log(split/sO)
 return base
def mB(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values());n=sum(freqs)
 if not n:
  return 0.0,0.0,0.0
 v1=sum(1 for f in freqs if f==1);sO=v1/(n+v1)if n+v1>0 else 0.0
 return(gr(freqs,sO),te(freqs,sO,v1),sO)
def k3(qs):
 return-sum(q*math.log(q)for q in qs if q>0)
def i6(ps,qs):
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
def kn_qs(freqs,pO=0.75,lam=None,lower=None):
 freqs=[f for f in freqs if f>0];n,v=sum(freqs),len(freqs)
 if not n or not v:
  return[],0.0
 if lam is None:
  lam=pO*v/n
 if lower is None:
  lower=[1/v]*v
 qs=[max(f-pO,0.0)/n+lam*u for f,u in zip(freqs,lower)]
 return qs,lam
def f9(freq):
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
 _,_,_,_,c1,c2,c3=f9(freq)
 def disc(f):
  return c1 if f==1 else c2 if f==2 else c3
 lam=sum(disc(f)for f in freqs)/n;qs=[max(f-disc(f),0.0)/n+lam/v for f in freqs]
 return qs,lam
def lF(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0,0.0
 qs,lam=kn_qs(freqs);qms,_=mkn_qs(freq)
 return k3(qs),k3(qms),lam
def hG(freq):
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
def lE(freq):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 if not freqs:
  return 0.0,0.0
 return(k3(jm_qs(freqs)),hG(freq))
def qb(freq,oG=5,pO=0.75,lower=None,n_q=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"alpha":0.0,"r":0.0,"qs":[],"seen":[],"sum_seen":0.0}
 seen=[f>oG for f in freqs];rR=n if n_q is None else n_q
 qs=[(f-pO)/rR if s else 0.0 for f,s in zip(freqs,seen)]
 sum_seen=sum(q for q,s in zip(qs,seen)if s);sO=1.0-sum_seen
 if not any(not s for s in seen):
  alpha=0.0
  if sum_seen>0:
   qs=[q/sum_seen if s else 0.0 for q,s in zip(qs,seen)];sum_seen=sum(qs)
 else:
  if lower is None:
   u_val=1.0/(v if v_u is None else v_u)if(v if v_u is None else v_u)else 0.0
   lower=[u_val]*v
  sZ=sum(u for u,s in zip(lower,seen)if not s)
  alpha=sO/sZ if sZ else 0.0
  qs=[q if s else alpha*u for q,s,u in zip(qs,seen,lower)]
 return{"h":k3(qs),"alpha":alpha,"r":sO,"qs":qs,"seen":seen,
  "sum_seen":sum_seen}
def hF(freq):
 raw=qb(freq)
 return raw["h"],raw["alpha"],raw["r"]
def sb_raw(freq,oG=5,alpha=0.4,lower=None,n_s=None,v_u=None):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 if not n or not v:
  return{"h":0.0,"z":0.0,"qs":[],"rs":[],"seen":[]}
 seen=[f>oG for f in freqs];rR=n if n_s is None else n_s
 if lower is None:
  vv=v if v_u is None else v_u;u_val=1.0/vv if vv else 0.0;lower=[u_val]*v
 rs=[f/rR if s and rR else alpha*u if not s else 0.0 for f,s,u
  in zip(freqs,seen,lower)]
 z=sum(rs);qs=[r/z if z else 0.0 for r in rs]
 return{"h":k3(qs),"z":z,"qs":qs,"rs":rs,"seen":seen}
def mf(freq):
 raw=sb_raw(freq)
 return raw["h"],raw["z"]
def ff(freq,kmax=10,rq=False,use_z=True,jX=
 None):
 freq={x:f for x,f in freq.items()if f>0};vk=vk_of(freq)
 qG=sorted(k for k,c in vk.items()if c>0);z_of_k={}
 for idx,k in enumerate(qG):
  q=qG[idx-1]if idx else 0;t=(qG[idx+1]if idx+1<len(qG)else 2*k-q)
  z_of_k[k]=ratio(2*vk[k],t-q)
 ks=[k for k in qG if kmax is None or k<=kmax]
 if not ks:
  return ks,z_of_k,0.0,0.0,0.0,[]
 ys=[math.log(z_of_k[k])if use_z and z_of_k[k]>0 else math.log(vk[k])if
  not use_z else 0.0 for k in ks]
 xs=[math.log(k)for k in ks]
 if jX is not None:
  b=jX;a=sr([y-b*x for x,y in zip(xs,ys)])
 elif len(ks)<2:
  b,a=0.0,ys[0]
 else:
  ws=[vk[k]if rq else 1.0 for k in ks];sw=sum(ws)
  mx=sum(w*x for w,x in zip(ws,xs))/sw;my=sum(w*y for w,y in zip(ws,ys))/sw
  denom=sum(w*(x-mx)**2 for w,x in zip(ws,xs))
  b=(sum(w*(x-mx)*(y-my)for w,x,y in zip(ws,xs,ys))/denom if denom else
   0.0)
  a=my-b*mx
 residuals=[y-(a+b*x)for x,y in zip(xs,ys)];my=sr(ys)
 ss_tot=sum((y-my)**2 for y in ys);ss_res=sum(r*r for r in residuals)
 r2=1-ss_res/ss_tot if ss_tot>0 else 0.0
 return ks,z_of_k,a,b,r2,residuals
def ov(k,b):
 if k<1:
  return 0.0
 return(k+1)*(1+1/k)**b
def sX(freq,kmax=10,rq=False,use_z=True,jX=None,
 sO=None,pO="smoothed"):
 freq={x:f for x,f in freq.items()if f>0};freqs=list(freq.values())
 n,v=sum(freqs),len(freqs)
 ks,z_of_k,a,b,r2,residuals=ff(freq,kmax=kmax,rq=
  rq,use_z=use_z,jX=jX)
 if not n or not v:
  return{"h":0.0,"p0":0.0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":z_of_k,
   "residuals":residuals,"qs":[],"fstars":[],"sum_fstar":0.0}
 vk=vk_of(freq);v1=vk.get(1,0);p0=ratio(v1,n)if sO is None else sO
 def p1(k):
  if pO=="none":
   return float(k)
  if pO=="raw_turing"and vk.get(k+1,0)>0 and vk.get(k,0):
   return(k+1)*vk[k+1]/vk[k]
  return ov(k,b)
 fstars=[p1(f)for f in freqs];sum_fstar=sum(fstars)
 qs=[(1-p0)*fs/sum_fstar if sum_fstar else 0.0 for fs in fstars]
 return{"h":k3(qs),"p0":p0,"a":a,"b":b,"r2":r2,"ks":ks,"z_of_k":
  z_of_k,"residuals":residuals,"qs":qs,"fstars":fstars,"sum_fstar":
  sum_fstar}
def jU(freq):
 raw=sX(freq)
 return raw["h"],raw["p0"],raw["a"],raw["b"]
def dp(ids):
 left={x:set()for x in set(ids)};right={x:set()for x in set(ids)}
 for prev,cur in zip(ids,ids[1:]):
  left[cur].add(prev);right[prev].add(cur)
 return({x:len(s)for x,s in left.items()},{x:len(s)for x,s in right.items
  ()})
def hD(tf):
 items=sorted(tf.items())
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
def bV(lengths):
 out={};code,prev=0,0
 for ident,length in sorted(lengths.items(),key=lambda kv:(kv[1],kv[0])):
  code<<=(length-prev);out[ident]=format(code,"b").zfill(length);code+=1;prev=length
 return out
def h6(freq):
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
def ee(freq):
 freq={x:f for x,f in freq.items()if f>0};n,v=sum(freq.values()),len(freq)
 if not n or not v:
  return(0.0,0.0,0.0,0)
 lengths,_,_=hD(freq);h_bits=dt(freq)/math.log(2)
 length=sum(f*lengths[x]for x,f in freq.items())/n
 return(length,h_bits,length-h_bits,max(lengths.values()))
def fJ(ids,alpha,ks=()):
 v=len(set(ids));counts={};total=0.0;prefix={};wanted=set(ks)
 for t,ident in enumerate(ids,start=1):
  before=counts.get(ident,0.0)+alpha;denom=(t-1)+alpha*v
  if denom>0 and before>0:
   total-=math.log2(before/denom)
  counts[ident]=counts.get(ident,0.0)+1
  if t in wanted:
   prefix[t]=total
 return total,prefix
def mZ(x):
 return math.ceil(math.log2(x))if x>1 else 0
def lL(seq):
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
def sj(seq,mA=None):
 parse=lL(seq);v=(len(set(seq))if mA is None else mA)
 literal=mZ(max(v,1))
 bits=sum(mZ(max(b,1))+literal for b in parse["bounds"])
 if parse["incomplete"]is not None:
  bits+=mZ(max(parse["dict_size"],1))
 return parse,float(bits)
def sk(seq):
 n=len(seq);freq=jm(seq)
 h_bits=(dt(freq)/math.log(2)if n else 0.0);parse,bits=sj(seq)
 c=len(parse["phrases"]);norm=(c*math.log2(n)/n if n>1 else 0.0)
 return(h_bits,c,bits,ratio(bits,n),norm)
def mn(x):
 return(1,x)if isinstance(x,str)else(0,x)
def jS(seq):
 sent="__sentinel__";sH=set(seq)
 while sent in sH:
  sent+="_"
 return sent
def ib(ranks):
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
def cd(ranks):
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
def l3(seq,alphabet):
 lst=list(alphabet);out=[]
 for x in seq:
  idx=lst.index(x);out.append(idx)
  if idx:
   lst.pop(idx);lst.insert(0,x)
 return out
def sT(seq):
 runs=[]
 for x in seq:
  if runs and runs[-1][0]==x:
   runs[-1]=(x,runs[-1][1]+1)
  else:
   runs.append((x,1))
 return runs
def bW(counts,total):
 if not total:
  return 0.0
 return-sum((c/total)*math.log2(c/total)for c in counts if c)
def pA(seq,gh="first",qA=None):
 seq=list(seq);n=len(seq);alphabet=sorted(set(seq),key=mn)
 if gh=="none":
  sent=None;ext=seq;rank={x:i for i,x in enumerate(alphabet)}
  order=cd([rank[x]for x in ext])
  last=[ext[i-1]for i in order]if n else[];primary_index=order.index(0)if n else 0
 else:
  sent=jS(seq);ext=seq+[sent]
  if gh=="last":
   rank={x:i for i,x in enumerate(alphabet)};rank[sent]=len(alphabet)
  else:
   rank={sent:0};rank.update({x:i+1 for i,x in enumerate(alphabet)})
  order=ib([rank[x]for x in ext]);last=[ext[i-1]for i in order]
  primary_index=order.index(0)
 m=len(ext);runs=sT(last)
 if qA is not None:
  hQ=list(qA)
 elif sent is not None:
  hQ=[sent]+alphabet
 else:
  hQ=alphabet
 mtf=l3(last,hQ)
 h_mtf_bits=bW(Counter(mtf).values(),m);b_mtf=m*h_mtf_bits
 h_l_bits=bW(Counter(last).values(),m);starts={}
 for pos,x in enumerate(sorted(last,key=lambda y:rank[y])):
  starts.setdefault(x,pos)
 seen=Counter();lf=[]
 for x in last:
  lf.append(starts[x]+seen[x]);seen[x]+=1
 m7=[];idx=primary_index
 for _ in range(m):
  m7.append(last[idx]);idx=lf[idx]
 sM=m7[::-1]
 return{"n":n,"m":m,"sentinel":sent,"primary_index":primary_index,"last":
  last,"runs":runs,"run_count":len(runs),"mtf":mtf,"zero_share":ratio(mtf
  .count(0),m),"h_mtf_bits":h_mtf_bits,"b_mtf":b_mtf,"per_token":ratio(
  b_mtf,n),"h_l_bits":h_l_bits,"b_bwt0":m*h_l_bits,"lf":lf,"inverse_ok":
  sM==ext,}
def qQ(seq,n4=2,method="C",mv=True,qy=None):
 seq=list(seq);n=len(seq);ta=len(set(seq))
 tb=(ta if qy is None else qy)
 contexts={o:{}for o in range(n4+1)};bits=[];probs=[];coded=[]
 escape_counts=Counter()
 for t,x in enumerate(seq):
  prob=1.0;jG=None
  for order in range(n4,-1,-1):
   if order>t:
    escape_counts[order]+=1
    continue
   ctx=tuple(seq[t-order:t])if order else();rN=contexts[order].get(ctx)
   if not rN:
    escape_counts[order]+=1
    continue
   total=sum(rN.values());distinct=len(rN);c=rN.get(x,0)
   if c>0:
    if method=="A":
     factor=c/(total+1)
    elif method=="B":
     factor=(c-0.5)/total
    elif method=="D":
     factor=(2*c-1)/(2*total)
    else:
     factor=c/(total+distinct)
    prob*=factor;jG=order
    break
   if method=="A":
    factor=1/(total+1)
   elif method in("B","D"):
    factor=distinct/(2*total)
   else:
    factor=distinct/(total+distinct)
   prob*=factor;escape_counts[order]+=1
  if jG is None:
   jG= -1;prob*=(1/tb if tb>0 else 1.0)
  probs.append(prob);bits.append(-math.log2(prob)if prob>0 else 0.0)
  coded.append(jG)
  if mv or jG<0:
   top=n4
  else:
   top=jG
  for order in range(min(top,t)+1):
   ctx=tuple(seq[t-order:t])if order else()
   rN=contexts[order].setdefault(ctx,Counter());rN[x]+=1
 return{"bits":bits,"probs":probs,"coded":coded,"escape_counts":
  escape_counts,"contexts":contexts,"total_bits":sum(bits)}
def nS(a,b):
 m=max(a,b)
 return m+math.log(math.exp(a-m)+math.exp(b-m))
def pK(seq,n3=2,alpha=0.5,prior=0.5,kE=None):
 seq=list(seq);n=len(seq);ta=len(set(seq))
 s9=(ta if kE is None else kE);nodes={};bits=[];probs=[]
 kt_bits=[[],[],[]]
 def sx(ctx):
  node=nodes.get(ctx)
  if node is None:
   node={"counts":Counter(),"total":0,"log_pe":0.0,"log_pw":0.0,
    "sum_child":0.0}
   nodes[ctx]=node
  return node
 for t,x in enumerate(seq):
  path=[tuple(seq[t-d:t])if d else()for d in range(min(n3,t)+1)]
  for ctx in path:
   sx(ctx)
  for d in range(3):
   ctx=(tuple(seq[t-d:t])if d and t>=d else());node=nodes.get(ctx)
   c=node["counts"].get(x,0)if node else 0;total=node["total"]if node else 0
   q=((c+alpha)/(total+alpha*s9)if s9>0 else 1.0)
   kt_bits[d].append(-math.log2(q)if q>0 else 0.0)
  jN=nodes[()]["log_pw"]
  for ctx in path:
   node=nodes[ctx]
   if s9>0:
    node["log_pe"]+=math.log((node["counts"].get(x,0)+alpha)/(node[
     "total"]+alpha*s9))
  m4=None;m3=None
  for depth in range(len(path)-1,-1,-1):
   node=nodes[path[depth]];old_pw=node["log_pw"]
   if depth==n3:
    new_pw=node["log_pe"]
   else:
    if m4 is not None:
     node["sum_child"]+=(m3-m4)
    new_pw=nS(math.log(prior)+node["log_pe"],math.log(1-prior)+
     node["sum_child"])
   node["log_pw"]=new_pw;m4,m3=old_pw,new_pw
  delta=nodes[()]["log_pw"]-jN;probs.append(math.exp(delta))
  bits.append(-delta/math.log(2))
  for ctx in path:
   node=nodes[ctx];node["counts"][x]+=1;node["total"]+=1
 return{"bits":bits,"probs":probs,"total_bits":sum(bits),"nodes":nodes,
  "kt_bits":kt_bits}
def qD(node,depth,n3=2,prior=0.5):
 if depth==n3:
  return 1.0
 return math.exp(math.log(prior)+node["log_pe"]-node["log_pw"])
def jK(seq,tie="min_repr",kU="overlap",oG=2,cap=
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
  if kU=="nonoverlap":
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
  if best<oG:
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
def fR(sym,rules):
 if sym[0]=="T":
  return[sym[1]]
 a,b=rules[sym[1]]
 return fR(a,rules)+fR(b,rules)
def fc(seq,**kw):
 seq=list(seq);n=len(seq);v=len(set(seq));core=jK(seq,**kw)
 r_count=len(core["rules"]);m=len(core["final"]);g=m+2*r_count;alphabet=v+r_count
 b_fixed=float(g*mZ(alphabet))if alphabet>1 else 0.0
 return{"core":core,"n":n,"v":v,"r_count":r_count,"m":m,"g":g,"alphabet":
  alphabet,"b_fixed":b_fixed,"per_token":ratio(b_fixed,n),"g_over_n":
  ratio(g,n)}
def pQ(seq,alpha0=0.5,oG=4,beta=0.5,guard=True,reset=True):
 seq=list(seq);v=len(set(seq))
 def n8(b,total):
  return{"b":b,"e":{},"C":total,"next":{},"default":0,"tc":{},"visits":0}
 states=[n8(alpha0,v*alpha0)];current=0;clones=0;bits=[];probs=[];coded_at=[]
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
  ce=states[dest]["visits"]-(1 if dest==current else 0);cloned=False
  if st["tc"][x]>=oG and(not guard or ce>st["tc"][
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
def oj(vals,q):
 if not vals:
  return 0.0
 s=sorted(vals)
 if len(s)==1:
  return float(s[0])
 pos=q*(len(s)-1);lo=math.floor(pos);hi=math.ceil(pos)
 if lo==hi:
  return float(s[int(pos)])
 return s[lo]+(s[hi]-s[lo])*(pos-lo)
def gO(syms):
 try:
  return sorted(syms)
 except TypeError:
  return sorted(syms,key=repr)
def o8(freq,m,alloc="primary"):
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
def om(seq,m=None,alloc="primary",eW="asc",r6=
 False,lower=1<<23,flush=4):
 seq=list(seq);freq=jm(seq);n,v=len(seq),len(freq)
 if m is None:
  m=4096 if v<=4096 else 1
  while m<2*v:
   m<<=1
 elif m<v:
  m=1
  while m<2*v:
   m<<=1
 mbits=int(math.log2(m))if m>0 else 0
 if eW=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=gO(freq)
 q=o8(freq,m,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/m)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/m)*math.log2(q[x]/m)for x in alphabet)if v else 0.0)
 oa=(list(range(n))if r6 else list(range(n-1,-1,-1)));state=lower
 emitted=[];rows=[]
 for pos in oa:
  x=seq[pos];before=state;qq,cc=q[x],cum[x];x_max=((lower>>mbits)<<8)*qq;cnt=0
  while state>=x_max:
   emitted.append(state&255);state>>=8;cnt+=1
  state=((state//qq)<<mbits)+(state%qq)+cc
  rows.append((pos+1,x,qq,cc,before,cnt,state))
 x_final=state;rV=len(emitted)
 if not n:
  total_bits=0.0
 elif flush is None:
  total_bits=8*rV+math.log2(x_final)
 else:
  total_bits=float(8*(rV+flush))
 stack=list(emitted);dstate=x_final;decoded=[];rb=[None]*m if v else[]
 for x in alphabet:
  for slot in range(cum[x],cum[x]+q[x]):
   rb[slot]=x
 ok=True
 for _ in range(n):
  slot=dstate&(m-1);x=rb[slot]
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
 pW=list(reversed(seq))if r6 else list(seq)
 decode_ok=bool(ok and decoded==pW)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"m":m,"mbits":
  mbits,"lower":lower,"ideal":ideal,"cross":cross,"h_q":h_q,"x_final":
  x_final,"emitted":emitted,"e":rV,"total_bits":total_bits,"rows":
  rows,"decode_ok":decode_ok,"decode_final":dstate,"consumed":rV-len
  (stack),"decoded":decoded}
def gP(slot,table_l,r_bits,spread):
 if spread=="bitrev":
  rank=0;x=slot
  for _ in range(r_bits):
   rank=(rank<<1)|(x&1);x>>=1
  return rank
 return(slot*spread)%table_l
def oE(seq,table_l=None,alloc="primary",eW="asc",
 r6=False,end_state=None,h9=None,spread=2654435761):
 seq=list(seq);freq=jm(seq);n,v=len(seq),len(freq)
 if table_l is None:
  table_l=4096 if v<=4096 else 1
  while table_l<2*v:
   table_l<<=1
 elif table_l<v:
  table_l=1
  while table_l<2*v:
   table_l<<=1
 r_bits=int(math.log2(table_l))if table_l>0 else 0
 if eW=="freq":
  alphabet=sorted(freq,key=lambda x:(-freq[x],repr(x)))
 else:
  alphabet=gO(freq)
 q=o8(freq,table_l,alloc)if v else{};cum={};run=0
 for x in alphabet:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in alphabet}if v else{}
 cross=(sum(freq[x]*ideal[x]for x in alphabet)/n if n else 0.0)
 h_q=(-sum((q[x]/table_l)*math.log2(q[x]/table_l)for x in alphabet)if v
  else 0.0)
 ends=[cum[x]+q[x]for x in alphabet];slot_symbol=[];slot_rank=[]
 for slot in range(table_l):
  rank=gP(slot,table_l,r_bits,spread);slot_rank.append(rank)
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
 oa=(list(range(n))if r6 else list(range(n-1,-1,-1)));cur=end_state
 emitted=[];rows=[];nb_by_pos=[0]*n
 for pos in oa:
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
 initial=cur;rV=sum(nb_by_pos)
 if h9 is None:
  h9=r_bits
 total_bits=float(h9+rV)if n else 0.0;stack=list(emitted)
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
 pW=list(reversed(seq))if r6 else list(seq)
 decode_ok=bool(ok and decoded==pW and dstate==end_state and not
  stack)
 return{"freq":freq,"alphabet":alphabet,"q":q,"cum":cum,"l":table_l,"r":
  r_bits,"ideal":ideal,"cross":cross,"h_q":h_q,"slot_symbol":slot_symbol,
  "slot_rank":slot_rank,"slots_of":slots_of,"slot_j":slot_j,"slot_t":
  slot_t,"slot_nb":slot_nb,"initial":initial,"end_state":end_state,
  "emitted":emitted,"e":rV,"total_bits":total_bits,"rows":rows,
  "nb_by_pos":nb_by_pos,"decode_ok":decode_ok,"decode_final":dstate,
  "consumed":rV if decode_ok else 0,"decoded":decoded,"visits":
  visits,"spread":spread}
def f0(m):
 b=0 if m==1 else(m-1).bit_length()
 return b,(1<<b)-m
def fZ(n,m):
 q,rem=divmod(n,m)
 if m==1:
  return q+1
 b,cutoff=f0(m)
 return q+1+(b-1 if rem<cutoff else b)
def ec(n,m,unary="zeros_one"):
 q,rem=divmod(n,m)
 if unary=="ones_zero":
  prefix="1"*q+"0"
 else:
  prefix="0"*q+"1"
 if m==1:
  return prefix
 b,cutoff=f0(m)
 if rem<cutoff:
  return prefix+(format(rem,f"0{b-1}b")if b>1 else"")
 return prefix+format(rem+cutoff,f"0{b}b")
def ge(ids,freq,mode="freq_desc"):
 if mode=="id_asc":
  return gO(freq)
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
def jo(ids,ol="freq_desc",r5=None,unary="zeros_one"):
 ids=list(ids);freq=jm(ids);order=ge(ids,freq,ol)
 ranks={x:i for i,x in enumerate(order)};occ_ranks=[ranks[x]for x in ids]
 if r5 is not None:
  m_star=r5
 elif ids:
  m_star=min(range(1,65),key=lambda m:(sum(fZ(r,m)for r in
   occ_ranks),m))
 else:
  m_star=1
 lengths=[fZ(r,m_star)for r in occ_ranks]
 codewords={x:ec(ranks[x],m_star,unary)for x in order}
 bits="".join(codewords[x]for x in ids);decoded=[];pos=0
 b,cutoff=f0(m_star);ok=True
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
def d9(v):
 return 2*(v.bit_length()-1)+1
def d8(v):
 fl=v.bit_length()-1
 return d9(fl+1)+fl
def ea(v):
 total=1;k=v
 while k>1:
  bits=k.bit_length();total+=bits;k=bits-1
 return total
def fV(v):
 a,b=1,2;k=2
 while b<=v:
  a,b=b,a+b;k+=1
 return k
def e5(v):
 fl=v.bit_length()-1
 return"0"*fl+format(v,"b")
def e1(v):
 fl=v.bit_length()-1;suffix=(format(v-(1<<fl),f"0{fl}b")if fl else"")
 return e5(fl+1)+suffix
def e9(v):
 groups=[];k=v
 while k>1:
  groups.append(format(k,"b"));k=len(groups[-1])-1
 return"".join(reversed(groups))+"0"
def cf(v):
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
def fi(v):
 return"0"*(v-1)+"1"
ih=(("delta",e1,d8),("gamma",
 e5,d9),("omega",e9,ea)
 ,("fibonacci",cf,fV),("unary",fi,
 lambda v:v))
def fv(bits,pos):
 z=0
 while pos<len(bits)and bits[pos]=="0":
  z+=1;pos+=1
 if pos+z+1>len(bits):
  return None,pos
 return int(bits[pos:pos+z+1],2),pos+z+1
def fu(bits,pos):
 head,pos=fv(bits,pos)
 if head is None:
  return None,pos
 fl=head-1
 if pos+fl>len(bits):
  return None,pos
 suffix=int(bits[pos:pos+fl],2)if fl else 0
 return(1<<fl)+suffix,pos+fl
def fw(bits,pos):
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
en={"delta":fu,"gamma":fv,"omega":
 fw}
def k0(ids,ol="freq_desc",offset=0):
 ids=list(ids);freq=jm(ids);order=ge(ids,freq,ol)
 ranks={x:i+1 for i,x in enumerate(order)};coded={x:ranks[x]+offset for x in order}
 totals,codewords,lengths={},{},{}
 for label,cw_fn,len_fn in ih:
  codewords[label]={x:cw_fn(coded[x])for x in order}
  lengths[label]={x:len_fn(coded[x])for x in order}
  totals[label]=sum(lengths[label][x]for x in ids)
 occ_lengths=[lengths["delta"][x]for x in ids];decode={}
 for label in("delta","gamma","omega"):
  bits="".join(codewords[label][x]for x in ids);inv={coded[x]:x for x in order}
  decoded,pos,ok=[],0,True
  for _ in ids:
   value,pos=en[label](bits,pos)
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
def ma(freq,limit=10,nJ=False,rg=False,
 e6=False):
 freq={x:f for x,f in freq.items()if f>0};v=len(freq)
 if not v:
  return{},True,limit
 feasible=v<=(1<<limit);used=limit if feasible else mZ(v)
 if v==1:
  return{next(iter(freq)):1},feasible,used
 asc=gO(freq);rank={x:i for i,x in enumerate(asc)}
 def s0(x):
  return-rank[x]if rg else rank[x]
 s1=[(freq[x],0,s0(x),x)for x in asc]
 s1.sort(key=lambda t:(t[0],t[1],t[2]))
 if e6:
  queue=sorted(s1,key=lambda t:(-t[0],repr(t[3])))
 else:
  queue=list(s1)
 for _level in range(used,1,-1):
  qL=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];qL.append((a[0]+b[0],1,len(qL),(a,b)))
  merged=s1+qL
  merged.sort(key=lambda t:(t[0],-t[1]if nJ else t[1],t[2]));queue=merged
 lengths={x:0 for x in freq}
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*v-2]:
  count(item)
 return lengths,feasible,used
def sE(ids,limit=10,**kw):
 ids=list(ids);freq=jm(ids)
 lengths,feasible,used=ma(freq,limit,**kw);codewords={}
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
oY="\uffffNYT"
def o7(counts,distinct,l5,ju,f4):
 rank={x:i for i,x in enumerate(distinct)};heap=[]
 for x in distinct:
  if x in counts or f4 is not None:
   weight=counts.get(x,0)+(f4 or 0.0)
   heap.append((weight,0,x,rank[x],("leaf",x)))
 if ju:
  heap.append((l5,0,oY,len(distinct),("leaf",oY)))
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
def ke(seq,bitstring,distinct,width,lC,l5,
 me,f4):
 counts={};pos=0;decoded=[];v=len(distinct)
 for _ in range(len(seq)):
  sc=(me or f4 is not None or len(counts)<v)
  root,_paths,rB=o7(counts,distinct,l5,sc,
   f4)
  if root is None:
   return False,pos,len(bitstring)-pos
  node=root
  while node[0]!="leaf":
   if pos>=len(bitstring):
    return False,pos,0
   bit=bitstring[pos];pos+=1;node=node[1]if bit=="0"else node[2]
  if node[1]==oY:
   if width:
    chunk=bitstring[pos:pos+width]
    if len(chunk)<width:
     return False,pos,0
    pos+=width;idx=int(chunk,2)
   else:
    idx=0
   if idx>=len(lC):
    return False,pos,len(bitstring)-pos
   symbol=lC[idx]
  else:
   symbol=node[1]
  decoded.append(symbol);counts[symbol]=counts.get(symbol,0)+1
 ok=decoded==list(seq)and pos==len(bitstring)
 return ok,pos,len(bitstring)-pos
def rD(seq,l5=1.0,me=False,jv="id_asc",
 j3=False,gq=False,f4=None):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct)
 if j3:
  width=mZ(v+1)
 else:
  width=mZ(v)
 if jv=="first":
  lC=[]
  for x in seq:
   if x not in lC:
    lC.append(x)
 else:
  lC=list(distinct)
 p8={x:i for i,x in enumerate(lC)};counts={};rows=[];mV=[]
 attributed={};first_pos={};first_bits={};split=[0,0,0];new_count=0;repeat_count=0
 cum=0
 for pos,x in enumerate(seq,1):
  jO=x in counts;hn=counts.get(x,0)
  if gq:
   counts[x]=hn+1
  sc=(me or f4 is not None or len(counts)<v)
  _root,paths,rB=o7(counts,distinct,l5,sc,
   f4)
  if jO:
   repeat_count+=1
  else:
   new_count+=1;first_pos[x]=pos
  if f4 is not None or jO or gq:
   code=paths[x]
   if jO:
    split[2]+=len(code)
   else:
    split[0]+=len(code)
  else:
   qF=paths[oY];fixed=format(p8[x],"b").zfill(width)if width else""
   code=qF+fixed;split[0]+=len(qF);split[1]+=width
  if not jO:
   first_bits[x]=len(code)
  cum+=len(code);mV.append(code);attributed[x]=attributed.get(x,0)+len(code)
  rows.append((pos,x,jO,hn,code,len(code),cum))
  if not gq:
   counts[x]=hn+1
 bitstring="".join(mV)
 f3=(me or f4 is not None or len(counts)<v)
 _root,final_paths,final_depths=o7(counts,distinct,l5,
  f3,f4)
 if gq:
  decode_ok=False;consumed=0;trailing=len(bitstring)
 elif seq:
  decode_ok,consumed,trailing=ke(seq,bitstring,distinct,width,
   lC,l5,me,f4)
 else:
  decode_ok,consumed,trailing=True,0,0
 return{"total":cum,"rows":rows,"bitstring":bitstring,"occ_lengths":[r[5]
  for r in rows],"attributed":attributed,"first_pos":first_pos,
  "first_bits":first_bits,"split":tuple(split),"new_count":new_count,
  "repeat_count":repeat_count,"final_paths":final_paths,"final_depths":
  final_depths,"decode_ok":decode_ok,"consumed":consumed,"trailing":
  trailing,"width":width,"distinct":distinct}
def fK(seq):
 seq=list(seq);distinct=sorted(set(seq));v=len(distinct);width=mZ(v)
 rank={x:i for i,x in enumerate(distinct)};counts={};total=0;pop=heapq.heappop
 push=heapq.heappush;r9=heapq.heapify
 for x in seq:
  nyt=x not in counts;leaves=[(c,0,s,rank[s],s==x)for s,c in counts.items()]
  if len(counts)<v:
   leaves.append((1.0,0,oY,v,nyt))
  r9(leaves);seqn=v+1;depth=0
  while len(leaves)>1:
   w1,h1,m1,_a,c1=pop(leaves);w2,h2,m2,_b,c2=pop(leaves);pE=c1 or c2
   if pE:
    depth+=1
   push(leaves,(w1+w2,1+(h1 if h1>h2 else h2),m1 if m1<m2 else m2,seqn,
    pE))
   seqn+=1
  total+=depth+(width if nyt else 0);counts[x]=counts.get(x,0)+1
 return total
def kr(seq,i,window,max_len,overlap,j0):
 n=len(seq);py,best_d=0,0;sp=min(max_len,n-i)
 for d in range(1,min(window,i)+1):
  ell=0;limit=sp if overlap else min(sp,d)
  while ell<limit and seq[i+ell]==seq[i-d+ell]:
   ell+=1
  if ell>py or(j0 and ell==py and ell>0):
   py,best_d=ell,d
   if py==sp and not j0:
    break
 return py,best_d
def nZ(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,j0=False,hH=True,lY=True,f7=
 "sorted",width_v=None):
 seq=list(seq);n=len(seq);v=len(set(seq))if width_v is None else width_v
 width=mZ(v)if v>1 else 0;lJ=(1 if hH else 0)+width
 ne=mZ(window)if window>1 else 0
 qd=mZ(max_len-min_match+1)if max_len>=min_match else 0;tokens=[]
 allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter();cum=0;i=0
 while i<n:
  ell,d=kr(seq,i,window,max_len,overlap,j0)
  hv=ell<min_match
  if lazy and not hv and i+1<n:
   pT,rA=kr(seq,i+1,window,max_len,overlap,j0
    )
   if pT>=ell+1:
    hv=True
  if hv:
   charge=lJ;cum+=charge
   tokens.append((i+1,"literal",seq[i],1,charge,cum,(seq[i],)));allocated[i]+=charge
   lit_counts[seq[i]]+=1;i+=1
  else:
   charge=((1 if lY else 0)+ne+qd);cum+=charge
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
def gI(seq,order):
 freq=jm(seq)
 if order=="freq_desc":
  return[x for x,_f in sorted(freq.items(),key=lambda kv:(-kv[1],repr(kv[
   0])))]
 if order=="first":
  seen=[]
  for x in seq:
   if x not in seen:
    seen.append(x)
  return seen
 return gO(freq)
def lR(codes,initial,offset=0,cap=None,pC=None,lZ=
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
  out.extend(cur);skip=(lZ is not None and len(prev)>=lZ)
  if not skip:
   if cap is not None and pC=="freeze"and next_code>=cap:
    pass
   else:
    dictionary[next_code]=prev+(cur[0],);next_code+=1
    if cap is not None and pC=="reset"and next_code>=cap and cap>len(
     initial):
     dictionary={offset+i:(x,)for i,x in enumerate(initial)}
     next_code=offset+len(initial)
  prev=cur
 return{"ok":ok,"out":out,"kwkwk":kwkwk,"final_size":len(dictionary),
  "next_code":next_code}
def qu(seq,order="sorted",offset=0,cap=None,pC=None,
 lZ=None,mC="primary",width_v=None):
 seq=list(seq);n=len(seq);initial=gI(seq,order);v=len(initial)
 dictionary={(x,):offset+i for i,x in enumerate(initial)};next_code=offset+v;raw=[]
 additions=[]
 if n:
  w=(seq[0],);start=1
  for i in range(1,n):
   c=seq[i]
   if lZ is not None and len(w)>=lZ:
    raw.append((start,dictionary[w],w,next_code));w=(c,);start=i+1
   elif w+(c,)in dictionary:
    w=w+(c,)
   else:
    raw.append((start,dictionary[w],w,next_code))
    if cap is not None and pC=="freeze"and next_code>=cap:
     pass
    else:
     phrase=w+(c,);dictionary[phrase]=next_code
     additions.append((next_code,phrase,len(phrase),len(raw)));next_code+=1
     if cap is not None and pC=="reset"and next_code>=cap and cap>v:
      dictionary={(x,):offset+j for j,x in enumerate(initial)};next_code=offset+v
    w=(c,);start=i+1
  raw.append((start,dictionary[w],w,next_code))
 final_size=len(dictionary);widths=[]
 for _start,code,rC,sv in raw:
  if mC=="fixed_final":
   width=mZ(max(2,final_size))
  elif mC=="fixed_initial":
   vv=v if width_v is None else width_v;width=max(1,mZ(vv))
  elif mC=="code_value":
   width=max(1,code.bit_length())
  elif v<=1:
   width=1
  elif offset:
   width=max(1,mZ(sv+1))
  else:
   width=max(1,mZ(sv))
  widths.append(width)
 emissions=[];allocated=[0.0]*n;contain_counts=Counter();multi_counts=Counter();cum=0
 for idx,((start,code,phrase,sv),width)in enumerate(zip(raw,widths),
  1):
  cum+=width;emissions.append((idx,start,code,phrase,len(phrase),width,cum,sv))
  for j,x in enumerate(phrase):
   allocated[start-1+j]+=width/len(phrase)
   if len(phrase)>1:
    multi_counts[x]+=1
  for x in set(phrase):
   contain_counts[x]+=1
 dec=lR([e[2]for e in emissions],initial,offset=offset,cap=cap,
  pC=pC,lZ=lZ)
 return{"total":cum,"emissions":emissions,"additions":additions,
  "allocated":allocated,"contain_counts":contain_counts,"multi_counts":
  multi_counts,"final_size":final_size,"final_next_code":next_code,
  "decode_ok":dec["ok"]and dec["out"]==seq,"covered":len(dec["out"]),
  "trailing":0,"kwkwk":dec["kwkwk"],"decoder_final_size":dec["final_size"
  ]}
def bO(freq,alphabet,limit=15):
 used=[x for x in alphabet if freq.get(x,0)>0];lengths={x:0 for x in alphabet}
 m=len(used)
 if not m:
  return lengths
 if m==1:
  lengths[used[0]]=1
  return lengths
 feasible=m<=(1<<limit);mw=limit if feasible else mZ(m)
 order={x:i for i,x in enumerate(alphabet)}
 s1=sorted([(freq[x],0,order[x],x)for x in used],key=lambda t:(t[0],
  t[1],t[2]))
 queue=list(s1)
 for _level in range(mw,1,-1):
  qL=[]
  for i in range(0,len(queue)-1,2):
   a,b=queue[i],queue[i+1];qL.append((a[0]+b[0],1,len(qL),(a,b)))
  queue=sorted(s1+qL,key=lambda t:(t[0],t[1],t[2]))
 def count(item):
  if item[1]==0:
   lengths[item[3]]+=1
  else:
   count(item[3][0]);count(item[3][1])
 for item in queue[:2*m-2]:
  count(item)
 return lengths
def kh(lengths,alphabet):
 codes={};code,prev=0,0
 for x in sorted((x for x in alphabet if lengths.get(x,0)>0),key=lambda x
  :(lengths[x],alphabet.index(x))):
  ln=lengths[x];code<<=(ln-prev);codes[x]=format(code,"b").zfill(ln);code+=1;prev=ln
 return codes
def hs(seq,window=64,max_len=16,min_match=2,overlap=True,lazy=
 False,j0=False,header_mode="primary",i9=4,qw=15,
 pZ=False,lk=False,pD=False,hJ=False,
 cI=None):
 seq=list(seq);n=len(seq);distinct=gO(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if hJ:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=kr(seq,i,window,max_len,overlap,j0)
  hv=ell<min_match
  if lazy and not hv and i+1<n:
   pT,_dn=kr(seq,i+1,window,max_len,overlap,j0)
   if pT>=ell+1:
    hv=True
  if hv:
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
 if pD:
  alphabet=(distinct+len_syms+[("dist",d)for d in dist_alphabet]+[("eob",
   )])
  freq=Counter(ll_freq)
  for d,c in dist_freq.items():
   freq[("dist",d)]+=c
  lengths=bO(freq,alphabet,qw)
  ll_lengths={x:lengths[x]for x in ll_alphabet}
  dist_lengths={d:lengths[("dist",d)]for d in dist_alphabet}
  codes=kh(lengths,alphabet)
  qj={x:codes[x]for x in ll_alphabet if x in codes}
  kZ={d:codes[("dist",d)]for d in dist_alphabet if("dist",d)in
   codes}
 else:
  if pZ:
   w_ll=mZ(v+16)if v+16>1 else 1;ll_lengths={x:w_ll for x in ll_alphabet}
  else:
   ll_lengths=bO(ll_freq,ll_alphabet,qw)
  if lk:
   dist_lengths={d:6 for d in dist_alphabet}
  else:
   dist_lengths=bO(dist_freq,dist_alphabet,qw)
  qj=kh(ll_lengths,ll_alphabet)
  kZ=kh(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 elif header_mode=="three_only":
  header=3
 elif pD:
  header=3+i9*len(alphabet)
 else:
  lK=(len(ll_alphabet)if cI is None else
   cI)
  header=(3+i9*lK+i9*window)
 tokens=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;kF=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   ll_len=ll_lengths[arg];d_len=0;charge=ll_len;shown=arg
   kF.append(qj[arg]);lit_counts[arg]+=1;covering_counts[arg]+=1
  else:
   ll_len=ll_lengths[("len",ell)];d_len=dist_lengths[arg];charge=ll_len+d_len
   shown=(ell,arg);kF.append(qj[("len",ell)])
   kF.append(kZ[arg])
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
 kF.append(qj[("eob",)]);bits="".join(kF)
 rev_ll={c:x for x,c in qj.items()}
 q0={c:x for x,c in kZ.items()}
 max_ll=max((len(c)for c in rev_ll),default=0)
 max_d=max((len(c)for c in q0),default=0);decoded=[];pos=0;ok=True;trailing=0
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
    if bits[pos:end]in q0:
     hit_d=bits[pos:end]
     break
   if hit_d is None:
    ok=False
    break
   pos+=len(hit_d);d=q0[hit_d]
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
def dB(seq,pos,fW,mode):
 if mode=="single":
  return 0
 if fW:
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
  if fW:
   return 0
  return 1 if base in(1,2)else 2
 if mode=="eight":
  return 2*base+(pos%2)
 raise ValueError(mode)
def b1(mode):
 return{"primary":4,"single":1,"two":3,"eight":8}[mode]
def iZ(seq,window=128,max_len=24,min_match=2,overlap=True,lazy=
 False,j0=False,hm="primary",oq=4,i9=4
 ,header_mode="primary",qw=15,hJ=False):
 seq=list(seq);n=len(seq);distinct=gO(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if hJ:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=kr(seq,i,window,max_len,overlap,j0)
  hv=ell<min_match
  if lazy and not hv and i+1<n:
   pT,_dn=kr(seq,i+1,window,max_len,overlap,j0)
   if pT>=ell+1:
    hv=True
  if hv:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 hl=[];sD=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   sD.append((start,arg))
  else:
   oy=sD[0][0]if sD else start
   hl.append((oy,list(sD),ell,arg));sD=[]
 if sD:
  hl.append((sD[0][0],list(sD),0,0))
 n_ctx=b1(hm);lit_freq=[Counter()for _ in range(n_ctx)]
 lit_contexts={};fW=True
 for _start,lits,_ell,_d in hl:
  for pos1,sym in lits:
   ctx=dB(seq,pos1-1,fW,hm);fW=False
   lit_contexts[pos1]=ctx;lit_freq[ctx][sym]+=1
 lit_lengths=[bO(lit_freq[c],distinct,64 if qw is
  None else qw)for c in range(n_ctx)]
 nN=[kh(lit_lengths[c],distinct)for c in range(n_ctx)]
 m6=sorted({(len(lits),ell)for _s,lits,ell,_d in hl})
 cmd_alphabet=m6+[("eob",)];cmd_freq=Counter()
 for _s,lits,ell,_d in hl:
  cmd_freq[(len(lits),ell)]+=1
 cmd_freq[("eob",)]+=1
 cmd_lengths=bO(cmd_freq,cmd_alphabet,64 if qw is
  None else qw)
 m5=kh(cmd_lengths,cmd_alphabet)
 dist_alphabet=([("short",k)for k in range(oq)]+[("dist",d)for d
  in range(1,window+1)])
 dist_freq=Counter();ring=[];ring_hits=[0]*oq;explicit=0;hj=[]
 for _s,_lits,ell,d in hl:
  if not ell:
   hj.append(None)
   continue
  if oq and d in ring:
   slot=ring.index(d);sym=("short",slot);ring_hits[slot]+=1
  else:
   sym=("dist",d);explicit+=1
  dist_freq[sym]+=1;hj.append(sym)
  if oq:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:oq]
 dist_lengths=bO(dist_freq,dist_alphabet,64 if qw
  is None else qw)
 kZ=kh(dist_lengths,dist_alphabet)
 if header_mode=="excluded":
  header=0
 else:
  header=(6+2+i9*(n_ctx*v+len(cmd_alphabet)+len(dist_alphabet))+
   10*(len(cmd_alphabet)-1))
 commands=[];allocated=[0.0]*n;lit_counts=Counter();covered_counts=Counter()
 covering_counts=Counter();payload=0;kF=[]
 for idx,(start,lits,ell,d)in enumerate(hl,1):
  pair=(len(lits),ell);rL=cmd_lengths[pair];kF.append(m5[pair])
  qh=[];contexts=[]
  for pos1,sym in lits:
   ctx=lit_contexts[pos1];contexts.append(ctx);ln=lit_lengths[ctx][sym]
   qh.append(ln);kF.append(nN[ctx][sym]);allocated[pos1-1]+=ln
   lit_counts[sym]+=1
  pP=0
  if ell:
   sym_d=hj[idx-1];pP=dist_lengths[sym_d]
   kF.append(kZ[sym_d]);kT=start+len(lits)
   for j in range(ell):
    allocated[kT-1+j]+=(rL+pP)/ell
    covered_counts[seq[kT-1+j]]+=1
  charge=rL+sum(qh)+pP;payload+=charge
  commands.append((idx,start,len(lits),ell,d,tuple(contexts),rL,
   pP,tuple(qh),sum(qh),charge,payload))
  ho=[sym for _p,sym in lits]
  if ell:
   cs=start+len(lits);ho+=seq[cs-1:cs-1+ell]
  for x in set(ho):
   covering_counts[x]+=1
 eob_len=cmd_lengths[("eob",)];payload+=eob_len
 kF.append(m5[("eob",)]);bits="".join(kF)
 sP={c:x for x,c in m5.items()}
 sQ=[{c:x for x,c in codes.items()}for codes in nN]
 q0={c:x for x,c in kZ.items()}
 so=max((len(c)for c in sP),default=0)
 sq=[max((len(c)for c in rev),default=0)for rev in sQ]
 qx=max((len(c)for c in q0),default=0)
 def qV(rev,pos,maxlen):
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];pos=0;ok=True;trailing=0;pN=[];cC=True
 while True:
  sym,pos2=qV(sP,pos,so)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   trailing=len(bits)-pos
   break
  ins,ell=sym
  for _ in range(ins):
   if hm=="single":
    ctx=0
   elif cC:
    base=0;ctx=(2*base+(len(decoded)%2)if hm=="eight"else base)
   else:
    prev=decoded[-1]
    if isinstance(prev,str)and prev.startswith("_"):
     base=1
    elif isinstance(prev,str)and prev[:1].isupper():
     base=2
    else:
     base=3
    if hm=="primary":
     ctx=base
    elif hm=="two":
     ctx=1 if base in(1,2)else 2
    else:
     ctx=2*base+(len(decoded)%2)
   cC=False;lit,pos2=qV(sQ[ctx],pos,sq[ctx])
   if lit is None:
    ok=False
    break
   pos=pos2;decoded.append(lit)
  if not ok:
   break
  if ell:
   dsym,pos2=qV(q0,pos,qx)
   if dsym is None:
    ok=False
    break
   pos=pos2
   if dsym[0]=="short":
    if dsym[1]>=len(pN):
     ok=False
     break
    d=pN[dsym[1]]
   else:
    d=dsym[1]
   if d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
   if oq:
    pN=[d]+[x for x in pN if x!=d];pN=pN[:oq]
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
def kj(tf,alphabet,table_l):
 v=len(alphabet)
 if not v:
  return{}
 q={x:1 for x in alphabet};rest=table_l-v
 s5=sum(tf.get(x,0)for x in alphabet)
 if rest<=0 or s5<=0:
  return q
 raw={x:rest*tf.get(x,0)/s5 for x in alphabet}
 base={x:math.floor(raw[x])for x in alphabet}
 for x in alphabet:
  q[x]+=base[x]
 rem=rest-sum(base.values())
 order=sorted(alphabet,key=lambda x:(-(raw[x]-base[x]),-tf.get(x,0),
  repr(x)))
 for x in order[:rem]:
  q[x]+=1
 return q
def oX(seq,window=128,max_len=24,min_match=3,overlap=True,lazy=
 False,j0=False,oq=3,fse_l=4096,hI="fse",
 i9=4,header_mode="primary",qw=15,hJ=False):
 seq=list(seq);n=len(seq);distinct=gO(set(seq));v=len(distinct);raw=[];i=0
 while i<n:
  if hJ:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=kr(seq,i,window,max_len,overlap,j0)
  hv=ell<min_match
  if lazy and not hv and i+1<n:
   pT,_dn=kr(seq,i+1,window,max_len,overlap,j0)
   if pT>=ell+1:
    hv=True
  if hv:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 q8=[];sD=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   sD.append((start,arg))
  else:
   oA=sD[0][0]if sD else start
   q8.append((oA,list(sD),ell,arg));sD=[]
 if sD:
  q8.append((sD[0][0],list(sD),0,0))
 f5=[];jy=[]
 for _s,lits,_ell,_d in q8:
  for pos1,sym in lits:
   f5.append(pos1);jy.append(sym)
 lit_n=len(jy);lit_freq=Counter(jy);table_l=fse_l
 while table_l<max(2,v):
  table_l<<=1
 r_bits=int(math.log2(table_l));q=kj(lit_freq,distinct,table_l);cum={};run=0
 for x in distinct:
  cum[x]=run;run+=q[x]
 ideal={x:-math.log2(q[x]/table_l)for x in distinct};nb_by_pos={}
 if hI=="huffman":
  lit_lengths=bO(lit_freq,distinct,64 if qw is
   None else qw)
  for pos1,sym in zip(f5,jy):
   nb_by_pos[pos1]=lit_lengths[sym]
  renorm_bits=sum(nb_by_pos.values());final_bits=0;lit_bits=renorm_bits
  jn=list(jy);fse_ok=True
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
   x=jy[idx];found=None
   for nb in range(r_bits+1):
    t=cur>>nb
    if q[x]<=t<2*q[x]and nb==r_bits-(t.bit_length()-1):
     found=(t-q[x],nb,t)
     break
   if found is None:
    raise ValueError("FSE encode state")
   j,nb,t=found;emitted.append(cur-(t<<nb));nb_by_pos[f5[idx]]=nb
   cur=table_l+slots_of[x][j]
  initial=cur;renorm_bits=sum(nb_by_pos.values());final_bits=r_bits if lit_n else 0
  lit_bits=renorm_bits+final_bits;stack=list(emitted);dstate=initial;jn=[]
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
   jn.append(x);t=slot_t[slot];nb=slot_nb[slot]
   value=stack.pop()if stack else 0;dstate=(t<<nb)+value
  fse_ok=bool(fse_ok and jn==jy and dstate==table_l and
   not stack)
 ll_values=sorted({len(lits)for _s,lits,_e,_d in q8})
 ll_alphabet=ll_values+[("eob",)]
 ll_freq=Counter(len(lits)for _s,lits,_e,_d in q8);ll_freq[("eob",)]+=1
 ml_alphabet=sorted({ell for _s,_l,ell,_d in q8 if ell})
 ml_freq=Counter(ell for _s,_l,ell,_d in q8 if ell);ring=[]
 ring_hits=[0]*oq;explicit=0;repeat_n=0;mh=[]
 for _s,_lits,ell,d in q8:
  if not ell:
   mh.append(None)
   continue
  if oq and d in ring:
   slot=ring.index(d);sym=("R",slot+1);ring_hits[slot]+=1;repeat_n+=1
  else:
   sym=("OF",d);explicit+=1
  mh.append(sym)
  if oq:
   ring=[d]+[x for x in ring if x!=d];ring=ring[:oq]
 l8={s for s in mh if s}
 of_alphabet=([("R",k+1)for k in range(oq)if("R",k+1)in l8
  ]+sorted((s for s in l8 if s[0]=="OF"),key=lambda s:s[1]))
 of_freq=Counter(s for s in mh if s)
 limit=64 if qw is None else qw
 ll_lengths=bO(ll_freq,ll_alphabet,limit)
 ml_lengths=bO(ml_freq,ml_alphabet,limit)
 of_lengths=bO(of_freq,of_alphabet,limit)
 qj=kh(ll_lengths,ll_alphabet)
 qz=kh(ml_lengths,ml_alphabet)
 qI=kh(of_lengths,of_alphabet)
 cF=sum(1 for s in of_alphabet if s[0]=="OF")
 if header_mode=="excluded":
  header=0
 else:
  header=(8+i9*(v+len(ll_alphabet)+len(ml_alphabet)+len(
   of_alphabet))+6*(len(ll_values)+len(ml_alphabet))+8*cF)
 sequences=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 q6=0;kW=0;kF=[];jf=ratio(final_bits,lit_n)
 for idx,(start,lits,ell,d)in enumerate(q8,1):
  ll=len(lits);ll_len=ll_lengths[ll];ml_len=ml_lengths[ell]if ell else 0
  of_sym=mh[idx-1];of_len=of_lengths[of_sym]if ell else 0
  lit_nb=sum(nb_by_pos[pos1]for pos1,_sym in lits)
  for pos1,_sym in lits:
   allocated[pos1-1]+=nb_by_pos[pos1]+jf
  if ell:
   kT=start+ll
   for j in range(ell):
    allocated[kT-1+j]+=(ll_len+ml_len+of_len)/ell
    covered_counts[seq[kT-1+j]]+=1
  charge=lit_nb+ll_len+ml_len+of_len;kW+=charge
  q6+=ll_len+ml_len+of_len;kF.append(qj[ll])
  if ell:
   kF.append(qz[ell]);kF.append(qI[of_sym])
  kR=(of_sym[0]+str(of_sym[1])if of_sym and of_sym[0]=="R"else d)
  sequences.append((idx,start,ll,ell,d,kR,lit_nb,ll_len,ml_len,
   of_len,charge,kW))
  ho=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;ho+=seq[cs-1:cs-1+ell]
  for x in set(ho):
   covering_counts[x]+=1
 eob_len=ll_lengths[("eob",)];q6+=eob_len;kF.append(qj[("eob",)])
 bits="".join(kF);payload=lit_bits+q6
 rev_ll={c:x for x,c in qj.items()};rev_ml={c:x for x,c in qz.items()}
 rev_of={c:x for x,c in qI.items()}
 def qV(rev,pos):
  maxlen=max((len(c)for c in rev),default=0)
  for end in range(pos+1,min(len(bits),pos+maxlen)+1):
   if bits[pos:end]in rev:
    return rev[bits[pos:end]],end
  return None,pos
 decoded=[];nP=list(jn);pos=0;ok=fse_ok;pN=[]
 while ok:
  sym,pos2=qV(rev_ll,pos)
  if sym is None:
   ok=False
   break
  pos=pos2
  if sym==("eob",):
   break
  ll=sym
  if ll>len(nP):
   ok=False
   break
  decoded.extend(nP[:ll]);nP=nP[ll:]
  if len(decoded)==n:
   continue
  if len(decoded)>n:
   ok=False
   break
  ml,pos2=qV(rev_ml,pos)
  if ml is None:
   ok=False
   break
  pos=pos2;of_sym,pos2=qV(rev_of,pos)
  if of_sym is None:
   ok=False
   break
  pos=pos2
  if of_sym[0]=="R":
   if of_sym[1]-1>=len(pN):
    ok=False
    break
   d=pN[of_sym[1]-1]
  else:
   d=of_sym[1]
  if d>len(decoded)or not d:
   ok=False
   break
  for _ in range(ml):
   decoded.append(decoded[-d])
  if oq:
   pN=[d]+[x for x in pN if x!=d];pN=pN[:oq]
 trailing=len(bits)-pos;consumed=lit_bits+pos
 ok=bool(ok and decoded==seq and not nP and pos==q6==len(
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
def qm(seq,window=256,max_len=64,min_match=4,overlap=True,lazy=
 False,j0=False,hS=16,hI="fixed",mq=
 8,header_mode="primary",hJ=False):
 seq=list(seq);n=len(seq);distinct=gO(set(seq));v=len(distinct)
 width_v=max(1,mZ(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hJ:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=kr(seq,i,window,max_len,overlap,j0)
  hv=ell<min_match
  if lazy and not hv and i+1<n:
   pT,_dn=kr(seq,i+1,window,max_len,overlap,j0)
   if pT>=ell+1:
    hv=True
  if hv:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 q8=[];sD=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   sD.append((start,arg))
  else:
   oA=sD[0][0]if sD else start
   q8.append((oA,list(sD),ell,arg));sD=[]
 if sD:
  q8.append((sD[0][0],list(sD),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in q8 for _p,sym in lits)
 if hI=="huffman":
  lit_lengths=bO(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def ns(x):
  return 0 if x<15 else(x-15)//255+1
 header=0 if header_mode=="excluded"else 64;sequences=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();kW=0
 split={"token":0,"ll_ext":0,"ml_ext":0,"offset":0,"literal":0}
 for idx,(start,lits,ell,d)in enumerate(q8,1):
  ll=len(lits);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
  ll_ext=8*ns(ll);ml_ext=8*ns(ell-4)if ell else 0
  qJ=hS if ell else 0
  charge=(mq+ll_ext+ml_ext+qJ+lit_bits);kW+=charge
  split["token"]+=mq;split["ll_ext"]+=ll_ext;split["ml_ext"]+=ml_ext
  split["offset"]+=qJ;split["literal"]+=lit_bits
  for pos1,sym in lits:
   allocated[pos1-1]+=lit_lengths[sym]
  if ell:
   kT=start+ll;per=(mq+ll_ext+ml_ext+qJ)/ell
   for j in range(ell):
    allocated[kT-1+j]+=per;covered_counts[seq[kT-1+j]]+=1
  sequences.append((idx,start,ll,ell,d,mq,lit_bits,ll_ext,ml_ext,
   qJ,charge,kW))
  ho=[sym for _p,sym in lits]
  if ell:
   cs=start+ll;ho+=seq[cs-1:cs-1+ell]
  for x in set(ho):
   covering_counts[x]+=1
 payload=kW;decoded=[]
 nP=[sym for _s,lits,_e,_d in q8 for _p,sym in lits];ok=True
 for _start,lits,ell,d in q8:
  ll=len(lits)
  if ll>len(nP):
   ok=False
   break
  decoded.extend(nP[:ll]);nP=nP[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=header+payload;ok=bool(ok and decoded==seq and not nP)
 return{"total":total,"header":header,"payload":payload,"sequences":
  sequences,"raw":raw,"allocated":allocated,"lit_freq":lit_freq,
  "lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def jY(seq,window=65536,max_len=64,min_match=4,overlap=True,lazy
 =False,j0=False,m8="cheapest",hI="fixed",
 gb="primary",rh="primary",hJ=False):
 seq=list(seq);n=len(seq);distinct=gO(set(seq));v=len(distinct)
 width_v=max(1,mZ(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hJ:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=kr(seq,i,window,max_len,overlap,j0)
  hv=ell<min_match
  if lazy and not hv and i+1<n:
   pT,_dn=kr(seq,i+1,window,max_len,overlap,j0)
   if pT>=ell+1:
    hv=True
  if hv:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 nl=[];sD=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   sD.append((start,arg))
  else:
   if sD:
    nl.append((sD[0][0],list(sD),0,0));sD=[]
   nl.append((start,[],ell,arg))
 if sD:
  nl.append((sD[0][0],list(sD),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in nl for _p,sym in lits)
 if hI=="huffman":
  lit_lengths=bO(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def oD(ll):
  if rh=="extended":
   return 2
  if ll-1<60:
   return 1
  return min(5,1+max(1,(ll-1).bit_length()//8+(1 if(ll-1).bit_length()%8
   else 0)))
 def i4(ell,d):
  if m8=="copy2":
   return 24,"copy_2"
  if m8=="copy4":
   return 40,"copy_4"
  if 4<=ell<=11 and d<2048:
   return 16,"copy_1"
  if d<65536:
   return 24,"copy_2"
  return 40,"copy_4"
 preamble=0
 if gb!="excluded":
  varint=max(1,(n.bit_length()+6)//7 if n else 1);preamble=8*varint
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 kW=0
 split={"preamble":preamble,"literal_tag":0,"literal_payload":0,"copy_1":
  0,"copy_2":0,"copy_4":0}
 for idx,(start,lits,ell,d)in enumerate(nl,1):
  if lits:
   ll=len(lits);tag=8*oD(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;kW+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    kW))
   ho=[sym for _p,sym in lits]
  else:
   charge,label=i4(ell,d);kW+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,kW))
   ho=seq[start-1:start-1+ell]
  for x in set(ho):
   covering_counts[x]+=1
 payload=kW;decoded=[]
 nP=[sym for _s,lits,_e,_d in nl for _p,sym in lits];ok=True
 for _start,lits,ell,d in nl:
  ll=len(lits)
  if ll>len(nP):
   ok=False
   break
  decoded.extend(nP[:ll]);nP=nP[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=preamble+payload;ok=bool(ok and decoded==seq and not nP)
 return{"total":total,"header":preamble,"preamble":preamble,"payload":
  payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq":
  lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def qt(seq,window=65536,max_len=64,min_match=3,overlap=True,lazy=
 False,j0=False,m8="cheapest",hI="fixed",
 header_mode="primary",rh="primary",hJ=False):
 seq=list(seq);n=len(seq);distinct=gO(set(seq));v=len(distinct)
 width_v=max(1,mZ(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hJ:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=kr(seq,i,window,max_len,overlap,j0)
  hv=ell<min_match
  if lazy and not hv and i+1<n:
   pT,_dn=kr(seq,i+1,window,max_len,overlap,j0)
   if pT>=ell+1:
    hv=True
  if hv:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 nl=[];sD=[]
 for start,kind,arg,ell in raw:
  if kind=="literal":
   sD.append((start,arg))
  else:
   if sD:
    nl.append((sD[0][0],list(sD),0,0));sD=[]
   nl.append((start,[],ell,arg))
 if sD:
  nl.append((sD[0][0],list(sD),0,0))
 lit_freq=Counter(sym for _s,lits,_e,_d in nl for _p,sym in lits)
 if hI=="huffman":
  lit_lengths=bO(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 def oD(ll):
  if rh=="extended":
   return 2
  if ll<=18:
   return 1
  return 1+(ll-18+254)//255
 def i4(ell,d):
  if m8=="medium":
   return 24,"medium_copy"
  if m8=="long":
   extra=(max(0,ell-33)+254)//255
   return 24+8*extra,"long_copy"
  if ell<=8 and d<=16384:
   return 16,"short_copy"
  if ell<=33 and d<=49151:
   return 24,"medium_copy"
  extra=(max(0,ell-33)+254)//255
  return 24+8*extra,"long_copy"
 lw=0
 if header_mode!="excluded":
  lw=48
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 kW=0
 split={"header":lw//2,"literal_tag":0,"literal_payload":0,
  "short_copy":0,"medium_copy":0,"long_copy":0,"eos":lw//2}
 for idx,(start,lits,ell,d)in enumerate(nl,1):
  if lits:
   ll=len(lits);tag=8*oD(ll);lit_bits=sum(lit_lengths[sym]for _p,sym in lits)
   charge=tag+lit_bits;kW+=charge;split["literal_tag"]+=tag
   split["literal_payload"]+=lit_bits
   for pos1,sym in lits:
    allocated[pos1-1]+=(lit_lengths[sym]+tag/ll)
   elements.append((idx,"literal",start,ll,0,tag,lit_bits,charge,
    kW))
   ho=[sym for _p,sym in lits]
  else:
   charge,label=i4(ell,d);kW+=charge;split[label]+=charge
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   elements.append((idx,"match",start,ell,d,charge,0,charge,kW))
   ho=seq[start-1:start-1+ell]
  for x in set(ho):
   covering_counts[x]+=1
 payload=kW;decoded=[]
 nP=[sym for _s,lits,_e,_d in nl for _p,sym in lits];ok=True
 for _start,lits,ell,d in nl:
  ll=len(lits)
  if ll>len(nP):
   ok=False
   break
  decoded.extend(nP[:ll]);nP=nP[ll:]
  if ell:
   if not d or d>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-d])
 total=lw+payload;ok=bool(ok and decoded==seq and not nP)
 return{"total":total,"header":lw,"preamble":lw,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "covered_counts":covered_counts,"covering_counts":covering_counts,
  "distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
def nW(seq,window=4096,max_len=273,min_match=2,overlap=True,lazy=
 False,j0=False,qW=4,hI="fixed",header_mode=
 "primary",hJ=False):
 seq=list(seq);n=len(seq);distinct=gO(set(seq));v=len(distinct)
 width_v=max(1,mZ(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hJ:
   raw.append((i+1,"literal",seq[i],1));i+=1
   continue
  ell,d=kr(seq,i,window,max_len,overlap,j0)
  hv=ell<min_match
  if lazy and not hv and i+1<n:
   pT,_dn=kr(seq,i+1,window,max_len,overlap,j0)
   if pT>=ell+1:
    hv=True
  if hv:
   raw.append((i+1,"literal",seq[i],1));i+=1
  else:
   raw.append((i+1,"match",d,ell));i+=ell
 lit_freq=Counter(arg for _s,kind,arg,_e in raw if kind=="literal")
 if hI=="huffman":
  lit_lengths=bO(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 104
 end_marker=0 if header_mode=="excluded"else 32;lv=header+end_marker
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 kW=0
 split={"header":header,"literal":0,"rep_match":0,"explicit_match":0,
  "end_marker":end_marker}
 ring=[]
 for idx,(start,kind,arg,ell)in enumerate(raw,1):
  if kind=="literal":
   charge=2+lit_lengths[arg];op= -1;d=0;split["literal"]+=charge
   allocated[start-1]+=charge;ho=[arg]
  else:
   d=arg;qe=mZ(ell)
   if qW>0 and d in ring:
    op=ring.index(d);charge=4+qe;split["rep_match"]+=charge
   else:
    op= -1;charge=20+qe;split["explicit_match"]+=charge
   if qW>0:
    if d in ring:
     ring.remove(d)
    ring.insert(0,d);del ring[qW:]
   per=charge/ell
   for j in range(ell):
    allocated[start-1+j]+=per;covered_counts[seq[start-1+j]]+=1
   ho=seq[start-1:start-1+ell]
  kW+=charge
  elements.append((idx,kind,start,ell,d,op,charge,kW))
  for x in set(ho):
   covering_counts[x]+=1
 payload=kW;decoded=[];ok=True
 for _s,kind,arg,ell in raw:
  if kind=="literal":
   decoded.append(arg)
  else:
   if not arg or arg>len(decoded):
    ok=False
    break
   for _ in range(ell):
    decoded.append(decoded[-arg])
 total=lv+payload;ok=bool(ok and decoded==seq)
 return{"total":total,"header":lv,"preamble":lv,"payload"
  :payload,"elements":elements,"raw":raw,"allocated":allocated,"lit_freq"
  :lit_freq,"lit_lengths":lit_lengths,"width_v":width_v,"split":split,
  "ring":list(ring),"covered_counts":covered_counts,"covering_counts":
  covering_counts,"distinct":distinct,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0}
def qp(seq,window=8192,max_len=262,min_match=3,overlap=True,lazy=
 False,j0=False,sR=32,hI="fixed",header_mode=
 "primary",oG=8,hJ=False):
 seq=list(seq);n=len(seq);distinct=gO(set(seq));v=len(distinct)
 width_v=max(1,mZ(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hJ:
   raw.append(("literal",i));i+=1
   continue
  ell,d=kr(seq,i,window,max_len,overlap,j0)
  hv=ell<min_match
  if lazy and not hv and i+1<n:
   pT,_dn=kr(seq,i+1,window,max_len,overlap,j0)
   if pT>=ell+1:
    hv=True
  if hv:
   raw.append(("literal",i));i+=1
  else:
   raw.append(("match",i,d,ell));i+=ell
 grouped=[];j=0
 while j<len(raw):
  if raw[j][0]=="match":
   grouped.append(raw[j]);j+=1
   continue
  start=raw[j][1];run=0
  while(j<len(raw)and raw[j][0]=="literal"and run<sR):
   run+=1;j+=1
  grouped.append(("literal",start,run))
 lit_freq=Counter()
 for item in grouped:
  if item[0]=="literal":
   for x in seq[item[1]:item[1]+item[2]]:
    lit_freq[x]+=1
 if hI=="huffman":
  lit_lengths=bO(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;elements=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();kW=0
 split={"control":0,"literal_payload":0,"short_match":0,"long_match":0}
 for idx,item in enumerate(grouped,1):
  if item[0]=="literal":
   _k,start,ll=item;hX=sum(lit_lengths[x]for x in seq[start:start+ll])
   charge=8+hX;split["control"]+=8;split["literal_payload"]+=hX
   per=charge/ll
   for t in range(ll):
    allocated[start+t]+=per
   ho=seq[start:start+ll]
   elements.append((idx,"literal",start+1,ll,0,charge,kW+charge))
  else:
   _k,start,d,ell=item
   if ell<=oG:
    charge=16;split["short_match"]+=charge
   else:
    charge=24;split["long_match"]+=charge
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   ho=seq[start:start+ell]
   elements.append((idx,"match",start+1,ell,d,charge,kW+charge))
  kW+=charge
  for x in set(ho):
   covering_counts[x]+=1
 payload=kW;decoded=[];ok=True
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
def nV(seq,window=1024,max_len=10,min_match=3,overlap=True,lazy=
 False,j0=False,block=8,hI="fixed",header_mode=
 "primary",match_charge=16,hJ=False):
 seq=list(seq);n=len(seq);distinct=gO(set(seq));v=len(distinct)
 width_v=max(1,mZ(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hJ:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=kr(seq,i,window,max_len,overlap,j0)
  hv=ell<min_match
  if lazy and not hv and i+1<n:
   pT,_dn=kr(seq,i+1,window,max_len,overlap,j0)
   if pT>=ell+1:
    hv=True
  if hv:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if hI=="huffman":
  lit_lengths=bO(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;sd=len(raw)
 blocks=(sd+block-1)//block if sd else 0;full_blocks=sd//block
 partial_items=sd%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();kW=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  iX=block if idx<=full_blocks*block else partial_items
  lX=8.0/iX if iX else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+lX
   allocated[start]+=charge;ho=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+lX;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   ho=seq[start:start+ell]
  kW+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),kW if kW!=int(kW)else int(
   kW)))
  for x in set(ho):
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
def nY(seq,window=4096,max_len=18,min_match=3,overlap=True,lazy=
 False,j0=False,block=8,hI="fixed",header_mode=
 "primary",match_charge=16,hJ=False):
 seq=list(seq);n=len(seq);distinct=gO(set(seq));v=len(distinct)
 width_v=max(1,mZ(v))if v>1 else 1;raw=[];i=0
 while i<n:
  if hJ:
   raw.append(("literal",i,1,0));i+=1
   continue
  ell,d=kr(seq,i,window,max_len,overlap,j0)
  hv=ell<min_match
  if lazy and not hv and i+1<n:
   pT,_dn=kr(seq,i+1,window,max_len,overlap,j0)
   if pT>=ell+1:
    hv=True
  if hv:
   raw.append(("literal",i,1,0));i+=1
  else:
   raw.append(("match",i,ell,d));i+=ell
 lit_freq=Counter()
 for kind,start,ell,_d in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if hI=="huffman":
  lit_lengths=bO(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=32 if header_mode=="plus32"else 0;sd=len(raw)
 blocks=(sd+block-1)//block if sd else 0;full_blocks=sd//block
 partial_items=sd%block;elements=[];allocated=[0.0]*n;covered_counts=Counter()
 covering_counts=Counter();kW=0.0
 split={"control_mask":8*blocks,"literal":0,"match":0}
 for idx,(kind,start,ell,d)in enumerate(raw,1):
  iX=block if idx<=full_blocks*block else partial_items
  lX=8.0/iX if iX else 0.0
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base;charge=base+lX
   allocated[start]+=charge;ho=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+lX;per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   ho=seq[start:start+ell]
  kW+=charge
  elements.append((idx,kind,start+1,ell,d,charge if charge!=int(charge)
   else int(charge),kW if kW!=int(kW)else int(
   kW)))
  for x in set(ho):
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
def gH(pos):
 for limit,bits in((16,12),(32,11),(64,10),(128,9),(256,8),(512,7),(1024,
  6),(2048,5)):
  if pos<limit:
   return bits
 return 4
def lO(seq,window=4096,chunk_size=4096,min_match=3,overlap=True,
 lazy=False,j0=False,block=8,hI="fixed",header_mode=
 "primary",match_charge=16,hJ=False,cG=None):
 seq=list(seq);n=len(seq);distinct=gO(set(seq));v=len(distinct)
 width_v=max(1,mZ(v))if v>1 else 1
 chunks=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[];raw=[]
 for ci,chunk in enumerate(chunks):
  base=ci*chunk_size;i=0
  while i<len(chunk):
   if hJ:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
    continue
   lb=cG if cG else gH(i);cap=(1<<lb)+2
   eff_w=min(window,i,1<<(16-lb))
   ell,d=kr(chunk,i,eff_w,cap,overlap,j0);hv=ell<min_match
   if lazy and not hv and i+1<len(chunk):
    lb2=cG if cG else gH(i+1)
    pT,_dn=kr(chunk,i+1,min(window,i+1,1<<(16-lb2)),(1<<lb2
     )+2,overlap,j0)
    if pT>=ell+1:
     hv=True
   if hv:
    raw.append((ci,"literal",base+i,i,1,0,0));i+=1
   else:
    raw.append((ci,"match",base+i,i,ell,d,lb));i+=ell
 lit_freq=Counter()
 for _ci,kind,start,_pos,_ell,_d,_lb in raw:
  if kind=="literal":
   lit_freq[seq[start]]+=1
 if hI=="huffman":
  lit_lengths=bO(lit_freq,distinct,15)
 else:
  lit_lengths={x:width_v for x in distinct}
 header=0 if header_mode=="excluded"else 16*len(chunks)
 eh=[0]*len(chunks)
 for item in raw:
  eh[item[0]]+=1
 blocks=sum((c+block-1)//block for c in eh)
 full_blocks=sum(c//block for c in eh)
 partial_blocks=sum(1 for c in eh if c%block)
 partial_items=eh[-1]%block if eh else 0;pG=Counter()
 iY=[];lD=[]
 for item in raw:
  ci=item[0];hY=pG[ci];pG[ci]+=1;bi=hY//block
  lD.append((ci,bi))
 iW=Counter(lD);block_starts=[];jP=set()
 for item,key in zip(raw,lD):
  if key not in jP:
   jP.add(key);block_starts.append(item[2]+1)
 elements=[];allocated=[0.0]*n;covered_counts=Counter();covering_counts=Counter()
 kW=0.0
 split={"chunk_header":header,"flag_mask":8*blocks,"literal":0,"match":0}
 fb=[0]*len(chunks)
 for idx,(ci,kind,start,pos,ell,d,lb)in enumerate(raw,1):
  lX=8.0/iW[lD[idx-1]]
  hC=(16.0/eh[ci]if header else 0.0)
  if kind=="literal":
   base=lit_lengths[seq[start]];split["literal"]+=base
   charge=base+lX+hC;allocated[start]+=charge
   ho=seq[start:start+1]
  else:
   base=match_charge;split["match"]+=base;charge=base+lX+hC
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   ho=seq[start:start+ell]
  fb[ci]+=base;kW+=charge
  elements.append((idx,ci,kind,start+1,pos,ell,d,lb,charge if charge!=int
   (charge)else int(charge),kW if kW!=int(kW)else
   int(kW)))
  for x in set(ho):
   covering_counts[x]+=1
 for ci in range(len(chunks)):
  rG=(eh[ci]+block-1)//block
  fb[ci]+=8*rG+(16 if header else 0)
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
 per_chunk=tuple((ci,min(chunk_size,n-ci*chunk_size),eh[ci],
  sum(1 for r in raw if r[0]==ci and r[1]=="literal"),sum(1 for r in raw
  if r[0]==ci and r[1]=="match"),fb[ci])for ci in range(len(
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
def mM(of,ring,jL):
 if jL and of in ring:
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
 if jL:
  ring[:]=[of,ring[0],ring[1]]
 return slot,extra,value
def qv(seq,window=32768,block_size=32768,min_match=2,max_len=257,
 overlap=True,lazy=False,j0=False,jL=True,hI=
 "huffman",header_mode="primary",k9=0,hJ=False):
 seq=list(seq);n=len(seq);distinct=gO(set(seq));v=len(distinct)
 p8={x:i for i,x in enumerate(distinct)}
 width_v=max(1,mZ(v))if v>1 else 1
 kH=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 raw=[]
 for bi,block in enumerate(kH):
  base=bi*block_size;ring=[1,1,1];i=0
  while i<len(block):
   if hJ:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,p8[block[i]],None
     ))
    i+=1
    continue
   ell,d=kr(block,i,window,max_len,overlap,j0)
   hv=ell<min_match
   if lazy and not hv and i+1<len(block):
    pT,_dn=kr(block,i+1,window,max_len,overlap,j0)
    if pT>=ell+1:
     hv=True
   if hv:
    raw.append((bi,"literal",base+i,1,0,-1,-1,0,0,p8[block[i]],None
     ))
    i+=1
   else:
    slot,extra,value=mM(d,ring,jL);lh=min(ell-2,7)
    ls=ell-10 if ell>=10 else None
    raw.append((bi,"match",base+i,ell,d,slot,lh,extra,value,v+slot*8+lh,
     ls))
    i+=ell
 lit_freq=Counter()
 for item in raw:
  if item[1]=="literal":
   lit_freq[seq[item[2]]]+=1
 eg=[0]*len(kH)
 for item in raw:
  eg[item[0]]+=1
 hN=[];e7=[];block_headers=[]
 for bi in range(len(kH)):
  items=[r for r in raw if r[0]==bi];n2=Counter(r[9]for r in items)
  qf=Counter(r[10]for r in items if r[10]is not None)
  ml,_,_=hD(n2);ll,_,_=hD(qf)
  hN.append(ml);e7.append(ll)
  block_headers.append(0 if header_mode=="excluded"else 24+4*len(
   n2)+4*len(qf))
 header=sum(block_headers);elements=[];element_bases=[];allocated=[0.0]*n
 covered_counts=Counter();covering_counts=Counter();kW=0.0
 split={"block_header":header,"main_tree":0,"length_tree":0,
  "extra_offset":0}
 fa=list(block_headers)
 for idx,(bi,kind,start,ell,d,slot,lh,extra,_value,sym,ls)in enumerate(
  raw,1):
  if kind=="literal"and hI=="fixed":
   n1=width_v
  else:
   n1=hN[bi][sym]
  jw=e7[bi][ls]if ls is not None else 0
  k8=extra+(k9 if kind=="match"and slot>=3 else 0)
  split["main_tree"]+=n1;split["length_tree"]+=jw
  split["extra_offset"]+=k8;iS=n1+jw+k8
  element_bases.append(iS)
  hC=(block_headers[bi]/eg[bi]if eg[
   bi]else 0.0)
  charge=iS+hC
  if kind=="literal":
   allocated[start]+=charge;ho=seq[start:start+1]
  else:
   per=charge/ell
   for t in range(ell):
    allocated[start+t]+=per;covered_counts[seq[start+t]]+=1
   ho=seq[start:start+ell]
  fa[bi]+=iS;kW+=charge
  elements.append((idx,bi,kind,start+1,ell,d,slot,lh,extra,charge if
   charge!=int(charge)else int(charge),kW if kW!=int(
   kW)else int(kW)))
  for x in set(ho):
   covering_counts[x]+=1
 payload=split["main_tree"]+split["length_tree"]+split["extra_offset"];decoded=[]
 ok=True
 for bi,block in enumerate(kH):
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
     if jL:
      ring[:]=[of,ring[0],ring[1]]
    else:
     e=slot-3;of=(1<<e)+value
     if jL:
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
 per_block=tuple((bi,min(block_size,n-bi*block_size),eg[bi],
  sum(1 for r in raw if r[0]==bi and r[1]=="literal"),sum(1 for r in raw
  if r[0]==bi and r[1]=="match"),fa[bi])for bi in range(len(
  kH)))
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"raw":raw,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"width_v":width_v,"split":
  split,"blocks":len(kH),"block_size":block_size,"window":window,
  "min_match":min_match,"max_len":max_len,"block_headers":block_headers,
  "main_distinct":sum(len(x)for x in hN),"length_distinct":sum(
  len(x)for x in e7),"covered_counts":covered_counts,
  "covering_counts":covering_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "per_block":per_block}
def b2(sS):
 bits=bin(sS+1)[3:]
 return[int(ch)for ch in reversed(bits)]
def kI(seq,block_size=4096,s6=True,s7=True,s8=True
 ,fd=False,group_size=50,header_mode="primary",ji=
 False):
 seq=list(seq);n=len(seq);distinct=gO(set(seq))
 kH=[seq[i:i+block_size]for i in range(0,n,block_size)]if n else[
  ]
 elements=[];element_bases=[];element_ends=[];allocated=[0.0]*n
 covering_counts=Counter();covered_counts=Counter()
 split={"block_header":0,"selector":0,"table_header":0,"coded":0};block_headers=[]
 block_overheads=[];per_block=[];ss=[];zero_runs=[];huff_lengths=[]
 counts=Counter();a_sizes=[];hB=0;kW=0.0;decoded=[];ok=True
 for bi,block in enumerate(kH):
  base=bi*block_size;eY=gO(set(block));sent=jS(block)
  if fd:
   alphabet=[sent]+eY
  else:
   alphabet=eY+[sent]
  a_size=len(alphabet);a_sizes.append(a_size)
  rank={x:i for i,x in enumerate(alphabet)}
  if s6:
   ext=block+[sent];order=cd([rank[x]for x in ext])
   last=[ext[i-1]for i in order];primary_index=order.index(0)
   i5=[base+i-1 if i else None for i in order]
  else:
   ext=list(block);last=list(block);primary_index=0
   i5=[base+j for j in range(len(block))]
  if s7:
   mtf=l3(last,alphabet)
  else:
   mtf=[]
  ss.extend(mtf)
  dY=([ln for val,ln in sT(mtf)if val==0]if s7
   else[])
  zero_runs.extend(dY);coded=[]
  if s7:
   j=0
   while j<len(mtf):
    if mtf[j]==0 and s8:
     sS=1
     while j+sS<len(mtf)and mtf[j+sS]==0:
      sS+=1
     cover=tuple(range(j,j+sS))
     for sym in b2(sS):
      coded.append((sym,"runa"if sym==0 else"runb",cover))
     j+=sS
    elif mtf[j]==0:
     coded.append((0,"zero",(j,)));j+=1
    else:
     coded.append((mtf[j]+1,"nonzero",(j,)));j+=1
   eob=a_size+1;i2=a_size+2
  else:
   for j,x in enumerate(last):
    coded.append((rank[x],"bwt",(j,)))
   eob=a_size;i2=a_size+1
  coded.append((eob,"eob",()));freq=Counter(sym for sym,_k,_c in coded)
  if ji:
   width=max(1,mZ(i2))if i2>1 else 1
   lengths={sym:(width if freq.get(sym)else 0)for sym in range(
    i2)}
   mo=0
  else:
   lengths=bO(freq,list(range(i2)),20);mo=5
   qR=lengths[0]
   for sym in range(i2):
    mo+=1+2*abs(lengths[sym]-qR);qR=lengths[sym]
  huff_lengths.extend(lengths[sym]for sym in range(i2))
  groups= -(-len(coded)//group_size);hB+=groups;gg=3+15+groups
  jq=0 if header_mode=="excluded"else 48+16+16*(-(-a_size//16))
  kS=sum(lengths[sym]for sym,_k,_c in coded)
  qK=(jq+gg+mo);block_headers.append(jq)
  block_overheads.append(qK);split["block_header"]+=jq
  split["selector"]+=gg;split["table_header"]+=mo
  split["coded"]+=kS
  per_block.append((bi,len(block),a_size,primary_index,len(
   dY),len(coded),groups,qK+kS))
  spread=(qK+lengths[eob])/len(block)
  for t in range(len(block)):
   allocated[base+t]+=spread
  for sym,kind,cover in coded:
   counts[kind]+=1;element_bases.append(lengths[sym])
   if kind=="eob":
    element_ends.append(len(block))
   else:
    element_ends.append(max(cover)+1)
   charge=lengths[sym]+qK/len(coded);kW+=charge
   elements.append((len(elements)+1,bi,sym,kind,charge if charge!=int(
    charge)else int(charge),kW if kW!=int(kW)else
    int(kW)))
   if kind=="eob":
    continue
   share=lengths[sym]/len(cover);ot=set()
   for j in cover:
    pos=i5[j]
    if pos is None:
     for t in range(len(block)):
      allocated[base+t]+=share/len(block)
    else:
     allocated[pos]+=share;ot.add(seq[pos])
   for x in ot:
    covering_counts[x]+=1
  if s7:
   for j,v in enumerate(mtf):
    if v==0 and i5[j]is not None:
     covered_counts[seq[i5[j]]]+=1
  s1=[sym for sym,_k,_c in coded]
  if ji:
   bitstr="".join(format(sym,"b").zfill(width)for sym in s1)
   got=[int(bitstr[i:i+width],2)for i in range(0,len(bitstr),width)]
   consumed=len(bitstr)
  else:
   codes=kh(lengths,list(range(i2)))
   bitstr="".join(codes[sym]for sym in s1)
   rev={c:sym for sym,c in codes.items()};got=[];cur=""
   for ch in bitstr:
    cur+=ch
    if cur in rev:
     got.append(rev[cur]);cur=""
   consumed=len(bitstr)-len(cur)
   if cur:
    ok=False
  if got!=s1 or consumed!=kS:
   ok=False
  if s7:
   su=[];sD=[]
   for sym in got:
    if sym==eob:
     break
    if s8 and sym in(0,1):
     sD.append(sym)
     continue
    if sD:
     sS=sum((d+1)*(1<<k)for k,d in enumerate(sD))
     su.extend([0]*sS);sD=[]
    su.append(0 if sym==0 else sym-1)
   if sD:
    sS=sum((d+1)*(1<<k)for k,d in enumerate(sD))
    su.extend([0]*sS)
   lst=list(alphabet);qc=[]
   for idx in su:
    x=lst[idx];qc.append(x)
    if idx:
     lst.pop(idx);lst.insert(0,x)
  else:
   qc=[alphabet[sym]for sym in got if sym!=eob]
  if s6:
   starts={}
   for pos,x in enumerate(sorted(qc,key=lambda y:rank[y])):
    starts.setdefault(x,pos)
   seen=Counter();lf=[]
   for x in qc:
    lf.append(starts[x]+seen[x]);seen[x]+=1
   m7=[];idx=primary_index
   for _ in range(len(qc)):
    m7.append(qc[idx]);idx=lf[idx]
   sM=m7[::-1];mW=sM[:-1]
   if sM!=ext:
    ok=False
  else:
   mW=qc
  if mW!=block:
   ok=False
  decoded.extend(mW)
 header=split["block_header"];total=sum(split.values());payload=total-header
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"element_ends":
  element_ends,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"blocks":len(kH),"block_size":block_size,"group_size":
  group_size,"block_headers":block_headers,"block_overheads":
  block_overheads,"per_block":tuple(per_block),"mtf":ss,"zero_runs":
  zero_runs,"huff_lengths":huff_lengths,"counts":counts,"a_sizes":a_sizes
  ,"groups":hB,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def dW(value):
 return 8*(-(-max(1,value.bit_length())//7))
def tg(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,j0=False,qW=4,dh=
 False,cS=True,kN="choice",container_mode=
 "primary",f6=2):
 seq=list(seq);n=len(seq);distinct=gO(set(seq));v=len(distinct)
 wlit=max(1,mZ(v))if v else 0
 kP=[seq[i:i+chunk_size]for i in range(0,n,chunk_size)]if n else[
  ]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;chunk_payloads=0;kW=0;decoded=[]
 ok=True
 for ci,chunk in enumerate(kP):
  base=ci*chunk_size;m=len(chunk);raw=[];i=0
  while i<m:
   ell,d=kr(chunk,i,window,max_len,overlap,j0)
   hv=ell<min_match
   if lazy and not hv and i+1<m:
    pT,_dn=kr(chunk,i+1,window,max_len,overlap,j0)
    if pT>=ell+1:
     hv=True
   if hv:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[];tokens=[];mq=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=f6+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    qe=mZ(ell)
    if qW>0 and arg in ring:
     slot=ring.index(arg);charge=4+qe;tkind="rep_match"
    else:
     slot= -1;charge=20+qe;tkind="explicit_match"
    if qW>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[qW:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   mq+=charge
  props=8 if(cS or ci==0)else 0;jA=40+props
  hM=mq+32;go=24;fk=m*wlit
  if kN=="uncompressed":
   choice="uncompressed"
  elif kN=="lzma":
   choice="lzma"
  else:
   choice=("lzma"if jA+hM<=go+
    fk else"uncompressed")
  if dh or ci==0:
   reset="dict+state+props"
  elif cS:
   reset="state+props"
  else:
   reset="none"
  if choice=="lzma":
   jq=jA;hX=hM
  else:
   jq=go;hX=fk;reset="uncompressed"
  chunk_headers+=jq;chunk_payloads+=hX
  sV=(go+fk-jq-hX)
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   jq,hX,sV))
  counts[choice+"_chunk"]+=1;spread=jq/m
  for t in range(m):
   allocated[base+t]+=spread
  if choice=="lzma":
   k1=32/m
   for t in range(m):
    allocated[base+t]+=k1
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1;kW+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,kW))
    element_bases.append(charge);ho=chunk[start:start+ell];per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    for x in set(ho):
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
   kW+=hX
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,
    hX,kW))
   element_bases.append(hX)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   out=list(chunk)
  if out!=chunk:
   ok=False
  decoded.extend(out)
 end_control=8;block_padding=(-(64+chunk_headers+chunk_payloads+end_control))%32
 kL=64
 unpadded= -(-(64+chunk_headers+chunk_payloads+end_control+kL)//8
  )
 varints=(dW(1),dW(unpadded),dW(n)
  )
 nH=8+sum(varints);lB=nH+(-nH)%32+32
 split={"stream_header":96,"block_header":64,"chunk_headers":
  chunk_headers,"chunk_payloads":chunk_payloads,"end_control":end_control
  ,"block_padding":block_padding,"check":kL,"index":lB,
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
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(kP),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"unpadded":unpadded,"varints":varints,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
es=(3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,
 83,99,115,131,163,195,227,258)
dy=(0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,
 0)
dx=(1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,
 769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577)
cU=(0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11
 ,12,12,13,13)
def c5(ml):
 if ml<=3:
  return 257,3,0
 if ml>=258:
  return 285,258,0
 for idx in range(len(es)-1):
  if es[idx]<=ml<es[idx+1]:
   return(257+idx,es[idx],dy[idx])
 return 285,258,0
def cm(of):
 of=min(max(of,1),32768)
 for idx in range(len(dx)-1):
  if dx[idx]<=of<dx[idx+1]:
   return(idx,dx[idx],cU[idx])
 return(29,dx[29],cU[29])
def mK(lengths):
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
def nA(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,j0=False,kG="dynamic",container_mode="primary",
 jC=None,cH=0):
 seq=list(seq);n=len(seq);distinct=gO(set(seq));v=len(distinct)
 wlit=max(1,mZ(v))if v else 0
 if jC:
  chunks=[seq[i:i+jC]for i in range(0,n,jC)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"gzip_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 kW=0;decoded=[];ok=True;pY=tuple(0 for _ in range(286))
 lg=tuple(0 for _ in range(30));pX=tuple(0 for _ in range(19))
 nu=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*jC if jC else 0);m=len(chunk)
  e0=gO(set(chunk))
  sym_of={x:i for i,x in enumerate(e0)};raw=[]
  if kG=="stored":
   raw=[]
  elif kG=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=kr(chunk,i,window,max_len,overlap,j0);emit=ell<min_match
    if lazy and not emit and i+1<m:
     pT,_dn=kr(chunk,i+1,window,max_len,overlap,j0
      )
     if pT>=ell+1:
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
    ll_freq[c5(ell)[0]]+=1;dist_freq[cm(arg)[0]]+=1
  if kG!="stored":
   ll_freq[256]+=1
  if kG in("dynamic","static"):
   hK=bO(ll_freq,list(range(286)),15)
   e2=bO(dist_freq,list(range(30)),15)
  elif kG=="fixed":
   hK={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   e2={x:5 for x in range(30)}
  else:
   hK={x:0 for x in range(286)};e2={x:0 for x in range(30)}
  si=[hK[x]for x in range(286)]
  nf=[e2[x]for x in range(30)]
  if kG in("dynamic","static"):
   rle=mK(si+nf);rK=Counter(sym for sym,_t,_e in rle)
   hh=bO(rK,list(range(19)),7)
   table=sum(hh[sym]+extra for sym,_t,extra in rle);block_header=74
  elif kG=="fixed":
   rle=[];hh={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];hh={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   pY=tuple(si);lg=tuple(nf)
   pX=tuple(hh[x]for x in range(19));nu=list(rle)
  mq=0;l0=0;hO=0
  if kG=="stored":
   mq=m*wlit;kW+=mq
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,mq,
    kW))
   element_bases.append(mq)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=hK[sym_of[arg]];l0+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=c5(ell);dsym,_db,dextra=cm(arg)
     charge=(hK[lsym]+lextra+e2[dsym]+dextra);hO+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     ho=chunk[start:start+ell]
     for x in set(ho):
      covering_counts[x]+=1
     for x in ho:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    mq+=charge;kW+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     kW))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  pV=(0 if kG=="stored"else hK[256])
  if kG!="stored":
   kW+=pV
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,pV,
    kW))
   element_bases.append(pV);counts["eob"]+=1
  if kG=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+mq+pV))%8
  gzip_header=80+cH;trailer=64;gk=table
  if container_mode=="no_container":
   gzip_header=0;trailer=0
  elif container_mode=="no_header":
   gzip_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   gk=0
  hP=(gzip_header+block_header+gk+mq+
   pV+padding+trailer)
  split["gzip_header"]+=gzip_header;split["block_header"]+=block_header
  split["table"]+=gk;split["tokens"]+=mq;split["eob"]+=pV
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,l0+hO,l0,hO
   ,gzip_header,block_header,gk,mq,pV,padding,
   trailer,hP))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":pY
  ,"dist_lengths":lg,"cl_lengths":pX,"rle":nu,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0}
def oV(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,j0=False,kG="dynamic",container_mode="primary",
 jC=None,cH=0,cinfo=7,flevel=2,fdict=False):
 seq=list(seq);n=len(seq);distinct=gO(set(seq));v=len(distinct)
 wlit=max(1,mZ(v))if v else 0
 if jC:
  chunks=[seq[i:i+jC]for i in range(0,n,jC)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"zlib_header":0,"block_header":0,"table":0,"tokens":0,"eob":0,
  "padding":0,"trailer":0}
 kW=0;decoded=[];ok=True;pY=tuple(0 for _ in range(286))
 lg=tuple(0 for _ in range(30));pX=tuple(0 for _ in range(19))
 nu=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*jC if jC else 0);m=len(chunk)
  e0=gO(set(chunk))
  sym_of={x:i for i,x in enumerate(e0)};raw=[]
  if kG=="stored":
   raw=[]
  elif kG=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=kr(chunk,i,window,max_len,overlap,j0);emit=ell<min_match
    if lazy and not emit and i+1<m:
     pT,_dn=kr(chunk,i+1,window,max_len,overlap,j0
      )
     if pT>=ell+1:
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
    ll_freq[c5(ell)[0]]+=1;dist_freq[cm(arg)[0]]+=1
  if kG!="stored":
   ll_freq[256]+=1
  if kG in("dynamic","static"):
   hK=bO(ll_freq,list(range(286)),15)
   e2=bO(dist_freq,list(range(30)),15)
  elif kG=="fixed":
   hK={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   e2={x:5 for x in range(30)}
  else:
   hK={x:0 for x in range(286)};e2={x:0 for x in range(30)}
  si=[hK[x]for x in range(286)]
  nf=[e2[x]for x in range(30)]
  if kG in("dynamic","static"):
   rle=mK(si+nf);rK=Counter(sym for sym,_t,_e in rle)
   hh=bO(rK,list(range(19)),7)
   table=sum(hh[sym]+extra for sym,_t,extra in rle);block_header=74
  elif kG=="fixed":
   rle=[];hh={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];hh={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   pY=tuple(si);lg=tuple(nf)
   pX=tuple(hh[x]for x in range(19));nu=list(rle)
  mq=0;l0=0;hO=0
  if kG=="stored":
   mq=m*wlit;kW+=mq
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,mq,
    kW))
   element_bases.append(mq)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=hK[sym_of[arg]];l0+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=c5(ell);dsym,_db,dextra=cm(arg)
     charge=(hK[lsym]+lextra+e2[dsym]+dextra);hO+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     ho=chunk[start:start+ell]
     for x in set(ho):
      covering_counts[x]+=1
     for x in ho:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    mq+=charge;kW+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     kW))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  pV=(0 if kG=="stored"else hK[256])
  if kG!="stored":
   kW+=pV
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,pV,
    kW))
   element_bases.append(pV);counts["eob"]+=1
  if kG=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+mq+pV))%8
  zlib_header=16+cH;trailer=32;gk=table
  if container_mode=="no_container":
   zlib_header=0;trailer=0
  elif container_mode=="no_header":
   zlib_header=0
  elif container_mode=="no_trailer":
   trailer=0
  elif container_mode=="no_table":
   gk=0
  hP=(zlib_header+block_header+gk+mq+
   pV+padding+trailer)
  split["zlib_header"]+=zlib_header;split["block_header"]+=block_header
  split["table"]+=gk;split["tokens"]+=mq;split["eob"]+=pV
  split["padding"]+=padding;split["trailer"]+=trailer;counts["member"]+=1
  counts["rle"]+=len(rle)
  per_member.append((mi,m,l0+hO,l0,hO
   ,zlib_header,block_header,gk,mq,pV,padding,
   trailer,hP))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":pY
  ,"dist_lengths":lg,"cl_lengths":pX,"rle":nu,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,"cmf"
  :(cinfo<<4)|8,"flg":((flevel<<6)|(32 if fdict else 0)|((-(((cinfo<<4)|8
  )*256+(flevel<<6)+(32 if fdict else 0)))%31))}
def rv(seq,window=32768,min_match=3,max_len=258,overlap=True,lazy=
 False,j0=False,kG="dynamic",container_mode="primary",
 jC=None,cH=0):
 seq=list(seq);n=len(seq);distinct=gO(set(seq));v=len(distinct)
 wlit=max(1,mZ(v))if v else 0
 if jC:
  chunks=[seq[i:i+jC]for i in range(0,n,jC)]
  if not chunks:
   chunks=[[]]
 else:
  chunks=[seq]
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 len_syms=[];dist_syms=[];len_extras=[];dist_extras=[];per_member=[]
 split={"local_header":0,"central_directory":0,"eocd":0,"extra":0,
  "block_header":0,"table":0,"tokens":0,"eob":0,"padding":0}
 kW=0;decoded=[];ok=True;pY=tuple(0 for _ in range(286))
 lg=tuple(0 for _ in range(30));pX=tuple(0 for _ in range(19))
 nu=[]
 for mi,chunk in enumerate(chunks):
  base=(mi*jC if jC else 0);m=len(chunk)
  e0=gO(set(chunk))
  sym_of={x:i for i,x in enumerate(e0)};raw=[]
  if kG=="stored":
   raw=[]
  elif kG=="static":
   raw=[(i,"literal",chunk[i],1)for i in range(m)]
  else:
   i=0
   while i<m:
    ell,d=kr(chunk,i,window,max_len,overlap,j0);emit=ell<min_match
    if lazy and not emit and i+1<m:
     pT,_dn=kr(chunk,i+1,window,max_len,overlap,j0
      )
     if pT>=ell+1:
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
    ll_freq[c5(ell)[0]]+=1;dist_freq[cm(arg)[0]]+=1
  if kG!="stored":
   ll_freq[256]+=1
  if kG in("dynamic","static"):
   hK=bO(ll_freq,list(range(286)),15)
   e2=bO(dist_freq,list(range(30)),15)
  elif kG=="fixed":
   hK={x:(8 if x<=143 else 9 if x<=255 else 7 if x<=279 else 8)
    for x in range(286)}
   e2={x:5 for x in range(30)}
  else:
   hK={x:0 for x in range(286)};e2={x:0 for x in range(30)}
  si=[hK[x]for x in range(286)]
  nf=[e2[x]for x in range(30)]
  if kG in("dynamic","static"):
   rle=mK(si+nf);rK=Counter(sym for sym,_t,_e in rle)
   hh=bO(rK,list(range(19)),7)
   table=sum(hh[sym]+extra for sym,_t,extra in rle);block_header=74
  elif kG=="fixed":
   rle=[];hh={x:0 for x in range(19)};table=0;block_header=3
  else:
   rle=[];hh={x:0 for x in range(19)};table=32;block_header=3
  if mi==0:
   pY=tuple(si);lg=tuple(nf)
   pX=tuple(hh[x]for x in range(19));nu=list(rle)
  mq=0;l0=0;hO=0
  if kG=="stored":
   mq=m*wlit;kW+=mq
   elements.append((len(elements)+1,mi,"stored",base+1,m,0,mq,
    kW))
   element_bases.append(mq)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   counts["stored"]+=1;out=list(chunk)
  else:
   out=[]
   for start,kind,arg,ell in raw:
    if kind=="literal":
     charge=hK[sym_of[arg]];l0+=1;lit_freq[arg]+=1
     covering_counts[arg]+=1;out.append(arg)
    else:
     lsym,_lb,lextra=c5(ell);dsym,_db,dextra=cm(arg)
     charge=(hK[lsym]+lextra+e2[dsym]+dextra);hO+=1
     ml_vals.append(ell);of_vals.append(arg);len_syms.append(lsym)
     dist_syms.append(dsym);len_extras.append(lextra);dist_extras.append(dextra)
     ho=chunk[start:start+ell]
     for x in set(ho):
      covering_counts[x]+=1
     for x in ho:
      covered_counts[x]+=1
     if not arg or arg>len(out):
      ok=False
     else:
      for _ in range(ell):
       out.append(out[-arg])
    mq+=charge;kW+=charge
    elements.append((len(elements)+1,mi,kind,base+start+1,ell,arg,charge,
     kW))
    element_bases.append(charge);per=charge/ell
    for t in range(ell):
     allocated[base+start+t]+=per
    counts[kind]+=1
  pV=(0 if kG=="stored"else hK[256])
  if kG!="stored":
   kW+=pV
   elements.append((len(elements)+1,mi,"eob",base+m+1,0,256,pV,
    kW))
   element_bases.append(pV);counts["eob"]+=1
  if kG=="stored":
   padding=(-block_header)%8
  else:
   padding=(-(block_header+table+mq+pV))%8
  local_header=328;central_directory=456;eocd=176 if mi==0 else 0
  extra=cH if mi==0 else 0;gk=table
  if container_mode=="no_container":
   local_header=0;central_directory=0;eocd=0;extra=0
  elif container_mode=="no_local":
   local_header=0
  elif container_mode=="no_cd":
   central_directory=0
  elif container_mode=="no_eocd":
   eocd=0
  elif container_mode=="no_table":
   gk=0
  hP=(local_header+central_directory+eocd+extra+block_header+
   gk+mq+pV+padding)
  split["local_header"]+=local_header;split["central_directory"]+=central_directory
  split["eocd"]+=eocd;split["extra"]+=extra;split["block_header"]+=block_header
  split["table"]+=gk;split["tokens"]+=mq;split["eob"]+=pV
  split["padding"]+=padding;counts["member"]+=1;counts["rle"]+=len(rle)
  per_member.append((mi,m,l0+hO,l0,hO
   ,local_header,block_header,gk,mq,pV,padding,
   central_directory,eocd,extra,hP))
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
  "len_extras":len_extras,"dist_extras":dist_extras,"ll_lengths":pY
  ,"dist_lengths":lg,"cl_lengths":pX,"rle":nu,"wlit"
  :wlit,"window":window,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"decode_ok":ok,
  "covered":len(decoded),"consumed":total if ok else 0,"trailing":0,
  "container":(split["local_header"]+split["central_directory"]+split[
  "eocd"]+split["extra"]),"filename_len":11,"entries":len(chunks),
  "method":(0 if kG=="stored"else 8)}
iq=(("name",100),("mode",8),("uid",8),("gid",8),("size",12),(
 "mtime",12),("chksum",8),("typeflag",1),("linkname",100),("magic",6),(
 "version",2),("uname",32),("gname",32),("devmajor",8),("devminor",8),(
 "prefix",155),("padding",12))
def iD(name,size,fmt="ustar",typeflag=b"0",prefix=b""):
 magic=b"ustar "if fmt=="gnu"else b"ustar\x00"
 version=b" \x00"if fmt=="gnu"else b"00"
 parts=[name,b"0000644\x00",b"0000000\x00",b"0000000\x00",("%011o\x00"%
  size).encode(),b"00000000000\x00",b"        ",typeflag,b"",magic,
  version,b"",b"",b"0000000\x00",b"0000000\x00",prefix,b""]
 out=b""
 for(_label,width),val in zip(iq,parts):
  out+=val[:width].ljust(width,b"\x00")
 assert len(out)==512
 return out
def fH(header):
 return sum(header)
def ri(seq,blocking=20,end_blocks=2,record_padding=True,fmt="ustar"
 ,container_mode="primary",data_mode="wlit",k5=None):
 seq=list(seq);n=len(seq);distinct=gO(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mZ(v))if v else 0
 if k5:
  chunks=[seq[i:i+k5]for i in range(0,n,k5)]or[[]]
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
 fT=0;jc=0
 if fmt in("pax","longname"):
  fT=1;jc=1024
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oe=[]
 d4=0;fM=0;eZ=0;jq=0;d5=0
 kW=0;decoded=[];ok=True;hy=None;li=0;qP=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m
  elif data_mode=="utf8":
   data_bytes=sum(len(str(x).encode())+1 for x in chunk);data_bits=8*data_bytes
  elif data_mode=="dictionary":
   rf=m*wlit;data_bytes=dict_bytes+(rf+7)//8;data_bits=rf
  else:
   data_bits=m*wlit;data_bytes=(data_bits+7)//8
  byte_pad=data_bytes*8-data_bits if data_mode in("wlit","dictionary")else 0
  if data_mode=="dictionary":
   byte_pad=(data_bytes-dict_bytes)*8-data_bits
  he=((data_bytes+511)//512)*512 if data_bytes else 0
  mX=he-data_bytes
  hdr=iD(name if fmt!="longname"else b"identifiers",data_bytes,
   fmt="gnu"if fmt=="gnu"else"ustar",prefix=prefix)
  if ei==0:
   hy=hdr;li=data_bytes
  jq+=4096;d5+=8*he;d4+=data_bits
  fM+=byte_pad;eZ+=mX;counts["entry"]+=1
  counts["literal"]+=m;counts["data_block"]+=he//512
  oe.append((ei,m,fmt,data_mode,m,4096,8*he,8*mX+
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   kW+=wlit if data_mode in("wlit","dictionary")else 8
   charge=wlit if data_mode in("wlit","dictionary")else 8
   elements.append((len(elements)+1,ei,"literal",qP+t+1,1,(x,index[
    x]),charge,kW))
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
  qP+=m
 pU=8*512*end_blocks
 subtotal_bytes=512*fT+(512 if fT else 0)+sum(512+(
  (r[8]+511)//512)*512 if r[8]else 512 for r in oe)+512*end_blocks
 if record_padding and blocking:
  record_bytes=(-subtotal_bytes)%(512*blocking)
 else:
  record_bytes=0
 jI=8*record_bytes;k8=8*jc;nq=len(chunks)
 split={"header_name":800*nq,"header_rest":3296*nq,
  "extra_entry":k8,"data_bits":d4,"dictionary":8*
  dict_bytes*nq if data_mode=="dictionary"else 0,"byte_padding":
  fM,"block_padding":8*(sum((((r[8]+511)//512)*512-r[8])if r[8
  ]else 0 for r in oe)),"end_blocks":pU,"record_padding":
  jI}
 if data_mode in("byte8","utf8"):
  pass
 total=sum(split.values());payload=d4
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
 checksum=fH(hy)if hy else 0;total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":nq,
  "chunk_size":k5 or 0,"window":blocking,"per_chunk":tuple(
  oe),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":d5,"packed_bytes":
  d5//8,"metadata":{"bytes":total_bytes,"pack":nq,
  "unpack":end_blocks,"files":nq+fT,"name_bytes":len(
  name)},"lit_bits":d4,"rep_bits":fM,"exp_bits":
  split["block_padding"],"uncomp_bits":jI,"files":nq+
  fT,"fixed":fixed,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"checksum":checksum
  ,"checksum_octal":"%06o"%checksum,"data_bytes":li,
  "data_blocks_bytes":((li+511)//512)*512 if li else 0,
  "total_bytes":total_bytes,"blocking":blocking,"end_blocks":end_blocks,
  "record_bytes":record_bytes,"subtotal_bytes":subtotal_bytes,
  "dict_bytes":dict_bytes,"decode_ok":ok,"covered":len(decoded),
  "consumed":total if ok else 0,"trailing":0}
gw=(("magic",6),("ino",8),("mode",8),("uid",8),("gid",8),(
 "nlink",8),("mtime",8),("filesize",8),("devMajor",8),("devMinor",8),(
 "rdevMajor",8),("rdevMinor",8),("namesize",8),("check",8))
def gA(name,size,fmt="newc",ino=1,mode=0o100644,nlink=1,check=0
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
def mI(fmt,lx,qB):
 total=lx+qB+1
 if fmt in("newc","newc_crc"):
  return(-total)%4
 if fmt=="binary":
  return total%2
 return 0
def eK(fmt,data_bytes):
 if fmt in("newc","newc_crc"):
  return(-data_bytes)%4
 if fmt=="binary":
  return data_bytes%2
 return 0
def na(seq,fmt="newc",trailer=True,archive_block=512,n7=
 "primary",extra_entry=None,container_mode="primary",data_mode="wlit",
 k5=None):
 seq=list(seq);n=len(seq);distinct=gO(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mZ(v))if v else 0
 if k5:
  chunks=[seq[i:i+k5]for i in range(0,n,k5)]or[[]]
 else:
  chunks=[seq]
 if n7=="short":
  name=b"x"
 elif n7=="long":
  name=b"a"*101
 else:
  name=b"identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oe=[]
 d4=0;fM=0;kW=0;decoded=[];ok=True;qP=0
 split={"header_magic":0,"header_fields":0,"name":0,"name_padding":0,
  "extra_entry":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0,"trailer_header":0,"trailer_name":0,"trailer_padding":
  0,"archive_padding":0}
 lj=();li=0;jg=0;e4=0;subtotal_bytes=0
 def jc(kind):
  if kind=="directory":
   return(b"d",0o040755,b"",2)
  if kind=="symlink":
   return(b"link",0o120777,b"identifiers",2)
  return(name,0o100644,b"",1)
 def mP(kind):
  nonlocal subtotal_bytes;ename,emode,edata,eino=jc(kind)
  hdr,_vals=gA(ename,len(edata),fmt=fmt,ino=eino,mode=emode)
  npad=mI(fmt,len(hdr),len(ename));dpad=eK(fmt,len(edata))
  s4=len(hdr)+len(ename)+1+npad+len(edata)+dpad;split["extra_entry"]+=8*s4
  subtotal_bytes+=s4;counts["extra_entry"]+=1
 if extra_entry in("directory","symlink"):
  mP(extra_entry)
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oC=(data_bits+7)//8;data_bytes=dict_bytes+oC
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
  hdr,vals=gA(name,data_bytes,fmt=fmt,check=check)
  npad=mI(fmt,len(hdr),len(name));dpad=eK(fmt,data_bytes)
  if ei==0:
   lj=vals;li=data_bytes;jg=check;e4=dpad
  sm=6 if fmt!="binary"else 2;split["header_magic"]+=8*sm
  split["header_fields"]+=8*(len(hdr)-sm);split["name"]+=8*(len(name)+1)
  split["name_padding"]+=8*npad;split["data_bits"]+=data_bits
  split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
  split["byte_padding"]+=byte_pad;split["data_padding"]+=8*dpad
  i8=len(hdr)+len(name)+1+npad+data_bytes+dpad;subtotal_bytes+=i8
  d4+=data_bits;fM+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  oe.append((ei,m,fmt,data_mode,m,8*(len(hdr)+len(name)+1+npad),8*
   (data_bytes+dpad),byte_pad+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kW+=charge
   elements.append((len(elements)+1,ei,"literal",qP+t+1,1,(x,index[
    x]),charge,kW))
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
  qP+=m
 if extra_entry=="hardlink":
  mP("hardlink")
 trailer_vals=()
 if trailer:
  thdr,trailer_vals=gA(b"TRAILER!!!",0,fmt=fmt,ino=0,mode=0)
  tpad=mI(fmt,len(thdr),10);split["trailer_header"]=8*len(thdr)
  split["trailer_name"]=8*11;split["trailer_padding"]=8*tpad
  subtotal_bytes+=len(thdr)+11+tpad
 if archive_block:
  iG=(-subtotal_bytes)%archive_block
 else:
  iG=0
 split["archive_padding"]=8*iG;total=sum(split.values())
 hX=d4
 if container_mode=="data_only":
  total=hX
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
 header=total-hX
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);nq=len(chunks)
 extra_n=counts.get("extra_entry",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  hX,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  nq,"chunk_size":k5 or 0,"window":archive_block,
  "per_chunk":tuple(oe),"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*(li+e4),
  "packed_bytes":li+e4,"metadata":{"bytes":
  total_bytes,"pack":nq,"unpack":1 if trailer else 0,"files":
  nq+extra_n+(1 if trailer else 0),"name_bytes":len(name)},
  "lit_bits":d4,"rep_bits":fM,"exp_bits":split[
  "data_padding"],"uncomp_bits":split["archive_padding"],"files":
  nq+extra_n,"extra_n":extra_n,"archive_blocks":total_bytes//512
  if archive_block==512 else(total_bytes+511)//512,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":jg,"check_hex":"%08x"%jg,
  "data_bytes":li,"data_padded_bytes":li+e4,
  "total_bytes":total_bytes,"archive_block":archive_block,"trailer":1 if
  trailer else 0,"archive_pad_bytes":iG,"subtotal_bytes":
  subtotal_bytes,"dict_bytes":dict_bytes,"header_vals":lj,
  "header_hex":tuple("%08x"%x for x in lj),"trailer_vals":
  trailer_vals,"trailer_hex":tuple("%08x"%x for x in trailer_vals),
  "magic":"070702"if fmt=="newc_crc"else"070707"if fmt in("odc","binary")
  else"070701","namesize":len(name)+1,"mode":0o100644,
  "header_name_padded":oe[0][5]//8 if oe else 0,
  "trailer_padded":(split["trailer_header"]+split["trailer_name"]+split[
  "trailer_padding"])//8,"decode_ok":ok,"covered":len(decoded),"consumed"
  :total if ok else 0,"trailing":0}
j5=(("name",16),("mtime",12),("uid",6),("gid",6),("mode",8),(
 "size",10),("end_magic",2))
mG=b"!<arch>\n";eo=b"!<thin>\n"
def kf(name_field,size,mtime=0,uid=0,gid=0,mode="100644"):
 vals=(name_field,mtime,uid,gid,mode,size,"`\n")
 renders=(name_field.ljust(16),str(mtime).ljust(12),str(uid).ljust(6),str
  (gid).ljust(6),mode.ljust(8),str(size).ljust(10),"`\n")
 hdr="".join(renders).encode();assert len(hdr)==60,renders
 return hdr,vals,renders
def gy(data_bytes):
 return data_bytes%2
def rE(seq,fmt="primary",n7="primary",extra_member=None,
 container_mode="primary",data_mode="wlit",k5=None,nonzero=False):
 seq=list(seq);n=len(seq);distinct=gO(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mZ(v))if v else 0
 if k5:
  chunks=[seq[i:i+k5]for i in range(0,n,k5)]or[[]]
 else:
  chunks=[seq]
 if n7=="short":
  member_name="x/"
 elif n7=="no_slash":
  member_name="identifiers"
 elif n7=="long":
  member_name="a"*101
 else:
  member_name="identifiers/"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oe=[]
 d4=0;fM=0;kW=0;decoded=[];ok=True;qP=0
 split={"global_magic":64,"header_name":0,"header_mtime":0,"header_uid":0
  ,"header_gid":0,"header_mode":0,"header_size":0,"header_end_magic":0,
  "extra_member":0,"data_bits":0,"dictionary":0,"byte_padding":0,
  "data_padding":0}
 lj=();fX=();li=0;e4=0;la=()
 fU=();mtime,uid,gid=(1,1000,1000)if nonzero else(0,0,0)
 def mQ(jZ):
  nonlocal la,fU
  hdr,vals,renders=kf("//",len(jZ),mtime=mtime,uid=uid,
   gid=gid)
  dpad=gy(len(jZ));s4=60+len(jZ)+dpad
  split["extra_member"]+=8*s4;counts["extra_member"]+=1;la=vals
  fU=renders
 if fmt=="gnu"or n7=="long":
  mQ((member_name+"\n").encode())
 if extra_member=="symbol_table":
  hdr,vals,renders=kf("/",4,mtime=mtime,uid=uid,gid=gid)
  split["extra_member"]+=8*(60+4);counts["extra_member"]+=1;la=vals
  fU=renders
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oC=(data_bits+7)//8;data_bytes=dict_bytes+oC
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
   name_field="#1/11";mk=data_bytes+11;split["extra_member"]+=88
   dpad=gy(mk)
  elif fmt=="gnu"or n7=="long":
   name_field="/0";mk=data_bytes;dpad=gy(data_bytes)
  else:
   name_field=member_name;mk=data_bytes;dpad=gy(data_bytes)
  if fmt=="thin":
   dpad=0
  hdr,vals,renders=kf(name_field,mk,mtime=mtime,uid=uid,
   gid=gid)
  if ei==0:
   lj=vals;fX=renders;li=data_bytes;e4=dpad
  split["header_name"]+=128;split["header_mtime"]+=96;split["header_uid"]+=48
  split["header_gid"]+=48;split["header_mode"]+=64;split["header_size"]+=80
  split["header_end_magic"]+=16
  if fmt=="thin":
   split["data_bits"]+=0;split["byte_padding"]+=0
  else:
   split["data_bits"]+=data_bits
   split["dictionary"]+=8*dict_bytes if data_mode=="dictionary"else 0
   split["byte_padding"]+=byte_pad
  split["data_padding"]+=8*dpad;d4+=data_bits
  fM+=byte_pad if fmt!="thin"else 0;counts["entry"]+=1
  counts["literal"]+=m;stored=0 if fmt=="thin"else data_bytes
  oe.append((ei,m,fmt,data_mode,m,480,8*(stored+dpad),(byte_pad if
   fmt!="thin"else 0)+8*dpad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kW+=charge
   elements.append((len(elements)+1,ei,"literal",qP+t+1,1,(x,index[
    x]),charge,kW))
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
  qP+=m
 total=sum(split.values());hX=0 if fmt=="thin"else d4
 if container_mode=="data_only":
  total=hX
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
 header=total-hX
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);nq=len(chunks)
 extra_n=counts.get("extra_member",0);total_bytes=total//8
 return{"total":total,"header":header,"preamble":header,"payload":
  hX,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  nq,"chunk_size":k5 or 0,"window":68,"per_chunk":tuple(
  oe),"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*((0 if fmt=="thin"else li)+
  e4),"packed_bytes":(0 if fmt=="thin"else li)+
  e4,"metadata":{"bytes":total_bytes,"pack":nq,
  "unpack":extra_n,"files":nq+extra_n,"name_bytes":len(member_name
  )},"lit_bits":d4,"rep_bits":fM,"exp_bits":split
  ["data_padding"],"uncomp_bits":split["extra_member"],"files":nq+
  extra_n,"extra_n":extra_n,"archive_blocks":nq+extra_n,"fixed":
  header,"covering_counts":covering_counts,"covered_counts":
  covered_counts,"distinct":distinct,"check":li,"check_hex":str(
  li).ljust(10),"data_bytes":li,"data_padded_bytes":
  li+e4,"total_bytes":total_bytes,"archive_block":2,
  "trailer":0,"archive_pad_bytes":e4,"subtotal_bytes":
  total_bytes,"dict_bytes":dict_bytes,"header_vals":lj,
  "header_hex":fX,"trailer_vals":la,"trailer_hex":
  fU,"magic":"!<thin>"if fmt=="thin"else"!<arch>","namesize":
  len(member_name),"mode":"100644","header_name_padded":60,
  "trailer_padded":8,"member_name":member_name,"end_magic":(0x60,0x0A),
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
ew=(0x52,0x61,0x72,0x21,0x1A,0x07,0x01,0x00)
dz=(0x52,0x61,0x72,0x21,0x1A,0x07,0x00)
def mO(value):
 out=[];value=int(value)
 while True:
  byte=value&0x7F;value>>=7
  if value:
   out.append(byte|0x80)
  else:
   out.append(byte)
   return bytes(out)
def gN(value):
 return len(mO(value))
def ky(data):
 crc=0xFFFFFFFF
 for byte in data:
  crc^=byte
  for _ in range(8):
   crc=(crc>>1)^(0xEDB88320 if crc&1 else 0)
 return crc^0xFFFFFFFF
def kx(fields):
 size=len(fields);body=mO(size)+fields;crc=ky(body)
 return crc.to_bytes(4,"little")+body,crc,size
def dQ(solid=False):
 fields=(mO(1)+mO(0)+mO(1 if solid else 0))
 return kx(fields)
def eQ():
 fields=(mO(5)+mO(0)+mO(0))
 return kx(fields)
def dP(name,data_bytes,rn=None):
 if rn is None:
  rn=data_bytes
 name_b=name.encode();vals=(2,2,data_bytes,0,rn,32,0,2,len(name_b))
 fields=b"".join(mO(x)for x in vals)+name_b;block,crc,size=kx(fields)
 renders=tuple(tuple(mO(x))for x in vals)+(tuple(name_b),)
 widths=(("crc32",4),("header_size",gN(size)),("type",1),(
  "header_flags",1),("data_size",gN(data_bytes)),("file_flags",
  1),("unpacked_size",gN(rn)),("attributes",1),(
  "compression_info",1),("host_os",1),("name_length",gN(len(
  name_b))),("name",len(name_b)))
 return block,crc,size,vals,renders,widths
def qT(seq,rar4=False,solid=False,extra_block=None,n7=
 "primary",container_mode="primary",data_mode="wlit",k5=None,
 gj=False):
 seq=list(seq);n=len(seq);distinct=gO(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mZ(v))if v else 0
 if k5 or gj:
  size=k5 or 4096;chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if n7=="short":
  member_name="x"
 elif n7=="long":
  member_name="a"*101
 elif n7=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oe=[]
 d4=0;fM=0;kW=0;decoded=[];ok=True;qP=0
 split={"signature":0,"main_header":0,"file_crc":0,"file_header_size":0,
  "file_type":0,"file_header_flags":0,"file_data_size":0,"file_flags":0,
  "file_unpacked":0,"file_attributes":0,"file_compression":0,"file_host":
  0,"file_name_length":0,"file_name":0,"extra_block":0,"data_bits":0,
  "dictionary":0,"byte_padding":0,"end_header":0}
 je={"recovery":24,"encryption":32,"comment":16}
 extra_n=1 if extra_block else 0
 if extra_block:
  split["extra_block"]+=8*je[extra_block];counts["extra_member"]+=1
 first={};td=len(chunks)if gj else 1;ox=7 if rar4 else 8
 lU=13 if rar4 else 8;split["signature"]+=8*ox*td
 split["main_header"]+=8*lU*td;split["end_header"]+=64*td
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oC=(data_bits+7)//8;data_bytes=dict_bytes+oC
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
  directory=n7=="directory";stored=0 if directory else data_bytes
  rn=0 if directory else data_bytes
  block,crc,hsize,vals,renders,widths=dP(member_name,stored,
   rn)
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
  d4+=data_bits;fM+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  oe.append((ei,m,"rar4"if rar4 else"rar5",data_mode,m,8*len(block
   ),8*stored,byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kW+=charge
   elements.append((len(elements)+1,ei,"literal",qP+t+1,1,(x,index[
    x]),charge,kW))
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
  qP+=m
 total=sum(split.values())
 hX=0 if n7=="directory"else d4
 if container_mode=="data_only":
  total=hX
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_signature":
  total-=split["signature"];split["signature"]=0
 elif container_mode=="no_headers":
  ni=("main_header","file_crc","file_header_size","file_type",
   "file_header_flags","file_data_size","file_flags","file_unpacked",
   "file_attributes","file_compression","file_host","file_name_length",
   "file_name","extra_block","end_header")
  total-=sum(split[k]for k in ni)
  for k in ni:
   split[k]=0
 elif container_mode=="no_end":
  total-=split["end_header"];split["end_header"]=0
 header=total-hX
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);nq=len(chunks);total_bytes=total//8
 main_block,main_crc,lW=dQ(solid)
 no,rZ,np=eQ()
 return{"total":total,"header":header,"preamble":header,"payload":
  hX,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":
  nq,"chunk_size":(k5 or 4096)if(k5 or
  gj)else 0,"window":51,"per_chunk":tuple(oe),"counts":
  counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*first["stored"],"packed_bytes":first["stored"],
  "metadata":{"bytes":total_bytes,"pack":nq,"unpack":extra_n,
  "files":nq+extra_n,"name_bytes":len(member_name)},"lit_bits":
  d4,"rep_bits":fM,"exp_bits":split["extra_block"
  ],"uncomp_bits":split["dictionary"],"files":nq+extra_n,"extra_n"
  :extra_n,"archive_blocks":nq+extra_n,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":first["data_bytes"],"check_hex":tuple(
  mO(first["data_bytes"])),"data_bytes":first["data_bytes"],
  "data_padded_bytes":first["stored"],"total_bytes":total_bytes,
  "archive_block":2+nq+extra_n+(2*(td-1)if gj else
  0),"trailer":8,"archive_pad_bytes":0,"subtotal_bytes":total_bytes,
  "dict_bytes":dict_bytes,"header_vals":first["vals"]+(first["hsize"],
  first["crc"],1 if solid else 0,main_crc,lW,rZ,np),
  "header_hex":first["renders"],"trailer_vals":(5,0,0,np,rZ),
  "trailer_hex":tuple(tuple(mO(x))for x in(5,0,0)),"magic":
  dz if rar4 else ew,"namesize":len(member_name)
  ,"mode":32,"header_name_padded":first["block_bytes"],"trailer_padded":8
  ,"member_name":member_name,"end_magic":(5,0,0),"fields":first["widths"]
  ,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0}
ep=tuple(b"MSCF")
def pf(value):
 return int(value).to_bytes(2,"little")
def pg(value):
 return int(value).to_bytes(4,"little")
def pB(seq,gn=0,reserved_area=False,oh=False,
 set_id=0,nG=0,n7="primary",container_mode="primary",
 data_mode="wlit",k5=None,jj=None,block_size=32768):
 seq=list(seq);n=len(seq);distinct=gO(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mZ(v))if v else 0
 size=k5 or jj
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if n7=="short":
  member_name="x"
 elif n7=="long":
  member_name="a"*101
 elif n7=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 directory=n7=="directory";files=len(chunks)
 folders=files if jj else 1
 jc=12 if reserved_area else 24 if oh else 0
 extra_n=1 if reserved_area else 2 if oh else 0
 flags=0x0004 if reserved_area else 0x0003 if oh else 0
 coff_files=36+jc+8*folders;hg=16+len(member_name)+1
 data_start=coff_files+hg*files;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();oe=[];kO=[];d4=0
 fM=0;kW=0;decoded=[];ok=True;qP=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oC=(data_bits+7)//8;data_bytes=dict_bytes+oC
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
  kO.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"blocks":blocks,"byte_pad":byte_pad,"payload":payload}
   )
  d4+=data_bits;fM+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  oe.append((ei,m,"cab",data_mode,m,8*hg,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kW+=charge
   elements.append((len(elements)+1,ei,"literal",qP+t+1,1,(x,index[
    x]),charge,kW))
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
  qP+=m
 total_blocks=sum(r["blocks"]for r in kO)
 ia=sum(r["stored"]for r in kO)
 total_bytes=data_start+ia+8*total_blocks;folder_starts=[]
 cursor=data_start
 if jj:
  for row in kO:
   folder_starts.append(cursor);cursor+=8*row["blocks"]+row["stored"]
 else:
  folder_starts=[data_start]
 bX=[r["blocks"]for r in kO]if jj else[
  total_blocks]
 split={"cfheader_signature":32,"cfheader_reserved1":32,
  "cfheader_cb_cabinet":32,"cfheader_reserved2":32,"cfheader_coff_files":
  32,"cfheader_reserved3":32,"cfheader_version_minor":8,
  "cfheader_version_major":8,"cfheader_c_folders":16,"cfheader_c_files":
  16,"cfheader_flags":16,"cfheader_set_id":16,"cfheader_i_cabinet":16,
  "reserved_area":8*12 if reserved_area else 0,"prev_next_strings":8*24
  if oh else 0,"cffolder_coff_cab_start":32*folders,
  "cffolder_c_cf_data":16*folders,"cffolder_type_compress":16*folders,
  "cffile_cb_file":32*files,"cffile_uoff_folder_start":32*files,
  "cffile_i_folder":16*files,"cffile_date":16*files,"cffile_time":16*
  files,"cffile_attribs":16*files,"cffile_name":8*len(member_name)*files,
  "cffile_nul":8*files,"extra_entry":0,"cfdata_headers":64*total_blocks,
  "data_bits":0 if directory else d4,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":fM}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());hX=0 if directory else d4
 if container_mode=="data_only":
  total=hX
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
 header=total-hX
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kO[0]
 jh=min(block_size,first["stored"])
 archive_blocks=1+folders+files+total_blocks
 header_vals=(0,total_bytes,0,coff_files,0,3,1,folders,files,flags,set_id
  ,nG,folder_starts[0],total_blocks,gn,first["stored"],
  0,0,0x0021,0,0x20)
 header_hex=(tuple(b"MSCF"),tuple(pg(total_bytes)),tuple(pg(
  coff_files)),tuple(pg(folder_starts[0])),tuple(pf(
  total_blocks)),tuple(pf(gn)),tuple(pg(first[
  "stored"])),tuple(member_name.encode()),(0,))
 fields=(("cfheader",36),("cffolder",8),("cffile_fixed",16),("name",len(
  member_name)),("nul",1),("cfdata_header",8))
 return{"total":total,"header":header,"preamble":header,"payload":
  hX,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":block_size,"per_chunk":tuple(oe)
  ,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*ia,"packed_bytes":ia,"metadata":{
  "bytes":total_bytes,"pack":folders,"unpack":total_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":d4,"rep_bits":
  fM,"exp_bits":split["reserved_area"]+split[
  "prev_next_strings"],"uncomp_bits":split["dictionary"],"files":files,
  "extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(pg(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  ia,"total_bytes":total//8,"trailer":8,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0,jh,jh,first["blocks"]),
  "trailer_hex":(tuple(pg(0)),tuple(pf(jh)),tuple(
  pf(jh))),"magic":ep,"namesize":len(
  member_name),"mode":0x20,"header_name_padded":hg,
  "trailer_padded":8,"member_name":member_name,"end_magic":(gn
  ,flags,coff_files),"fields":fields,"decode_ok":ok,"covered":len(decoded
  ),"consumed":total if ok else 0,"trailing":0,"folders":folders,
  "folder_starts":tuple(folder_starts),"folder_blocks":tuple(
  bX),"data_start":data_start,"coff_files":coff_files,
  "total_blocks":total_blocks}
ry=(0x60,0xEA)
def pd(value):
 return int(value).to_bytes(2,"little")
def pe(value):
 return int(value).to_bytes(4,"little")
def pb(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def pv(seq,method=0,nw=None,extended=False,dX=0
 ,file_comment=0,n7="primary",container_mode="primary",data_mode=
 "wlit",k5=None):
 seq=list(seq);n=len(seq);distinct=gO(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mZ(v))if v else 0
 size=k5
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if n7=="short":
  member_name="x"
 elif n7=="long":
  member_name="a"*101
 elif n7=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 g0="identifiers.arj";directory=n7=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);lV={"volume":0x04,"chapter":0x08}.get(nw,0)
 file_flags=0x01 if nw=="garble"else 0
 extra_n=((1 if extended else 0)+(1 if dX else 0)+(1 if
  file_comment else 0))
 main_block=(34+len(g0)+1+dX+1+4+2+(16 if extended
  else 0))
 file_block=(34+len(member_name)+1+file_comment+1+4+2);elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();oe=[];kO=[];d4=0
 fM=0;kW=0;decoded=[];ok=True;qP=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oC=(data_bits+7)//8;data_bytes=dict_bytes+oC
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
  kO.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  d4+=data_bits;fM+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  oe.append((ei,m,"arj",data_mode,m,8*file_block,8*stored,byte_pad
   if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kW+=charge
   elements.append((len(elements)+1,ei,"literal",qP+t+1,1,(x,index[
    x]),charge,kW))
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
  qP+=m
 ia=sum(r["stored"]for r in kO)
 total_bytes=main_block+files*file_block+ia+4
 split={"main_header_id":16,"main_basic_size":16,"main_first_size":8,
  "main_archiver_version":8,"main_min_version":8,"main_host_os":8,
  "main_arj_flags":8,"main_security_version":8,"main_file_type":8,
  "main_reserved":8,"main_time_created":32,"main_time_modified":32,
  "main_archive_size":32,"main_security_offset":32,"main_filespec_pos":16
  ,"main_security_length":16,"main_encryption_version":8,
  "main_last_chapter":8,"main_name":8*len(g0),"main_name_nul":8
  ,"main_comment":8*dX,"main_comment_nul":8,"main_crc":32,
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
  directory else d4,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":fM,
  "end_marker_id":16,"end_marker_size":16}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());hX=0 if directory else d4
 if container_mode=="data_only":
  total=hX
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
 header=total-hX
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kO[0];archive_blocks=files+2
 lT=(pd(0xEA60)+pd(30)+bytes([30,11,1,2,lV,0,
  2,0])+pe(0)+pe(0)+pe(total_bytes)+pe(0)+
  pd(0)+pd(0)+bytes([0,0]))
 assert len(lT)==34
 main_crc=pb(lT+g0.encode()+b"\x00"+b"c"*
  dX+b"\x00")
 ld=(pd(0xEA60)+pd(30)+bytes([30,11,1,2,file_flags,
  method,1 if directory else 0,0])+pe(0)+pe(first["stored"])+
  pe(first["stored"])+pe(pb(first["payload"]))+pd
  (0)+pd(0x20)+pd(0))
 assert len(ld)==34
 file_crc=pb(ld+member_name.encode()+b"\x00"+b"c"*
  file_comment+b"\x00")
 header_vals=(0xEA60,30,30,11,1,2,lV,0,2,0,0,0,total_bytes,0,0,0,
  0,0,main_crc,16 if extended else 0,0xEA60,30,30,11,1,2,file_flags,
  method,1 if directory else 0,0,0,first["stored"],first["stored"],
  pb(first["payload"]),0,0x20,0,file_crc,0)
 header_hex=(tuple(lT),tuple(g0.encode()),(0,),tuple(
  pe(main_crc)),tuple(ld),tuple(member_name.encode()),(0,),
  tuple(pe(file_crc)),tuple(pd(0xEA60)+pd(0)))
 fields=(("main_header",main_block),("file_header",file_block),(
  "end_marker",4))
 return{"total":total,"header":header,"preamble":header,"payload":
  hX,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":114,"per_chunk":tuple(oe),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*ia,"packed_bytes":ia,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":d4,"rep_bits":
  fM,"exp_bits":split["main_comment"]+split["file_comment"]+
  split["main_extended_data"],"uncomp_bits":split["dictionary"],"files":
  files,"extra_n":extra_n,"archive_blocks":archive_blocks,"fixed":header,
  "covering_counts":covering_counts,"covered_counts":covered_counts,
  "distinct":distinct,"check":total_bytes,"check_hex":tuple(pe(
  total_bytes)),"data_bytes":first["data_bytes"],"data_padded_bytes":
  ia,"total_bytes":total//8,"trailer":4,"subtotal_bytes":total
  //8,"archive_pad_bytes":0,"archive_block":archive_blocks,"dict_bytes":
  dict_bytes,"header_vals":header_vals,"header_hex":header_hex,
  "trailer_vals":(0xEA60,0,method,lV,file_flags),"trailer_hex":(
  tuple(pd(0xEA60)),tuple(pd(0)),tuple(pe(main_crc))),
  "magic":ry,"namesize":len(member_name),"mode":0x20,
  "header_name_padded":file_block,"trailer_padded":4,"member_name":
  member_name,"end_magic":(method,lV,file_flags),"fields":fields,
  "decode_ok":ok,"covered":len(decoded),"consumed":total if ok else 0,
  "trailing":0,"main_block":main_block,"file_block":file_block,"main_crc"
  :main_crc,"file_crc":file_crc}
ip="-lh0-"
def pm(value):
 return int(value).to_bytes(2,"little")
def pn(value):
 return int(value).to_bytes(4,"little")
def kq(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def fz(mode):
 if mode=="extended16":
  return bytes(16)
 if mode=="directory":
  return b"\x02identifiers/\x00"
 if mode=="comment16":
  return b"\x3f"+b"c"*16+b"\x00"
 return b""
def qg(seq,method="-lh0-",level=1,fS=None,n7=
 "primary",container_mode="primary",data_mode="wlit",k5=None):
 seq=list(seq);n=len(seq);distinct=gO(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mZ(v))if v else 0
 size=k5
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if n7=="short":
  member_name="x"
 elif n7=="long":
  member_name="a"*101
 elif n7=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 directory=n7=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extended_data=fz(fS)
 extra_n=1 if fS else 0
 if level==0:
  header_block=22+len(member_name)
 elif level==2:
  header_block=28+len(member_name)
 else:
  header_block=27+len(member_name)
 header_block+=len(extended_data)
 cJ=(20+len(member_name)if level==0 else 25+len(
  member_name))
 elements=[];element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oe=[]
 kO=[];d4=0;fM=0;kW=0;decoded=[];ok=True
 qP=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oC=(data_bits+7)//8;data_bytes=dict_bytes+oC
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
  kO.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  d4+=data_bits;fM+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  oe.append((ei,m,"lha",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kW+=charge
   elements.append((len(elements)+1,ei,"literal",qP+t+1,1,(x,index[
    x]),charge,kW))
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
  qP+=m
 ia=sum(r["stored"]for r in kO)
 total_bytes=files*header_block+ia+1;r8=0 if level==0 else 1
 split={"header_size":(16 if level==2 else 8)*files,"header_checksum":8*
  files,"method_id":40*files,"compressed_size":32*files,"original_size":
  32*files,"timestamp":32*files,"file_attribute":8*files,"level":8*files,
  "filename_length":8*files,"filename":8*len(member_name)*files,"crc16":
  16*r8*files,"os_id":8*r8*files,"extended_size":16*r8*
  files,"extended_data":8*len(extended_data)*files,"extra_entry":0,
  "data_bits":0 if directory else d4,"dictionary":8*
  dict_bytes if data_mode=="dictionary"and not directory else 0,
  "byte_padding":fM,"end_marker":8}
 if extra_n:
  counts["extra_member"]+=extra_n
 total=sum(split.values());hX=0 if directory else d4
 if container_mode=="data_only":
  total=hX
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
 header=total-hX
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kO[0];archive_blocks=files+1
 crc16=kq(first["payload"])
 body=(method.encode()+pn(first["stored"])+pn(first["stored"]
  )+pn(0)+bytes([0x20,level,len(member_name)])+member_name.encode()
  )
 if level:
  body+=(pm(crc16)+b"U"+pm(len(extended_data)))
 assert len(body)==cJ;checksum=sum(body)%256
 mk=(pm(cJ)if level==2 else bytes([
  cJ]))
 header_bytes=(mk+bytes([checksum])+body+extended_data)
 assert len(header_bytes)==header_block
 header_vals=(cJ,checksum,method,first["stored"],first[
  "stored"],0,0x20,level,len(member_name),crc16 if level else 0,0x55 if
  level else 0,len(extended_data)if level else 0,total_bytes,files,
  header_block,1)
 header_hex=(tuple(mk),(checksum,),tuple(method.encode()),tuple(
  pn(first["stored"])),tuple(member_name.encode()),tuple(pm(
  crc16)),(0x55,)if level else(),tuple(pm(len(extended_data))),(0,)
  )
 fields=(("header",header_block),("end_marker",1))
 return{"total":total,"header":header,"preamble":header,"payload":
  hX,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":39,"per_chunk":tuple(oe),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*ia,"packed_bytes":ia,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":d4,"rep_bits":
  fM,"exp_bits":split["extended_data"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(method.encode()),"data_bytes":first["data_bytes"],
  "data_padded_bytes":ia,"total_bytes":total//8,"trailer":1,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,level,len(
  extended_data),files),"trailer_hex":((0,),tuple(method.encode()),tuple(
  pm(crc16))),"magic":tuple(method.encode()),"namesize":len(
  member_name),"mode":0x20,"header_name_padded":header_block,
  "trailer_padded":1,"member_name":member_name,"end_magic":(method,level,
  len(extended_data)),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "header_checksum":checksum,"crc16":crc16,"header_bytes":header_bytes}
ik=2;ij=0x1A
def o9(value):
 return int(value).to_bytes(2,"little")
def pa(value):
 return int(value).to_bytes(4,"little")
def kg(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def pu(seq,method=2,n7="primary",container_mode="primary",
 data_mode="wlit",k5=None):
 seq=list(seq);n=len(seq);distinct=gO(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mZ(v))if v else 0
 size=k5
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if n7=="short":
  member_name="x"
 elif n7=="long13":
  member_name="a"*13
 elif n7=="truncated":
  member_name=("a"*101)[:13]
 elif n7=="directory":
  member_name="identifiers/"
 else:
  member_name="identifiers"
 lc=member_name[:13];sz=13-len(lc)
 directory=n7=="directory";dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=29;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();oe=[];kO=[];d4=0
 fM=0;kW=0;decoded=[];ok=True;qP=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oC=(data_bits+7)//8;data_bytes=dict_bytes+oC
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
  kO.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  d4+=data_bits;fM+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  oe.append((ei,m,"arc",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kW+=charge
   elements.append((len(elements)+1,ei,"literal",qP+t+1,1,(x,index[
    x]),charge,kW))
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
  qP+=m
 ia=sum(r["stored"]for r in kO)
 total_bytes=files*header_block+ia+2
 split={"marker":8*files,"method":8*files,"filename":8*len(lc)*
  files,"nul_padding":8*sz*files,"compressed_size":32*files,
  "dos_date":16*files,"dos_time":16*files,"crc16":16*files,
  "original_size":32*files,"extra_entry":0,"data_bits":0 if directory
  else d4,"dictionary":8*dict_bytes if data_mode==
  "dictionary"and not directory else 0,"byte_padding":fM,
  "end_marker":16}
 total=sum(split.values());hX=0 if directory else d4
 if container_mode=="data_only":
  total=hX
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
 header=total-hX
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kO[0];archive_blocks=files+1
 crc16=kg(first["payload"]);field=lc.encode()+bytes(sz)
 assert len(field)==13
 header_bytes=(bytes([0x1A,method])+field+pa(first["stored"])+
  o9(0x0021)+o9(0)+o9(crc16)+pa(first["stored"]))
 assert len(header_bytes)==header_block;checksum=crc16
 header_vals=(0x1A,method,lc,first["stored"],0x0021,0,crc16,first
  ["stored"],total_bytes,files,header_block,2,len(lc),sz,13,
  method)
 header_hex=((0x1A,),(method,),tuple(field),tuple(pa(first["stored"
  ])),tuple(o9(0x0021)),tuple(o9(crc16)),tuple(pa(first
  ["stored"])),(0x1A,0),(13,))
 fields=(("header",header_block),("end_marker",2))
 return{"total":total,"header":header,"preamble":header,"payload":
  hX,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":31,"per_chunk":tuple(oe),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*ia,"packed_bytes":ia,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":d4,"rep_bits":
  fM,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":ia,"total_bytes":total//8,"trailer":2,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0x1A,0,method,sz,files),
  "trailer_hex":((0x1A,0),tuple(field),tuple(o9(crc16))),"magic":(
  0x1A,method),"namesize":len(lc),"mode":method,
  "header_name_padded":header_block,"trailer_padded":2,"member_name":
  member_name,"end_magic":(method,len(lc),sz),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc16":
  crc16,"header_bytes":header_bytes}
ir=0;o6=0xFDC4A7DC
def pq(value):
 return int(value).to_bytes(2,"little")
def pr(value):
 return int(value).to_bytes(4,"little")
def kB(data):
 crc=0
 for byte in data:
  crc^=byte
  for _ in range(8):
   if crc&1:
    crc=(crc>>1)^0xA001
   else:
    crc>>=1
 return crc&0xFFFF
def kC(data):
 import binascii
 return binascii.crc32(data)&0xFFFFFFFF
def rw(seq,method=0,n7="primary",container_mode="primary",
 data_mode="wlit",k5=None,dX=0,fQ=0,
 tc=0,deleted=0):
 seq=list(seq);n=len(seq);distinct=gO(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mZ(v))if v else 0
 size=k5
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if n7=="short":
  member_name="x"
 elif n7=="long13":
  member_name="a"*13
 elif n7=="truncated":
  member_name=("a"*101)[:13]
 else:
  member_name="identifiers"
 lc=member_name[:13];sz=13-len(lc);directory=False;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks)
 extra_n=((1 if dX else 0)+(1 if fQ else 0)+(1 if
  tc else 0))
 header_block=56;archive_block_bytes=34;elements=[];element_bases=[]
 allocated=[0.0]*n;covering_counts=Counter();covered_counts=Counter()
 lit_freq=Counter(seq);counts=Counter();oe=[];kO=[];d4=0
 fM=0;kW=0;decoded=[];ok=True;qP=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oC=(data_bits+7)//8;data_bytes=dict_bytes+oC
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
  kO.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload if not directory
   else b""})
  d4+=data_bits;fM+=byte_pad if not directory else 0
  counts["entry"]+=1;counts["literal"]+=m
  oe.append((ei,m,"zoo",data_mode,m,8*header_block,8*stored,
   byte_pad if not directory else 0,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kW+=charge
   elements.append((len(elements)+1,ei,"literal",qP+t+1,1,(x,index[
    x]),charge,kW))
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
  qP+=m
 ia=sum(r["stored"]for r in kO)
 jc=dX+files*(fQ+tc)
 total_bytes=archive_block_bytes+dX+files*header_block+jc\
  -dX+ia
 split={"archive_tag":32,"first_offset":32,"zero":32,"major_version":8,
  "minor_version":8,"archive_comment_offset":32,"archive_comment_length":
  16,"reserved":96,"archive_padding":16,"entry_tag":32*files,
  "next_offset":32*files,"entry_offset":32*files,"dos_date":16*files,
  "dos_time":16*files,"crc16":16*files,"original_size":32*files,
  "compressed_size":32*files,"entry_major":8*files,"entry_minor":8*files,
  "deleted":8*files,"structure":8*files,"entry_comment_offset":32*files,
  "entry_comment_length":16*files,"filename":8*len(lc)*files,
  "nul_padding":8*sz*files,"variable_dir_length":8*files,"timezone":
  8*files,"crc32":32*files,"entry_padding":8*files,"extra_entry":8*
  jc,"data_bits":0 if directory else d4,
  "dictionary":8*dict_bytes if data_mode=="dictionary"and not directory
  else 0,"byte_padding":fM}
 total=sum(split.values());hX=0 if directory else d4
 gZ=tuple(k for k in split if k in("archive_tag","first_offset"
  ,"zero","major_version","minor_version","archive_comment_offset",
  "archive_comment_length","reserved","archive_padding"))
 k4=tuple(k for k in split if k not in gZ and k not in(
  "extra_entry","data_bits","dictionary","byte_padding"))
 if container_mode=="data_only":
  total=hX
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in gZ)
  for k in gZ:
   split[k]=0
 elif container_mode=="no_entry_header":
  total-=sum(split[k]for k in k4)
  for k in k4:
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
 header=total-hX
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kO[0];archive_blocks=files+1
 crc16=kB(first["payload"]);field=lc.encode()+bytes(sz)
 assert len(field)==13;first_offset=archive_block_bytes+dX;offsets=[]
 pos=first_offset
 for r in kO:
  offsets.append(pos);pos+=header_block+tc+fQ+r["stored"]
 assert pos==total_bytes,(pos,total_bytes);crc16=kB(first["payload"])
 crc32=kC(first["payload"])
 bU=archive_block_bytes if dX else 0
 cE=(offsets[0]+header_block+tc if fQ else
  0)
 next_offset=offsets[1]if files>1 else 0
 fL=(pr(o6)+pr(first_offset)+pr(0)+
  bytes([2,10])+pr(bU)+pq(dX)+
  bytes(12)+bytes(2))
 assert len(fL)==34
 i8=(pr(o6)+pr(next_offset)+pr(offsets[0
  ])+pq(0x0021)+pq(0)+pq(crc16)+pr(first["stored"
  ])+pr(first["stored"])+bytes([2,10,deleted,0])+pr(
  cE)+pq(fQ)+field+bytes([tc,0])+
  pr(crc32)+bytes(1))
 assert len(i8)==header_block;header_bytes=fL+i8
 checksum=crc16
 header_vals=(o6,first_offset,0,2,10,bU,
  dX,12,o6,next_offset,offsets[0],0x0021,0,crc16,first
  ["stored"],first["stored"],2,10,deleted,0,cE,
  fQ,lc,tc,0,crc32,total_bytes,files,
  archive_block_bytes,header_block,len(lc),sz,13,method)
 header_hex=(tuple(pr(o6)),tuple(pr(first_offset)),
  tuple(pr(0)),(2,),(10,),tuple(pr(bU)),
  tuple(pq(dX)),tuple(bytes(12)),tuple(bytes(2)),tuple
  (pr(o6)),tuple(pr(next_offset)),tuple(pr(
  offsets[0])),tuple(pq(0x0021)),tuple(pq(0)),tuple(pq(
  crc16)),tuple(pr(first["stored"])),tuple(pr(first["stored"]
  )),(2,),(10,),(deleted,),(0,),tuple(pr(cE)),tuple(
  pq(fQ)),tuple(field),(tc,),(0,),tuple(pr(
  crc32)),tuple(bytes(1)))
 fields=(("archive_header",archive_block_bytes),("entry_header",
  header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  hX,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":90,"per_chunk":tuple(oe),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*ia,"packed_bytes":ia,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":d4,"rep_bits":
  fM,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":ia,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,method,deleted,sz,files)
  ,"trailer_hex":((0,),tuple(field),tuple(pq(crc16))),"magic":(
  o6,),"namesize":len(lc),"mode":method,
  "header_name_padded":header_block,"trailer_padded":0,"member_name":
  member_name,"end_magic":(method,len(lc),sz),"fields":
  fields,"decode_ok":ok,"covered":len(decoded),"consumed":total if ok
  else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"header_checksum":crc16,"crc32":
  crc32,"archive_block_bytes":archive_block_bytes,"first_offset":
  first_offset,"offsets":tuple(offsets),"crc16":crc16,"header_bytes":
  header_bytes}
ka=b"PACK"
def po(value):
 return int(value).to_bytes(4,"little")
def qN(seq,n7="primary",container_mode="primary",data_mode=
 "wlit",k5=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=gO(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mZ(v))if v else 0
 size=k5
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if n7=="short":
  member_name="x"
 elif n7=="long56":
  member_name="a"*56
 elif n7=="truncated":
  member_name=("a"*101)[:56]
 else:
  member_name="identifiers"
 lc=member_name[:56];sz=56-len(lc);dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=64;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oe=[]
 kO=[];d4=0;fM=0;kW=0;decoded=[];ok=True
 qP=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oC=(data_bits+7)//8;data_bytes=dict_bytes+oC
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
  kO.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  d4+=data_bits;fM+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  oe.append((ei,m,"pak",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kW+=charge
   elements.append((len(elements)+1,ei,"literal",qP+t+1,1,(x,index[
    x]),charge,kW))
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
  qP+=m
 ia=sum(r["stored"]for r in kO);jc=0
 total_bytes=archive_block_bytes+ia+files*header_block
 split={"magic":32,"directory_offset":32,"directory_length":32,"filename"
  :8*len(lc)*files,"nul_padding":8*sz*files,"file_offset":32
  *files,"file_length":32*files,"extra_entry":0,"data_bits":
  d4,"dictionary":8*dict_bytes if data_mode=="dictionary"
  else 0,"byte_padding":fM}
 total=sum(split.values());hX=d4
 gZ=("magic","directory_offset","directory_length")
 k4=("filename","nul_padding","file_offset","file_length")
 if container_mode=="data_only":
  total=hX
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_archive_header":
  total-=sum(split[k]for k in gZ)
  for k in gZ:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in k4)
  for k in k4:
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
 header=total-hX
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kO[0];archive_blocks=files+1
 field=lc.encode()+bytes(sz);assert len(field)==56
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in kO:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in kO:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 fL=(ka+po(dir_offset)+po(dir_length))
 assert len(fL)==12
 i8=(field+po(offsets[0])+po(first["stored"]))
 assert len(i8)==header_block;header_bytes=fL+i8
 header_vals=("PACK",dir_offset,dir_length,lc,offsets[0],first[
  "stored"],total_bytes,files,archive_block_bytes,header_block,len(
  lc),sz,56,0,layout,data_mode)
 header_hex=(tuple(ka),tuple(po(dir_offset)),tuple(po
  (dir_length)),tuple(field),tuple(po(offsets[0])),tuple(po(
  first["stored"])))
 fields=(("archive_header",archive_block_bytes),("directory",header_block
  ))
 return{"total":total,"header":header,"preamble":header,"payload":
  hX,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":76,"per_chunk":tuple(oe),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*ia,"packed_bytes":ia,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":d4,"rep_bits":
  fM,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":ia,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,sz,files),
  "trailer_hex":((0,),tuple(field)),"magic":("PACK",),"namesize":len(
  lc),"mode":0,"header_name_padded":header_block,"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(lc),sz),
  "fields":fields,"decode_ok":ok,"covered":len(decoded),"consumed":total
  if ok else 0,"trailing":0,"header_block":header_block,"main_block":
  header_block,"file_block":header_block,"crc32":0,"archive_block_bytes":
  archive_block_bytes,"dir_offset":dir_offset,"dir_length":dir_length,
  "offsets":tuple(offsets),"header_bytes":header_bytes}
kc=b"PWAD"
def pp(value):
 return int(value).to_bytes(4,"little")
def rp(seq,n7="primary",lS="primary",container_mode=
 "primary",data_mode="wlit",k5=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=gO(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mZ(v))if v else 0
 size=k5
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if n7=="short":
  member_name="X"
 elif n7=="lower":
  member_name="identifi"
 elif n7=="truncated":
  member_name="identifiers".upper()[:8]
 else:
  member_name="IDENTIFI"
 lc=member_name[:8];sz=8-len(lc)
 magic=b"IWAD"if lS=="iwad"else kc;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=12;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oe=[]
 kO=[];d4=0;fM=0;kW=0;decoded=[];ok=True
 qP=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oC=(data_bits+7)//8;data_bytes=dict_bytes+oC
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
  kO.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  d4+=data_bits;fM+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  oe.append((ei,m,"wad",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kW+=charge
   elements.append((len(elements)+1,ei,"literal",qP+t+1,1,(x,index[
    x]),charge,kW))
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
  qP+=m
 ia=sum(r["stored"]for r in kO);jc=0
 total_bytes=archive_block_bytes+ia+files*header_block
 split={"magic":32,"numlumps":32,"infotableofs":32,"filepos":32*files,
  "size":32*files,"name_field":8*len(lc)*files,"nul_padding":8*
  sz*files,"extra_entry":0,"data_bits":d4,"dictionary":
  8*dict_bytes if data_mode=="dictionary"else 0,"byte_padding":
  fM}
 total=sum(split.values());hX=d4
 gZ=("magic","numlumps","infotableofs")
 k4=("filepos","size","name_field","nul_padding")
 if container_mode=="data_only":
  total=hX
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in gZ)
  for k in gZ:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in k4)
  for k in k4:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_filepos_size":
  drop=("filepos","size");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-hX
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kO[0];archive_blocks=files+1
 field=lc.encode()+bytes(sz);assert len(field)==8
 if layout=="dir_before":
  dir_offset=12;offsets=[];pos=12+files*header_block
  for r in kO:
   offsets.append(pos);pos+=r["stored"]
 else:
  offsets=[];pos=12
  for r in kO:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 dir_length=files*header_block
 assert dir_offset+dir_length==total_bytes or layout=="dir_before"
 if layout=="dir_before":
  assert pos==total_bytes
 fL=(magic+pp(files)+pp(dir_offset))
 assert len(fL)==12
 i8=(pp(offsets[0])+pp(first["stored"])+field)
 assert len(i8)==header_block;header_bytes=fL+i8
 header_vals=(magic.decode(),files,dir_offset,lc,offsets[0],first
  ["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  lc),sz,8,0,layout,data_mode)
 header_hex=(tuple(magic),tuple(pp(files)),tuple(pp(
  dir_offset)),tuple(pp(offsets[0])),tuple(pp(first["stored"]
  )),tuple(field))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  hX,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":28,"per_chunk":tuple(oe),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*ia,"packed_bytes":ia,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":d4,"rep_bits":
  fM,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":ia,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,sz,files),
  "trailer_hex":((0,),tuple(field)),"magic":(magic.decode(),),"namesize":
  len(lc),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  lc),sz),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
er=b"KenSilverman"
def pj(value):
 return int(value).to_bytes(4,"little")
def p3(seq,n7="primary",ra="primary",container_mode=
 "primary",data_mode="wlit",k5=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=gO(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mZ(v))if v else 0
 size=k5
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if n7=="short":
  member_name="X.DAT"
 elif n7=="lower":
  member_name="identifi.dat"
 elif n7=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFI.DAT"
 lc=member_name[:12];sz=12-len(lc)
 signature=b"kensilverman"if ra=="lower_sig"else er;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=16;archive_block_bytes=16;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oe=[]
 kO=[];d4=0;fM=0;kW=0;decoded=[];ok=True
 qP=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oC=(data_bits+7)//8;data_bytes=dict_bytes+oC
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
  kO.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  d4+=data_bits;fM+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  oe.append((ei,m,"grp",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kW+=charge
   elements.append((len(elements)+1,ei,"literal",qP+t+1,1,(x,index[
    x]),charge,kW))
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
  qP+=m
 ia=sum(r["stored"]for r in kO);jc=0
 total_bytes=archive_block_bytes+ia+files*header_block
 split={"signature":96,"numfiles":32,"name_field":8*len(lc)*files
  ,"nul_padding":8*sz*files,"size":32*files,"extra_entry":0,
  "data_bits":d4,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":fM}
 total=sum(split.values());hX=d4
 gZ=("signature","numfiles");k4=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=hX
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in gZ)
  for k in gZ:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in k4)
  for k in k4:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-hX
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kO[0];archive_blocks=files+1
 field=lc.encode()+bytes(sz);assert len(field)==12
 if layout=="dir_after":
  offsets=[];pos=16
  for r in kO:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=16;offsets=[];pos=16+files*header_block
  for r in kO:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 fL=(signature+pj(files));assert len(fL)==16
 i8=(field+pj(first["stored"]));assert len(i8)==header_block
 header_bytes=fL+i8
 header_vals=(signature.decode(),files,dir_offset,lc,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  lc),sz,12,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(pj(files)),tuple(pj(
  dir_offset)),tuple(field),tuple(pj(first["stored"])),tuple(
  pj(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  hX,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":32,"per_chunk":tuple(oe),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*ia,"packed_bytes":ia,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":d4,"rep_bits":
  fM,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":ia,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,sz,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(lc),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  lc),sz),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
et=b"DHF"
def pk(value):
 return int(value).to_bytes(4,"little")
def p6(seq,n7="primary",ra="primary",container_mode=
 "primary",data_mode="wlit",k5=None,layout="primary"):
 seq=list(seq);n=len(seq);distinct=gO(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mZ(v))if v else 0
 size=k5
 if size:
  chunks=[seq[i:i+size]for i in range(0,n,size)]or[[]]
 else:
  chunks=[seq]
 if n7=="short":
  member_name="X.DAT"
 elif n7=="lower":
  member_name="identifiers.d"
 elif n7=="full12":
  member_name="IDENTIFIER.D"
 else:
  member_name="IDENTIFIERS.D"
 lc=member_name[:13];sz=13-len(lc)
 signature=b"dhf"if ra=="lower_sig"else et;dict_bytes=0
 if data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct)
 files=len(chunks);extra_n=0;header_block=17;archive_block_bytes=7;elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter(seq);counts=Counter();oe=[]
 kO=[];d4=0;fM=0;kW=0;decoded=[];ok=True
 qP=0
 for ei,chunk in enumerate(chunks):
  m=len(chunk)
  if data_mode=="byte8":
   data_bits=8*m;data_bytes=m;payload=bytes(index[x]%256 for x in chunk)
  elif data_mode=="utf8":
   payload="".join(str(x)+"\n"for x in chunk).encode();data_bytes=len(payload)
   data_bits=8*data_bytes
  elif data_mode=="dictionary":
   data_bits=m*wlit;oC=(data_bits+7)//8;data_bytes=dict_bytes+oC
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
  kO.append({"m":m,"data_bits":data_bits,"data_bytes":data_bytes,
   "stored":stored,"byte_pad":byte_pad,"payload":payload})
  d4+=data_bits;fM+=byte_pad;counts["entry"]+=1
  counts["literal"]+=m
  oe.append((ei,m,"hog",data_mode,m,8*header_block,8*stored,
   byte_pad,data_bytes))
  for t,x in enumerate(chunk):
   charge=wlit if data_mode in("wlit","dictionary")else 8;kW+=charge
   elements.append((len(elements)+1,ei,"literal",qP+t+1,1,(x,index[
    x]),charge,kW))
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
  qP+=m
 ia=sum(r["stored"]for r in kO);jc=0
 total_bytes=archive_block_bytes+ia+files*header_block
 split={"signature":24,"numfiles":32,"name_field":8*len(lc)*files
  ,"nul_padding":8*sz*files,"size":32*files,"extra_entry":0,
  "data_bits":d4,"dictionary":8*dict_bytes if data_mode==
  "dictionary"else 0,"byte_padding":fM}
 total=sum(split.values());hX=d4
 gZ=("signature","numfiles");k4=("name_field","nul_padding","size")
 if container_mode=="data_only":
  total=hX
  split={k:(val if k=="data_bits"else 0)for k,val in split.items()}
 elif container_mode=="no_header":
  total-=sum(split[k]for k in gZ)
  for k in gZ:
   split[k]=0
 elif container_mode=="no_directory":
  total-=sum(split[k]for k in k4)
  for k in k4:
   split[k]=0
 elif container_mode=="no_name":
  drop=("name_field","nul_padding");total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 elif container_mode=="no_size":
  drop=("size",);total-=sum(split[k]for k in drop)
  for k in drop:
   split[k]=0
 header=total-hX
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+header/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+header\
     /n
 ok=bool(ok and decoded==seq);first=kO[0];archive_blocks=files+1
 field=lc.encode()+bytes(sz);assert len(field)==13
 if layout=="dir_after":
  offsets=[];pos=7
  for r in kO:
   offsets.append(pos);pos+=r["stored"]
  dir_offset=pos
 else:
  dir_offset=7;offsets=[];pos=7+files*header_block
  for r in kO:
   offsets.append(pos);pos+=r["stored"]
  assert pos==total_bytes
 dir_length=files*header_block
 if layout=="dir_after":
  assert dir_offset+dir_length==total_bytes
 fL=(signature+pk(files));assert len(fL)==7
 i8=(field+pk(first["stored"]));assert len(i8)==header_block
 header_bytes=fL+i8
 header_vals=(signature.decode(),files,dir_offset,lc,offsets[0],
  first["stored"],total_bytes,files,archive_block_bytes,header_block,len(
  lc),sz,13,0,layout,data_mode)
 header_hex=(tuple(signature),tuple(pk(files)),tuple(pk(
  dir_offset)),tuple(field),tuple(pk(first["stored"])),tuple(
  pk(offsets[0])))
 fields=(("header",archive_block_bytes),("directory",header_block))
 return{"total":total,"header":header,"preamble":header,"payload":
  hX,"elements":elements,"element_bases":element_bases,
  "allocated":allocated,"lit_freq":lit_freq,"split":split,"chunks":files,
  "chunk_size":size or 0,"window":24,"per_chunk":tuple(oe),
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*ia,"packed_bytes":ia,"metadata":{
  "bytes":total_bytes,"pack":files,"unpack":archive_blocks,"files":files,
  "name_bytes":len(member_name)},"lit_bits":d4,"rep_bits":
  fM,"exp_bits":split["nul_padding"],"uncomp_bits":split[
  "dictionary"],"files":files,"extra_n":extra_n,"archive_blocks":
  archive_blocks,"fixed":header,"covering_counts":covering_counts,
  "covered_counts":covered_counts,"distinct":distinct,"check":total_bytes
  ,"check_hex":tuple(field),"data_bytes":first["data_bytes"],
  "data_padded_bytes":ia,"total_bytes":total//8,"trailer":0,
  "subtotal_bytes":total//8,"archive_pad_bytes":0,"archive_block":
  archive_blocks,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(0,0,sz,files),
  "trailer_hex":((0,),tuple(field)),"magic":(signature.decode(),),
  "namesize":len(lc),"mode":0,"header_name_padded":header_block,
  "trailer_padded":0,"member_name":member_name,"end_magic":(0,len(
  lc),sz),"fields":fields,"decode_ok":ok,"covered":len(
  decoded),"consumed":total if ok else 0,"trailing":0,"header_block":
  header_block,"main_block":header_block,"file_block":header_block,
  "crc32":0,"archive_block_bytes":archive_block_bytes,"dir_offset":
  dir_offset,"dir_length":dir_length,"offsets":tuple(offsets),
  "header_bytes":header_bytes}
io=b"(This file must be converted with BinHex 4.0)"
fp=("!\"#$%&'()*+,-012345689@ABCDEFGHIJKLMN"
 "PQRSTUVXYZ[`abcdefhijklmpqr")
assert len(fp)==64;assert len(io)==45
def km(data):
 crc=0
 for byte in data:
  crc^=byte<<8
  for _ in range(8):
   crc=((crc<<1)^0x1021)&0xFFFF if crc&0x8000 else(crc<<1)&0xFFFF
 return crc
def dH(data):
 out=bytearray();escaped=0
 for byte in data:
  out.append(byte)
  if byte==0x90:
   out.append(0);escaped+=1
 return bytes(out),escaped
def gF(data):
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
def kn(data,q5):
 out=bytearray();i=0
 while i<len(data):
  byte=data[i]
  if byte==0x90:
   if i+1>=len(data):
    return None
   nxt=data[i+1]
   if nxt==0:
    out.append(0x90);i+=2
   elif q5 and out:
    out.extend([out[-1]]*nxt);i+=2
   else:
    return None
  else:
   out.append(byte);i+=1
 return bytes(out)
def p7(seq,iI="primary",line_mode="lf",wrap=64,n7=
 "primary",oI="primary",gf="empty",q4="escape",
 container_mode="primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gO(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mZ(v))if v else 0
 if n7=="short":
  member_name="X.DAT"
 elif n7=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 oH="BINA"if oI=="bina_muse"else"TEXT"
 rO="MUSE"if oI=="bina_muse"else"????";dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oC=(data_bits+7)//8;data_bytes=dict_bytes+oC
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oC*8-data_bits)).to_bytes(oC,"big")if oC else b""
  else:
   sym=bytes(oC)
  payload=dictionary+sym;byte_pad=oC*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 qY=payload if gf=="copy"else b"";name_bytes=member_name.encode()
 ly=(bytes([len(name_bytes)])+name_bytes+bytes([0])+oH.
  encode()+rO.encode()+(0).to_bytes(2,"big")+data_bytes.to_bytes(4,
  "big")+len(qY).to_bytes(4,"big"))
 lu=km(ly);pM=km(payload)
 h3=km(qY);header=ly+lu.to_bytes(2,"big")
 assert len(header)==22+len(name_bytes)
 if container_mode=="no_header":
  binary=(payload+pM.to_bytes(2,"big")+qY+h3.
   to_bytes(2,"big"))
 elif container_mode=="no_crcs":
  binary=ly+payload+qY
 else:
  binary=(header+payload+pM.to_bytes(2,"big")+qY+h3
   .to_bytes(2,"big"))
 ha=len(binary)
 if q4=="run":
  rle,escaped=gF(binary)
 else:
  rle,escaped=dH(binary)
 os=len(rle);encoded_chars=(8*os+5)//6
 qM=encoded_chars*6-8*os
 acc=int.from_bytes(rle,"big")<<qM if os else 0;chars=[]
 for pos in range(encoded_chars):
  shift=6*(encoded_chars-1-pos);chars.append(fp[(acc>>shift)&63])
 rY="".join(chars).encode();assert len(rY)==encoded_chars
 width=wrap if wrap else max(1,encoded_chars)
 lines=[rY[i:i+width]for i in range(0,encoded_chars,width)]or[b""]
 lG=len(lines)if encoded_chars else 0
 if not encoded_chars:
  lines=[]
 eol=b"\r\n"if line_mode=="crlf"else b"\n";banner=io
 if iI in("no_banner","banner_excluded"):
  iJ=b"";iH=0;eX=0
 elif iI=="banner_no_lf":
  iJ=banner;iH=8*len(banner);eX=0
 else:
  iJ=banner+eol;iH=8*len(banner);eX=8*len(eol)
 if iI=="colons_lfs_excluded":
  text=banner+rY
  split={"banner":iH,"banner_lf":0,"opening_colon":0,
   "encoded_chars":8*encoded_chars,"line_lfs":0,"closing_colon":0,
   "final_lf":0}
 else:
  body=eol.join(lines)
  if lines:
   body+=eol
  text=(iJ+b":"+body+b":"+eol)
  split={"banner":iH,"banner_lf":eX,"opening_colon":
   8,"encoded_chars":8*encoded_chars,"line_lfs":8*len(eol)*lG,
   "closing_colon":8,"final_lf":8*len(eol)}
 total=sum(split.values());assert total==8*len(text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split};split["encoded_chars"]=0
 hX=data_bits;jq=total-hX;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if iI not in("no_banner","banner_excluded",
   "colons_lfs_excluded"):
   if iI=="banner_no_lf":
    assert raw.startswith(banner);raw=raw[len(banner):]
   else:
    assert raw.startswith(banner+eol);raw=raw[len(banner)+len(eol):]
  elif iI=="colons_lfs_excluded":
   assert raw.startswith(banner);raw=raw[len(banner):]
  if iI!="colons_lfs_excluded":
   assert raw.startswith(b":");assert raw.endswith(b":"+eol);raw=raw[1:-1-len(eol)]
   raw=raw.replace(eol,b"")
  if raw!=rY:
   ok=False
  rev={c:i for i,c in enumerate(fp)};value=0
  for byte in raw:
   value=(value<<6)|rev[chr(byte)]
  if qM and value&((1<<qM)-1):
   ok=False
  q3=(value>>qM).to_bytes(os,"big")if os else b""
  if q3!=rle:
   ok=False
  iT=kn(q3,q4=="run")
  if iT!=binary:
   ok=False
  if container_mode=="no_header":
   fork=iT[:data_bytes]if iT else b""
   rest=iT[data_bytes:]if iT else b""
   if len(rest)!=4+len(qY):
    ok=False
   elif int.from_bytes(rest[:2],"big")!=pM:
    ok=False
   elif rest[2:2+len(qY)]!=qY:
    ok=False
   elif int.from_bytes(rest[2+len(qY):],"big")!=h3:
    ok=False
  elif container_mode=="no_crcs":
   fork=iT[len(ly):len(ly)+data_bytes]if iT else b""
   if iT[:len(ly)]!=ly:
    ok=False
  else:
   if iT[:len(header)]!=header:
    ok=False
   fork=iT[len(header):len(header)+data_bytes]if iT else b""
   tail=iT[len(header)+data_bytes:]if iT else b""
   if len(tail)!=4+len(qY):
    ok=False
   elif int.from_bytes(tail[:2],"big")!=pM:
    ok=False
   elif tail[2:2+len(qY)]!=qY:
    ok=False
   elif int.from_bytes(tail[2+len(qY):],"big")!=h3:
    ok=False
   if km(ly)!=lu:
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
    packed=int.from_bytes(sym,"big");fg=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fg-wlit*(t+1)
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
 elements=[];element_bases=[];kW=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kW+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kW))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jq/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jq\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oe=((0,n,"hqx",data_mode,n,8*len(header),8*data_bytes,byte_pad,
  data_bytes),)
 header_vals=(io.decode(),member_name,0,oH,rO,0,
  data_bytes,len(qY),lu,pM,h3,ha,
  os,escaped,encoded_chars,lG,qM,len(text),wrap,
  data_mode,len(header),byte_pad)
 header_hex=(tuple(name_bytes),tuple(oH.encode()),tuple(rO.
  encode()),tuple(lu.to_bytes(2,"big")),tuple(pM.to_bytes(2
  ,"big")),tuple(h3.to_bytes(2,"big")))
 fields=(("banner",45),("header",len(header)),("data_fork",data_bytes),(
  "resource_fork",len(qY)),("encoded_chars",encoded_chars),("lines"
  ,lG))
 return{"total":total,"header":jq,"preamble":jq,
  "payload":hX,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":0,"window":wrap,"per_chunk":oe,
  "counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],"wlit":wlit,
  "packed_bits":8*os,"packed_bytes":os,"metadata":{"bytes":
  len(text),"pack":1,"unpack":2,"files":1,"name_bytes":len(member_name)},
  "lit_bits":data_bits,"rep_bits":byte_pad,"exp_bits":8*escaped,
  "uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,"archive_blocks":2,
  "fixed":jq,"covering_counts":Counter(seq),"covered_counts":
  Counter(),"distinct":distinct,"check":ha,"check_hex":tuple(
  name_bytes),"data_bytes":data_bytes,"data_padded_bytes":data_bytes,
  "total_bytes":total//8 if container_mode!="data_only"else data_bytes,
  "trailer":0,"subtotal_bytes":ha,"archive_pad_bytes":qM,
  "archive_block":2,"dict_bytes":dict_bytes,"header_vals":header_vals,
  "header_hex":header_hex,"trailer_vals":(lu,pM,
  h3,escaped),"trailer_hex":(tuple(lu.to_bytes(2,"big")
  ),tuple(name_bytes)),"magic":(io.decode(),),"namesize":len(
  member_name),"mode":0,"header_name_padded":len(header),"trailer_padded"
  :0,"member_name":member_name,"end_magic":(0,len(member_name),0),
  "fields":fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,
  "consumed":total if ok else 0,"trailing":0,"header_block":len(header),
  "main_block":len(header),"file_block":len(header),"crc32":0,
  "archive_block_bytes":41,"dir_offset":len(header),"dir_length":
  lG,"offsets":(len(header),),"header_bytes":header,"hqx_text":
  text,"hqx_binary":binary,"hqx_rle":rle,"hqx_encoded":rY}
def cz(data,oT):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];spaces=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    spaces+=1;out.append(96 if oT=="backtick"else 32)
   else:
    out.append(32+group)
 return bytes(out),pad,spaces
def cy(chars,oT):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if byte==32 or byte==96:
    group=0;want=96 if oT=="backtick"else 32
    if byte!=want:
     return None
   else:
    group=byte-32
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def ro(seq,og="644",n7="primary",line_mode="lf",
 oT="space",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=gO(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mZ(v))if v else 0
 if n7=="short":
  member_name="X.DAT"
 elif n7=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=og;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oC=(data_bits+7)//8;data_bytes=dict_bytes+oC
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oC*8-data_bits)).to_bytes(oC,"big")if oC else b""
  else:
   sym=bytes(oC)
  payload=dictionary+sym;byte_pad=oC*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
 jt=f"begin {perm} {member_name}";jr=jt.encode()+eol
 oS=b"`"if oT=="backtick"else b" ";zero_line=oS+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 l4=len(chunks);fP=[];ny=0;space_count=0;kY=[]
 for chunk in chunks:
  enc,pad,spaces=cz(chunk,oT);ny+=pad
  space_count+=spaces;fP.append(enc)
  if container_mode=="length_excluded":
   kY.append(enc)
  else:
   kY.append(bytes([32+len(chunk)])+enc)
 rY=b"".join(fP);encoded_chars=len(rY)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 qC=container_mode in("no_header_end","header_end_excluded")
 lm=b""if qC else jr;lq=b""if qC else end_line
 body=b"".join(line+eol for line in kY)
 text=lm+body+zero_line+lq
 split={"header":0 if qC else 8*len(jt),"header_lf":0 if
  qC else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*l4,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*l4,"zero_line":8*len(zero_line),
  "end_line":0 if qC else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hX=data_bits;jq=total-hX;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qC:
   if not raw.startswith(jr):
    ok=False
   raw=raw[len(jr):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  hW=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=oS:
    length=raw[0]-32;rX=4*((length+2)//3)
    kM=cy(raw[1:1+rX],oT)
    if kM is None or length<1:
     ok=False
     break
    parts.append(kM[:length]);raw=raw[1+rX:]
   if raw!=oS:
    ok=False
   hW=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=oS:
    ok=False;d0=lines
   else:
    d0=lines[:-1]
   if len(d0)!=l4:
    ok=False
   parts=[]
   for line in d0:
    if container_mode=="length_excluded":
     kM=cy(line,oT)
     if kM is None:
      ok=False;kM=b""
     parts.append(kM)
    else:
     if not line:
      ok=False
      continue
     length=line[0]-32
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     kM=cy(line[1:],oT)
     if kM is None:
      ok=False;kM=b""
     parts.append(kM[:length])
   hW=b"".join(parts)
   if container_mode=="length_excluded":
    hW=hW[:data_bytes]
  if hW!=payload:
   ok=False
  fork=hW
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fg=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fg-wlit*(t+1)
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
 elements=[];element_bases=[];kW=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kW+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kW))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jq/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jq\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oe=((0,n,"uue",data_mode,n,8*len(jr),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jt,member_name,int(perm),oT,chunk_size,
  data_bytes,l4,len(jr),encoded_chars,ny,byte_pad
  ,len(text),l4,l4,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(jr),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(jt.encode()),tuple(oS),tuple(b"end"))
 fields=(("header",len(jr)),("data_bytes",data_bytes),("chunks",
  l4),("encoded_chars",encoded_chars),("length_chars",l4)
  ,("text_bytes",len(text)))
 return{"total":total,"header":jq,"preamble":jq,
  "payload":hX,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":oe,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ny,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jq,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ny,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ny,"archive_pad_bytes":ny,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(l4,encoded_chars,ny,
  space_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode()
  )),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(jr),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jr),"main_block":len
  (jr),"file_block":len(jr),"crc32":0,
  "archive_block_bytes":len(jr)+len(zero_line)+len(end_line),
  "dir_offset":len(jr),"dir_length":l4,"offsets":(len(
  jr),),"header_bytes":jr,"uue_text":text,"uue_data":
  payload,"uue_encoded":rY}
gs=(b"+-0123456789ABCDEFGHIJKLMNOPQR"
 b"STUVWXYZabcdefghijklmnopqrstuv"b"wxyz")
def cB(data,alphabet_mode):
 pad=(3-len(data)%3)%3;padded=data+bytes(pad);out=[];j4=0
 for i in range(0,len(padded),3):
  value=int.from_bytes(padded[i:i+3],"big")
  for shift in(18,12,6,0):
   group=(value>>shift)&63
   if group==0:
    j4+=1
   if alphabet_mode=="uue":
    out.append(32+group)
   else:
    out.append(gs[group])
 return bytes(out),pad,j4
def cA(chars,alphabet_mode):
 if len(chars)%4:
  return None
 out=bytearray()
 for i in range(0,len(chars),4):
  value=0
  for byte in chars[i:i+4]:
   if alphabet_mode=="uue":
    group=byte-32
   elif byte in gs:
    group=gs.index(byte)
   else:
    return None
   if not 0<=group<=63:
    return None
   value=(value<<6)|group
  out.extend(value.to_bytes(3,"big"))
 return bytes(out)
def rr(seq,og="644",n7="primary",line_mode="lf",
 alphabet_mode="xxe",chunk_size=45,container_mode="primary",data_mode=
 "wlit"):
 seq=list(seq);n=len(seq);distinct=gO(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mZ(v))if v else 0
 if n7=="short":
  member_name="X.DAT"
 elif n7=="lower":
  member_name="identifiers.dat"
 else:
  member_name="IDENTIFIERS.DAT"
 perm=og;dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oC=(data_bits+7)//8;data_bytes=dict_bytes+oC
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oC*8-data_bits)).to_bytes(oC,"big")if oC else b""
  else:
   sym=bytes(oC)
  payload=dictionary+sym;byte_pad=oC*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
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
 jt=f"begin {perm} {member_name}";jr=jt.encode()+eol
 oS=b" "if alphabet_mode=="uue"else b"+";zero_line=oS+eol
 end_line=b"end"+eol
 chunks=[payload[i:i+chunk_size]for i in range(0,data_bytes,chunk_size)]
 l4=len(chunks);fP=[];ny=0;zero_count=0;kY=[]
 for chunk in chunks:
  enc,pad,zeros=cB(chunk,alphabet_mode);ny+=pad
  zero_count+=zeros;fP.append(enc)
  if container_mode=="length_excluded":
   kY.append(enc)
  else:
   if alphabet_mode=="uue":
    jx=bytes([32+len(chunk)])
   else:
    jx=gs[len(chunk):len(chunk)+1]
   kY.append(jx+enc)
 rY=b"".join(fP);encoded_chars=len(rY)
 assert encoded_chars==sum(4*((len(c)+2)//3)for c in chunks)
 qC=container_mode in("no_header_end","header_end_excluded")
 lm=b""if qC else jr;lq=b""if qC else end_line
 body=b"".join(line+eol for line in kY)
 text=lm+body+zero_line+lq
 split={"header":0 if qC else 8*len(jt),"header_lf":0 if
  qC else 8*len(eol),"length_chars":0 if container_mode==
  "length_excluded"else 8*l4,"encoded_chars":8*encoded_chars,
  "data_line_lfs":8*len(eol)*l4,"zero_line":8*len(zero_line),
  "end_line":0 if qC else 8*len(end_line)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hX=data_bits;jq=total-hX;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qC:
   if not raw.startswith(jr):
    ok=False
   raw=raw[len(jr):]
   if not raw.endswith(end_line):
    ok=False
   raw=raw[:len(raw)-len(end_line)]if end_line else raw
  hW=b""
  if container_mode=="lfs_excluded":
   parts=[]
   while raw and raw[:1]!=oS:
    if alphabet_mode=="uue":
     length=raw[0]-32
    elif raw[0]in gs:
     length=gs.index(raw[0])
    else:
     length= -1
    rX=4*((length+2)//3)
    kM=cA(raw[1:1+rX],alphabet_mode)
    if kM is None or length<1:
     ok=False
     break
    parts.append(kM[:length]);raw=raw[1+rX:]
   if raw!=oS:
    ok=False
   hW=b"".join(parts)
  else:
   lines=raw.split(eol)if raw else[]
   if lines and lines[-1]==b"":
    lines=lines[:-1]
   if not lines or lines[-1]!=oS:
    ok=False;d0=lines
   else:
    d0=lines[:-1]
   if len(d0)!=l4:
    ok=False
   parts=[]
   for line in d0:
    if container_mode=="length_excluded":
     kM=cA(line,alphabet_mode)
     if kM is None:
      ok=False;kM=b""
     parts.append(kM)
    else:
     if not line:
      ok=False
      continue
     if alphabet_mode=="uue":
      length=line[0]-32
     elif line[0]in gs:
      length=gs.index(line[0])
     else:
      length= -1
     if not 1<=length<=chunk_size:
      ok=False
     if len(line)-1!=4*((length+2)//3):
      ok=False
     kM=cA(line[1:],alphabet_mode)
     if kM is None:
      ok=False;kM=b""
     parts.append(kM[:length])
   hW=b"".join(parts)
   if container_mode=="length_excluded":
    hW=hW[:data_bytes]
  if hW!=payload:
   ok=False
  fork=hW
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fg=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fg-wlit*(t+1)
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
 elements=[];element_bases=[];kW=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kW+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kW))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jq/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jq\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oe=((0,n,"xxe",data_mode,n,8*len(jr),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jt,member_name,int(perm),alphabet_mode,chunk_size,
  data_bytes,l4,len(jr),encoded_chars,ny,byte_pad
  ,len(text),l4,l4,encoded_chars,len(zero_line),len(
  end_line),len(text),chunk_size,data_mode,len(jr),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"begin"),tuple(perm.
  encode()),tuple(jt.encode()),tuple(oS),tuple(b"end"))
 fields=(("header",len(jr)),("data_bytes",data_bytes),("chunks",
  l4),("encoded_chars",encoded_chars),("length_chars",l4)
  ,("text_bytes",len(text)))
 return{"total":total,"header":jq,"preamble":jq,
  "payload":hX,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":chunk_size,"window":chunk_size,
  "per_chunk":oe,"counts":counts,"ml_vals":[],"of_vals":[],
  "rep_slots":[],"wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":
  data_bytes,"metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ny,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jq,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ny,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ny,"archive_pad_bytes":ny,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(l4,encoded_chars,ny,
  zero_count),"trailer_hex":(tuple(zero_line),tuple(member_name.encode())
  ),"magic":("begin",),"namesize":len(member_name),"mode":int(perm),
  "header_name_padded":len(jr),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jr),"main_block":len
  (jr),"file_block":len(jr),"crc32":0,
  "archive_block_bytes":len(jr)+len(zero_line)+len(end_line),
  "dir_offset":len(jr),"dir_length":l4,"offsets":(len(
  jr),),"header_bytes":jr,"xxe_text":text,"xxe_data":
  payload,"xxe_encoded":rY,"xxe_alphabet":gs}
def gY(payload,line_size,ja,container_mode):
 pI={0,10,13,61}
 if ja=="tab":
  pI=pI|{9}
 emitted=bytearray();oK=0;r3=0;line_start_escapes=0
 for byte in payload:
  c=(byte+42)%256;pw=len(emitted)%line_size==0
  lH=(pw and c in(32,46)and ja!="no_line_start")
  if container_mode=="escapes_excluded":
   emitted.append(c);oK+=1
  elif c in pI or lH:
   emitted.append(61);emitted.append((c+64)%256);r3+=1
   if lH and c not in pI:
    line_start_escapes+=1
  else:
   emitted.append(c);oK+=1
 return(bytes(emitted),oK,r3,line_start_escapes)
def bH(emitted,container_mode):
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
def oQ(seq,line_size=128,n7="primary",line_mode="crlf",
 ja="primary",header_mode="primary",container_mode="primary",
 data_mode="wlit"):
 import binascii;seq=list(seq);n=len(seq);distinct=gO(set(seq))
 v=len(distinct);index={x:i for i,x in enumerate(distinct)}
 wlit=max(1,mZ(v))if v else 0
 if n7=="short":
  member_name="X.DAT"
 elif n7=="lower":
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
  oC=(data_bits+7)//8;data_bytes=dict_bytes+oC
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oC*8-data_bits)).to_bytes(oC,"big")if oC else b""
  else:
   sym=bytes(oC)
  payload=dictionary+sym;byte_pad=oC*8-data_bits
 else:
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
  jt=(f"=ybegin part=1 total=1 "f"line={line_size} size={
   data_bytes} "f"name={member_name}")
 else:
  jt=(f"=ybegin line={line_size} "f"size={data_bytes} "f"name={
   member_name}")
 jl=(f"=yend size={data_bytes} "f"crc32={crc32:08x}")
 if header_mode=="pcrc32":
  jl+=f" pcrc32={crc32:08x}"
 jr=jt.encode()+eol;jk=jl.encode()+eol
 emitted,oK,r3,line_start_escapes=gY(payload,
  line_size,ja,container_mode)
 lines=[emitted[i:i+line_size]for i in range(0,len(emitted),line_size)]
 n9=len(lines)
 qC=container_mode in("no_header_footer","header_footer_excluded")
 lm=b""if qC else jr
 lq=b""if qC else jk;body=b"".join(line+eol for line in lines)
 text=lm+body+lq
 split={"header":0 if qC else 8*len(jt),"header_crlf":0 if
  qC else 8*len(eol),"unescaped_bytes":8*oK,
  "escape_introducers":8*(r3-line_start_escapes),"escaped_bytes":8*(
  r3-line_start_escapes),"line_start_escapes":16*line_start_escapes,
  "encoded_line_crlfs":8*len(eol)*n9,"footer":0 if qC else 8
  *len(jl),"footer_crlf":0 if qC else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hX=data_bits;jq=total-hX;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qC:
   if not raw.startswith(jr):
    ok=False
   if f"size={data_bytes}"not in jt:
    ok=False
   raw=raw[len(jr):]
   if not raw.endswith(jk):
    ok=False
   if f"crc32={crc32:08x}"not in jl:
    ok=False
   raw=raw[:len(raw)-len(jk)]if jk else raw
  if container_mode=="escapes_excluded":
   parts=[];pos=0;oo=len(emitted)
   while oo>0:
    take=min(line_size,oo);parts.append(raw[pos:pos+take]);pos+=take
    if raw[pos:pos+len(eol)]!=eol:
     ok=False
    pos+=len(eol);oo-=take
   if pos!=len(raw):
    ok=False
   hw=b"".join(parts)
  elif not eol:
   hw=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=n9:
    ok=False
   hw=b"".join(rows)
  if hw!=emitted:
   ok=False
  hW=bH(hw,container_mode)
  if hW is None:
   ok=False;hW=b""
  if hW!=payload:
   ok=False
  if binascii.crc32(hW)&0xFFFFFFFF!=crc32:
   ok=False
  fork=hW
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fg=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fg-wlit*(t+1)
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
 elements=[];element_bases=[];kW=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kW+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kW))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jq/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jq\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oe=((0,n,"yenc",data_mode,n,8*len(jr),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jt,member_name,line_size,ja,line_size,
  data_bytes,n9,len(jr),len(emitted),r3,byte_pad,len
  (text),oK,n9,len(emitted),len(jk),len(
  jk),len(text),line_size,data_mode,len(jr),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"=ybegin"),tuple(str(
  line_size).encode()),tuple(jt.encode()),tuple(jl.
  encode()),tuple(b"=yend"))
 fields=(("header",len(jr)),("data_bytes",data_bytes),("lines",
  n9),("emitted_bytes",len(emitted)),("escape_count",r3),(
  "text_bytes",len(text)))
 return{"total":total,"header":jq,"preamble":jq,
  "payload":hX,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oe,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*r3,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":0,
  "archive_blocks":2,"fixed":jq,"covering_counts":Counter(seq),
  "covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+r3,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+r3,"archive_pad_bytes":r3,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n9,len(emitted),r3,
  line_start_escapes),"trailer_hex":(tuple(jk),tuple(member_name
  .encode())),"magic":("=ybegin",),"namesize":len(member_name),"mode":
  line_size,"header_name_padded":len(jr),"trailer_padded":0,
  "member_name":member_name,"end_magic":(0,len(member_name),0),"fields":
  fields,"decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":
  total if ok else 0,"trailing":0,"header_block":len(jr),
  "main_block":len(jr),"file_block":len(jr),"crc32":
  crc32,"archive_block_bytes":len(jr)+len(jk),
  "dir_offset":len(jr),"dir_length":n9,"offsets":(len(
  jr),),"header_bytes":jr,"yenc_text":text,"yenc_data":
  payload,"yenc_emitted":emitted,"yenc_crc32":crc32}
o3=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789+/")
o4=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789-_")
def eD(payload,alphabet_mode,hV,container_mode):
 alphabet=o4 if alphabet_mode=="urlsafe"else o3;chars=[]
 for i in range(0,len(payload),3):
  group=payload[i:i+3];value=int.from_bytes(group.ljust(3,b"\x00"),"big")
  take=len(group)+1
  for shift in(18,12,6,0)[:take]:
   chars.append(alphabet[(value>>shift)&63])
 kX=len(chars);l9=(-kX)%4
 if hV=="none"or container_mode=="padding_excluded":
  ob=0
 else:
  ob=l9
 rY=("".join(chars)+"="*ob).encode()
 return rY,kX,ob
def bj(rY,alphabet_mode):
 alphabet=o4 if alphabet_mode=="urlsafe"else o3
 try:
  text=rY.decode("ascii")
 except Exception:
  return None
 rc=text.rstrip("=");ob=len(text)-len(rc)
 if ob>2 or"="in rc:
  return None
 if ob and len(text)%4:
  return None
 if len(rc)%4==1:
  return None
 if any(c not in alphabet for c in rc):
  return None
 padded=rc+"="*((-len(rc))%4);out=bytearray()
 for i in range(0,len(padded),4):
  group=padded[i:i+4];value=0
  for c in group:
   value=(value<<6)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(3,"big");take=3-group.count("=");out+=raw[:take]
 return bytes(out)
def iP(seq,line_size=64,alphabet_mode="primary",hV=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gO(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mZ(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oC=(data_bits+7)//8;data_bytes=dict_bytes+oC
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oC*8-data_bits)).to_bytes(oC,"big")if oC else b""
  else:
   sym=bytes(oC)
  payload=dictionary+sym;byte_pad=oC*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jt=(f"-----begin {member_name}-----")
  jl=(f"-----end {member_name}-----")
 else:
  jt=(f"-----BEGIN {member_name}-----")
  jl=(f"-----END {member_name}-----")
 jr=jt.encode()+eol;jk=jl.encode()+eol
 rY,kX,ob=eD(payload,alphabet_mode,
  hV,container_mode)
 if line_size:
  lines=[rY[i:i+line_size]for i in range(0,len(rY),line_size)]
 else:
  lines=[rY]if rY else[]
 n9=len(lines)
 qC=container_mode in("no_header_footer","header_footer_excluded")
 lm=b""if qC else jr
 lq=b""if qC else jk;body=b"".join(line+eol for line in lines)
 text=lm+body+lq
 split={"header":0 if qC else 8*len(jt),"header_crlf":0 if
  qC else 8*len(eol),"encoded_data_chars":8*kX,
  "padding_chars":8*ob,"encoded_line_crlfs":8*len(eol)*n9,
  "footer":0 if qC else 8*len(jl),"footer_crlf":0 if
  qC else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hX=data_bits;jq=total-hX;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qC:
   if not raw.startswith(jr):
    ok=False
   raw=raw[len(jr):]
   if not raw.endswith(jk):
    ok=False
   raw=raw[:len(raw)-len(jk)]if jk else raw
  if not eol:
   hx=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=n9:
    ok=False
   hx=b"".join(rows)
  if hx!=rY:
   ok=False
  hW=bj(hx,alphabet_mode)
  if hW is None:
   ok=False;hW=b""
  if hW!=payload:
   ok=False
  if len(hW)!=data_bytes:
   ok=False
  fork=hW
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fg=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fg-wlit*(t+1)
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
 elements=[];element_bases=[];kW=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kW+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kW))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jq/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jq\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oe=((0,n,"base64",data_mode,n,8*len(jr),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jt,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n9,len(jr),len(rY),ob,byte_pad,
  len(text),kX,n9,len(rY),len(jk),len(
  jk),len(text),line_size,data_mode,len(jr),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jt.encode()),tuple(jl.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jr)),("data_bytes",data_bytes),("lines",
  n9),("encoded_chars",len(rY)),("padding_count",ob),(
  "text_bytes",len(text)))
 return{"total":total,"header":jq,"preamble":jq,
  "payload":hX,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oe,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ob,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jq,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ob,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ob,"archive_pad_bytes":ob,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n9,len(rY),ob,kX)
  ,"trailer_hex":(tuple(jk),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jr),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jr),"main_block":len
  (jr),"file_block":len(jr),"archive_block_bytes":len(
  jr)+len(jk),"dir_offset":len(jr),
  "dir_length":n9,"offsets":(len(jr),),"header_bytes":
  jr,"base64_text":text,"base64_data":payload,"base64_encoded":
  rY}
o1=("ABCDEFGHIJKLMNOPQRSTUVWXYZ234567")
oZ=("0123456789ABCDEFGHIJKLMNOPQRSTUV");mH={0:0,1:2,2:4,3:5,4:7,5:8}
o0={0:0,2:6,4:4,5:3,7:1}
def ez(payload,alphabet_mode,hV,container_mode):
 alphabet=oZ if alphabet_mode=="hex"else o1;chars=[]
 for i in range(0,len(payload),5):
  group=payload[i:i+5];value=int.from_bytes(group.ljust(5,b"\x00"),"big")
  take=mH[len(group)]
  for shift in(35,30,25,20,15,10,5,0)[:take]:
   chars.append(alphabet[(value>>shift)&31])
 kX=len(chars);l9=(-kX)%8
 if hV=="none"or container_mode=="padding_excluded":
  ob=0
 else:
  ob=l9
 rY=("".join(chars)+"="*ob).encode()
 return rY,kX,ob
def be(rY,alphabet_mode):
 alphabet=oZ if alphabet_mode=="hex"else o1
 try:
  text=rY.decode("ascii").upper()
 except Exception:
  return None
 rc=text.rstrip("=");ob=len(text)-len(rc)
 if"="in rc:
  return None
 rem=len(rc)%8
 if rem not in o0:
  return None
 if ob and(len(text)%8 or ob!=o0[rem]):
  return None
 if any(c not in alphabet for c in rc):
  return None
 padded=rc+"="*((-len(rc))%8);out=bytearray()
 for i in range(0,len(padded),8):
  group=padded[i:i+8];value=0
  for c in group:
   value=(value<<5)|(0 if c=="="else alphabet.index(c))
  raw=value.to_bytes(5,"big");take=(8-group.count("="))*5//8;out+=raw[:take]
 return bytes(out)
def iL(seq,line_size=64,alphabet_mode="primary",hV=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gO(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mZ(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oC=(data_bits+7)//8;data_bytes=dict_bytes+oC
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oC*8-data_bits)).to_bytes(oC,"big")if oC else b""
  else:
   sym=bytes(oC)
  payload=dictionary+sym;byte_pad=oC*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jt=(f"-----begin {member_name}-----")
  jl=(f"-----end {member_name}-----")
 else:
  jt=(f"-----BEGIN {member_name}-----")
  jl=(f"-----END {member_name}-----")
 jr=jt.encode()+eol;jk=jl.encode()+eol
 rY,kX,ob=ez(payload,alphabet_mode,
  hV,container_mode)
 if label_mode=="lower_encoded":
  rY=rY.lower()
 if line_size:
  lines=[rY[i:i+line_size]for i in range(0,len(rY),line_size)]
 else:
  lines=[rY]if rY else[]
 n9=len(lines)
 qC=container_mode in("no_header_footer","header_footer_excluded")
 lm=b""if qC else jr
 lq=b""if qC else jk;body=b"".join(line+eol for line in lines)
 text=lm+body+lq
 split={"header":0 if qC else 8*len(jt),"header_crlf":0 if
  qC else 8*len(eol),"encoded_data_chars":8*kX,
  "padding_chars":8*ob,"encoded_line_crlfs":8*len(eol)*n9,
  "footer":0 if qC else 8*len(jl),"footer_crlf":0 if
  qC else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hX=data_bits;jq=total-hX;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qC:
   if not raw.startswith(jr):
    ok=False
   raw=raw[len(jr):]
   if not raw.endswith(jk):
    ok=False
   raw=raw[:len(raw)-len(jk)]if jk else raw
  if not eol:
   hx=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=n9:
    ok=False
   hx=b"".join(rows)
  if hx!=rY:
   ok=False
  hW=be(hx,alphabet_mode)
  if hW is None:
   ok=False;hW=b""
  if hW!=payload:
   ok=False
  if len(hW)!=data_bytes:
   ok=False
  fork=hW
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fg=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fg-wlit*(t+1)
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
 elements=[];element_bases=[];kW=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kW+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kW))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jq/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jq\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oe=((0,n,"base32",data_mode,n,8*len(jr),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jt,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n9,len(jr),len(rY),ob,byte_pad,
  len(text),kX,n9,len(rY),len(jk),len(
  jk),len(text),line_size,data_mode,len(jr),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jt.encode()),tuple(jl.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jr)),("data_bytes",data_bytes),("lines",
  n9),("encoded_chars",len(rY)),("padding_count",ob),(
  "text_bytes",len(text)))
 return{"total":total,"header":jq,"preamble":jq,
  "payload":hX,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oe,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ob,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jq,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ob,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ob,"archive_pad_bytes":ob,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n9,len(rY),ob,kX)
  ,"trailer_hex":(tuple(jk),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jr),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jr),"main_block":len
  (jr),"file_block":len(jr),"archive_block_bytes":len(
  jr)+len(jk),"dir_offset":len(jr),
  "dir_length":n9,"offsets":(len(jr),),"header_bytes":
  jr,"base32_text":text,"base32_data":payload,"base32_encoded":
  rY}
_B16="0123456789ABCDEF";j6="0123456789abcdef"
def ey(payload,alphabet_mode,hV,container_mode):
 pairs=[_B16[b>>4]+_B16[b&15]for b in payload]
 if alphabet_mode=="lower":
  rY="".join(p.lower()for p in pairs)
 elif alphabet_mode=="space":
  rY=" ".join(pairs)
 elif alphabet_mode=="colon":
  rY=":".join(pairs)
 elif alphabet_mode=="0x":
  rY="".join("0x"+p for p in pairs)
 else:
  rY="".join(pairs)
 raw=rY.encode()
 return raw,len(raw),0
def bc(rY,alphabet_mode):
 try:
  text=rY.decode("ascii")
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
 alphabet=j6 if alphabet_mode=="lower"else _B16
 if len(text)%2:
  return None
 if any(c not in alphabet for c in text):
  return None
 return bytes(int(text[i:i+2],16)for i in range(0,len(text),2))
def iK(seq,line_size=64,alphabet_mode="primary",hV=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gO(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mZ(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oC=(data_bits+7)//8;data_bytes=dict_bytes+oC
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oC*8-data_bits)).to_bytes(oC,"big")if oC else b""
  else:
   sym=bytes(oC)
  payload=dictionary+sym;byte_pad=oC*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jt=(f"-----begin {member_name}-----")
  jl=(f"-----end {member_name}-----")
 else:
  jt=(f"-----BEGIN {member_name}-----")
  jl=(f"-----END {member_name}-----")
 jr=jt.encode()+eol;jk=jl.encode()+eol
 rY,kX,ob=ey(payload,alphabet_mode,
  hV,container_mode)
 if line_size:
  lines=[rY[i:i+line_size]for i in range(0,len(rY),line_size)]
 else:
  lines=[rY]if rY else[]
 n9=len(lines)
 qC=container_mode in("no_header_footer","header_footer_excluded")
 lm=b""if qC else jr
 lq=b""if qC else jk;body=b"".join(line+eol for line in lines)
 text=lm+body+lq
 split={"header":0 if qC else 8*len(jt),"header_crlf":0 if
  qC else 8*len(eol),"encoded_data_chars":8*kX,
  "padding_chars":8*ob,"encoded_line_crlfs":8*len(eol)*n9,
  "footer":0 if qC else 8*len(jl),"footer_crlf":0 if
  qC else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hX=data_bits;jq=total-hX;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qC:
   if not raw.startswith(jr):
    ok=False
   raw=raw[len(jr):]
   if not raw.endswith(jk):
    ok=False
   raw=raw[:len(raw)-len(jk)]if jk else raw
  if not eol:
   hx=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=n9:
    ok=False
   hx=b"".join(rows)
  if hx!=rY:
   ok=False
  hW=bc(hx,alphabet_mode)
  if hW is None:
   ok=False;hW=b""
  if hW!=payload:
   ok=False
  if len(hW)!=data_bytes:
   ok=False
  fork=hW
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fg=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fg-wlit*(t+1)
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
 elements=[];element_bases=[];kW=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kW+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kW))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jq/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jq\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oe=((0,n,"base16",data_mode,n,8*len(jr),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jt,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n9,len(jr),len(rY),ob,byte_pad,
  len(text),kX,n9,len(rY),len(jk),len(
  jk),len(text),line_size,data_mode,len(jr),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jt.encode()),tuple(jl.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jr)),("data_bytes",data_bytes),("lines",
  n9),("encoded_chars",len(rY)),("padding_count",ob),(
  "text_bytes",len(text)))
 return{"total":total,"header":jq,"preamble":jq,
  "payload":hX,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oe,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ob,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jq,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ob,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ob,"archive_pad_bytes":ob,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n9,len(rY),ob,kX)
  ,"trailer_hex":(tuple(jk),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jr),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jr),"main_block":len
  (jr),"file_block":len(jr),"archive_block_bytes":len(
  jr)+len(jk),"dir_offset":len(jr),
  "dir_length":n9,"offsets":(len(jr),),"header_bytes":
  jr,"base16_text":text,"base16_data":payload,"base16_encoded":
  rY}
def eF(payload,alphabet_mode):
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
def eE(payload,alphabet_mode,hV,container_mode):
 groups=eF(payload,alphabet_mode)
 if alphabet_mode=="space":
  rY=b" ".join(groups)
 else:
  rY=b"".join(groups)
 return rY,len(rY),0
def bk(rY,alphabet_mode):
 try:
  text=rY.decode("ascii")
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
   if eF(raw,"primary")[0].decode()!=group:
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
def iQ(seq,line_size=64,alphabet_mode="primary",hV=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gO(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mZ(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oC=(data_bits+7)//8;data_bytes=dict_bytes+oC
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oC*8-data_bits)).to_bytes(oC,"big")if oC else b""
  else:
   sym=bytes(oC)
  payload=dictionary+sym;byte_pad=oC*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jt=(f"-----begin {member_name}-----")
  jl=(f"-----end {member_name}-----")
 else:
  jt=(f"-----BEGIN {member_name}-----")
  jl=(f"-----END {member_name}-----")
 if alphabet_mode=="adobe":
  jt="<~";jl="~>"
 jr=jt.encode()+eol;jk=jl.encode()+eol
 rY,kX,ob=eE(payload,alphabet_mode,
  hV,container_mode)
 if line_size:
  lines=[rY[i:i+line_size]for i in range(0,len(rY),line_size)]
 else:
  lines=[rY]if rY else[]
 n9=len(lines)
 qC=container_mode in("no_header_footer","header_footer_excluded")
 lm=b""if qC else jr
 lq=b""if qC else jk;body=b"".join(line+eol for line in lines)
 text=lm+body+lq
 split={"header":0 if qC else 8*len(jt),"header_crlf":0 if
  qC else 8*len(eol),"encoded_data_chars":8*kX,
  "padding_chars":8*ob,"encoded_line_crlfs":8*len(eol)*n9,
  "footer":0 if qC else 8*len(jl),"footer_crlf":0 if
  qC else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hX=data_bits;jq=total-hX;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qC:
   if not raw.startswith(jr):
    ok=False
   raw=raw[len(jr):]
   if not raw.endswith(jk):
    ok=False
   raw=raw[:len(raw)-len(jk)]if jk else raw
  if not eol:
   hx=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=n9:
    ok=False
   hx=b"".join(rows)
  if hx!=rY:
   ok=False
  hW=bk(hx,alphabet_mode)
  if hW is None:
   ok=False;hW=b""
  if hW!=payload:
   ok=False
  if len(hW)!=data_bytes:
   ok=False
  fork=hW
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fg=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fg-wlit*(t+1)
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
 elements=[];element_bases=[];kW=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kW+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kW))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jq/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jq\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oe=((0,n,"base85",data_mode,n,8*len(jr),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jt,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n9,len(jr),len(rY),ob,byte_pad,
  len(text),kX,n9,len(rY),len(jk),len(
  jk),len(text),line_size,data_mode,len(jr),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jt.encode()),tuple(jl.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jr)),("data_bytes",data_bytes),("lines",
  n9),("encoded_chars",len(rY)),("padding_count",ob),(
  "text_bytes",len(text)))
 return{"total":total,"header":jq,"preamble":jq,
  "payload":hX,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oe,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ob,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jq,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ob,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ob,"archive_pad_bytes":ob,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n9,len(rY),ob,kX)
  ,"trailer_hex":(tuple(jk),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jr),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jr),"main_block":len
  (jr),"file_block":len(jr),"archive_block_bytes":len(
  jr)+len(jk),"dir_offset":len(jr),
  "dir_length":n9,"offsets":(len(jr),),"header_bytes":
  jr,"base85_text":text,"base85_data":payload,"base85_encoded":
  rY}
o2=("123456789ABCDEFGHJKLMNPQRSTUVWXYZ""abcdefghijkmnopqrstuvwxyz")
il=("123456789abcdefghijkmnopqrstuvwxyz"
 "ABCDEFGHJKLMNPQRSTUVWXYZ")
im=("rpshnaf39wBUDNEGHJKLM4PQRST7VWXYZ2bcde"
 "Cg65jkm8oFqi1tuvAxyz")
def cW(alphabet_mode):
 if alphabet_mode=="flickr":
  return il
 if alphabet_mode=="ripple":
  return im
 return o2
def eB(payload,alphabet_mode,hV,container_mode):
 alpha=cW(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,58);digits.append(alpha[rem])
 jW="".join(reversed(digits));rY=alpha[0]*zeros+jW
 if alphabet_mode=="space":
  groups=[rY[i:i+8]for i in range(0,len(rY),8)];rY=" ".join(groups)
 raw=rY.encode()
 return raw,len(raw)-zeros,zeros
def bg(rY,alphabet_mode):
 try:
  text=rY.decode("ascii")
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
 alpha=cW(alphabet_mode)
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
def iN(seq,line_size=64,alphabet_mode="primary",hV=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gO(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mZ(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oC=(data_bits+7)//8;data_bytes=dict_bytes+oC
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oC*8-data_bits)).to_bytes(oC,"big")if oC else b""
  else:
   sym=bytes(oC)
  payload=dictionary+sym;byte_pad=oC*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jt=(f"-----begin {member_name}-----")
  jl=(f"-----end {member_name}-----")
 else:
  jt=(f"-----BEGIN {member_name}-----")
  jl=(f"-----END {member_name}-----")
 jr=jt.encode()+eol;jk=jl.encode()+eol
 rY,kX,ob=eB(payload,alphabet_mode,
  hV,container_mode)
 if line_size:
  lines=[rY[i:i+line_size]for i in range(0,len(rY),line_size)]
 else:
  lines=[rY]if rY else[]
 n9=len(lines)
 qC=container_mode in("no_header_footer","header_footer_excluded")
 lm=b""if qC else jr
 lq=b""if qC else jk;body=b"".join(line+eol for line in lines)
 text=lm+body+lq
 split={"header":0 if qC else 8*len(jt),"header_crlf":0 if
  qC else 8*len(eol),"encoded_data_chars":8*kX,
  "padding_chars":8*ob,"encoded_line_crlfs":8*len(eol)*n9,
  "footer":0 if qC else 8*len(jl),"footer_crlf":0 if
  qC else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hX=data_bits;jq=total-hX;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qC:
   if not raw.startswith(jr):
    ok=False
   raw=raw[len(jr):]
   if not raw.endswith(jk):
    ok=False
   raw=raw[:len(raw)-len(jk)]if jk else raw
  if not eol:
   hx=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=n9:
    ok=False
   hx=b"".join(rows)
  if hx!=rY:
   ok=False
  hW=bg(hx,alphabet_mode)
  if hW is None:
   ok=False;hW=b""
  if hW!=payload:
   ok=False
  if len(hW)!=data_bytes:
   ok=False
  fork=hW
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fg=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fg-wlit*(t+1)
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
 elements=[];element_bases=[];kW=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kW+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kW))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jq/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jq\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oe=((0,n,"base58",data_mode,n,8*len(jr),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jt,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n9,len(jr),len(rY),ob,byte_pad,
  len(text),kX,n9,len(rY),len(jk),len(
  jk),len(text),line_size,data_mode,len(jr),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jt.encode()),tuple(jl.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jr)),("data_bytes",data_bytes),("lines",
  n9),("encoded_chars",len(rY)),("padding_count",ob),(
  "text_bytes",len(text)))
 return{"total":total,"header":jq,"preamble":jq,
  "payload":hX,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oe,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ob,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jq,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ob,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ob,"archive_pad_bytes":ob,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n9,len(rY),ob,kX)
  ,"trailer_hex":(tuple(jk),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jr),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jr),"main_block":len
  (jr),"file_block":len(jr),"archive_block_bytes":len(
  jr)+len(jk),"dir_offset":len(jr),
  "dir_length":n9,"offsets":(len(jr),),"header_bytes":
  jr,"base58_text":text,"base58_data":payload,"base58_encoded":
  rY}
gv=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz")
j9=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
 "abcdefghijklmnopqrstuvwxyz0123456789")
j8=("abcdefghijklmnopqrstuvwxyz"
 "ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789")
def cX(alphabet_mode):
 if alphabet_mode=="upper":
  return j9
 if alphabet_mode=="lower":
  return j8
 return gv
def eC(payload,alphabet_mode,hV,container_mode):
 alpha=cX(alphabet_mode);data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 zeros=0
 while zeros<len(data)and data[zeros]==0:
  zeros+=1
 value=int.from_bytes(data,"big");digits=[]
 while value:
  value,rem=divmod(value,62);digits.append(alpha[rem])
 jW="".join(reversed(digits));rY=alpha[0]*zeros+jW
 if alphabet_mode=="space":
  groups=[rY[i:i+8]for i in range(0,len(rY),8)];rY=" ".join(groups)
 raw=rY.encode()
 return raw,len(raw)-zeros,zeros
def bh(rY,alphabet_mode):
 try:
  text=rY.decode("ascii")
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
 alpha=cX(alphabet_mode)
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
def iO(seq,line_size=64,alphabet_mode="primary",hV=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gO(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mZ(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oC=(data_bits+7)//8;data_bytes=dict_bytes+oC
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oC*8-data_bits)).to_bytes(oC,"big")if oC else b""
  else:
   sym=bytes(oC)
  payload=dictionary+sym;byte_pad=oC*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jt=(f"-----begin {member_name}-----")
  jl=(f"-----end {member_name}-----")
 else:
  jt=(f"-----BEGIN {member_name}-----")
  jl=(f"-----END {member_name}-----")
 jr=jt.encode()+eol;jk=jl.encode()+eol
 rY,kX,ob=eC(payload,alphabet_mode,
  hV,container_mode)
 if line_size:
  lines=[rY[i:i+line_size]for i in range(0,len(rY),line_size)]
 else:
  lines=[rY]if rY else[]
 n9=len(lines)
 qC=container_mode in("no_header_footer","header_footer_excluded")
 lm=b""if qC else jr
 lq=b""if qC else jk;body=b"".join(line+eol for line in lines)
 text=lm+body+lq
 split={"header":0 if qC else 8*len(jt),"header_crlf":0 if
  qC else 8*len(eol),"encoded_data_chars":8*kX,
  "padding_chars":8*ob,"encoded_line_crlfs":8*len(eol)*n9,
  "footer":0 if qC else 8*len(jl),"footer_crlf":0 if
  qC else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hX=data_bits;jq=total-hX;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qC:
   if not raw.startswith(jr):
    ok=False
   raw=raw[len(jr):]
   if not raw.endswith(jk):
    ok=False
   raw=raw[:len(raw)-len(jk)]if jk else raw
  if not eol:
   hx=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=n9:
    ok=False
   hx=b"".join(rows)
  if hx!=rY:
   ok=False
  hW=bh(hx,alphabet_mode)
  if hW is None:
   ok=False;hW=b""
  if hW!=payload:
   ok=False
  if len(hW)!=data_bytes:
   ok=False
  fork=hW
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fg=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fg-wlit*(t+1)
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
 elements=[];element_bases=[];kW=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kW+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kW))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jq/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jq\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oe=((0,n,"base62",data_mode,n,8*len(jr),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jt,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n9,len(jr),len(rY),ob,byte_pad,
  len(text),kX,n9,len(rY),len(jk),len(
  jk),len(text),line_size,data_mode,len(jr),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jt.encode()),tuple(jl.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jr)),("data_bytes",data_bytes),("lines",
  n9),("encoded_chars",len(rY)),("padding_count",ob),(
  "text_bytes",len(text)))
 return{"total":total,"header":jq,"preamble":jq,
  "payload":hX,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oe,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ob,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jq,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ob,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ob,"archive_pad_bytes":ob,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n9,len(rY),ob,kX)
  ,"trailer_hex":(tuple(jk),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jr),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jr),"main_block":len
  (jr),"file_block":len(jr),"archive_block_bytes":len(
  jr)+len(jk),"dir_offset":len(jr),
  "dir_length":n9,"offsets":(len(jr),),"header_bytes":
  jr,"base62_text":text,"base62_data":payload,"base62_encoded":
  rY}
j7=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"" $%*+-./:")
def eA(payload,alphabet_mode,hV,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 chars=[];i=0
 while i+1<len(data):
  value=data[i]*256+data[i+1];digits=[value%45,(value//45)%45,value//2025]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(j7[d]for d in digits);i+=2
 lr=len(chars);h7=0
 if i<len(data):
  digits=[data[i]%45,data[i]//45]
  if alphabet_mode=="msf":
   digits.reverse()
  chars.extend(j7[d]for d in digits);h7=2
 rY="".join(chars)
 if alphabet_mode=="space":
  groups=[rY[j:j+8]for j in range(0,len(rY),8)];rY=" ".join(groups)
  if groups:
   lr+=len(groups)-1
 raw=rY.encode()
 return raw,lr,h7
def bf(rY,alphabet_mode):
 try:
  text=rY.decode("ascii")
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
 if any(c not in j7 for c in text):
  return None
 if len(text)%3==1:
  return None
 idx=[j7.index(c)for c in text];raw=bytearray()
 p2=len(idx)-(2 if len(idx)%3==2 else 0)
 for j in range(0,p2,3):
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
def iM(seq,line_size=64,alphabet_mode="primary",hV=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gO(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mZ(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oC=(data_bits+7)//8;data_bytes=dict_bytes+oC
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oC*8-data_bits)).to_bytes(oC,"big")if oC else b""
  else:
   sym=bytes(oC)
  payload=dictionary+sym;byte_pad=oC*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jt=(f"-----begin {member_name}-----")
  jl=(f"-----end {member_name}-----")
 else:
  jt=(f"-----BEGIN {member_name}-----")
  jl=(f"-----END {member_name}-----")
 jr=jt.encode()+eol;jk=jl.encode()+eol
 rY,kX,ob=eA(payload,alphabet_mode,
  hV,container_mode)
 if line_size:
  lines=[rY[i:i+line_size]for i in range(0,len(rY),line_size)]
 else:
  lines=[rY]if rY else[]
 n9=len(lines)
 qC=container_mode in("no_header_footer","header_footer_excluded")
 lm=b""if qC else jr
 lq=b""if qC else jk;body=b"".join(line+eol for line in lines)
 text=lm+body+lq
 split={"header":0 if qC else 8*len(jt),"header_crlf":0 if
  qC else 8*len(eol),"full_pair_chars":8*kX,
  "final_single_byte_chars":8*ob,"encoded_line_crlfs":8*len(eol)*
  n9,"footer":0 if qC else 8*len(jl),"footer_crlf":
  0 if qC else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hX=data_bits;jq=total-hX;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qC:
   if not raw.startswith(jr):
    ok=False
   raw=raw[len(jr):]
   if not raw.endswith(jk):
    ok=False
   raw=raw[:len(raw)-len(jk)]if jk else raw
  if not eol:
   hx=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=n9:
    ok=False
   hx=b"".join(rows)
  if hx!=rY:
   ok=False
  hW=bf(hx,alphabet_mode)
  if hW is None:
   ok=False;hW=b""
  if hW!=payload:
   ok=False
  if len(hW)!=data_bytes:
   ok=False
  fork=hW
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fg=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fg-wlit*(t+1)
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
 elements=[];element_bases=[];kW=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kW+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kW))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jq/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jq\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oe=((0,n,"base45",data_mode,n,8*len(jr),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jt,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n9,len(jr),len(rY),ob,byte_pad,
  len(text),kX,n9,rY.count(b" "),len(jk),len
  (jk),len(text),line_size,data_mode,len(jr),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jt.encode()),tuple(jl.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jr)),("data_bytes",data_bytes),("lines",
  n9),("encoded_chars",len(rY)),("final_single_byte_chars",
  ob),("space_chars",rY.count(b" ")),("text_bytes",len(text))
  )
 return{"total":total,"header":jq,"preamble":jq,
  "payload":hX,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oe,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ob,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jq,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ob,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ob,"archive_pad_bytes":ob,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n9,len(rY),ob,kX)
  ,"trailer_hex":(tuple(jk),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jr),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jr),"main_block":len
  (jr),"file_block":len(jr),"archive_block_bytes":len(
  jr)+len(jk),"dir_offset":len(jr),
  "dir_length":n9,"offsets":(len(jr),),"header_bytes":
  jr,"base45_text":text,"space_chars":rY.count(b" "),
  "base45_data":payload,"base45_encoded":rY}
kd=("0123456789abcdefghijklmnopqrstu"
 "vwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ"".-:+=^!/*?&<>()[]{}@%$#")
def iE(payload,alphabet_mode,hV,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 ob=(-len(data))%4;padded=data+bytes(ob);chars=[]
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
  chars.extend(kd[d]for d in digits)
 rY="".join(chars)
 if alphabet_mode=="space":
  groups=[rY[j:j+8]for j in range(0,len(rY),8)];rY=" ".join(groups)
 raw=rY.encode()
 return raw,len(raw),ob
def bT(rY,alphabet_mode):
 try:
  text=rY.decode("ascii")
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
 if any(c not in kd for c in text):
  return None
 if len(text)%5!=0:
  return None
 idx=[kd.index(c)for c in text];raw=bytearray()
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
def ru(seq,line_size=64,alphabet_mode="primary",hV=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gO(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mZ(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oC=(data_bits+7)//8;data_bytes=dict_bytes+oC
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oC*8-data_bits)).to_bytes(oC,"big")if oC else b""
  else:
   sym=bytes(oC)
  payload=dictionary+sym;byte_pad=oC*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jt=(f"-----begin {member_name}-----")
  jl=(f"-----end {member_name}-----")
 else:
  jt=(f"-----BEGIN {member_name}-----")
  jl=(f"-----END {member_name}-----")
 jr=jt.encode()+eol;jk=jl.encode()+eol
 rY,kX,ob=iE(payload,alphabet_mode,
  hV,container_mode)
 if line_size:
  lines=[rY[i:i+line_size]for i in range(0,len(rY),line_size)]
 else:
  lines=[rY]if rY else[]
 n9=len(lines)
 qC=container_mode in("no_header_footer","header_footer_excluded")
 lm=b""if qC else jr
 lq=b""if qC else jk;body=b"".join(line+eol for line in lines)
 text=lm+body+lq
 split={"header":0 if qC else 8*len(jt),"header_crlf":0 if
  qC else 8*len(eol),"encoded_chars":8*kX,
  "encoded_line_crlfs":8*len(eol)*n9,"footer":0 if qC else 8
  *len(jl),"footer_crlf":0 if qC else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hX=data_bits;jq=total-hX;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qC:
   if not raw.startswith(jr):
    ok=False
   raw=raw[len(jr):]
   if not raw.endswith(jk):
    ok=False
   raw=raw[:len(raw)-len(jk)]if jk else raw
  if not eol:
   hx=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=n9:
    ok=False
   hx=b"".join(rows)
  if hx!=rY:
   ok=False
  hW=bT(hx,alphabet_mode)
  if hW is None:
   ok=False;hW=b""
  k6=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hW)<k6:
   ok=False
  if any(hW[k6:]):
   ok=False
  hW=hW[:k6]
  if alphabet_mode=="check":
   if len(hW)<4:
    ok=False;hW=b""
   else:
    body,chk=(hW[:-4],hW[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hW=body
  if hW!=payload:
   ok=False
  if len(hW)!=data_bytes:
   ok=False
  fork=hW
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fg=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fg-wlit*(t+1)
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
 elements=[];element_bases=[];kW=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kW+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kW))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jq/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jq\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oe=((0,n,"z85",data_mode,n,8*len(jr),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jt,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n9,len(jr),len(rY),ob,byte_pad,
  len(text),kX,n9,rY.count(b" "),len(jk),len
  (jk),len(text),line_size,data_mode,len(jr),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jt.encode()),tuple(jl.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jr)),("data_bytes",data_bytes),("lines",
  n9),("encoded_chars",len(rY)),("zero_pad_bytes",ob),
  ("space_chars",rY.count(b" ")),("text_bytes",len(text)))
 return{"total":total,"header":jq,"preamble":jq,
  "payload":hX,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oe,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ob,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jq,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ob,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ob,"archive_pad_bytes":ob,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n9,len(rY),ob,kX)
  ,"trailer_hex":(tuple(jk),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jr),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jr),"main_block":len
  (jr),"file_block":len(jr),"archive_block_bytes":len(
  jr)+len(jk),"dir_offset":len(jr),
  "dir_length":n9,"offsets":(len(jr),),"header_bytes":
  jr,"z85_text":text,"space_chars":rY.count(b" "),
  "z85_data":payload,"z85_encoded":rY}
fn=("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789!#$%&()*+,./:;<=>?""@[]^_`{|}~\"")
def fq(mode):
 if mode=="rev_alpha":
  return fn[::-1]
 return fn
def bZ(data,mode):
 alpha=fq(mode);b=0;n=0;c13=0;c14=0;pairs=0;chars=[]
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
def eG(payload,alphabet_mode,hV,container_mode):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 rY,stats=bZ(data,alphabet_mode)
 if alphabet_mode=="space":
  groups=[rY[j:j+8]for j in range(0,len(rY),8)];rY=" ".join(groups)
 raw=rY.encode()
 return raw,len(raw),stats
def bl(rY,alphabet_mode):
 try:
  text=rY.decode("ascii")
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
 alpha=fq(alphabet_mode)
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
 back=bytes(raw);again,_stats=bZ(back,alphabet_mode)
 if again!=text:
  return None
 return back
def iR(seq,line_size=64,alphabet_mode="primary",hV=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gO(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mZ(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oC=(data_bits+7)//8;data_bytes=dict_bytes+oC
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oC*8-data_bits)).to_bytes(oC,"big")if oC else b""
  else:
   sym=bytes(oC)
  payload=dictionary+sym;byte_pad=oC*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jt=(f"-----begin {member_name}-----")
  jl=(f"-----end {member_name}-----")
 else:
  jt=(f"-----BEGIN {member_name}-----")
  jl=(f"-----END {member_name}-----")
 jr=jt.encode()+eol;jk=jl.encode()+eol
 rY,kX,stats=eG(payload,alphabet_mode,
  hV,container_mode)
 (rH,rI,pair_count,final_n,final_b,ob)=stats
 if line_size:
  lines=[rY[i:i+line_size]for i in range(0,len(rY),line_size)]
 else:
  lines=[rY]if rY else[]
 n9=len(lines)
 qC=container_mode in("no_header_footer","header_footer_excluded")
 lm=b""if qC else jr
 lq=b""if qC else jk;body=b"".join(line+eol for line in lines)
 text=lm+body+lq
 split={"header":0 if qC else 8*len(jt),"header_crlf":0 if
  qC else 8*len(eol),"encoded_chars":8*kX,
  "encoded_line_crlfs":8*len(eol)*n9,"footer":0 if qC else 8
  *len(jl),"footer_crlf":0 if qC else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hX=data_bits;jq=total-hX;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qC:
   if not raw.startswith(jr):
    ok=False
   raw=raw[len(jr):]
   if not raw.endswith(jk):
    ok=False
   raw=raw[:len(raw)-len(jk)]if jk else raw
  if not eol:
   hx=raw
  else:
   rows=raw.split(eol)if raw else[]
   if rows and rows[-1]==b"":
    rows=rows[:-1]
   if len(rows)!=n9:
    ok=False
   hx=b"".join(rows)
  if hx!=rY:
   ok=False
  hW=bl(hx,alphabet_mode)
  if hW is None:
   ok=False;hW=b""
  k6=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hW)!=k6:
   ok=False
  if alphabet_mode=="check":
   if len(hW)<4:
    ok=False;hW=b""
   else:
    body,chk=(hW[:-4],hW[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hW=body
  if hW!=payload:
   ok=False
  if len(hW)!=data_bytes:
   ok=False
  fork=hW
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fg=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fg-wlit*(t+1)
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
 elements=[];element_bases=[];kW=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kW+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kW))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jq/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jq\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oe=((0,n,"base91",data_mode,n,8*len(jr),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jt,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n9,len(jr),len(rY),ob,byte_pad,
  len(text),kX,n9,rY.count(b" "),len(jk),len
  (jk),len(text),line_size,data_mode,len(jr),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jt.encode()),tuple(jl.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jr)),("data_bytes",data_bytes),("lines",
  n9),("encoded_chars",len(rY)),("final_flush_chars",
  ob),("space_chars",rY.count(b" ")),("text_bytes",len(text))
  ,("chunk13_count",rH),("chunk14_count",rI),("pair_count",
  pair_count),("final_n",final_n),("final_b",final_b))
 return{"total":total,"header":jq,"preamble":jq,
  "payload":hX,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oe,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ob,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jq,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ob,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ob,"archive_pad_bytes":ob,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n9,len(rY),ob,kX)
  ,"trailer_hex":(tuple(jk),tuple(member_name.encode())),"magic"
  :("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jr),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jr),"main_block":len
  (jr),"file_block":len(jr),"archive_block_bytes":len(
  jr)+len(jk),"dir_offset":len(jr),
  "dir_length":n9,"offsets":(len(jr),),"header_bytes":
  jr,"base91_text":text,"space_chars":rY.count(b" "),
  "base91_data":payload,"base91_encoded":rY}
def iA(data,i,cur,limit,mode):
 b=data[i]
 if b in(32,9):
  if mode=="escape_ws"or i==len(data)-1:
   return 3
  nxt=iA(data,i+1,cur+1,limit,mode)
  return 3 if cur+1+nxt>limit else 1
 if(33<=b<=60 or 62<=b<=126)and not(mode=="escape_dot_dash"and b in(46,45
  )):
  return 1
 return 3
def mN(data,i,cur,limit,mode):
 b=data[i];ln=iA(data,i,cur,limit,mode)
 if ln==1:
  kind="litws"if b in(32,9)else"literal"
  return bytes([b]),kind
 fmt="=%02x"if mode=="lower_hex"else"=%02X";kind="escws"if b in(32,9)else"escaped"
 return(fmt%b).encode(),kind
def eP(data,mode,line_size,eol):
 limit=line_size-1 if line_size else 10**9;lines=[];cur=bytearray()
 counts={"literal":0,"escaped":0,"litws":0,"escws":0}
 for i in range(len(data)):
  while True:
   tok,kind=mN(data,i,len(cur),limit,mode)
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
def ku(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return eP(data,alphabet_mode,line_size,eol)
def dL(body,mode,line_size,eol,nM):
 if not body:
  return b""if not nM else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(nM):
   return None
  pF=[]
  for j,row in enumerate(rows):
   if line_size and len(row)>line_size:
    return None
   if j<len(rows)-1:
    if not row.endswith(b"="):
     return None
    rM=row[:-1]
   else:
    rM=row
   if rM[-1:]in(b" ",b"\t"):
    return None
   pF.append(rM)
 else:
  pF=[];pos=0
  for j,ln in enumerate(nM):
   rM=body[pos:pos+ln]
   if len(rM)!=ln:
    return None
   pos+=ln
   if j<len(nM)-1:
    if body[pos:pos+1]!=b"=":
     return None
    pos+=1
   if rM[-1:]in(b" ",b"\t"):
    return None
   pF.append(rM)
  if pos!=len(body):
   return None
 if[len(c)for c in pF]!=nM:
  return None
 text=b"".join(pF)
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
 back=bytes(out);again,_c,_s,_l=eP(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def sJ(seq,line_size=76,alphabet_mode="primary",hV=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gO(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mZ(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oC=(data_bits+7)//8;data_bytes=dict_bytes+oC
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oC*8-data_bits)).to_bytes(oC,"big")if oC else b""
  else:
   sym=bytes(oC)
  payload=dictionary+sym;byte_pad=oC*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jt=(f"-----begin {member_name}-----")
  jl=(f"-----end {member_name}-----")
 else:
  jt=(f"-----BEGIN {member_name}-----")
  jl=(f"-----END {member_name}-----")
 jr=jt.encode()+eol;jk=jl.encode()+eol
 rY,kX,stats,lines=ku(payload,alphabet_mode,
  line_size,eol)
 (nO,nr,jz,jb,ob,ki,
  max_line_len,mean_line_len)=stats
 n9=len(lines)
 qC=container_mode in("no_header_footer","header_footer_excluded")
 lm=b""if qC else jr
 lq=b""if qC else jk;body=rY+(eol if lines else b"")
 text=lm+body+lq
 split={"header":0 if qC else 8*len(jt),"header_crlf":0 if
  qC else 8*len(eol),"literal_chars":8*nO,"escaped_triplets"
  :24*nr,"literal_space_tab":8*jz,"escaped_space_tab":24*
  jb,"soft_breaks":8*ob,"soft_break_crlfs":8*len(eol)*
  ob,"final_crlf":8*len(eol)if lines else 0,"footer":0 if qC
  else 8*len(jl),"footer_crlf":0 if qC else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hX=data_bits;jq=total-hX;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qC:
   if not raw.startswith(jr):
    ok=False
   raw=raw[len(jr):]
   if not raw.endswith(jk):
    ok=False
   raw=raw[:len(raw)-len(jk)]if jk else raw
  hx=raw
  if hx!=body:
   ok=False
  hW=dL(hx,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if hW is None:
   ok=False;hW=b""
  k6=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hW)!=k6:
   ok=False
  if alphabet_mode=="check":
   if len(hW)<4:
    ok=False;hW=b""
   else:
    body,chk=(hW[:-4],hW[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hW=body
  if hW!=payload:
   ok=False
  if len(hW)!=data_bytes:
   ok=False
  fork=hW
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fg=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fg-wlit*(t+1)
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
 elements=[];element_bases=[];kW=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kW+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kW))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jq/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jq\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oe=((0,n,"qp",data_mode,n,8*len(jr),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jt,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n9,len(jr),kX,ob,byte_pad,len
  (text),kX,n9,jz,len(jk),len(
  jk),len(text),line_size,data_mode,len(jr),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jt.encode()),tuple(jl.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jr)),("data_bytes",data_bytes),("lines",
  n9),("encoded_chars",kX),("soft_breaks",ob),(
  "literal_space_tab",jz),("text_bytes",len(text)),(
  "literal_count",nO),("escaped_count",nr),(
  "escaped_space_tab",jb),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":jq,"preamble":jq,
  "payload":hX,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oe,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ob,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jq,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ob,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ob,"archive_pad_bytes":ob,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n9,kX,ob,kX),
  "trailer_hex":(tuple(jk),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jr),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jr),"main_block":len
  (jr),"file_block":len(jr),"archive_block_bytes":len(
  jr)+len(jk),"dir_offset":len(jr),
  "dir_length":n9,"offsets":(len(jr),),"header_bytes":
  jr,"qp_text":text,"space_chars":jz,"qp_data":payload,
  "qp_encoded":rY}
kb=set(b"ABCDEFGHIJKLMNOPQRSTUVWXYZ"b"abcdefghijklmnopqrstuvwxyz"
 b"0123456789-._~")
o5=set(b"!$&'()*+,;=")
def gJ(byte,mode):
 if mode=="escape_tilde"and byte==126:
  return False
 if byte in kb:
  return True
 if mode=="subdelims"and byte in o5:
  return True
 if mode=="path"and byte in(47,58):
  return True
 return False
def kt(byte,mode):
 if mode=="form_plus"and byte==32:
  return b"+","plus"
 if gJ(byte,mode):
  return bytes([byte]),"literal"
 fmt="%%%02x"if mode=="lower_hex"else"%%%02X"
 return(fmt%byte).encode(),"escaped"
def dK(data,mode,line_size,eol):
 lines=[];cur=bytearray();counts={"literal":0,"escaped":0,"space":0,"plus":0}
 for byte in data:
  tok,kind=kt(byte,mode)
  if line_size and cur and len(cur)+len(tok)>line_size:
   lines.append(bytes(cur));cur=bytearray()
  cur+=tok;counts[kind]+=1
  if kind=="plus":
   counts["literal"]+=1
  if byte==32:
   counts["space"]+=1
 if cur:
  lines.append(bytes(cur))
 ob=len(lines)-1 if lines else 0;body=eol.join(lines)
 encoded_chars=sum(len(r)for r in lines);phys=[len(r)for r in lines]
 stats=(counts["literal"],counts["escaped"],counts["space"],counts["plus"
  ],ob,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def iz(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dK(data,alphabet_mode,line_size,eol)
def c8(body,mode,line_size,eol,nM):
 if not body:
  return b""if not nM else None
 if eol:
  if not body.endswith(eol):
   return None
  rows=body[:-len(eol)].split(eol)
  if len(rows)!=len(nM):
   return None
  pF=rows
 else:
  pF=[];pos=0
  for ln in nM:
   rM=body[pos:pos+ln]
   if len(rM)!=ln:
    return None
   pos+=ln;pF.append(rM)
  if pos!=len(body):
   return None
 if[len(c)for c in pF]!=nM:
  return None
 for row in pF:
  if line_size and len(row)>line_size:
   return None
  if row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pF)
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
  elif gJ(c,mode):
   out.append(c);i+=1
  else:
   return None
 back=bytes(out);again,_c,_s,_l=dK(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def qO(seq,line_size=64,alphabet_mode="primary",hV=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gO(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mZ(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oC=(data_bits+7)//8;data_bytes=dict_bytes+oC
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oC*8-data_bits)).to_bytes(oC,"big")if oC else b""
  else:
   sym=bytes(oC)
  payload=dictionary+sym;byte_pad=oC*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jt=(f"-----begin {member_name}-----")
  jl=(f"-----end {member_name}-----")
 else:
  jt=(f"-----BEGIN {member_name}-----")
  jl=(f"-----END {member_name}-----")
 jr=jt.encode()+eol;jk=jl.encode()+eol
 rY,kX,stats,lines=iz(payload,alphabet_mode,
  line_size,eol)
 (nO,nr,jz,jb,ob,ki,
  max_line_len,mean_line_len)=stats
 n9=len(lines)
 qC=container_mode in("no_header_footer","header_footer_excluded")
 lm=b""if qC else jr
 lq=b""if qC else jk;body=rY+(eol if lines else b"")
 text=lm+body+lq
 split={"header":0 if qC else 8*len(jt),"header_crlf":0 if
  qC else 8*len(eol),"literal_chars":8*nO,"percent_triplets"
  :24*nr,"line_crlfs":8*len(eol)*ob,"final_crlf":8*len(eol)
  if lines else 0,"footer":0 if qC else 8*len(jl),
  "footer_crlf":0 if qC else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hX=data_bits;jq=total-hX;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qC:
   if not raw.startswith(jr):
    ok=False
   raw=raw[len(jr):]
   if not raw.endswith(jk):
    ok=False
   raw=raw[:len(raw)-len(jk)]if jk else raw
  hx=raw
  if hx!=body:
   ok=False
  hW=c8(hx,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if hW is None:
   ok=False;hW=b""
  k6=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hW)!=k6:
   ok=False
  if alphabet_mode=="check":
   if len(hW)<4:
    ok=False;hW=b""
   else:
    body,chk=(hW[:-4],hW[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hW=body
  if hW!=payload:
   ok=False
  if len(hW)!=data_bytes:
   ok=False
  fork=hW
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fg=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fg-wlit*(t+1)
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
 elements=[];element_bases=[];kW=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kW+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kW))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jq/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jq\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oe=((0,n,"pct",data_mode,n,8*len(jr),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jt,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n9,len(jr),kX,ob,byte_pad,len
  (text),kX,n9,jz,len(jk),len(
  jk),len(text),line_size,data_mode,len(jr),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jt.encode()),tuple(jl.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jr)),("data_bytes",data_bytes),("lines",
  n9),("encoded_chars",kX),("line_breaks",ob),(
  "space_count",jz),("text_bytes",len(text)),("literal_count",
  nO),("escaped_count",nr),("plus_count",jb),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len))
 return{"total":total,"header":jq,"preamble":jq,
  "payload":hX,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oe,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ob,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jq,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ob,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ob,"archive_pad_bytes":ob,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n9,kX,ob,kX),
  "trailer_hex":(tuple(jk),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jr),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jr),"main_block":len
  (jr),"file_block":len(jr),"archive_block_bytes":len(
  jr)+len(jk),"dir_offset":len(jr),
  "dir_length":n9,"offsets":(len(jr),),"header_bytes":
  jr,"pct_text":text,"space_chars":jz,"pct_data":
  payload,"pct_encoded":rY}
def gM(mode):
 if mode=="offset0200":
  return 0x200
 if mode=="basic":
  return 0
 return 0x100
def gL(data,mode):
 offset=gM(mode)
 return"".join(chr(offset+byte)for byte in data)
def eO(data,mode):
 mapped=gL(data,mode)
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
def c9(data,mode,line_size,eol):
 raw=eO(data,mode);mapped=gL(data,mode)
 basic=sum(1 for ch in mapped if ord(ch)<128);qE=len(mapped)-basic
 sb=raw.count(b"-");hz=raw.find(b"-")
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 ob=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(basic,qE,sb,hz,ob,encoded_chars,max(
  phys)if phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0)
 return body,encoded_chars,stats,lines
def gK(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return c9(data,alphabet_mode,line_size,eol)
def cq(body,mode,line_size,eol,nM):
 if not body:
  return b""if not nM else None
 pF=[];pos=0
 for idx,ln in enumerate(nM):
  rM=body[pos:pos+ln]
  if len(rM)!=ln:
   return None
  pos+=ln;pF.append(rM)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pF:
  if line_size and len(row)>line_size:
   return None
  if mode!="basic"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pF)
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
 offset=gM(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=c9(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def oi(seq,line_size=64,alphabet_mode="primary",hV=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gO(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mZ(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oC=(data_bits+7)//8;data_bytes=dict_bytes+oC
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oC*8-data_bits)).to_bytes(oC,"big")if oC else b""
  else:
   sym=bytes(oC)
  payload=dictionary+sym;byte_pad=oC*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jt=(f"-----begin {member_name}-----")
  jl=(f"-----end {member_name}-----")
 else:
  jt=(f"-----BEGIN {member_name}-----")
  jl=(f"-----END {member_name}-----")
 jr=jt.encode()+eol;jk=jl.encode()+eol
 rY,kX,stats,lines=gK(payload,alphabet_mode,
  line_size,eol)
 (nO,nr,jz,jb,ob,ki,
  max_line_len,mean_line_len)=stats
 n9=len(lines)
 qC=container_mode in("no_header_footer","header_footer_excluded")
 lm=b""if qC else jr
 lq=b""if qC else jk;body=rY+(eol if lines else b"")
 text=lm+body+lq
 split={"header":0 if qC else 8*len(jt),"header_crlf":0 if
  qC else 8*len(eol),"punycode_body_chars":8*(kX-
  jz),"delimiter_hyphens":8*jz,"line_crlfs":8*len(eol)*
  ob,"final_crlf":8*len(eol)if lines else 0,"footer":0 if qC
  else 8*len(jl),"footer_crlf":0 if qC else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hX=data_bits;jq=total-hX;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qC:
   if not raw.startswith(jr):
    ok=False
   raw=raw[len(jr):]
   if not raw.endswith(jk):
    ok=False
   raw=raw[:len(raw)-len(jk)]if jk else raw
  hx=raw
  if hx!=body:
   ok=False
  hW=cq(hx,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if hW is None:
   ok=False;hW=b""
  k6=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hW)!=k6:
   ok=False
  if alphabet_mode=="check":
   if len(hW)<4:
    ok=False;hW=b""
   else:
    body,chk=(hW[:-4],hW[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hW=body
  if hW!=payload:
   ok=False
  if len(hW)!=data_bytes:
   ok=False
  fork=hW
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fg=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fg-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kW=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kW+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kW))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jq/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jq\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oe=((0,n,"puny",data_mode,n,8*len(jr),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jt,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n9,len(jr),kX,ob,byte_pad,len
  (text),kX,n9,jz,len(jk),len(
  jk),len(text),line_size,data_mode,len(jr),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jt.encode()),tuple(jl.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jr)),("data_bytes",data_bytes),("lines",
  n9),("encoded_chars",kX),("line_breaks",ob),(
  "delimiter_hyphens",jz),("text_bytes",len(text)),(
  "basic_count",nO),("nonbasic_count",nr),(
  "first_hyphen_pos",jb),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len))
 return{"total":total,"header":jq,"preamble":jq,
  "payload":hX,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oe,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ob,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jq,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ob,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ob,"archive_pad_bytes":ob,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n9,kX,ob,kX),
  "trailer_hex":(tuple(jk),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jr),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jr),"main_block":len
  (jr),"file_block":len(jr),"archive_block_bytes":len(
  jr)+len(jk),"dir_offset":len(jr),
  "dir_length":n9,"offsets":(len(jr),),"header_bytes":
  jr,"puny_text":text,"hyphen_chars":jz,"puny_data":
  payload,"puny_encoded":rY}
def gX(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("basic","optional"):
  return 0
 return 0x100
def gW(data,mode):
 offset=gX(mode)
 return"".join(chr(offset+byte)for byte in data)
rz=set("ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijklmnopqrstuvwxyz"
 "0123456789'(),-./:? \t\r\n")
def gT(ch,mode):
 if mode=="optional":
  return ch in rz
 return ch.encode("utf-7")==ch.encode("ascii","ignore")and ord(ch)<128
def gV(mapped):
 import base64 as _b64;out=bytearray();i=0
 while i<len(mapped):
  ch=mapped[i]
  if ch=="+":
   out+=b"+-";i+=1
  elif ch in rz:
   out+=ch.encode();i+=1
  else:
   j=i
   while j<len(mapped)and mapped[j]not in rz and mapped[j]!="+":
    j+=1
   raw=mapped[i:j].encode("utf-16-be")
   out+=b"+"+_b64.b64encode(raw).rstrip(b"=")+b"-";i=j
 return bytes(out)
def eU(data,mode):
 mapped=gW(data,mode)
 if mode=="optional":
  return gV(mapped)
 raw=mapped.encode("utf-7")
 if mode=="imap":
  raw=raw.replace(b"/",b",")
 return raw
def kA(raw,mode):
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
def dg(data,mode,line_size,eol):
 raw=eU(data,mode);mapped=gW(data,mode)
 direct=sum(1 for ch in mapped if gT(ch,mode));sY=len(mapped)-direct
 starts,terms=kA(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 ob=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(direct,sY,len(starts),starts[0]if starts else-1,ob,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,len(terms),tuple(starts),tuple(terms))
 return body,encoded_chars,stats,lines
def gU(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dg(data,alphabet_mode,line_size,eol)
def cx(body,mode,line_size,eol,nM):
 if not body:
  return b""if not nM else None
 pF=[];pos=0
 for idx,ln in enumerate(nM):
  rM=body[pos:pos+ln]
  if len(rM)!=ln:
   return None
  pos+=ln;pF.append(rM)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pF:
  if line_size and len(row)>line_size:
   return None
  if mode not in("basic","optional")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pF)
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
 offset=gX(mode);out=bytearray()
 for ch in decoded:
  value=ord(ch)-offset
  if value<0 or value>255:
   return None
  out.append(value)
 back=bytes(out);again,_c,_s,_l=dg(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def oL(seq,line_size=64,alphabet_mode="primary",hV=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gO(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mZ(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oC=(data_bits+7)//8;data_bytes=dict_bytes+oC
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oC*8-data_bits)).to_bytes(oC,"big")if oC else b""
  else:
   sym=bytes(oC)
  payload=dictionary+sym;byte_pad=oC*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jt=(f"-----begin {member_name}-----")
  jl=(f"-----end {member_name}-----")
 else:
  jt=(f"-----BEGIN {member_name}-----")
  jl=(f"-----END {member_name}-----")
 jr=jt.encode()+eol;jk=jl.encode()+eol
 rY,kX,stats,lines=gU(payload,alphabet_mode,
  line_size,eol)
 (nO,nr,jz,jb,ob,ki,
  max_line_len,mean_line_len,mp,oz,rj)=stats
 n9=len(lines)
 qC=container_mode in("no_header_footer","header_footer_excluded")
 lm=b""if qC else jr
 lq=b""if qC else jk;body=rY+(eol if lines else b"")
 text=lm+body+lq
 split={"header":0 if qC else 8*len(jt),"header_crlf":0 if
  qC else 8*len(eol),"utf7_body_chars":8*(kX-jz-
  mp),"shift_starts":8*jz,"shift_terminators":8*
  mp,"line_crlfs":8*len(eol)*ob,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if qC else 8*len(jl),
  "footer_crlf":0 if qC else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hX=data_bits;jq=total-hX;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qC:
   if not raw.startswith(jr):
    ok=False
   raw=raw[len(jr):]
   if not raw.endswith(jk):
    ok=False
   raw=raw[:len(raw)-len(jk)]if jk else raw
  hx=raw
  if hx!=body:
   ok=False
  hW=cx(hx,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if hW is None:
   ok=False;hW=b""
  k6=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hW)!=k6:
   ok=False
  if alphabet_mode=="check":
   if len(hW)<4:
    ok=False;hW=b""
   else:
    body,chk=(hW[:-4],hW[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hW=body
  if hW!=payload:
   ok=False
  if len(hW)!=data_bytes:
   ok=False
  fork=hW
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fg=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fg-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kW=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kW+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kW))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jq/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jq\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oe=((0,n,"utf7",data_mode,n,8*len(jr),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jt,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n9,len(jr),kX,ob,byte_pad,len
  (text),kX,n9,jz,len(jk),len(
  jk),len(text),line_size,data_mode,len(jr),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jt.encode()),tuple(jl.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jr)),("data_bytes",data_bytes),("lines",
  n9),("encoded_chars",kX),("line_breaks",ob),(
  "shift_starts",jz),("text_bytes",len(text)),("direct_count",
  nO),("shifted_count",nr),("first_shift_pos",jb),
  ("max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "shift_terminators",mp),("shift_start_positions",oz),(
  "shift_terminator_positions",rj))
 return{"total":total,"header":jq,"preamble":jq,
  "payload":hX,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oe,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ob,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jq,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ob,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ob,"archive_pad_bytes":ob,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n9,kX,ob,kX),
  "trailer_hex":(tuple(jk),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jr),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jr),"main_block":len
  (jr),"file_block":len(jr),"archive_block_bytes":len(
  jr)+len(jk),"dir_offset":len(jr),
  "dir_length":n9,"offsets":(len(jr),),"header_bytes":
  jr,"utf7_text":text,"shift_chars":jz,"utf7_data":
  payload,"utf7_encoded":rY}
def gS(mode):
 if mode=="offset0200":
  return 0x200
 if mode in("xesc","chrprint"):
  return 0
 return 0x100
def gR(byte,mode):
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
def eT(data,mode):
 return"".join(gR(byte,mode)for byte in data).encode("ascii")
def kz(raw,mode):
 hexset=set(b"0123456789ABCDEFabcdef");dist=[0]*16;esc=0;first= -1;nC=0;i=0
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
    nC+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 mT=raw.count(92);u_count=raw.count(117)+raw.count(85)
 if mode=="chrprint":
  u_count=esc
 elif mode in("xesc","html"):
  u_count=0
 other=len(raw)-mT-u_count-nC
 return(mT,u_count,esc,first,nC,tuple(dist),other)
def df(data,mode,line_size,eol):
 raw=eT(data,mode)
 (mT,u_count,esc,first,nC,dist,other)=kz(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 ob=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(mT,u_count,esc,first,ob,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nC,
  dist,other)
 return body,encoded_chars,stats,lines
def gQ(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return df(data,alphabet_mode,line_size,eol)
def cw(body,mode,line_size,eol,nM):
 if not body:
  return b""if not nM else None
 pF=[];pos=0
 for idx,ln in enumerate(nM):
  rM=body[pos:pos+ln]
  if len(rM)!=ln:
   return None
  pos+=ln;pF.append(rM)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pF:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pF)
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
 back=bytes(out);again,_c,_s,_l=df(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def oJ(seq,line_size=64,alphabet_mode="primary",hV=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gO(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mZ(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oC=(data_bits+7)//8;data_bytes=dict_bytes+oC
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oC*8-data_bits)).to_bytes(oC,"big")if oC else b""
  else:
   sym=bytes(oC)
  payload=dictionary+sym;byte_pad=oC*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jt=(f"-----begin {member_name}-----")
  jl=(f"-----end {member_name}-----")
 else:
  jt=(f"-----BEGIN {member_name}-----")
  jl=(f"-----END {member_name}-----")
 jr=jt.encode()+eol;jk=jl.encode()+eol
 rY,kX,stats,lines=gQ(payload,alphabet_mode,
  line_size,eol)
 (nO,nr,jz,jb,ob,ki,
  max_line_len,mean_line_len,mp,oz,rj)=stats
 n9=len(lines)
 qC=container_mode in("no_header_footer","header_footer_excluded")
 lm=b""if qC else jr
 lq=b""if qC else jk;body=rY+(eol if lines else b"")
 text=lm+body+lq
 split={"header":0 if qC else 8*len(jt),"header_crlf":0 if
  qC else 8*len(eol),"backslash_chars":8*nO,"u_chars":8*
  nr,"hex_digit_chars":8*mp,"other_body_chars":8*rj,
  "line_crlfs":8*len(eol)*ob,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if qC else 8*len(jl),"footer_crlf":0 if
  qC else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hX=data_bits;jq=total-hX;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qC:
   if not raw.startswith(jr):
    ok=False
   raw=raw[len(jr):]
   if not raw.endswith(jk):
    ok=False
   raw=raw[:len(raw)-len(jk)]if jk else raw
  hx=raw
  if hx!=body:
   ok=False
  hW=cw(hx,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if hW is None:
   ok=False;hW=b""
  k6=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hW)!=k6:
   ok=False
  if alphabet_mode=="check":
   if len(hW)<4:
    ok=False;hW=b""
   else:
    body,chk=(hW[:-4],hW[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hW=body
  if hW!=payload:
   ok=False
  if len(hW)!=data_bytes:
   ok=False
  fork=hW
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fg=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fg-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kW=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kW+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kW))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jq/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jq\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oe=((0,n,"uesc",data_mode,n,8*len(jr),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jt,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n9,len(jr),kX,ob,byte_pad,len
  (text),kX,n9,jz,len(jk),len(
  jk),len(text),line_size,data_mode,len(jr),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jt.encode()),tuple(jl.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jr)),("data_bytes",data_bytes),("lines",
  n9),("encoded_chars",kX),("line_breaks",ob),(
  "escape_count",jz),("text_bytes",len(text)),("backslash_count"
  ,nO),("u_count",nr),("first_escape_pos",jb),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",mp),("hex_digit_distribution",oz),(
  "other_body_chars",rj))
 return{"total":total,"header":jq,"preamble":jq,
  "payload":hX,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oe,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ob,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jq,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ob,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ob,"archive_pad_bytes":ob,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n9,kX,ob,kX),
  "trailer_hex":(tuple(jk),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jr),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jr),"main_block":len
  (jr),"file_block":len(jr),"archive_block_bytes":len(
  jr)+len(jk),"dir_offset":len(jr),
  "dir_length":n9,"offsets":(len(jr),),"header_bytes":
  jr,"uesc_text":text,"escape_chars":jz,"uesc_data":
  payload,"uesc_encoded":rY}
def gD(byte,mode):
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
def eL(data,mode):
 return"".join(gD(byte,mode)for byte in data).encode("ascii")
def fx(mode):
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
def kl(raw,mode):
 dist=[0]*16;ent=0;first= -1;nC=0;amp=0;hash_count=0;x_count=0;semi=0
 pat=fx(mode);i=0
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
     nC+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-amp-hash_count-x_count-nC-semi
 return(amp,hash_count,ent,first,nC,tuple(dist),other,x_count,semi
  )
def c6(data,mode,line_size,eol):
 raw=eL(data,mode)
 (amp,hash_count,ent,first,nC,dist,other,x_count,semi)=kl(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 ob=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(amp,hash_count,ent,first,ob,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nC,dist,
  other,x_count,semi)
 return body,encoded_chars,stats,lines
def gC(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return c6(data,alphabet_mode,line_size,eol)
def cn(body,mode,line_size,eol,nM):
 if not body:
  return b""if not nM else None
 pF=[];pos=0
 for idx,ln in enumerate(nM):
  rM=body[pos:pos+ln]
  if len(rM)!=ln:
   return None
  pos+=ln;pF.append(rM)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pF:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","css")and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pF)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=fx(mode)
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
 back=bytes(out);again,_c,_s,_l=c6(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def nB(seq,line_size=64,alphabet_mode="primary",hV=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gO(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mZ(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oC=(data_bits+7)//8;data_bytes=dict_bytes+oC
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oC*8-data_bits)).to_bytes(oC,"big")if oC else b""
  else:
   sym=bytes(oC)
  payload=dictionary+sym;byte_pad=oC*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jt=(f"-----begin {member_name}-----")
  jl=(f"-----end {member_name}-----")
 else:
  jt=(f"-----BEGIN {member_name}-----")
  jl=(f"-----END {member_name}-----")
 jr=jt.encode()+eol;jk=jl.encode()+eol
 rY,kX,stats,lines=gC(payload,alphabet_mode,
  line_size,eol)
 (nO,nr,jz,jb,ob,ki,
  max_line_len,mean_line_len,mp,oz,rj,x_count,
  mg)=stats
 n9=len(lines)
 qC=container_mode in("no_header_footer","header_footer_excluded")
 lm=b""if qC else jr
 lq=b""if qC else jk;body=rY+(eol if lines else b"")
 text=lm+body+lq
 split={"header":0 if qC else 8*len(jt),"header_crlf":0 if
  qC else 8*len(eol),"ampersand_chars":8*nO,"hash_chars":8*
  nr,"x_chars":8*x_count,"hex_digit_chars":8*mp,
  "semicolon_chars":8*mg,"other_body_chars":8*rj,
  "line_crlfs":8*len(eol)*ob,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if qC else 8*len(jl),"footer_crlf":0 if
  qC else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hX=data_bits;jq=total-hX;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qC:
   if not raw.startswith(jr):
    ok=False
   raw=raw[len(jr):]
   if not raw.endswith(jk):
    ok=False
   raw=raw[:len(raw)-len(jk)]if jk else raw
  hx=raw
  if hx!=body:
   ok=False
  hW=cn(hx,alphabet_mode,line_size,eol
   ,[len(r)for r in lines])
  if hW is None:
   ok=False;hW=b""
  k6=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hW)!=k6:
   ok=False
  if alphabet_mode=="check":
   if len(hW)<4:
    ok=False;hW=b""
   else:
    body,chk=(hW[:-4],hW[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hW=body
  if hW!=payload:
   ok=False
  if len(hW)!=data_bytes:
   ok=False
  fork=hW
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fg=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fg-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kW=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kW+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kW))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jq/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jq\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oe=((0,n,"hent",data_mode,n,8*len(jr),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jt,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n9,len(jr),kX,ob,byte_pad,len
  (text),kX,n9,jz,len(jk),len(
  jk),len(text),line_size,data_mode,len(jr),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jt.encode()),tuple(jl.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jr)),("data_bytes",data_bytes),("lines",
  n9),("encoded_chars",kX),("line_breaks",ob),(
  "entity_count",jz),("text_bytes",len(text)),("ampersand_count"
  ,nO),("hash_count",nr),("first_entity_pos",jb),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",mp),("hex_digit_distribution",oz),(
  "other_body_chars",rj),("x_count",x_count),("semicolon_count",
  mg),("body_chars",kX))
 return{"total":total,"header":jq,"preamble":jq,
  "payload":hX,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oe,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ob,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jq,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ob,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ob,"archive_pad_bytes":ob,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n9,kX,ob,kX),
  "trailer_hex":(tuple(jk),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jr),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jr),"main_block":len
  (jr),"file_block":len(jr),"archive_block_bytes":len(
  jr)+len(jk),"dir_offset":len(jr),
  "dir_length":n9,"offsets":(len(jr),),"header_bytes":
  jr,"hent_text":text,"entity_chars":jz,"hent_data":
  payload,"hent_encoded":rY}
def iu(byte,mode):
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
def fr(data,mode):
 return"".join(iu(byte,mode)for byte in data).encode("ascii")
def gB(mode):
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
def mJ(raw,mode):
 dist=[0]*16;ent=0;first= -1;nC=0;mT=0;sg=0;space=0
 pat=gB(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);mT+=token.count(92);space+=token.count(32)
   digits=m.group(1);lead=len(digits)-len(digits.lstrip(b"0"));sg+=lead
   for c in digits:
    nC+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-mT-nC-space
 return(mT,sg,ent,first,nC,tuple(dist),other,space,
  nC-sg)
def dC(data,mode,line_size,eol):
 raw=fr(data,mode)
 (mT,sg,ent,first,nC,dist,other,space,qZ)=mJ(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 ob=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(mT,sg,ent,first,ob,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nC,
  dist,other,space,qZ)
 return body,encoded_chars,stats,lines
def it(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dC(data,alphabet_mode,line_size,eol)
def cZ(body,mode,line_size,eol,nM):
 if not body:
  return b""if not nM else None
 pF=[];pos=0
 for idx,ln in enumerate(nM):
  rM=body[pos:pos+ln]
  if len(rM)!=ln:
   return None
  pos+=ln;pF.append(rM)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pF:
  if line_size and len(row)>line_size:
   return None
  if mode not in("chrprint","minimal","hex4","hex5","hex6space")and row[-
   1:]in(b" ",b"\t"):
   return None
 text=b"".join(pF)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=gB(mode)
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
 back=bytes(out);again,_c,_s,_l=dC(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def pJ(seq,line_size=64,alphabet_mode="primary",hV=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gO(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mZ(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oC=(data_bits+7)//8;data_bytes=dict_bytes+oC
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oC*8-data_bits)).to_bytes(oC,"big")if oC else b""
  else:
   sym=bytes(oC)
  payload=dictionary+sym;byte_pad=oC*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jt=(f"-----begin {member_name}-----")
  jl=(f"-----end {member_name}-----")
 else:
  jt=(f"-----BEGIN {member_name}-----")
  jl=(f"-----END {member_name}-----")
 jr=jt.encode()+eol;jk=jl.encode()+eol
 rY,kX,stats,lines=it(payload,alphabet_mode,
  line_size,eol)
 (nO,nr,jz,jb,ob,ki,
  max_line_len,mean_line_len,mp,oz,rj,x_count,
  mg)=stats
 n9=len(lines)
 qC=container_mode in("no_header_footer","header_footer_excluded")
 lm=b""if qC else jr
 lq=b""if qC else jk;body=rY+(eol if lines else b"")
 text=lm+body+lq
 split={"header":0 if qC else 8*len(jt),"header_crlf":0 if
  qC else 8*len(eol),"backslash_chars":8*nO,
  "leading_zero_hex_digit_chars":8*nr,"other_hex_digit_chars":8*
  mg,"space_chars":8*x_count,"other_body_chars":8*rj,
  "line_crlfs":8*len(eol)*ob,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if qC else 8*len(jl),"footer_crlf":0 if
  qC else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hX=data_bits;jq=total-hX;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qC:
   if not raw.startswith(jr):
    ok=False
   raw=raw[len(jr):]
   if not raw.endswith(jk):
    ok=False
   raw=raw[:len(raw)-len(jk)]if jk else raw
  hx=raw
  if hx!=body:
   ok=False
  hW=cZ(hx,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if hW is None:
   ok=False;hW=b""
  k6=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hW)!=k6:
   ok=False
  if alphabet_mode=="check":
   if len(hW)<4:
    ok=False;hW=b""
   else:
    body,chk=(hW[:-4],hW[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hW=body
  if hW!=payload:
   ok=False
  if len(hW)!=data_bytes:
   ok=False
  fork=hW
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fg=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fg-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kW=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kW+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kW))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jq/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jq\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oe=((0,n,"css",data_mode,n,8*len(jr),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jt,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n9,len(jr),kX,ob,byte_pad,len
  (text),kX,n9,jz,len(jk),len(
  jk),len(text),line_size,data_mode,len(jr),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jt.encode()),tuple(jl.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jr)),("data_bytes",data_bytes),("lines",
  n9),("encoded_chars",kX),("line_breaks",ob),(
  "escape_count",jz),("text_bytes",len(text)),("backslash_count"
  ,nO),("leading_zero_hex_digit_count",nr),(
  "first_escape_pos",jb),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",mp),(
  "hex_digit_distribution",oz),("other_body_chars",rj),(
  "space_count",x_count),("other_hex_digit_count",mg),(
  "body_chars",kX))
 return{"total":total,"header":jq,"preamble":jq,
  "payload":hX,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oe,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ob,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jq,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ob,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ob,"archive_pad_bytes":ob,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n9,kX,ob,kX),
  "trailer_hex":(tuple(jk),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jr),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jr),"main_block":len
  (jr),"file_block":len(jr),"archive_block_bytes":len(
  jr)+len(jk),"dir_offset":len(jr),
  "dir_length":n9,"offsets":(len(jr),),"header_bytes":
  jr,"css_text":text,"escape_chars":jz,"css_data":
  payload,"css_encoded":rY}
def kp(byte,mode):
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
def gG(data,mode):
 return"".join(kp(byte,mode)for byte in data).encode("ascii")
def ix(mode):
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
def pl(raw,mode):
 dist=[0]*16;ent=0;first= -1;nC=0;mT=0;u_count=0;brace=0;nt=0
 pat=ix(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);mT+=token.count(92);u_count+=token.count(117)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    nt+=1
   for c in digits:
    nC+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-mT-u_count-brace-nC
 return(mT,u_count,ent,first,nC,tuple(dist),other,brace,
  nt)
def eM(data,mode,line_size,eol):
 raw=gG(data,mode)
 (mT,u_count,ent,first,nC,dist,other,brace,nt)=pl(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 ob=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(mT,u_count,ent,first,ob,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nC,
  dist,other,brace,nt)
 return body,encoded_chars,stats,lines
def ko(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return eM(data,alphabet_mode,line_size,eol)
def dI(body,mode,line_size,eol,nM):
 if not body:
  return b""if not nM else None
 pF=[];pos=0
 for idx,ln in enumerate(nM):
  rM=body[pos:pos+ln]
  if len(rM)!=ln:
   return None
  pos+=ln;pF.append(rM)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pF:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pF)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=ix(mode)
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
 back=bytes(out);again,_c,_s,_l=eM(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def se(seq,line_size=64,alphabet_mode="primary",hV=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gO(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mZ(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oC=(data_bits+7)//8;data_bytes=dict_bytes+oC
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oC*8-data_bits)).to_bytes(oC,"big")if oC else b""
  else:
   sym=bytes(oC)
  payload=dictionary+sym;byte_pad=oC*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jt=(f"-----begin {member_name}-----")
  jl=(f"-----end {member_name}-----")
 else:
  jt=(f"-----BEGIN {member_name}-----")
  jl=(f"-----END {member_name}-----")
 jr=jt.encode()+eol;jk=jl.encode()+eol
 rY,kX,stats,lines=ko(payload,alphabet_mode,
  line_size,eol)
 (nO,nr,jz,jb,ob,ki,
  max_line_len,mean_line_len,mp,oz,rj,x_count,
  mg)=stats
 n9=len(lines)
 qC=container_mode in("no_header_footer","header_footer_excluded")
 lm=b""if qC else jr
 lq=b""if qC else jk;body=rY+(eol if lines else b"")
 text=lm+body+lq
 split={"header":0 if qC else 8*len(jt),"header_crlf":0 if
  qC else 8*len(eol),"backslash_chars":8*nO,"u_chars":8*
  nr,"brace_chars":8*x_count,"hex_digit_chars":8*mp,
  "other_body_chars":8*rj,"line_crlfs":8*len(eol)*ob,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if qC else 8*
  len(jl),"footer_crlf":0 if qC else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hX=data_bits;jq=total-hX;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qC:
   if not raw.startswith(jr):
    ok=False
   raw=raw[len(jr):]
   if not raw.endswith(jk):
    ok=False
   raw=raw[:len(raw)-len(jk)]if jk else raw
  hx=raw
  if hx!=body:
   ok=False
  hW=dI(hx,alphabet_mode,line_size,eol,[
   len(r)for r in lines])
  if hW is None:
   ok=False;hW=b""
  k6=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hW)!=k6:
   ok=False
  if alphabet_mode=="check":
   if len(hW)<4:
    ok=False;hW=b""
   else:
    body,chk=(hW[:-4],hW[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hW=body
  if hW!=payload:
   ok=False
  if len(hW)!=data_bytes:
   ok=False
  fork=hW
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fg=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fg-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kW=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kW+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kW))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jq/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jq\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oe=((0,n,"js",data_mode,n,8*len(jr),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jt,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n9,len(jr),kX,ob,byte_pad,len
  (text),kX,n9,jz,len(jk),len(
  jk),len(text),line_size,data_mode,len(jr),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jt.encode()),tuple(jl.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jr)),("data_bytes",data_bytes),("lines",
  n9),("encoded_chars",kX),("line_breaks",ob),(
  "escape_count",jz),("text_bytes",len(text)),("backslash_count"
  ,nO),("u_count",nr),("first_escape_pos",jb),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",mp),("hex_digit_distribution",oz),(
  "other_body_chars",rj),("brace_count",x_count),(
  "first_hex_digit_one_count",mg),("body_chars",kX))
 return{"total":total,"header":jq,"preamble":jq,
  "payload":hX,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oe,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ob,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jq,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ob,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ob,"archive_pad_bytes":ob,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n9,kX,ob,kX),
  "trailer_hex":(tuple(jk),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jr),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jr),"main_block":len
  (jr),"file_block":len(jr),"archive_block_bytes":len(
  jr)+len(jk),"dir_offset":len(jr),
  "dir_length":n9,"offsets":(len(jr),),"header_bytes":
  jr,"js_text":text,"escape_chars":jz,"js_data":payload
  ,"js_encoded":rY}
def fE(byte,mode):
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
def dR(data,mode):
 return"".join(fE(byte,mode)for byte in data).encode("ascii")
def eR(mode):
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
def iB(raw,mode):
 dist=[0]*16;ent=0;first= -1;nC=0;mT=0;x_count=0;brace=0;nt=0
 pat=eR(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);mT+=token.count(92);x_count+=token.count(120)
   brace+=token.count(123)+token.count(125);digits=m.group(1)
   if digits[:1]==b"1":
    nt+=1
   for c in digits:
    nC+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-mT-x_count-brace-nC
 return(mT,x_count,ent,first,nC,tuple(dist),other,brace,
  nt)
def ct(data,mode,line_size,eol):
 raw=dR(data,mode)
 (mT,x_count,ent,first,nC,dist,other,brace,nt)=iB(
  raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 ob=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(mT,x_count,ent,first,ob,encoded_chars,max(phys)if
  phys else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nC,
  dist,other,brace,nt)
 return body,encoded_chars,stats,lines
def fD(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return ct(data,alphabet_mode,line_size,eol)
def b9(body,mode,line_size,eol,nM):
 if not body:
  return b""if not nM else None
 pF=[];pos=0
 for idx,ln in enumerate(nM):
  rM=body[pos:pos+ln]
  if len(rM)!=ln:
   return None
  pos+=ln;pF.append(rM)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pF:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pF)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=eR(mode)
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
 back=bytes(out);again,_c,_s,_l=ct(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def md(seq,line_size=64,alphabet_mode="primary",hV=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gO(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mZ(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oC=(data_bits+7)//8;data_bytes=dict_bytes+oC
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oC*8-data_bits)).to_bytes(oC,"big")if oC else b""
  else:
   sym=bytes(oC)
  payload=dictionary+sym;byte_pad=oC*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jt=(f"-----begin {member_name}-----")
  jl=(f"-----end {member_name}-----")
 else:
  jt=(f"-----BEGIN {member_name}-----")
  jl=(f"-----END {member_name}-----")
 jr=jt.encode()+eol;jk=jl.encode()+eol
 rY,kX,stats,lines=fD(payload,alphabet_mode,
  line_size,eol)
 (nO,nr,jz,jb,ob,ki,
  max_line_len,mean_line_len,mp,oz,rj,x_count,
  mg)=stats
 n9=len(lines)
 qC=container_mode in("no_header_footer","header_footer_excluded")
 lm=b""if qC else jr
 lq=b""if qC else jk;body=rY+(eol if lines else b"")
 text=lm+body+lq
 split={"header":0 if qC else 8*len(jt),"header_crlf":0 if
  qC else 8*len(eol),"backslash_chars":8*nO,"x_chars":8*
  nr,"brace_chars":8*x_count,"hex_digit_chars":8*mp,
  "other_body_chars":8*rj,"line_crlfs":8*len(eol)*ob,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if qC else 8*
  len(jl),"footer_crlf":0 if qC else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hX=data_bits;jq=total-hX;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qC:
   if not raw.startswith(jr):
    ok=False
   raw=raw[len(jr):]
   if not raw.endswith(jk):
    ok=False
   raw=raw[:len(raw)-len(jk)]if jk else raw
  hx=raw
  if hx!=body:
   ok=False
  hW=b9(hx,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hW is None:
   ok=False;hW=b""
  k6=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hW)!=k6:
   ok=False
  if alphabet_mode=="check":
   if len(hW)<4:
    ok=False;hW=b""
   else:
    body,chk=(hW[:-4],hW[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hW=body
  if hW!=payload:
   ok=False
  if len(hW)!=data_bytes:
   ok=False
  fork=hW
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fg=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fg-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kW=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kW+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kW))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jq/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jq\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oe=((0,n,"regex",data_mode,n,8*len(jr),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jt,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n9,len(jr),kX,ob,byte_pad,len
  (text),kX,n9,jz,len(jk),len(
  jk),len(text),line_size,data_mode,len(jr),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jt.encode()),tuple(jl.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jr)),("data_bytes",data_bytes),("lines",
  n9),("encoded_chars",kX),("line_breaks",ob),(
  "escape_count",jz),("text_bytes",len(text)),("backslash_count"
  ,nO),("x_count",nr),("first_escape_pos",jb),(
  "max_line_len",max_line_len),("mean_line_len",mean_line_len),(
  "hex_digit_count",mp),("hex_digit_distribution",oz),(
  "other_body_chars",rj),("brace_count",x_count),(
  "first_hex_digit_one_count",mg),("body_chars",kX))
 return{"total":total,"header":jq,"preamble":jq,
  "payload":hX,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oe,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ob,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jq,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ob,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ob,"archive_pad_bytes":ob,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n9,kX,ob,kX),
  "trailer_hex":(tuple(jk),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jr),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jr),"main_block":len
  (jr),"file_block":len(jr),"archive_block_bytes":len(
  jr)+len(jk),"dir_offset":len(jr),
  "dir_length":n9,"offsets":(len(jr),),"header_bytes":
  jr,"regex_text":text,"escape_chars":jz,"regex_data":
  payload,"regex_encoded":rY}
eu={}
def rx(n):
 if n<0x80:
  return 1
 if n<0x4000:
  return 2
 if n<0x200000:
  return 3
 if n<0x10000000:
  return 4
 return min(9,5+(max(0,n.bit_length()-28)+7)//8)
def gu(packed_bytes,n,coder="lzma2",n7="identifiers",bcj
 =False,jd=False,files=1,folders=None,fY=None,
 hA=None):
 if folders is None:
  folders=1;fY=[packed_bytes];hA=[n]
 pack=(1+rx(0)+rx(folders)+1+sum(rx(x)for x in
  fY)+1+1+4*folders+1)
 if coder=="lzma1":
  hk=1+3+rx(5)+5
 elif coder=="copy":
  hk=1+1
 else:
  hk=1+1+rx(1)+1
 if bcj:
  hk+=1+4
 unpack=(1+1+rx(folders)+1+folders*(rx(2 if bcj else 1)+
  hk)+1+sum(rx(x)for x in hA)+(rx(n)if bcj
  else 0)+1+1+4*folders+1)
 if n7=="none":
  name_prop=0;name_bytes=0
 elif n7=="x":
  name_bytes=4;name_prop=1+rx(1+4*files)+1+4*files
 else:
  name_bytes=24;name_prop=1+rx(1+24*files)+1+24*files
 le=(1+rx(files)+name_prop+(32 if jd else 0)+1)
 total=1+1+pack+unpack+1+le+1
 return{"bytes":total,"pack":pack,"unpack":unpack,"files":le,
  "name_bytes":name_bytes,"name_prop":name_prop}
def jT(seq,chunk_size=4096,window=4096,min_match=2,max_len=273,
 overlap=True,lazy=False,j0=False,qW=4,coder="lzma2",
 container_mode="primary",n7="identifiers",solid=None,bcj=False,
 jd=False):
 seq=list(seq);n=len(seq);distinct=gO(set(seq));v=len(distinct)
 wlit=max(1,mZ(v))if v else 0
 nk=chunk_size if coder=="lzma2"else max(1,n)
 kP=[seq[i:i+nk]for i in range(0,n,nk)]if n else[];elements=[]
 element_bases=[];allocated=[0.0]*n;covering_counts=Counter()
 covered_counts=Counter();lit_freq=Counter();counts=Counter();ml_vals=[];of_vals=[]
 rep_slots=[];per_chunk=[];chunk_headers=0;dw=0
 lit_bits=rep_bits=exp_bits=0;uncomp_bits=0;eb=0;hU=0
 packed_bits=0;kW=0;decoded=[];ok=True;fY=[]
 for ci,chunk in enumerate(kP):
  base=ci*nk;m=len(chunk)
  if coder=="copy":
   payload=m*wlit;pad=(-payload)%8;jq=0;counts["uncompressed_chunk"]+=1
   kW+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    kW))
   element_bases.append(payload)
   for t in range(m):
    allocated[base+t]+=wlit
   for x in set(chunk):
    covering_counts[x]+=1
   uncomp_bits+=payload;hU+=pad;packed_bits+=payload+pad
   fY.append((payload+pad)//8)
   per_chunk.append((ci,m,"copy","copy",0,jq,payload,pad,0))
   decoded.extend(chunk)
   continue
  raw=[];i=0
  while i<m:
   ell,d=kr(chunk,i,window,max_len,overlap,j0)
   hv=ell<min_match
   if lazy and not hv and i+1<m:
    pT,_dn=kr(chunk,i+1,window,max_len,overlap,j0)
    if pT>=ell+1:
     hv=True
   if hv:
    raw.append((i,"literal",chunk[i],1));i+=1
   else:
    raw.append((i,"match",d,ell));i+=ell
  ring=[1,1,1,1]if qW>0 else[];tokens=[];mq=0
  for start,kind,arg,ell in raw:
   if kind=="literal":
    charge=2+wlit;tokens.append((kind,start,ell,arg,-1,charge))
   else:
    qe=mZ(ell)
    if qW>0 and arg in ring:
     slot=ring.index(arg);charge=4+qe;tkind="rep_match"
    else:
     slot= -1;charge=20+qe;tkind="explicit_match"
    if qW>0:
     if arg in ring:
      ring.remove(arg)
     ring.insert(0,arg);del ring[qW:]
    tokens.append((tkind,start,ell,arg,slot,charge))
   mq+=charge
  if coder=="lzma1":
   choice="lzma";jq=0;payload=mq+32;pad=(-payload)%8;sV=0
   reset="lzma1"
  else:
   hM=mq+32;qr=(-hM)%8;fk=m*wlit
   mt=(-fk)%8
   if 48+hM+qr<=24+fk+mt:
    choice="lzma"
   else:
    choice="uncompressed"
   sV=(24+fk+mt-(48+hM+qr))
   if choice=="lzma":
    jq=48;payload=hM;pad=qr;reset="dict+state+props"
   else:
    jq=24;payload=fk;pad=mt;reset="uncompressed"
    sV= -sV
  chunk_headers+=jq;hU+=pad;packed_bits+=jq+payload+pad
  fY.append((jq+payload+pad+8)//8 if solid==
   "nonsolid"else 0)
  counts[choice+"_chunk"]+=1
  per_chunk.append((ci,m,choice,reset,len(tokens)if choice=="lzma"else 0,
   jq,payload,pad,sV))
  if choice=="lzma":
   dw+=mq;eb+=32
   for tkind,start,ell,arg,slot,charge in tokens:
    counts[tkind]+=1
    if tkind=="literal":
     lit_bits+=charge
    elif tkind=="rep_match":
     rep_bits+=charge
    else:
     exp_bits+=charge
    kW+=charge
    elements.append((len(elements)+1,ci,tkind,base+start+1,ell,arg,charge
     ,kW))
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
   uncomp_bits+=payload;kW+=payload
   elements.append((len(elements)+1,ci,"uncompressed",base+1,m,0,payload,
    kW))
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
 if solid=="nonsolid"and len(kP)>1:
  end_control=8*len(kP)
 packed_bits+=end_control;packed_bytes=packed_bits//8;files=1
 if solid in("solid","nonsolid"):
  files=max(1,-(-n//4096))if n else 1
 if solid=="nonsolid":
  meta=gu(packed_bytes,n,coder=coder,n7=n7,bcj=
   bcj,jd=jd,files=files,folders=len(kP)or 1,
   fY=fY or[0],hA=[len(c)for c in
   kP]or[0])
 else:
  meta=gu(packed_bytes,n,coder=coder,n7=n7,bcj=
   bcj,jd=jd,files=files)
 signature=256;f8=8*meta["bytes"]
 if container_mode=="encoded_header":
  r7=meta["bytes"];f1=24+8*r7+8
  enc=gu(f1//8,r7);nn=1+enc["pack"]+enc["unpack"]+1
  f8=8*nn+f1
  meta=dict(meta,bytes=nn,encoded_header_packed=f1)
 elif container_mode=="no_signature":
  signature=0
 elif container_mode=="no_metadata":
  f8=0
 elif container_mode=="no_container":
  signature=0;f8=0
 gm=dw+uncomp_bits
 split={"signature":signature,"metadata":f8,"chunk_headers":
  chunk_headers,"tokens":gm,"end_marker":eb,
  "padding":hU,"end_control":end_control}
 total=sum(split.values());payload=gm+eb;header=total-payload
 fixed=total-gm
 if n:
  per=fixed/n
  for t in range(n):
   allocated[t]+=per
 ok=bool(ok and decoded==seq)
 return{"total":total,"header":header,"preamble":header,"payload":payload
  ,"elements":elements,"element_bases":element_bases,"allocated":
  allocated,"lit_freq":lit_freq,"split":split,"chunks":len(kP),
  "chunk_size":chunk_size,"window":window,"per_chunk":tuple(per_chunk),
  "counts":counts,"ml_vals":ml_vals,"of_vals":of_vals,"rep_slots":
  rep_slots,"wlit":wlit,"packed_bits":packed_bits,"packed_bytes":
  packed_bytes,"metadata":meta,"lit_bits":lit_bits,"rep_bits":rep_bits,
  "exp_bits":exp_bits,"uncomp_bits":uncomp_bits,"files":files,"fixed":
  fixed,"covering_counts":covering_counts,"covered_counts":covered_counts
  ,"distinct":distinct,"decode_ok":ok,"covered":len(decoded),"consumed":
  total if ok else 0,"trailing":0}
eu={}
def fG(byte,mode):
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
def dS(data,mode):
 return"".join(fG(byte,mode)for byte in data).encode("ascii")
def eS(mode):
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
def iC(raw,mode):
 dist=[0]*16;ent=0;first= -1;nC=0;dollar=0;quote=0;mT=0;u_count=0
 zero=0;one=0;pat=eS(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);mT+=token.count(92);u_count+=token.count(117)
   rest=token.replace(digits,b"",1);zero+=rest.count(48);one+=rest.count(49)
   for c in digits:
    nC+=1;dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-mT-u_count-zero-one-nC
 return(dollar,quote,mT,u_count,zero,one,ent,first,nC,tuple
  (dist),other)
def cu(data,mode,line_size,eol):
 raw=dS(data,mode)
 (dollar,quote,mT,u_count,zero,one,ent,first,nC,dist,other)\
  =iC(raw,mode)
 if line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 ob=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,mT,u_count,zero,one,ent,first,ob,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,nC,dist,other)
 return body,encoded_chars,stats,lines
def fF(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return cu(data,alphabet_mode,line_size,eol)
def ca(body,mode,line_size,eol,nM):
 if not body:
  return b""if not nM else None
 pF=[];pos=0
 for idx,ln in enumerate(nM):
  rM=body[pos:pos+ln]
  if len(rM)!=ln:
   return None
  pos+=ln;pF.append(rM)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pF:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pF)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=eS(mode)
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
 back=bytes(out);again,_c,_s,_l=cu(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def mj(seq,line_size=64,alphabet_mode="primary",hV=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gO(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mZ(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oC=(data_bits+7)//8;data_bytes=dict_bytes+oC
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oC*8-data_bits)).to_bytes(oC,"big")if oC else b""
  else:
   sym=bytes(oC)
  payload=dictionary+sym;byte_pad=oC*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jt=(f"-----begin {member_name}-----")
  jl=(f"-----end {member_name}-----")
 else:
  jt=(f"-----BEGIN {member_name}-----")
  jl=(f"-----END {member_name}-----")
 jr=jt.encode()+eol;jk=jl.encode()+eol
 rY,kX,stats,lines=fF(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,nO,u_count,zero_count,one_count,
  jz,jb,ob,ki,max_line_len,mean_line_len
  ,mp,oz,rj)=stats
 n9=len(lines)
 qC=container_mode in("no_header_footer","header_footer_excluded")
 lm=b""if qC else jr
 lq=b""if qC else jk;body=rY+(eol if lines else b"")
 text=lm+body+lq
 split={"header":0 if qC else 8*len(jt),"header_crlf":0 if
  qC else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*nO,"u_chars":8*u_count,
  "zero_chars":8*zero_count,"one_chars":8*one_count,"hex_digit_chars":8*
  mp,"other_body_chars":8*rj,"line_crlfs":8*len(eol)*
  ob,"final_crlf":8*len(eol)if lines else 0,"footer":0 if qC
  else 8*len(jl),"footer_crlf":0 if qC else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hX=data_bits;jq=total-hX;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qC:
   if not raw.startswith(jr):
    ok=False
   raw=raw[len(jr):]
   if not raw.endswith(jk):
    ok=False
   raw=raw[:len(raw)-len(jk)]if jk else raw
  hx=raw
  if hx!=body:
   ok=False
  hW=ca(hx,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hW is None:
   ok=False;hW=b""
  k6=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hW)!=k6:
   ok=False
  if alphabet_mode=="check":
   if len(hW)<4:
    ok=False;hW=b""
   else:
    body,chk=(hW[:-4],hW[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hW=body
  if hW!=payload:
   ok=False
  if len(hW)!=data_bytes:
   ok=False
  fork=hW
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fg=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fg-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kW=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kW+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kW))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jq/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jq\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oe=((0,n,"shell",data_mode,n,8*len(jr),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jt,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n9,len(jr),kX,ob,byte_pad,len
  (text),kX,n9,jz,len(jk),len(
  jk),len(text),line_size,data_mode,len(jr),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jt.encode()),tuple(jl.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jr)),("data_bytes",data_bytes),("lines",
  n9),("encoded_chars",kX),("line_breaks",ob),(
  "escape_count",jz),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",nO)
  ,("u_count",u_count),("zero_count",zero_count),("one_count",one_count),
  ("first_escape_pos",jb),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",mp),(
  "hex_digit_distribution",oz),("other_body_chars",rj),(
  "body_chars",kX))
 return{"total":total,"header":jq,"preamble":jq,
  "payload":hX,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oe,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ob,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jq,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ob,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ob,"archive_pad_bytes":ob,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n9,kX,ob,kX),
  "trailer_hex":(tuple(jk),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jr),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jr),"main_block":len
  (jr),"file_block":len(jr),"archive_block_bytes":len(
  jr)+len(jk),"dir_offset":len(jr),
  "dir_length":n9,"offsets":(len(jr),),"header_bytes":
  jr,"shell_text":text,"escape_chars":jz,"shell_data":
  payload,"shell_encoded":rY}
gx=("primary","boundary","check","minimal","twodigit",
 "chrprint")
def fB(byte,mode):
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
def dJ(data,mode):
 return"".join(fB(byte,mode)for byte in data).encode("ascii")
def eN(mode):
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
def iy(raw,mode):
 l7=mode in gx;dist=[0]*(8 if l7 else 16);ent=0;first= -1
 dollar=0;quote=0;mT=0;u_count=0;x_count=0;jE=0;nC=0
 pat=eN(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);mT+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if l7:
    jE+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nC+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-mT-u_count-x_count-jE-nC
 return(dollar,quote,mT,u_count,x_count,jE,ent,first,
  nC,tuple(dist),other)
def co(data,mode,line_size,eol):
 raw=dJ(data,mode)
 (dollar,quote,mT,u_count,x_count,jE,ent,first,nC,
  dist,other)=iy(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=fB(byte,mode).encode("ascii")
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
 ob=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,mT,u_count,x_count,jE,ent,first,
  ob,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,nC,dist,other)
 return body,encoded_chars,stats,lines
def fA(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return co(data,alphabet_mode,line_size,eol)
def b3(body,mode,line_size,eol,nM):
 if not body:
  return b""if not nM else None
 pF=[];pos=0
 for idx,ln in enumerate(nM):
  rM=body[pos:pos+ln]
  if len(rM)!=ln:
   return None
  pos+=ln;pF.append(rM)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pF:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pF)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=eN(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in gx:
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
 back=bytes(out);again,_c,_s,_l=co(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def l6(seq,line_size=64,alphabet_mode="primary",hV=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gO(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mZ(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oC=(data_bits+7)//8;data_bytes=dict_bytes+oC
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oC*8-data_bits)).to_bytes(oC,"big")if oC else b""
  else:
   sym=bytes(oC)
  payload=dictionary+sym;byte_pad=oC*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jt=(f"-----begin {member_name}-----")
  jl=(f"-----end {member_name}-----")
 else:
  jt=(f"-----BEGIN {member_name}-----")
  jl=(f"-----END {member_name}-----")
 jr=jt.encode()+eol;jk=jl.encode()+eol
 rY,kX,stats,lines=fA(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,nO,u_count,x_count,octal_digit_count,
  jz,jb,ob,ki,max_line_len,mean_line_len
  ,mp,oz,rj)=stats
 n9=len(lines)
 qC=container_mode in("no_header_footer","header_footer_excluded")
 lm=b""if qC else jr
 lq=b""if qC else jk;body=rY+(eol if lines else b"")
 text=lm+body+lq
 split={"header":0 if qC else 8*len(jt),"header_crlf":0 if
  qC else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*nO,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  mp,"other_body_chars":8*rj,"line_crlfs":8*len(eol)*
  ob,"final_crlf":8*len(eol)if lines else 0,"footer":0 if qC
  else 8*len(jl),"footer_crlf":0 if qC else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hX=data_bits;jq=total-hX;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qC:
   if not raw.startswith(jr):
    ok=False
   raw=raw[len(jr):]
   if not raw.endswith(jk):
    ok=False
   raw=raw[:len(raw)-len(jk)]if jk else raw
  hx=raw
  if hx!=body:
   ok=False
  hW=b3(hx,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hW is None:
   ok=False;hW=b""
  k6=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hW)!=k6:
   ok=False
  if alphabet_mode=="check":
   if len(hW)<4:
    ok=False;hW=b""
   else:
    body,chk=(hW[:-4],hW[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hW=body
  if hW!=payload:
   ok=False
  if len(hW)!=data_bytes:
   ok=False
  fork=hW
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fg=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fg-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kW=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kW+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kW))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jq/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jq\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oe=((0,n,"octal",data_mode,n,8*len(jr),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jt,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n9,len(jr),kX,ob,byte_pad,len
  (text),kX,n9,jz,len(jk),len(
  jk),len(text),line_size,data_mode,len(jr),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jt.encode()),tuple(jl.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jr)),("data_bytes",data_bytes),("lines",
  n9),("encoded_chars",kX),("line_breaks",ob),(
  "escape_count",jz),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",nO)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",jb),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  mp),("digit_distribution",oz),("other_body_chars",
  rj),("body_chars",kX))
 return{"total":total,"header":jq,"preamble":jq,
  "payload":hX,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oe,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ob,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jq,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ob,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ob,"archive_pad_bytes":ob,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n9,kX,ob,kX),
  "trailer_hex":(tuple(jk),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jr),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jr),"main_block":len
  (jr),"file_block":len(jr),"archive_block_bytes":len(
  jr)+len(jk),"dir_offset":len(jr),
  "dir_length":n9,"offsets":(len(jr),),"header_bytes":
  jr,"octal_text":text,"escape_chars":jz,"octal_data":
  payload,"octal_encoded":rY}
cV=("octalesc",)
def iw(byte,mode):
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
def fy(data,mode):
 return"".join(iw(byte,mode)for byte in data).encode("ascii")
def gE(mode):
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
def mL(raw,mode):
 l7=mode in cV;dist=[0]*(8 if l7 else 16);ent=0
 first= -1;dollar=0;quote=0;mT=0;u_count=0;x_count=0;jE=0;nC=0
 pat=gE(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=m.group(1);dollar+=token.count(36)
   quote+=token.count(39);mT+=token.count(92);u_count+=token.count(117)
   x_count+=token.count(120)
   if l7:
    jE+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nC+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-dollar-quote-mT-u_count-x_count-jE-nC
 return(dollar,quote,mT,u_count,x_count,jE,ent,first,
  nC,tuple(dist),other)
def dG(data,mode,line_size,eol):
 raw=fy(data,mode)
 (dollar,quote,mT,u_count,x_count,jE,ent,first,nC,
  dist,other)=mL(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=iw(byte,mode).encode("ascii")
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
 ob=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(dollar,quote,mT,u_count,x_count,jE,ent,first,
  ob,encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(
  phys),12)if phys else 0.0,nC,dist,other)
 return body,encoded_chars,stats,lines
def iv(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return dG(data,alphabet_mode,line_size,eol)
def c7(body,mode,line_size,eol,nM):
 if not body:
  return b""if not nM else None
 pF=[];pos=0
 for idx,ln in enumerate(nM):
  rM=body[pos:pos+ln]
  if len(rM)!=ln:
   return None
  pos+=ln;pF.append(rM)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pF:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pF)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=gE(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   if mode in("regexesc","jsesc","cssesc","hent"):
    value=int(m.group(1),16)-0x100
   elif mode in cV:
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
 back=bytes(out);again,_c,_s,_l=dG(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def p5(seq,line_size=64,alphabet_mode="primary",hV=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gO(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mZ(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oC=(data_bits+7)//8;data_bytes=dict_bytes+oC
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oC*8-data_bits)).to_bytes(oC,"big")if oC else b""
  else:
   sym=bytes(oC)
  payload=dictionary+sym;byte_pad=oC*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jt=(f"-----begin {member_name}-----")
  jl=(f"-----end {member_name}-----")
 else:
  jt=(f"-----BEGIN {member_name}-----")
  jl=(f"-----END {member_name}-----")
 jr=jt.encode()+eol;jk=jl.encode()+eol
 rY,kX,stats,lines=iv(payload,alphabet_mode,
  line_size,eol)
 (dollar_count,quote_count,nO,u_count,x_count,octal_digit_count,
  jz,jb,ob,ki,max_line_len,mean_line_len
  ,mp,oz,rj)=stats
 n9=len(lines)
 qC=container_mode in("no_header_footer","header_footer_excluded")
 lm=b""if qC else jr
 lq=b""if qC else jk;body=rY+(eol if lines else b"")
 text=lm+body+lq
 split={"header":0 if qC else 8*len(jt),"header_crlf":0 if
  qC else 8*len(eol),"dollar_chars":8*dollar_count,"quote_chars":8*
  quote_count,"backslash_chars":8*nO,"u_chars":8*u_count,"x_chars"
  :8*x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  mp,"other_body_chars":8*rj,"line_crlfs":8*len(eol)*
  ob,"final_crlf":8*len(eol)if lines else 0,"footer":0 if qC
  else 8*len(jl),"footer_crlf":0 if qC else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hX=data_bits;jq=total-hX;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qC:
   if not raw.startswith(jr):
    ok=False
   raw=raw[len(jr):]
   if not raw.endswith(jk):
    ok=False
   raw=raw[:len(raw)-len(jk)]if jk else raw
  hx=raw
  if hx!=body:
   ok=False
  hW=c7(hx,alphabet_mode,line_size,eol,
   [len(r)for r in lines])
  if hW is None:
   ok=False;hW=b""
  k6=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hW)!=k6:
   ok=False
  if alphabet_mode=="check":
   if len(hW)<4:
    ok=False;hW=b""
   else:
    body,chk=(hW[:-4],hW[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hW=body
  if hW!=payload:
   ok=False
  if len(hW)!=data_bytes:
   ok=False
  fork=hW
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fg=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fg-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kW=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kW+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kW))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jq/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jq\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oe=((0,n,"hex",data_mode,n,8*len(jr),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jt,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n9,len(jr),kX,ob,byte_pad,len
  (text),kX,n9,jz,len(jk),len(
  jk),len(text),line_size,data_mode,len(jr),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jt.encode()),tuple(jl.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jr)),("data_bytes",data_bytes),("lines",
  n9),("encoded_chars",kX),("line_breaks",ob),(
  "escape_count",jz),("text_bytes",len(text)),("dollar_count",
  dollar_count),("quote_count",quote_count),("backslash_count",nO)
  ,("u_count",u_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",jb),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  mp),("digit_distribution",oz),("other_body_chars",
  rj),("body_chars",kX))
 return{"total":total,"header":jq,"preamble":jq,
  "payload":hX,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oe,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ob,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jq,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ob,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ob,"archive_pad_bytes":ob,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n9,kX,ob,kX),
  "trailer_hex":(tuple(jk),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jr),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jr),"main_block":len
  (jr),"file_block":len(jr),"archive_block_bytes":len(
  jr)+len(jk),"dir_offset":len(jr),
  "dir_length":n9,"offsets":(len(jr),),"header_bytes":
  jr,"hex_text":text,"escape_chars":jz,"hex_data":
  payload,"hex_encoded":rY}
fo=("primary","boundary","check","minimal","prefix0b",
 "grouped","chrprint")
bK=("octalesc",)
def eJ(byte,mode):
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
def cY(data,mode):
 return"".join(eJ(byte,mode)for byte in data).encode("ascii")
def dA(mode):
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
def eH(m,mode):
 if mode=="grouped":
  return m.group(1)+m.group(2)
 return m.group(1)
def gz(raw,mode):
 iV=mode in fo;l7=mode in bK
 if iV:
  dist=[0]*2
 elif l7:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;b_count=0;one_count=0;mT=0;zero_count=0;x_count=0
 jE=0;nC=0;hc=0;pat=dA(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=eH(m,mode);b_count+=token.count(98)
   mT+=token.count(92);x_count+=token.count(120)
   if iV:
    hc+=len(digits);zero_count+=digits.count(48)
    one_count+=digits.count(49);dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif l7:
    jE+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nC+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-b_count-one_count-mT-zero_count-x_count-jE\
  -nC
 return(b_count,one_count,mT,zero_count,x_count,jE,ent,
  first,nC,tuple(dist),other,hc)
def b0(data,mode,line_size,eol):
 raw=cY(data,mode)
 (b_count,one_count,mT,zero_count,x_count,jE,ent,first,
  nC,dist,other,hc)=gz(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=eJ(byte,mode).encode("ascii")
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
 ob=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(b_count,one_count,mT,zero_count,x_count,jE,ent,
  first,ob,encoded_chars,max(phys)if phys else 0,round(sum(phys)/
  len(phys),12)if phys else 0.0,nC,dist,other,hc)
 return body,encoded_chars,stats,lines
def eI(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return b0(data,alphabet_mode,line_size,eol)
def bM(body,mode,line_size,eol,nM):
 if not body:
  return b""if not nM else None
 pF=[];pos=0
 for idx,ln in enumerate(nM):
  rM=body[pos:pos+ln]
  if len(rM)!=ln:
   return None
  pos+=ln;pF.append(rM)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pF:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pF)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=dA(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=eH(m,mode)
   if mode in fo:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in bK:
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
 back=bytes(out);again,_c,_s,_l=b0(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def iU(seq,line_size=64,alphabet_mode="primary",hV=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gO(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mZ(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oC=(data_bits+7)//8;data_bytes=dict_bytes+oC
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oC*8-data_bits)).to_bytes(oC,"big")if oC else b""
  else:
   sym=bytes(oC)
  payload=dictionary+sym;byte_pad=oC*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jt=(f"-----begin {member_name}-----")
  jl=(f"-----end {member_name}-----")
 else:
  jt=(f"-----BEGIN {member_name}-----")
  jl=(f"-----END {member_name}-----")
 jr=jt.encode()+eol;jk=jl.encode()+eol
 rY,kX,stats,lines=eI(payload,alphabet_mode,
  line_size,eol)
 (b_count,one_count,nO,zero_count,x_count,octal_digit_count,
  jz,jb,ob,ki,max_line_len,mean_line_len
  ,mp,oz,rj,binary_digit_count)=stats
 n9=len(lines)
 qC=container_mode in("no_header_footer","header_footer_excluded")
 lm=b""if qC else jr
 lq=b""if qC else jk;body=rY+(eol if lines else b"")
 text=lm+body+lq
 split={"header":0 if qC else 8*len(jt),"header_crlf":0 if
  qC else 8*len(eol),"b_chars":8*b_count,"one_bit_chars":8*
  one_count,"backslash_chars":8*nO,"zero_bit_chars":8*zero_count,
  "x_chars":8*x_count,"octal_digit_chars":8*octal_digit_count,
  "hex_digit_chars":8*mp,"other_body_chars":8*rj,
  "line_crlfs":8*len(eol)*ob,"final_crlf":8*len(eol)if lines else
  0,"footer":0 if qC else 8*len(jl),"footer_crlf":0 if
  qC else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hX=data_bits;jq=total-hX;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qC:
   if not raw.startswith(jr):
    ok=False
   raw=raw[len(jr):]
   if not raw.endswith(jk):
    ok=False
   raw=raw[:len(raw)-len(jk)]if jk else raw
  hx=raw
  if hx!=body:
   ok=False
  hW=bM(hx,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hW is None:
   ok=False;hW=b""
  k6=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hW)!=k6:
   ok=False
  if alphabet_mode=="check":
   if len(hW)<4:
    ok=False;hW=b""
   else:
    body,chk=(hW[:-4],hW[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hW=body
  if hW!=payload:
   ok=False
  if len(hW)!=data_bytes:
   ok=False
  fork=hW
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fg=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fg-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kW=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kW+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kW))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jq/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jq\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oe=((0,n,"binary",data_mode,n,8*len(jr),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jt,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n9,len(jr),kX,ob,byte_pad,len
  (text),kX,n9,jz,len(jk),len(
  jk),len(text),line_size,data_mode,len(jr),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jt.encode()),tuple(jl.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jr)),("data_bytes",data_bytes),("lines",
  n9),("encoded_chars",kX),("line_breaks",ob),(
  "escape_count",jz),("text_bytes",len(text)),("b_count",b_count
  ),("one_count",one_count),("backslash_count",nO),("zero_count",
  zero_count),("x_count",x_count),("octal_digit_count",octal_digit_count)
  ,("first_escape_pos",jb),("max_line_len",max_line_len),(
  "mean_line_len",mean_line_len),("hex_digit_count",mp),(
  "digit_distribution",oz),("other_body_chars",rj),(
  "body_chars",kX),("binary_digit_count",binary_digit_count))
 return{"total":total,"header":jq,"preamble":jq,
  "payload":hX,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oe,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ob,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jq,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ob,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ob,"archive_pad_bytes":ob,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n9,kX,ob,kX),
  "trailer_hex":(tuple(jk),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jr),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jr),"main_block":len
  (jr),"file_block":len(jr),"archive_block_bytes":len(
  jr)+len(jk),"dir_offset":len(jr),
  "dir_length":n9,"offsets":(len(jr),),"header_bytes":
  jr,"binary_text":text,"escape_chars":jz,"binary_data"
  :payload,"binary_encoded":rY}
eq=("primary","boundary","check","minimal","chrprint")
bu=("primary","boundary","check","minimal","chrprint",
 "dent")
bo=("binesc",);bv=("octalesc",)
def dF(byte,mode):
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
def cl(data,mode):
 return"".join(dF(byte,mode)for byte in data).encode("ascii"
  )
def c4(mode):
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
def dD(m,mode):
 return m.group(1)
def ft(raw,mode):
 hr=mode in bu;iV=mode in bo
 l7=mode in bv
 if hr:
  dist=[0]*10
 elif iV:
  dist=[0]*2
 elif l7:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;d_count=0;decimal_digit_count=0;mT=0;binary_digit_count=0
 x_count=0;jE=0;nC=0;pat=c4(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=dD(m,mode);d_count+=token.count(100)
   mT+=token.count(92);x_count+=token.count(120)
   if hr:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif iV:
    binary_digit_count+=len(digits);dist[0]+=digits.count(48)
    dist[1]+=digits.count(49)
   elif l7:
    jE+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nC+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-d_count-decimal_digit_count-mT-binary_digit_count-x_count\
  -jE-nC
 total_digit_count=decimal_digit_count+binary_digit_count+jE+nC
 return(d_count,decimal_digit_count,mT,binary_digit_count,x_count,
  jE,ent,first,nC,tuple(dist),other,total_digit_count)
def bN(data,mode,line_size,eol):
 raw=cl(data,mode)
 (d_count,decimal_digit_count,mT,binary_digit_count,x_count,
  jE,ent,first,nC,dist,other,total_digit_count)=ft(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=dF(byte,mode).encode("ascii")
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
 ob=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(d_count,decimal_digit_count,mT,binary_digit_count,x_count,
  jE,ent,first,ob,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,nC,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def dE(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bN(data,alphabet_mode,line_size,eol)
def bA(body,mode,line_size,eol,nM):
 if not body:
  return b""if not nM else None
 pF=[];pos=0
 for idx,ln in enumerate(nM):
  rM=body[pos:pos+ln]
  if len(rM)!=ln:
   return None
  pos+=ln;pF.append(rM)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pF:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pF)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=c4(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=dD(m,mode)
   if mode in eq:
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in bo:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in bv:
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
 back=bytes(out);again,_c,_s,_l=bN(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def hp(seq,line_size=64,alphabet_mode="primary",hV=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gO(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mZ(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oC=(data_bits+7)//8;data_bytes=dict_bytes+oC
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oC*8-data_bits)).to_bytes(oC,"big")if oC else b""
  else:
   sym=bytes(oC)
  payload=dictionary+sym;byte_pad=oC*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jt=(f"-----begin {member_name}-----")
  jl=(f"-----end {member_name}-----")
 else:
  jt=(f"-----BEGIN {member_name}-----")
  jl=(f"-----END {member_name}-----")
 jr=jt.encode()+eol;jk=jl.encode()+eol
 rY,kX,stats,lines=dE(payload,alphabet_mode,
  line_size,eol)
 (d_count,decimal_digit_count,nO,binary_digit_count,x_count,
  octal_digit_count,jz,jb,ob,ki,
  max_line_len,mean_line_len,mp,oz,rj,
  total_digit_count)=stats
 n9=len(lines)
 qC=container_mode in("no_header_footer","header_footer_excluded")
 lm=b""if qC else jr
 lq=b""if qC else jk;body=rY+(eol if lines else b"")
 text=lm+body+lq
 split={"header":0 if qC else 8*len(jt),"header_crlf":0 if
  qC else 8*len(eol),"d_chars":8*d_count,"decimal_digit_chars":8*
  decimal_digit_count,"backslash_chars":8*nO,"binary_digit_chars":
  8*binary_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*mp,"other_body_chars":8*
  rj,"line_crlfs":8*len(eol)*ob,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if qC else 8*len(jl),
  "footer_crlf":0 if qC else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hX=data_bits;jq=total-hX;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qC:
   if not raw.startswith(jr):
    ok=False
   raw=raw[len(jr):]
   if not raw.endswith(jk):
    ok=False
   raw=raw[:len(raw)-len(jk)]if jk else raw
  hx=raw
  if hx!=body:
   ok=False
  hW=bA(hx,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hW is None:
   ok=False;hW=b""
  k6=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hW)!=k6:
   ok=False
  if alphabet_mode=="check":
   if len(hW)<4:
    ok=False;hW=b""
   else:
    body,chk=(hW[:-4],hW[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hW=body
  if hW!=payload:
   ok=False
  if len(hW)!=data_bytes:
   ok=False
  fork=hW
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fg=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fg-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kW=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kW+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kW))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jq/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jq\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oe=((0,n,"decimal",data_mode,n,8*len(jr),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jt,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n9,len(jr),kX,ob,byte_pad,len
  (text),kX,n9,jz,len(jk),len(
  jk),len(text),line_size,data_mode,len(jr),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jt.encode()),tuple(jl.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jr)),("data_bytes",data_bytes),("lines",
  n9),("encoded_chars",kX),("line_breaks",ob),(
  "escape_count",jz),("text_bytes",len(text)),("d_count",d_count
  ),("decimal_digit_count",decimal_digit_count),("backslash_count",
  nO),("binary_digit_count",binary_digit_count),("x_count",x_count
  ),("octal_digit_count",octal_digit_count),("first_escape_pos",
  jb),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",mp),("digit_distribution",
  oz),("other_body_chars",rj),("body_chars",kX),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":jq,"preamble":jq,
  "payload":hX,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oe,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ob,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jq,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ob,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ob,"archive_pad_bytes":ob,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n9,kX,ob,kX),
  "trailer_hex":(tuple(jk),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jr),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jr),"main_block":len
  (jr),"file_block":len(jr),"archive_block_bytes":len(
  jr)+len(jk),"dir_offset":len(jr),
  "dir_length":n9,"offsets":(len(jr),),"header_bytes":
  jr,"decimal_text":text,"escape_chars":jz,
  "decimal_data":payload,"decimal_encoded":rY}
ex=("primary","boundary","check","minimal","chrprint")
by=("primary","boundary","check","minimal","chrprint")
bb=("descesc","dent");bq=("binesc",)
bz=("octalesc",)
def dT(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def dd(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def dV(byte,mode):
 if mode=="minimal":
  return"\\t"+dd(byte)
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
  return"\\t"+dT(byte)
 return"\\t"+dT(byte)
def cv(data,mode):
 return"".join(dV(byte,mode)for byte in data).encode("ascii"
  )
def de(mode):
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
def cb(m,mode):
 return m.group(1)
def fI(raw,mode):
 ie=mode in by
 hr=mode in bb
 iV=mode in bq;l7=mode in bz
 if ie:
  dist=[0]*3
 elif hr:
  dist=[0]*10
 elif iV:
  dist=[0]*2
 elif l7:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;t_count=0;ternary_digit_count=0;mT=0;decimal_digit_count=0
 x_count=0;jE=0;nC=0;pat=de(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=cb(m,mode)
   t_count+=token.count(116);mT+=token.count(92);x_count+=token.count(120)
   if ie:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif hr:
    decimal_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif iV:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif l7:
    jE+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nC+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-t_count-ternary_digit_count-mT-decimal_digit_count\
  -x_count-jE-nC
 total_digit_count=ternary_digit_count+decimal_digit_count+jE+nC
 return(t_count,ternary_digit_count,mT,decimal_digit_count,x_count
  ,jE,ent,first,nC,tuple(dist),other,total_digit_count)
def bS(data,mode,line_size,eol):
 raw=cv(data,mode)
 (t_count,ternary_digit_count,mT,decimal_digit_count,x_count,
  jE,ent,first,nC,dist,other,total_digit_count)=fI(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=dV(byte,mode).encode("ascii")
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
 ob=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(t_count,ternary_digit_count,mT,decimal_digit_count,x_count
  ,jE,ent,first,ob,encoded_chars,max(phys)if phys else 0,
  round(sum(phys)/len(phys),12)if phys else 0.0,nC,dist,other,
  total_digit_count)
 return body,encoded_chars,stats,lines
def dU(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bS(data,alphabet_mode,line_size,eol)
def bG(body,mode,line_size,eol,nM):
 if not body:
  return b""if not nM else None
 pF=[];pos=0
 for idx,ln in enumerate(nM):
  rM=body[pos:pos+ln]
  if len(rM)!=ln:
   return None
  pos+=ln;pF.append(rM)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pF:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pF)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=de(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=cb(m,mode)
   if mode in ex:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in bq:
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
def ic(seq,line_size=64,alphabet_mode="primary",hV=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gO(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mZ(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oC=(data_bits+7)//8;data_bytes=dict_bytes+oC
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oC*8-data_bits)).to_bytes(oC,"big")if oC else b""
  else:
   sym=bytes(oC)
  payload=dictionary+sym;byte_pad=oC*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jt=(f"-----begin {member_name}-----")
  jl=(f"-----end {member_name}-----")
 else:
  jt=(f"-----BEGIN {member_name}-----")
  jl=(f"-----END {member_name}-----")
 jr=jt.encode()+eol;jk=jl.encode()+eol
 rY,kX,stats,lines=dU(payload,alphabet_mode,
  line_size,eol)
 (t_count,ternary_digit_count,nO,decimal_digit_count,x_count,
  octal_digit_count,jz,jb,ob,ki,
  max_line_len,mean_line_len,mp,oz,rj,
  total_digit_count)=stats
 n9=len(lines)
 qC=container_mode in("no_header_footer","header_footer_excluded")
 lm=b""if qC else jr
 lq=b""if qC else jk;body=rY+(eol if lines else b"")
 text=lm+body+lq
 split={"header":0 if qC else 8*len(jt),"header_crlf":0 if
  qC else 8*len(eol),"t_chars":8*t_count,"ternary_digit_chars":8*
  ternary_digit_count,"backslash_chars":8*nO,"decimal_digit_chars"
  :8*decimal_digit_count,"x_chars":8*x_count,"octal_digit_chars":8*
  octal_digit_count,"hex_digit_chars":8*mp,"other_body_chars":8*
  rj,"line_crlfs":8*len(eol)*ob,"final_crlf":8*len(eol)if
  lines else 0,"footer":0 if qC else 8*len(jl),
  "footer_crlf":0 if qC else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hX=data_bits;jq=total-hX;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qC:
   if not raw.startswith(jr):
    ok=False
   raw=raw[len(jr):]
   if not raw.endswith(jk):
    ok=False
   raw=raw[:len(raw)-len(jk)]if jk else raw
  hx=raw
  if hx!=body:
   ok=False
  hW=bG(hx,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hW is None:
   ok=False;hW=b""
  k6=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hW)!=k6:
   ok=False
  if alphabet_mode=="check":
   if len(hW)<4:
    ok=False;hW=b""
   else:
    body,chk=(hW[:-4],hW[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hW=body
  if hW!=payload:
   ok=False
  if len(hW)!=data_bytes:
   ok=False
  fork=hW
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fg=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fg-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kW=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kW+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kW))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jq/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jq\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oe=((0,n,"ternary",data_mode,n,8*len(jr),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jt,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n9,len(jr),kX,ob,byte_pad,len
  (text),kX,n9,jz,len(jk),len(
  jk),len(text),line_size,data_mode,len(jr),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jt.encode()),tuple(jl.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jr)),("data_bytes",data_bytes),("lines",
  n9),("encoded_chars",kX),("line_breaks",ob),(
  "escape_count",jz),("text_bytes",len(text)),("t_count",t_count
  ),("ternary_digit_count",ternary_digit_count),("backslash_count",
  nO),("decimal_digit_count",decimal_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  jb),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",mp),("digit_distribution",
  oz),("other_body_chars",rj),("body_chars",kX),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":jq,"preamble":jq,
  "payload":hX,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oe,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ob,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jq,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ob,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ob,"archive_pad_bytes":ob,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n9,kX,ob,kX),
  "trailer_hex":(tuple(jk),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jr),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jr),"main_block":len
  (jr),"file_block":len(jr),"archive_block_bytes":len(
  jr)+len(jk),"dir_offset":len(jr),
  "dir_length":n9,"offsets":(len(jr),),"header_bytes":
  jr,"ternary_text":text,"escape_chars":jz,
  "ternary_data":payload,"ternary_encoded":rY}
ck=("primary","boundary","check","minimal","chrprint")
a4=("primary","boundary","check","minimal",
 "chrprint")
aZ=("ternesc",);aY=("descesc","dent")
a2=("binesc",);a5=("octalesc",)
def b5(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def bP(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def aU(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def b7(byte,mode):
 if mode=="minimal":
  return"\\q"+bP(byte)
 if mode=="ternesc":
  return"\\t"+aU(byte)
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
  return"\\q"+b5(byte)
 return"\\q"+b5(byte)
def bE(data,mode):
 return"".join(b7(byte,mode)for byte in data).encode(
  "ascii")
def bQ(mode):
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
def bt(m,mode):
 return m.group(1)
def da(raw,mode):
 ek=mode in a4
 ie=mode in aZ
 hr=mode in aY
 iV=mode in a2
 l7=mode in a5
 if ek:
  dist=[0]*4
 elif ie:
  dist=[0]*3
 elif hr:
  dist=[0]*10
 elif iV:
  dist=[0]*2
 elif l7:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;q_count=0;quaternary_digit_count=0;mT=0;ternary_digit_count=0
 x_count=0;jE=0;nC=0;pat=bQ(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=bt(m,mode)
   q_count+=token.count(113);mT+=token.count(92);x_count+=token.count(120)
   if ek:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif ie:
    ternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif hr:
    for c in digits:
     dist[c-48]+=1
   elif iV:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif l7:
    jE+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nC+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-q_count-quaternary_digit_count-mT-ternary_digit_count\
  -x_count-jE-nC
 total_digit_count=quaternary_digit_count+ternary_digit_count+jE\
  +nC
 return(q_count,quaternary_digit_count,mT,ternary_digit_count,
  x_count,jE,ent,first,nC,tuple(dist),other,
  total_digit_count)
def bn(data,mode,line_size,eol):
 raw=bE(data,mode)
 (q_count,quaternary_digit_count,mT,ternary_digit_count,x_count,
  jE,ent,first,nC,dist,other,total_digit_count)=da(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=b7(byte,mode).encode("ascii")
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
 ob=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(q_count,quaternary_digit_count,mT,ternary_digit_count,
  x_count,jE,ent,first,ob,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nC,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def b6(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bn(data,alphabet_mode,line_size,eol)
def a7(body,mode,line_size,eol,nM):
 if not body:
  return b""if not nM else None
 pF=[];pos=0
 for idx,ln in enumerate(nM):
  rM=body[pos:pos+ln]
  if len(rM)!=ln:
   return None
  pos+=ln;pF.append(rM)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pF:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pF)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=bQ(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=bt(m,mode)
   if mode in ck:
    value=int(digits,4)
   elif mode in aZ:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in a2:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in a5:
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
 back=bytes(out);again,_c,_s,_l=bn(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def ej(seq,line_size=64,alphabet_mode="primary",hV
 ="primary",line_mode="crlf",label_mode="primary",container_mode=
 "primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gO(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mZ(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oC=(data_bits+7)//8;data_bytes=dict_bytes+oC
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oC*8-data_bits)).to_bytes(oC,"big")if oC else b""
  else:
   sym=bytes(oC)
  payload=dictionary+sym;byte_pad=oC*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jt=(f"-----begin {member_name}-----")
  jl=(f"-----end {member_name}-----")
 else:
  jt=(f"-----BEGIN {member_name}-----")
  jl=(f"-----END {member_name}-----")
 jr=jt.encode()+eol;jk=jl.encode()+eol
 rY,kX,stats,lines=b6(payload,alphabet_mode,
  line_size,eol)
 (q_count,quaternary_digit_count,nO,ternary_digit_count,x_count,
  octal_digit_count,jz,jb,ob,ki,
  max_line_len,mean_line_len,mp,oz,rj,
  total_digit_count)=stats
 n9=len(lines)
 qC=container_mode in("no_header_footer","header_footer_excluded")
 lm=b""if qC else jr
 lq=b""if qC else jk;body=rY+(eol if lines else b"")
 text=lm+body+lq
 split={"header":0 if qC else 8*len(jt),"header_crlf":0 if
  qC else 8*len(eol),"q_chars":8*q_count,"quaternary_digit_chars":8
  *quaternary_digit_count,"backslash_chars":8*nO,
  "ternary_digit_chars":8*ternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*mp,
  "other_body_chars":8*rj,"line_crlfs":8*len(eol)*ob,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if qC else 8*
  len(jl),"footer_crlf":0 if qC else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hX=data_bits;jq=total-hX;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qC:
   if not raw.startswith(jr):
    ok=False
   raw=raw[len(jr):]
   if not raw.endswith(jk):
    ok=False
   raw=raw[:len(raw)-len(jk)]if jk else raw
  hx=raw
  if hx!=body:
   ok=False
  hW=a7(hx,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if hW is None:
   ok=False;hW=b""
  k6=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hW)!=k6:
   ok=False
  if alphabet_mode=="check":
   if len(hW)<4:
    ok=False;hW=b""
   else:
    body,chk=(hW[:-4],hW[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hW=body
  if hW!=payload:
   ok=False
  if len(hW)!=data_bytes:
   ok=False
  fork=hW
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fg=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fg-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kW=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kW+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kW))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jq/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jq\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oe=((0,n,"quaternary",data_mode,n,8*len(jr),8*data_bytes
  ,byte_pad,data_bytes),)
 header_vals=(jt,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n9,len(jr),kX,ob,byte_pad,len
  (text),kX,n9,jz,len(jk),len(
  jk),len(text),line_size,data_mode,len(jr),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jt.encode()),tuple(jl.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jr)),("data_bytes",data_bytes),("lines",
  n9),("encoded_chars",kX),("line_breaks",ob),(
  "escape_count",jz),("text_bytes",len(text)),("q_count",q_count
  ),("quaternary_digit_count",quaternary_digit_count),("backslash_count",
  nO),("ternary_digit_count",ternary_digit_count),("x_count",
  x_count),("octal_digit_count",octal_digit_count),("first_escape_pos",
  jb),("max_line_len",max_line_len),("mean_line_len",
  mean_line_len),("hex_digit_count",mp),("digit_distribution",
  oz),("other_body_chars",rj),("body_chars",kX),(
  "total_digit_count",total_digit_count))
 return{"total":total,"header":jq,"preamble":jq,
  "payload":hX,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oe,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ob,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jq,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ob,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ob,"archive_pad_bytes":ob,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n9,kX,ob,kX),
  "trailer_hex":(tuple(jk),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jr),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jr),"main_block":len
  (jr),"file_block":len(jr),"archive_block_bytes":len(
  jr)+len(jk),"dir_offset":len(jr),
  "dir_length":n9,"offsets":(len(jr),),"header_bytes":
  jr,"quaternary_text":text,"escape_chars":jz,
  "quaternary_data":payload,"quaternary_encoded":rY}
ev=("primary","boundary","check","minimal","chrprint")
bw=("primary","boundary","check","minimal","chrprint")
a0=("quatesc",);ba=("ternesc",)
a9=("descesc","dent");bp=("binesc",)
bx=("octalesc",)
def dM(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def db(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def aV(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def a8(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def dO(byte,mode):
 if mode=="minimal":
  return"\\5"+db(byte)
 if mode=="quatesc":
  return"\\q"+aV(byte)
 if mode=="ternesc":
  return"\\t"+a8(byte)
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
  return"\\5"+dM(byte)
 return"\\5"+dM(byte)
def cr(data,mode):
 return"".join(dO(byte,mode)for byte in data).encode("ascii"
  )
def dc(mode):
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
def b8(m,mode):
 return m.group(1)
def fC(raw,mode):
 h0=mode in bw
 ek=mode in a0
 ie=mode in ba
 hr=mode in a9
 iV=mode in bp;l7=mode in bx
 if h0:
  dist=[0]*5
 elif ek:
  dist=[0]*4
 elif ie:
  dist=[0]*3
 elif hr:
  dist=[0]*10
 elif iV:
  dist=[0]*2
 elif l7:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;five_count=0;senary_digit_count=0;mT=0
 quaternary_digit_count=0;x_count=0;jE=0;nC=0
 pat=dc(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=b8(m,mode)
   if h0:
    five_count+=token.count(53)
   mT+=token.count(92);x_count+=token.count(120)
   if h0:
    senary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif ek:
    quaternary_digit_count+=len(digits)
    for c in digits:
     dist[c-48]+=1
   elif ie:
    for c in digits:
     dist[c-48]+=1
   elif hr:
    for c in digits:
     dist[c-48]+=1
   elif iV:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif l7:
    jE+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nC+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-five_count-senary_digit_count-mT-quaternary_digit_count\
  -x_count-jE-nC
 total_digit_count=senary_digit_count+quaternary_digit_count+jE+nC
 return(five_count,senary_digit_count,mT,quaternary_digit_count,
  x_count,jE,ent,first,nC,tuple(dist),other,
  total_digit_count)
def bR(data,mode,line_size,eol):
 raw=cr(data,mode)
 (five_count,senary_digit_count,mT,quaternary_digit_count,x_count,
  jE,ent,first,nC,dist,other,total_digit_count)=fC(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=dO(byte,mode).encode("ascii")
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
 ob=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(five_count,senary_digit_count,mT,quaternary_digit_count,
  x_count,jE,ent,first,ob,encoded_chars,max(phys)if phys
  else 0,round(sum(phys)/len(phys),12)if phys else 0.0,nC,dist,
  other,total_digit_count)
 return body,encoded_chars,stats,lines
def dN(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bR(data,alphabet_mode,line_size,eol)
def bF(body,mode,line_size,eol,nM):
 if not body:
  return b""if not nM else None
 pF=[];pos=0
 for idx,ln in enumerate(nM):
  rM=body[pos:pos+ln]
  if len(rM)!=ln:
   return None
  pos+=ln;pF.append(rM)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pF:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pF)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=dc(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=b8(m,mode)
   if mode in ev:
    value=int(digits,5)
   elif mode in a0:
    value=int(digits,4)
   elif mode in ba:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in bp:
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
 back=bytes(out);again,_c,_s,_l=bR(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def hZ(seq,line_size=64,alphabet_mode="primary",hV=
 "primary",line_mode="crlf",label_mode="primary",container_mode="primary"
 ,data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gO(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mZ(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oC=(data_bits+7)//8;data_bytes=dict_bytes+oC
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oC*8-data_bits)).to_bytes(oC,"big")if oC else b""
  else:
   sym=bytes(oC)
  payload=dictionary+sym;byte_pad=oC*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jt=(f"-----begin {member_name}-----")
  jl=(f"-----end {member_name}-----")
 else:
  jt=(f"-----BEGIN {member_name}-----")
  jl=(f"-----END {member_name}-----")
 jr=jt.encode()+eol;jk=jl.encode()+eol
 rY,kX,stats,lines=dN(payload,alphabet_mode,
  line_size,eol)
 (five_count,senary_digit_count,nO,quaternary_digit_count,x_count,
  octal_digit_count,jz,jb,ob,ki,
  max_line_len,mean_line_len,mp,oz,rj,
  total_digit_count)=stats
 n9=len(lines)
 qC=container_mode in("no_header_footer","header_footer_excluded")
 lm=b""if qC else jr
 lq=b""if qC else jk;body=rY+(eol if lines else b"")
 text=lm+body+lq
 split={"header":0 if qC else 8*len(jt),"header_crlf":0 if
  qC else 8*len(eol),"five_chars":8*five_count,"senary_digit_chars"
  :8*senary_digit_count,"backslash_chars":8*nO,
  "quaternary_digit_chars":8*quaternary_digit_count,"x_chars":8*x_count,
  "octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*mp,
  "other_body_chars":8*rj,"line_crlfs":8*len(eol)*ob,
  "final_crlf":8*len(eol)if lines else 0,"footer":0 if qC else 8*
  len(jl),"footer_crlf":0 if qC else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hX=data_bits;jq=total-hX;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qC:
   if not raw.startswith(jr):
    ok=False
   raw=raw[len(jr):]
   if not raw.endswith(jk):
    ok=False
   raw=raw[:len(raw)-len(jk)]if jk else raw
  hx=raw
  if hx!=body:
   ok=False
  hW=bF(hx,alphabet_mode,line_size,
   eol,[len(r)for r in lines])
  if hW is None:
   ok=False;hW=b""
  k6=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hW)!=k6:
   ok=False
  if alphabet_mode=="check":
   if len(hW)<4:
    ok=False;hW=b""
   else:
    body,chk=(hW[:-4],hW[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hW=body
  if hW!=payload:
   ok=False
  if len(hW)!=data_bytes:
   ok=False
  fork=hW
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fg=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fg-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kW=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kW+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kW))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jq/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jq\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oe=((0,n,"quinary",data_mode,n,8*len(jr),8*data_bytes,
  byte_pad,data_bytes),)
 header_vals=(jt,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n9,len(jr),kX,ob,byte_pad,len
  (text),kX,n9,jz,len(jk),len(
  jk),len(text),line_size,data_mode,len(jr),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jt.encode()),tuple(jl.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jr)),("data_bytes",data_bytes),("lines",
  n9),("encoded_chars",kX),("line_breaks",ob),(
  "escape_count",jz),("text_bytes",len(text)),("five_count",
  five_count),("senary_digit_count",senary_digit_count),(
  "backslash_count",nO),("quaternary_digit_count",
  quaternary_digit_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",jb),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  mp),("digit_distribution",oz),("other_body_chars",
  rj),("body_chars",kX),("total_digit_count",
  total_digit_count))
 return{"total":total,"header":jq,"preamble":jq,
  "payload":hX,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oe,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ob,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jq,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ob,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ob,"archive_pad_bytes":ob,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n9,kX,ob,kX),
  "trailer_hex":(tuple(jk),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jr),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jr),"main_block":len
  (jr),"file_block":len(jr),"archive_block_bytes":len(
  jr)+len(jk),"dir_offset":len(jr),
  "dir_length":n9,"offsets":(len(jr),),"header_bytes":
  jr,"quinary_text":text,"escape_chars":jz,
  "quinary_data":payload,"quinary_encoded":rY}
bL=("primary","boundary","check","minimal","chrprint")
aW=("primary","boundary","check","minimal",
 "chrprint")
ab=("icositetresc",)
ad=("icositriesc",)
am=("icosididesc",)
an=("icosihenesc",)
aM=("icosaesc",)
ak=("enneaesc",)
av=("octaesc",)
al=("heptaesc",)
au=("hexaesc",)
ao=("pentaesc",)
ap=("tetraesc",)
aD=("triesc",);aB=("duoesc",)
aH=("unesc",);aS=("nonesc",)
aG=("octesc",);aC=("septesc",)
aT=("senesc",);aN=("quinesc",)
aw=("quatesc",);aO=("ternesc",)
aL=("descesc","dent");aR=("binesc",)
aX=("octalesc",)
def bB(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJKLMNO"[v%25]);v//=25
 return"".join(reversed(out))
def br(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append("0123456789ABCDEFGHIJKLMNO"[v%25]);v//=25
 return"".join(reversed(out))
def aa(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJKLMN"[v%24]);v//=24
 return"".join(reversed(out))
def ac(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJKLM"[v%23]);v//=23
 return"".join(reversed(out))
def ag(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJKL"[v%22]);v//=22
 return"".join(reversed(out))
def ah(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJK"[v%21]);v//=21
 return"".join(reversed(out))
def aI(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJ"[v%20]);v//=20
 return"".join(reversed(out))
def ae(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHI"[v%19]);v//=19
 return"".join(reversed(out))
def ar(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGH"[v%18]);v//=18
 return"".join(reversed(out))
def af(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFG"[v%17]);v//=17
 return"".join(reversed(out))
def aq(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEF"[v%16]);v//=16
 return"".join(reversed(out))
def ai(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789ABCDE"[v%15]);v//=15
 return"".join(reversed(out))
def aj(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789ABCD"[v%14]);v//=14
 return"".join(reversed(out))
def aA(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789ABC"[v%13]);v//=13
 return"".join(reversed(out))
def ax(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789AB"[v%12]);v//=12
 return"".join(reversed(out))
def aF(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789A"[v%11]);v//=11
 return"".join(reversed(out))
def aP(byte):
 out=[];v=byte
 for _ in range(3):
  out.append(str(v%9));v//=9
 return"".join(reversed(out))
def aE(byte):
 out=[];v=byte
 for _ in range(3):
  out.append(str(v%8));v//=8
 return"".join(reversed(out))
def az(byte):
 out=[];v=byte
 for _ in range(3):
  out.append(str(v%7));v//=7
 return"".join(reversed(out))
def aQ(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%6));v//=6
 return"".join(reversed(out))
def aJ(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def at(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def aK(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def bD(byte,mode):
 if mode=="minimal":
  return"\\y"+br(byte)
 if mode=="icositetresc":
  return"\\k"+aa(byte)
 if mode=="icositriesc":
  return"\\g"+ac(byte)
 if mode=="icosididesc":
  return"\\v"+ag(byte)
 if mode=="icosihenesc":
  return"\\w"+ah(byte)
 if mode=="icosaesc":
  return"\\i"+aI(byte)
 if mode=="enneaesc":
  return"\\n"+ae(byte)
 if mode=="octaesc":
  return"\\o"+ar(byte)
 if mode=="heptaesc":
  return"\\e"+af(byte)
 if mode=="hexaesc":
  return"\\h"+aq(byte)
 if mode=="pentaesc":
  return"\\p"+ai(byte)
 if mode=="tetraesc":
  return"\\q"+aj(byte)
 if mode=="triesc":
  return"\\t"+aA(byte)
 if mode=="duoesc":
  return"\\d"+ax(byte)
 if mode=="unesc":
  return"\\u"+aF(byte)
 if mode=="nonesc":
  return"\\9"+aP(byte)
 if mode=="octesc":
  return"\\8"+aE(byte)
 if mode=="septesc":
  return"\\7"+az(byte)
 if mode=="senesc":
  return"\\6"+aQ(byte)
 if mode=="quinesc":
  return"\\5"+aJ(byte)
 if mode=="quatesc":
  return"\\q"+at(byte)
 if mode=="ternesc":
  return"\\t"+aK(byte)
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
  return"\\y"+bB(byte)
 return"\\y"+bB(byte)
def bm(data,mode):
 return"".join(bD(byte,mode)for byte in data).encode(
  "ascii")
def bs(mode):
 if mode=="minimal":
  return re.compile(
   rb"\\y(0|[1-9ABCDEFGHIJKLMNO][0-9ABCDEFGHIJKLMNO]{0,1})")
 if mode=="icositetresc":
  return re.compile(rb"\\k([0-9ABCDEFGHIJKLMN]{2})")
 if mode=="icositriesc":
  return re.compile(rb"\\g([0-9ABCDEFGHIJKLM]{2})")
 if mode=="icosididesc":
  return re.compile(rb"\\v([0-9ABCDEFGHIJKL]{2})")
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
 return re.compile(rb"\\y([0-9ABCDEFGHIJKLMNO]{2})")
def a6(m,mode):
 return m.group(1)
def b4(raw,mode):
 cR=mode in aW
 bY=mode in ab
 cN=mode in ad
 dn=mode in am
 do=mode in an
 hE=mode in aM
 di=mode in ak
 ef=mode in av
 dk=mode in al
 ed=mode in au
 dr=mode in ao
 dv=mode in ap
 fh=mode in aD
 e3=mode in aB
 gp=mode in aH
 jD=mode in aS
 ga=mode in aG
 fe=mode in aC
 jQ=mode in aT
 h0=mode in aN
 ek=mode in aw
 ie=mode in aO
 hr=mode in aL
 iV=mode in aR
 l7=mode in aX
 if cR:
  dist=[0]*25
 elif bY:
  dist=[0]*24
 elif cN:
  dist=[0]*23
 elif dn:
  dist=[0]*22
 elif do:
  dist=[0]*21
 elif hE:
  dist=[0]*20
 elif di:
  dist=[0]*19
 elif ef:
  dist=[0]*18
 elif dk:
  dist=[0]*17
 elif ed:
  dist=[0]*16
 elif dr:
  dist=[0]*15
 elif dv:
  dist=[0]*14
 elif fh:
  dist=[0]*13
 elif e3:
  dist=[0]*12
 elif gp:
  dist=[0]*11
 elif jD:
  dist=[0]*9
 elif ga:
  dist=[0]*8
 elif fe:
  dist=[0]*7
 elif jQ:
  dist=[0]*6
 elif h0:
  dist=[0]*5
 elif ek:
  dist=[0]*4
 elif ie:
  dist=[0]*3
 elif hr:
  dist=[0]*10
 elif iV:
  dist=[0]*2
 elif l7:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;y_count=0;pentaicosary_digit_count=0;mT=0
 icositetradary_digit_count=0;x_count=0;jE=0;nC=0
 pat=bs(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=a6(m,mode)
   if cR:
    y_count+=token.count(121)
   mT+=token.count(92);x_count+=token.count(120)
   if cR:
    pentaicosary_digit_count+=len(digits)
    for c in digits:
     dist[24 if c==79 else 23 if c==78 else 22 if c==77 else 21 if c==76
      else 20 if c==75 else 19 if c==74 else 18 if c==73 else 17 if c==72
      else 16 if c==71 else 15 if c==70 else 14 if c==69 else 13 if c==68
      else 12 if c==67 else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif bY:
    icositetradary_digit_count+=len(digits)
    for c in digits:
     dist[23 if c==78 else 22 if c==77 else 21 if c==76 else 20 if c==75
      else 19 if c==74 else 18 if c==73 else 17 if c==72 else 16 if c==71
      else 15 if c==70 else 14 if c==69 else 13 if c==68 else 12 if c==67
      else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif cN:
    for c in digits:
     dist[22 if c==77 else 21 if c==76 else 20 if c==75 else 19 if c==74
      else 18 if c==73 else 17 if c==72 else 16 if c==71 else 15 if c==70
      else 14 if c==69 else 13 if c==68 else 12 if c==67 else 11 if c==66
      else 10 if c==65 else c-48]+=1
   elif dn:
    for c in digits:
     dist[21 if c==76 else 20 if c==75 else 19 if c==74 else 18 if c==73
      else 17 if c==72 else 16 if c==71 else 15 if c==70 else 14 if c==69
      else 13 if c==68 else 12 if c==67 else 11 if c==66 else 10 if c==65
      else c-48]+=1
   elif do:
    for c in digits:
     dist[20 if c==75 else 19 if c==74 else 18 if c==73 else 17 if c==72
      else 16 if c==71 else 15 if c==70 else 14 if c==69 else 13 if c==68
      else 12 if c==67 else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif hE:
    for c in digits:
     dist[19 if c==74 else 18 if c==73 else 17 if c==72 else 16 if c==71
      else 15 if c==70 else 14 if c==69 else 13 if c==68 else 12 if c==67
      else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif di:
    for c in digits:
     dist[18 if c==73 else 17 if c==72 else 16 if c==71 else 15 if c==70
      else 14 if c==69 else 13 if c==68 else 12 if c==67 else 11 if c==66
      else 10 if c==65 else c-48]+=1
   elif ef:
    for c in digits:
     dist[17 if c==72 else 16 if c==71 else 15 if c==70 else 14 if c==69
      else 13 if c==68 else 12 if c==67 else 11 if c==66 else 10 if c==65
      else c-48]+=1
   elif dk:
    for c in digits:
     dist[16 if c==71 else 15 if c==70 else 14 if c==69 else 13 if c==68
      else 12 if c==67 else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif ed:
    for c in digits:
     dist[15 if c==70 else 14 if c==69 else 13 if c==68 else 12 if c==67
      else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif dr:
    for c in digits:
     dist[14 if c==69 else 13 if c==68 else 12 if c==67 else 11 if c==66
      else 10 if c==65 else c-48]+=1
   elif dv:
    for c in digits:
     dist[13 if c==68 else 12 if c==67 else 11 if c==66 else 10 if c==65
      else c-48]+=1
   elif fh:
    for c in digits:
     dist[12 if c==67 else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif e3:
    for c in digits:
     dist[11 if c==66 else 10 if c==65 else c-48]+=1
   elif gp:
    for c in digits:
     dist[10 if c==65 else c-48]+=1
   elif jD:
    for c in digits:
     dist[c-48]+=1
   elif ga:
    for c in digits:
     dist[c-48]+=1
   elif fe:
    for c in digits:
     dist[c-48]+=1
   elif jQ:
    for c in digits:
     dist[c-48]+=1
   elif h0:
    for c in digits:
     dist[c-48]+=1
   elif ek:
    for c in digits:
     dist[c-48]+=1
   elif ie:
    for c in digits:
     dist[c-48]+=1
   elif hr:
    for c in digits:
     dist[c-48]+=1
   elif iV:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif l7:
    jE+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    nC+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-y_count-pentaicosary_digit_count-mT-icositetradary_digit_count\
  -x_count-jE-nC
 total_digit_count=pentaicosary_digit_count+icositetradary_digit_count+jE\
  +nC
 return(y_count,pentaicosary_digit_count,mT,
  icositetradary_digit_count,x_count,jE,ent,first,nC,
  tuple(dist),other,total_digit_count)
def a3(data,mode,line_size,eol):
 raw=bm(data,mode)
 (y_count,pentaicosary_digit_count,mT,icositetradary_digit_count,
  x_count,jE,ent,first,nC,dist,other,total_digit_count)=b4(
  raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=bD(byte,mode).encode("ascii")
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
 ob=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(y_count,pentaicosary_digit_count,mT,
  icositetradary_digit_count,x_count,jE,ent,first,ob,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,nC,dist,other,total_digit_count)
 return body,encoded_chars,stats,lines
def bC(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return a3(data,alphabet_mode,line_size,eol)
def a1(body,mode,line_size,eol,nM):
 if not body:
  return b""if not nM else None
 pF=[];pos=0
 for idx,ln in enumerate(nM):
  rM=body[pos:pos+ln]
  if len(rM)!=ln:
   return None
  pos+=ln;pF.append(rM)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in pF:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(pF)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=bs(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=a6(m,mode)
   if mode in bL:
    value=int(digits,25)
   elif mode in ab:
    value=int(digits,24)
   elif mode in ad:
    value=int(digits,23)
   elif mode in am:
    value=int(digits,22)
   elif mode in an:
    value=int(digits,21)
   elif mode in aM:
    value=int(digits,20)
   elif mode in ak:
    value=int(digits,19)
   elif mode in av:
    value=int(digits,18)
   elif mode in al:
    value=int(digits,17)
   elif mode in au:
    value=int(digits,16)
   elif mode in ao:
    value=int(digits,15)
   elif mode in ap:
    value=int(digits,14)
   elif mode in aD:
    value=int(digits,13)
   elif mode in aB:
    value=int(digits,12)
   elif mode in aH:
    value=int(digits,11)
   elif mode in aS:
    value=int(digits,9)
   elif mode in aG:
    value=int(digits,8)
   elif mode in aC:
    value=int(digits,7)
   elif mode in aT:
    value=int(digits,6)
   elif mode in aN:
    value=int(digits,5)
   elif mode in aw:
    value=int(digits,4)
   elif mode in aO:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in aR:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in aX:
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
 back=bytes(out);again,_c,_s,_l=a3(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
def cQ(seq,line_size=64,alphabet_mode="primary",
 hV="primary",line_mode="crlf",label_mode="primary",
 container_mode="primary",data_mode="wlit"):
 seq=list(seq);n=len(seq);distinct=gO(set(seq));v=len(distinct)
 index={x:i for i,x in enumerate(distinct)};wlit=max(1,mZ(v))if v else 0
 if label_mode=="lower":
  member_name="identifiers"
 elif label_mode=="longer":
  member_name="IDENTIFIERS DATA"
 else:
  member_name="IDENTIFIERS"
 dict_bytes=0
 if data_mode=="byte8":
  data_bits=8*n;data_bytes=n;payload=bytes(index[x]%256 for x in seq);byte_pad=0
 elif data_mode=="utf8":
  payload="".join(str(x)+"\n"for x in seq).encode();data_bytes=len(payload)
  data_bits=8*data_bytes;byte_pad=0
 elif data_mode=="dictionary":
  dict_bytes=sum(len(str(x).encode())+1 for x in distinct);data_bits=n*wlit
  oC=(data_bits+7)//8;data_bytes=dict_bytes+oC
  dictionary=b"".join(str(x).encode()+b"\n"for x in distinct)
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   sym=(packed<<(oC*8-data_bits)).to_bytes(oC,"big")if oC else b""
  else:
   sym=bytes(oC)
  payload=dictionary+sym;byte_pad=oC*8-data_bits
 else:
  data_bits=n*wlit;data_bytes=(data_bits+7)//8
  if wlit and n:
   packed=0
   for x in seq:
    packed=(packed<<wlit)|index[x]
   payload=(packed<<(data_bytes*8-data_bits)).to_bytes(data_bytes,"big")if data_bytes else b""
  else:
   payload=bytes(data_bytes)
  byte_pad=data_bytes*8-data_bits
 eol=b"\r\n"if line_mode=="crlf"else b"\n"
 if container_mode=="crlfs_excluded":
  eol=b""
 if label_mode=="lower":
  jt=(f"-----begin {member_name}-----")
  jl=(f"-----end {member_name}-----")
 else:
  jt=(f"-----BEGIN {member_name}-----")
  jl=(f"-----END {member_name}-----")
 jr=jt.encode()+eol;jk=jl.encode()+eol
 rY,kX,stats,lines=bC(payload,
  alphabet_mode,line_size,eol)
 (y_count,pentaicosary_digit_count,nO,icositetradary_digit_count,
  x_count,octal_digit_count,jz,jb,ob,ki,
  max_line_len,mean_line_len,mp,oz,rj,
  total_digit_count)=stats
 n9=len(lines)
 qC=container_mode in("no_header_footer","header_footer_excluded")
 lm=b""if qC else jr
 lq=b""if qC else jk;body=rY+(eol if lines else b"")
 text=lm+body+lq
 split={"header":0 if qC else 8*len(jt),"header_crlf":0 if
  qC else 8*len(eol),"y_chars":8*y_count,"pentaicosary_digit_chars"
  :8*pentaicosary_digit_count,"backslash_chars":8*nO,
  "icositetradary_digit_chars":8*icositetradary_digit_count,"x_chars":8*
  x_count,"octal_digit_chars":8*octal_digit_count,"hex_digit_chars":8*
  mp,"other_body_chars":8*rj,"line_crlfs":8*len(eol)*
  ob,"final_crlf":8*len(eol)if lines else 0,"footer":0 if qC
  else 8*len(jl),"footer_crlf":0 if qC else 8*len(eol)}
 total=sum(split.values());assert total==8*len(text),(total,text)
 if container_mode=="data_only":
  total=data_bits;split={k:0 for k in split}
 hX=data_bits;jq=total-hX;ok=True;decoded=[]
 if container_mode=="data_only":
  decoded=list(seq)if data_mode!="byte8"or v<=256 else[];ok=decoded==seq
 else:
  raw=text
  if not qC:
   if not raw.startswith(jr):
    ok=False
   raw=raw[len(jr):]
   if not raw.endswith(jk):
    ok=False
   raw=raw[:len(raw)-len(jk)]if jk else raw
  hx=raw
  if hx!=body:
   ok=False
  hW=a1(hx,alphabet_mode,
   line_size,eol,[len(r)for r in lines])
  if hW is None:
   ok=False;hW=b""
  k6=data_bytes+(4 if alphabet_mode=="check"else 0)
  if len(hW)!=k6:
   ok=False
  if alphabet_mode=="check":
   if len(hW)<4:
    ok=False;hW=b""
   else:
    body,chk=(hW[:-4],hW[-4:])
    digest=hashlib.sha256(hashlib.sha256(body).digest()).digest()
    if chk!=digest[:4]:
     ok=False
    hW=body
  if hW!=payload:
   ok=False
  if len(hW)!=data_bytes:
   ok=False
  fork=hW
  if data_mode=="byte8":
   decoded=[distinct[b]if b<v else None for b in fork]
  elif data_mode=="utf8":
   decoded=fork.decode().splitlines()if fork else[]
  elif data_mode=="dictionary":
   sym=fork[dict_bytes:]
   if wlit and n:
    packed=int.from_bytes(sym,"big");fg=len(sym)*8;decoded=[]
    for t in range(n):
     shift=fg-wlit*(t+1);_sym=((packed>>shift)&((1<<wlit)-1))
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
 elements=[];element_bases=[];kW=0
 for t,x in enumerate(seq):
  charge=wlit if data_mode in("wlit","dictionary")else 8;kW+=charge
  elements.append((t+1,0,"literal",t+1,1,(x,index[x]),charge,kW))
  element_bases.append(charge)
 allocated=[0.0]*n
 if n:
  for t,x in enumerate(seq):
   if data_mode=="utf8":
    allocated[t]=8*(len(str(x).encode())+1)+jq/n
   else:
    allocated[t]=(wlit if data_mode in("wlit","dictionary")else 8)+jq\
     /n
 counts=Counter();counts["entry"]=1;counts["literal"]=n
 oe=((0,n,"icosididary",data_mode,n,8*len(jr),8*
  data_bytes,byte_pad,data_bytes),)
 header_vals=(jt,member_name,line_size,alphabet_mode,line_size,
  data_bytes,n9,len(jr),kX,ob,byte_pad,len
  (text),kX,n9,jz,len(jk),len(
  jk),len(text),line_size,data_mode,len(jr),byte_pad)
 header_hex=(tuple(member_name.encode()),tuple(b"-----BEGIN"),tuple(str(
  line_size).encode()),tuple(jt.encode()),tuple(jl.
  encode()),tuple(b"-----END"))
 fields=(("header",len(jr)),("data_bytes",data_bytes),("lines",
  n9),("encoded_chars",kX),("line_breaks",ob),(
  "escape_count",jz),("text_bytes",len(text)),("y_count",y_count
  ),("pentaicosary_digit_count",pentaicosary_digit_count),(
  "backslase_count",nO),("icositetradary_digit_count",
  icositetradary_digit_count),("x_count",x_count),("octal_digit_count",
  octal_digit_count),("first_escape_pos",jb),("max_line_len",
  max_line_len),("mean_line_len",mean_line_len),("hex_digit_count",
  mp),("digit_distribution",oz),("other_body_chars",
  rj),("body_chars",kX),("total_digit_count",
  total_digit_count))
 return{"total":total,"header":jq,"preamble":jq,
  "payload":hX,"elements":elements,"element_bases":
  element_bases,"allocated":allocated,"lit_freq":Counter(seq),"split":
  split,"chunks":1,"chunk_size":line_size,"window":line_size,"per_chunk":
  oe,"counts":counts,"ml_vals":[],"of_vals":[],"rep_slots":[],
  "wlit":wlit,"packed_bits":8*data_bytes,"packed_bytes":data_bytes,
  "metadata":{"bytes":len(text),"pack":1,"unpack":2,"files":1,
  "name_bytes":len(member_name)},"lit_bits":data_bits,"rep_bits":byte_pad
  ,"exp_bits":8*ob,"uncomp_bits":8*dict_bytes,"files":1,"extra_n":
  0,"archive_blocks":2,"fixed":jq,"covering_counts":Counter(seq)
  ,"covered_counts":Counter(),"distinct":distinct,"check":len(text),
  "check_hex":tuple(member_name.encode()),"data_bytes":data_bytes,
  "data_padded_bytes":data_bytes+ob,"total_bytes":total//8 if
  container_mode!="data_only"else data_bytes,"trailer":0,"subtotal_bytes"
  :data_bytes+ob,"archive_pad_bytes":ob,"archive_block":2,
  "dict_bytes":dict_bytes,"header_vals":header_vals,"header_hex":
  header_hex,"trailer_vals":(n9,kX,ob,kX),
  "trailer_hex":(tuple(jk),tuple(member_name.encode())),"magic":
  ("-----BEGIN",),"namesize":len(member_name),"mode":line_size,
  "header_name_padded":len(jr),"trailer_padded":0,"member_name":
  member_name,"end_magic":(0,len(member_name),0),"fields":fields,
  "decode_ok":ok,"covered":len(decoded)if ok else 0,"consumed":total if
  ok else 0,"trailing":0,"header_block":len(jr),"main_block":len
  (jr),"file_block":len(jr),"archive_block_bytes":len(
  jr)+len(jk),"dir_offset":len(jr),
  "dir_length":n9,"offsets":(len(jr),),"header_bytes":
  jr,"pentaicosary_text":text,"escape_chars":jz,
  "pentaicosary_data":payload,"pentaicosary_encoded":rY}
def bJ(ids):
 key=tuple(ids)
 if key in eu:
  return eu[key]
 result=ay(list(ids));eu[key]=result
 return result
def ay(ids):
 freq=jm(ids);n,v=len(ids),len(freq);vk=vk_of(freq)
 freqs=list(freq.values());v1,v2=vk.get(1,0),vk.get(2,0)
 h=dt(freq)if n else 0.0;h_bits=h/math.log(2)
 ln_v=math.log(v)if v>1 else 0.0;even=ratio(h,ln_v)
 plugin=(r12(h),r12(h_bits),r12(h/math.log(10)),r12(math.exp(h))if n else
  0.0,r12(even),r12(1-even)if ln_v>0 else 0.0,r12(ln_v-h)if v else 0.0)
 core=cQ(ids)
 bI=float(cQ(ids,alphabet_mode=
  "icositetresc")["total"])
 cg=float(cQ(ids,alphabet_mode=
  "icositriesc")["total"])
 cL=float(cQ(ids,alphabet_mode=
  "icosididesc")["total"])
 cM=float(cQ(ids,alphabet_mode=
  "icosihenesc")["total"])
 f2=float(cQ(ids,alphabet_mode="icosaesc")[
  "total"])
 cD=float(cQ(ids,alphabet_mode="enneaesc")[
  "total"])
 dq=float(cQ(ids,alphabet_mode="octaesc")[
  "total"])
 cK=float(cQ(ids,alphabet_mode="heptaesc")[
  "total"])
 dl=float(cQ(ids,alphabet_mode="hexaesc")[
  "total"])
 cP=float(cQ(ids,alphabet_mode="pentaesc")[
  "total"])
 cT=float(cQ(ids,alphabet_mode="tetraesc")[
  "total"])
 em=float(cQ(ids,alphabet_mode="triesc")[
  "total"])
 d7=float(cQ(ids,alphabet_mode="duoesc")[
  "total"])
 fm=float(cQ(ids,alphabet_mode="unesc")[
  "total"])
 hR=float(cQ(ids,alphabet_mode="nonesc")["total"
  ])
 e8=float(cQ(ids,alphabet_mode="octesc")[
  "total"])
 el=float(cQ(ids,alphabet_mode="septesc")[
  "total"])
 h4=float(cQ(ids,alphabet_mode="senesc")["total"
  ])
 gd=float(hZ(ids)["total"])
 du=float(ej(ids)["total"])
 gl=float(ic(ids)["total"])
 fN=float(hp(ids)["total"])
 hd=float(iU(ids)["total"])
 nD=float(p5(ids)["total"]);jF=float(l6(ids)["total"])
 jV=float(mj(ids)["total"])
 jJ=float(md(ids)["total"]);qa=float(se(ids)["total"])
 nc=float(pJ(ids)["total"]);lz=float(nB(ids)["total"])
 ms=float(oJ(ids)["total"]);mz=float(oL(ids)["total"])
 mb=float(oi(ids)["total"]);od=float(qO(ids)["total"])
 qS=float(sJ(ids)["total"]);g9=float(iR(ids)["total"])
 oR=float(ru(ids)["total"])
 g4=float(iM(ids)["total"])
 g6=float(iO(ids)["total"])
 g5=float(iN(ids)["total"])
 g8=float(iQ(ids)["total"])
 g2=float(iK(ids)["total"])
 g3=float(iL(ids)["total"])
 g7=float(iP(ids)["total"])
 mD=float(oQ(ids)["total"]);oP=float(rr(ids)["total"])
 oM=float(ro(ids)["total"]);nF=float(p7(ids)["total"])
 nE=float(p6(ids)["total"]);nz=float(p3(ids)["total"])
 oN=float(rp(ids)["total"]);oc=float(qN(ids)["total"])
 oW=float(rw(ids)["total"]);mR=float(pu(ids)["total"])
 nL=float(qg(ids)["total"]);mS=float(pv(ids)["total"])
 mY=float(pB(ids)["total"]);on=float(qT(ids)["total"])
 pt=float(rE(ids)["total"]);kV=float(na(ids)["total"])
 oF=float(ri(ids)["total"])
 h5=float(jT(ids)["total"])
 oU=float(rv(ids)["total"]);mE=float(oV(ids)["total"])
 lt=float(nA(ids)["total"]);rt=float(tg(ids)["total"])
 i0=float(kI(ids)["total"]);n0=float(qv(ids)["total"])
 eV=float(fJ(ids,0.5)[0])if n else 0.0
 jB=float(lO(ids)["total"])
 lP=float(nY(ids)["total"]);lM=float(nV(ids)["total"])
 nU=float(qp(ids)["total"]);lN=float(nW(ids)["total"])
 nX=float(qt(ids)["total"])
 h8=float(jY(ids)["total"])
 nT=float(qm(ids)["total"]);mF=float(oX(ids)["total"])
 hf=float(iZ(ids)["total"])
 fO=float(hs(ids)["total"]);b_lz=float(core["total"])
 per_token=ratio(b_lz,n);occ_lengths=core["allocated"];rW=k0(ids)
 pm_c=sE(ids);gol=jo(ids);rans_c=om(ids);tans_c=oE(ids)
 nK,_,_=hD(freq)
 lA=float(sum(f*nK[x]for x,f in freq.items()))
 gi=float(sum(f*(0 if f==n else math.ceil(-math.log2(f/n)))for
  f in freq.values()))if n else 0.0
 sf=n*h_bits;_,qo=sj(ids);bwt=pA(ids);ppm=qQ(ids)
 ctw=pK(ids);rep=fc(ids);dmc=pQ(ids)
 lQ=float(nZ(ids)["total"])
 hT=[("pentaicosary",b_lz),("icositetradary",
  bI),("icositridary",cg),(
  "icosididary",cL),("icosihenary",cM),(
  "icosary",f2),("enneadecary",cD),(
  "octodecary",dq),("heptadecary",cK),(
  "hexadecary",dl),("pentadecary",cP),(
  "tetradecary",cT),("tridecary",em),(
  "duodecary",d7),("undecary",fm),("nonary",
  hR),("octonary",e8),("septenary",el)
  ,("senary",h4),("quinary",gd),("quaternary",
  du),("ternary",gl),("decimal",fN),(
  "binary",hd),("hex",nD),("octal",jF),("shell"
  ,jV),("regex",jJ),("js",qa),("css",nc),(
  "hent",lz),("uesc",ms),("utf7",mz),("puny",
  mb),("pct",od),("qp",qS),("base91",g9),(
  "z85",oR),("base45",g4),("base62",g6),(
  "base58",g5),("base85",g8),("base16",g2),
  ("base32",g3),("base64",g7),("yenc",mD),(
  "xxe",oP),("uue",oM),("hqx",nF),("hog",nE),
  ("grp",nz),("wad",oN),("pak",oc),("zoo",oW)
  ,("arc",mR),("lha",nL),("arj",mS),("cab",mY
  ),("rar",on),("ar",pt),("cpio",kV),("tar",
  oF),("7z",h5),("zip",oU),("zlib",mE),(
  "gzip",lt),("xz",rt),("bzip2",i0),("lzx",
  n0),("lznt1",jB),("lzrw",lP),("lzjb",lM
  ),("lzf",nU),("lzma",lN),("lzo",nX),("snappy",
  h8),("lz4",nT),("zstd",mF),("brotli",
  hf),("deflate",fO),("lzss",lQ),("lzw",
  float(qu(ids)["total"])),("lz77",lQ),("adaptive_huffman",
  float(fK(ids))),("elias_delta",float(rW["totals"][
  "delta"])),("elias_gamma",float(rW["totals"]["gamma"])),(
  "elias_omega",float(rW["totals"]["omega"])),("package_merge",float
  (pm_c["total"])),("golomb",float(gol["total"])),("huffman",lA),
  ("shannon_length",gi),("fixed_length",float(n*mZ(v))
  if v>1 else 0.0),("byte_8n",float(8*n)),("arithmetic_ideal",sf),(
  "arithmetic_terminated",sf+2 if n else 0.0),("adaptive_arithmetic"
  ,eV),("tans",tans_c["total_bits"]),("rans",rans_c[
  "total_bits"]),("dmc",dmc["total_bits"]),("repair",rep["b_fixed"]),(
  "ctw",ctw["total_bits"]),("ppm",ppm["total_bits"]),("bwt_mtf",bwt[
  "b_mtf"]),("lz78",qo)]
 i3=tuple((label,r12(other),r12(b_lz-other),r12(ratio(b_lz,other
  )),r12(other-b_lz),r12(ratio(other,b_lz)))for label,other in
  hT)
 elems=core["elements"];counts=core["counts"];nQ=counts.get("literal",0)
 rep_n=0;k7=0;s3=nQ;hL=core["archive_blocks"]
 fj=core["extra_n"];rJ=core["chunks"]
 def oB(vals):
  return(r12(sr(vals)),r12(n5(vals)),min(vals)if vals else 0,
   max(vals)if vals else 0,r12(sF(vals)))
 def ng(vals):
  cnts=Counter(vals)
  return tuple((x,cnts[x],r12(ratio(cnts[x],len(vals))))for x in sorted(
   cnts))
 def kQ(pairs):
  tot=sum(c for _lab,c in pairs)
  return tuple((lab,c,r12(ratio(c,tot)))for lab,c in pairs)
 lit_freq=core["lit_freq"];qi=[(x,lit_freq.get(x,0))for x in core["distinct"]]
 sh=sorted(qi,key=lambda r:(-r[1],repr(r[0])))[:10]
 lI=sorted(qi,key=lambda r:(r[1],repr(r[0])))[:10]
 width_v=mZ(v)if v>1 else 0;header=core["header"];payload=core["payload"]
 split=core["split"]
 mm=tuple((label,bits,r12(ratio(bits,b_lz)))for label,bits in((
  "header",split["header"]),("header_crlf",split["header_crlf"]),(
  "y_chars",split["y_chars"]),("pentaicosary_digit_chars",split[
  "pentaicosary_digit_chars"]),("backslash_chars",split["backslash_chars"
  ]),("icositetradary_digit_chars",split["icositetradary_digit_chars"]),(
  "x_chars",split["x_chars"]),("octal_digit_chars",split[
  "octal_digit_chars"]),("hex_digit_chars",split["hex_digit_chars"]),(
  "other_body_chars",split["other_body_chars"]),("line_crlfs",split[
  "line_crlfs"]),("final_crlf",split["final_crlf"]),("footer",split[
  "footer"]),("footer_crlf",split["footer_crlf"]),))
 sV=tuple((label,r12(other),r12(other-b_lz),r12(ratio(other,b_lz)))
  for label,other in(("fixed_length",float(n*width_v)),("stored",float(8+
  8*n)),("byte_8n",float(8*n))))
 ml_vals=core["ml_vals"];of_vals=core["of_vals"];i1=[e[6]for e in elems]
 gc=(core["total"],r12(per_token),r12(ratio(payload,n)),r12(
  per_token-h_bits),r12(ratio(per_token,h_bits)),r12(ratio(h_bits,
  per_token)),r12(b_lz-sf),header,payload,r12(ratio(header,b_lz)),
  r12(ratio(payload,b_lz)),s3,nQ,rep_n,k7,rJ,
  hL,fj,n,r12(ratio(s3,n)),r12(ratio(n,n)),r12
  (ratio(rep_n+k7,s3)),oB(ml_vals),oB(of_vals)
  ,oB(i1),ng(ml_vals),ng(of_vals),ng
  (core["rep_slots"]),ng([e[2]for e in elems]),mm,(core[
  "wlit"],core["chunk_size"],core["window"]),(rJ,hL,
  fj),(s3,rJ,n),tuple(sh),tuple(lI),(
  core["decode_ok"],core["covered"],core["consumed"],core["trailing"]),
  sV,kQ((("ml_2",sum(1 for x in ml_vals if x==2)),("ml_3",
  sum(1 for x in ml_vals if x==3)),("ml_4_6",sum(1 for x in ml_vals if 4
  <=x<=6)),("ml_7_12",sum(1 for x in ml_vals if 7<=x<=12)),("ml_13_32",
  sum(1 for x in ml_vals if 13<=x<=32)),("ml_33_plus",sum(1 for x in
  ml_vals if x>=33)))),kQ((("of_1",sum(1 for x in of_vals if x==1
  )),("of_2",sum(1 for x in of_vals if x==2)),("of_3_4",sum(1 for x in
  of_vals if 3<=x<=4)),("of_5_8",sum(1 for x in of_vals if 5<=x<=8)),(
  "of_9_32",sum(1 for x in of_vals if 9<=x<=32)),("of_33_plus",sum(1 for
  x in of_vals if x>=33)))),tuple((lab,c,r12(ratio(c,tot)))for lab,c,tot
  in(("entry",rJ,rJ),("header_block",hL,rJ),(
  "extra_block",fj,rJ),("token",s3,s3),(
  "literal",nQ,s3),("rep_match",rep_n,s3),(
  "explicit_match",k7,s3),("match",rep_n+k7,s3)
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
 j1=(list(elems[:10]),list(elems[max(0,len(elems)-10):]))
 ks=sorted({k for k in(1,2,4,8,16,32,64,128,256)if k<=n}|({n}if n else
  set()))
 jH,prev=[],None
 for k in ks:
  pc=cQ(ids[:k]);pay_k=pc["total"];elem_k=len(pc["elements"])
  vals=(float(pay_k),ratio(pay_k,k),ratio(pay_k,k))
  if prev is None:
   rS=(0.0,)*6
  else:
   rS=(r12(vals[0]-prev[0]),r12(ratio(vals[0],prev[0])),r12(vals[1]-
    prev[1]),r12(ratio(vals[1],prev[1])),r12(vals[2]-prev[2]),r12(ratio(
    vals[2],prev[2])))
  jH.append((k,elem_k,pay_k,r12(vals[1]),r12(vals[2]))+rS);prev=vals
 cj=(gc,i3,j1,tuple(
  jH))
 primary=per_token
 def j2(label,seq=None,**kw):
  if seq is None:
   seq=ids
  seq=list(seq);c=cQ(seq,**kw);bpt=ratio(c["total"],len(seq))
  return(label,c["total"],r12(bpt),c["header"],c["payload"],len(c[
   "elements"]),c["counts"].get("rep_match",0)+c["counts"].get(
   "explicit_match",0),c["counts"].get("uncompressed_chunk",0),r12(bpt-
   per_token),r12(ratio(bpt,per_token)),c["decode_ok"])
 hapax={x for x,f in freq.items()if f==1};dis={x for x,f in freq.items()if f<2}
 def kJ(cap_k):
  seen=Counter();out=[]
  for x in ids:
   seen[x]+=1;out.append(x if seen[x]<=cap_k else"__overflow__")
  return out
 ig=[j2("line_76",line_size=76),j2("line_72",
  line_size=72),j2("no_wrapping",line_size=0),j2(
  "escape_boundary_60",alphabet_mode="boundary",line_size=60),j2
  ("minimal_pentaicosary",alphabet_mode="minimal"),j2(
  "icositetradary_escape",alphabet_mode="icositetresc"),j2(
  "icositridary_escape",alphabet_mode="icositriesc"),j2(
  "icosididary_escape",alphabet_mode="icosididesc"),j2(
  "icosihenary_escape",alphabet_mode="icosihenesc"),j2(
  "icosary_escape",alphabet_mode="icosaesc"),j2(
  "enneadecary_escape",alphabet_mode="enneaesc"),j2(
  "octodecary_escape",alphabet_mode="octaesc"),j2(
  "heptadecary_escape",alphabet_mode="heptaesc"),j2(
  "hexadecary_escape",alphabet_mode="hexaesc"),j2(
  "pentadecary_escape",alphabet_mode="pentaesc"),j2(
  "tetradecary_escape",alphabet_mode="tetraesc"),j2(
  "tridecary_escape",alphabet_mode="triesc"),j2(
  "duodecary_escape",alphabet_mode="duoesc"),j2(
  "undecary_escape",alphabet_mode="unesc"),j2("nonary_escape",
  alphabet_mode="nonesc"),j2("octonary_escape",alphabet_mode=
  "octesc"),j2("septenary_escape",alphabet_mode="septesc"),
  j2("senary_escape",alphabet_mode="senesc"),j2(
  "quinary_escape",alphabet_mode="quinesc"),j2(
  "quaternary_escape",alphabet_mode="quatesc"),j2(
  "ternary_escape",alphabet_mode="ternesc"),j2("decimal_escape",
  alphabet_mode="descesc"),j2("decimal_entity",alphabet_mode=
  "dent"),j2("binary_escape",alphabet_mode="binesc"),j2
  ("hex_escape",alphabet_mode="hexesc"),j2("octal_escape",
  alphabet_mode="octalesc"),j2("shell_escape",alphabet_mode=
  "shellesc"),j2("regex_escape",alphabet_mode="regexesc"),
  j2("js_escape",alphabet_mode="jsesc"),j2("css_escape"
  ,alphabet_mode="cssesc"),j2("html_entity",alphabet_mode="hent"
  ),j2("chr_printable",alphabet_mode="chrprint"),j2(
  "checksum_double_sha256",alphabet_mode="check"),j2("lf",
  line_mode="lf"),j2("longer_label",label_mode="longer"),
  j2("no_header_footer",container_mode="no_header_footer"),
  j2("header_footer_excluded",container_mode=
  "header_footer_excluded"),j2("crlfs_excluded",container_mode=
  "crlfs_excluded"),j2("container_excluded",container_mode=
  "data_only"),j2("data_8bit",data_mode="byte8"),j2(
  "data_utf8_newline",data_mode="utf8"),j2("data_dictionary",
  data_mode="dictionary"),j2("reversed",list(reversed(ids))),
  j2("hapax_merged",["__hapax__"if x in hapax else x for x in
  ids]),j2("hapax_removed",[x for x in ids if x not in hapax]),
  j2("dis_merged",["__dis__"if x in dis else x for x in ids])]
 for cap_k in(2,3,5):
  ig.append(j2(f"cap_{cap_k}_overflow",kJ(
   cap_k)))
 half=n//2
 sA=[j2("first_half",ids[:half]),j2("second_half",
  ids[half:]),j2("even_positions",ids[1::2]),j2(
  "odd_positions",ids[0::2])]
 if hapax:
  nj=gO(hapax)[0];pR=[x for x in ids if x!=nj]
 else:
  pR=list(ids)
 rU=[]
 for x in ids:
  rU.append(x)
  if x in hapax:
   rU.append(x)
 jR=[j2("drop_one_hapax_type",pR),j2(
  "duplicate_hapax",rU)]
 variants=(tuple(ig),tuple(sA),tuple(jR))
 sgt=sX(freq)if n else{"h":0.0,"p0":0.0}
 q9=(sgt["h"]-sgt["p0"]*math.log(sgt["p0"]/v1)if sgt["p0"]>0 and v1
  >0 else sgt["h"])
 sb_h=mf(freq)[0];katz_h=hF(freq)[0];jm_h=k3(jm_qs(freqs))
 kn_h,mkn_h,_=lF(freq);wb_h,oO,_=mB(freq)
 r0,q1,sd_b=dZ(ids);huff_l=ratio(lA,n)
 ow=ratio(gi,n);r4=float(mZ(v))if v>1 else 0.0
 iF=(fJ(ids,0.5)[0]/n if n else 0.0);lz_pt=ratio(qo,n)
 lz_c=len(lL(ids)["phrases"]);sl=lz_c*math.log2(n)/n if n>1 else 0.0
 ln2=math.log(2);ppm_pt=ratio(ppm["total_bits"],n)
 sG=ratio(sum(ppm["escape_counts"].values()),n)
 r0=[("pentaicosary",ratio(b_lz,n)*ln2),("icositetradary",ratio(
  bI,n)*ln2),("icositridary",ratio(cg,n
  )*ln2),("icosididary",ratio(cL,n)*ln2),("icosihenary",
  ratio(cM,n)*ln2),("icosary",ratio(f2,n)*ln2),
  ("enneadecary",ratio(cD,n)*ln2),("octodecary",ratio(
  dq,n)*ln2),("heptadecary",ratio(cK,n)*ln2)
  ,("hexadecary",ratio(dl,n)*ln2),("pentadecary",ratio(
  cP,n)*ln2),("tetradecary",ratio(cT,n)*ln2
  ),("tridecary",ratio(em,n)*ln2),("duodecary",ratio(
  d7,n)*ln2),("undecary",ratio(fm,n)*ln2),(
  "nonary",ratio(hR,n)*ln2),("octonary",ratio(e8,n)
  *ln2),("septenary",ratio(el,n)*ln2),("senary",ratio(
  h4,n)*ln2),("quinary",ratio(gd,n)*ln2),(
  "quaternary",ratio(du,n)*ln2),("ternary",ratio(
  gl,n)*ln2),("decimal",ratio(fN,n)*ln2),("binary",
  ratio(hd,n)*ln2),("hex",ratio(nD,n)*ln2),("octal",
  ratio(jF,n)*ln2),("shell",ratio(jV,n)*ln2),("regex",
  ratio(jJ,n)*ln2),("js",ratio(qa,n)*ln2),("css",ratio(
  nc,n)*ln2),("hent",ratio(lz,n)*ln2),("uesc",ratio(
  ms,n)*ln2),("utf7",ratio(mz,n)*ln2),("puny",ratio(
  mb,n)*ln2),("pct",ratio(od,n)*ln2),("qp",ratio(qS,
  n)*ln2),("base91",ratio(g9,n)*ln2),("z85",ratio(oR,n)*
  ln2),("base45",ratio(g4,n)*ln2),("base62",ratio(g6,
  n)*ln2),("base58",ratio(g5,n)*ln2),("base85",ratio(
  g8,n)*ln2),("base16",ratio(g2,n)*ln2),("base32",
  ratio(g3,n)*ln2),("base64",ratio(g7,n)*ln2),("yenc"
  ,ratio(mD,n)*ln2),("xxe",ratio(oP,n)*ln2),("uue",ratio(
  oM,n)*ln2),("hqx",ratio(nF,n)*ln2),("hog",ratio(nE
  ,n)*ln2),("grp",ratio(nz,n)*ln2),("wad",ratio(oN,n)*ln2),
  ("pak",ratio(oc,n)*ln2),("zoo",ratio(oW,n)*ln2),("arc",
  ratio(mR,n)*ln2),("lha",ratio(nL,n)*ln2),("arj",ratio(
  mS,n)*ln2),("cab",ratio(mY,n)*ln2),("rar",ratio(on
  ,n)*ln2),("ar",ratio(pt,n)*ln2),("cpio",ratio(kV,n)*ln2),
  ("tar",ratio(oF,n)*ln2),("7z",ratio(h5,n)*ln2),("zip",
  ratio(oU,n)*ln2),("zlib",ratio(mE,n)*ln2),("gzip",ratio(
  lt,n)*ln2),("xz",ratio(rt,n)*ln2),("bzip2",ratio(
  i0,n)*ln2),("lzx",ratio(n0,n)*ln2),("lznt1",ratio(
  jB,n)*ln2),("lzrw",ratio(lP,n)*ln2),("lzjb",ratio(
  lM,n)*ln2),("lzf",ratio(nU,n)*ln2),("lzma",ratio(
  lN,n)*ln2),("lzo",ratio(nX,n)*ln2),("snappy",ratio(
  h8,n)*ln2),("lz4",ratio(nT,n)*ln2),("zstd",ratio(
  mF,n)*ln2),("brotli",ratio(hf,n)*ln2),("deflate",
  ratio(fO,n)*ln2),("lzss",ratio(lQ,n)*ln2),("lzw",
  ratio(qu(ids)["total"],n)*ln2),("lz77",ratio(lQ,n)*ln2),(
  "adaptive_huffman",ratio(fK(ids),n)*ln2),("elias_delta",
  ratio(rW["totals"]["delta"],n)*ln2),("elias_gamma",ratio(rW[
  "totals"]["gamma"],n)*ln2),("elias_omega",ratio(rW["totals"][
  "omega"],n)*ln2),("package_merge",ratio(pm_c["total"],n)*ln2),(
  "package_merge_l",10.0 if n else 0.0),("golomb",ratio(gol["total"],n)*
  ln2),("golomb_m",float(gol["m"])if n else 0.0),("tans",ratio(tans_c[
  "total_bits"],n)*ln2),("tans_e",float(tans_c["e"])if n else 0.0),(
  "rans",ratio(rans_c["total_bits"],n)*ln2),("rans_e",float(rans_c["e"])
  if n else 0.0),("dmc",ratio(dmc["total_bits"],n)*ln2),("dmc_states",
  float(len(dmc["states"]))if n else 0.0),("repair",rep["per_token"]*ln2)
  ,("repair_g_over_n",rep["g_over_n"]),("ctw",ratio(ctw["total_bits"],n)*
  ln2),("ppm",ppm_pt*ln2),("ppm_escapes_per_token",sG),("bwt_mtf",
  bwt["per_token"]*ln2),("bwt_run_count_share",ratio(bwt["run_count"],bwt
  ["m"])),("lz78",lz_pt*ln2),("lz78_normalized_complexity",sl),(
  "huffman",huff_l*ln2),("shannon_length",ow*ln2),("fixed_length",
  r4*ln2),("arithmetic_ideal",h_bits*ln2),("arithmetic_terminated",
  ratio(sf+2,n)*ln2 if n else 0.0),("adaptive_arithmetic_alpha_0p5",
  iF*ln2),("simple_good_turing",sgt["h"]),(
  "simple_good_turing_full",q9),("stupid_backoff",sb_h),(
  "katz_backoff",katz_h),("jelinek_mercer",jm_h),("kneser_ney",kn_h),(
  "modified_kneser_ney",mkn_h),("witten_bell",wb_h),("witten_bell_full",
  oO),("perks",ht(freqs,ratio(1,v))[0]),("laplace",
  ht(freqs,1.0)[0]),("jeffreys",ht(freqs,0.5)[0]),(
  "wolpert_wolf",ht(freqs,1/math.sqrt(n)if n else 0.0)[0]),(
  "nsb",sy(freqs)["primary"])]+r0
 mc={"package_merge_l","golomb_m","tans_e","rans_e","simpson",
  "gini_simpson","berger_parker","lz78_normalized_complexity",
  "bwt_run_count_share","ppm_escapes_per_token","repair_g_over_n",
  "dmc_states"}
 sW=sd_b/ln2;entropy_comp=[]
 for label,val in r0:
  val_b=val if label in mc else val/ln2
  entropy_comp.append((label,r12(val_b),r12(val_b-h_bits),r12(ratio(val_b
   ,h_bits)),r12(val_b-per_token),r12(ratio(val_b,per_token)),r12(ratio(
   val_b-h_bits,sW)),r12(ratio(val_b-per_token,sW))))
 exp_h=math.exp(h)if n else 0.0;two_lz=2.0**min(per_token,1000.0)if n else 0.0
 richness_comp=[(label,r12(val),r12(val-exp_h),r12(ratio(val,exp_h)),r12(
  val-two_lz),r12(ratio(val,two_lz)))for label,val in q1]
 shares=(r12(ratio(v1,v)),r12(ratio(v2,v)),r12(ratio(v-v1,v)),r12(ratio(
  v1,n)),r12(ratio(2*v2,n)))
 first_pos={}
 for _i,_x in enumerate(ids,1):
  first_pos.setdefault(_x,_i)
 spectrum=[];pL=nd=rP=cum_lz=0.0
 for k in range(1,11):
  group=[x for x in freq if freq[x]==k];count=len(group);pL+=ratio(count,v)
  nd+=ratio(k*count,n)
  nx=(count*(k/n)*(-math.log(k/n))/h if n and h>0 else 0.0);rP+=nx
  idx=[i for i,x in enumerate(ids)if freq[x]==k]
  qn=ratio(sum(occ_lengths[i]for i in idx),b_lz);cum_lz+=qn
  spectrum.append((k,count,r12(ratio(count,v)),r12(ratio(k*count,n)),r12(
   pL),r12(nd),r12(nx),r12(rP),r12(qn),r12
   (cum_lz),r12(sr([occ_lengths[i]for i in idx])),r12(sr([
   first_pos[x]for x in group]))))
 gt=[x for x in freq if freq[x]>10]
 gt_ent=sum((freq[x]/n)*(-math.log(freq[x]/n))/h for x in gt)if n and h>0 else 0.0
 gt_idx=[i for i,x in enumerate(ids)if freq[x]>10]
 gt_lz=ratio(sum(occ_lengths[i]for i in gt_idx),b_lz)
 spectrum.append(("gt10",len(gt),r12(ratio(len(gt),v)),r12(ratio(sum(freq
  [x]for x in gt),n)),r12(ratio(v,v)),r12(ratio(n,n)),r12(gt_ent),r12(
  rP+gt_ent),r12(gt_lz),r12(cum_lz+gt_lz),r12(sr([occ_lengths[i
  ]for i in gt_idx])),r12(sr([first_pos[x]for x in gt]))))
 m9=(h_bits,per_token)
 hu=gO(x for x,f in freq.items()if f>=3);per_id=[]
 sL,sK={},{}
 for ident in hu:
  f=freq[ident];p=ratio(f,n);ou= -math.log2(p)if p>0 else 0.0
  term= -p*math.log(p)if p>0 else 0.0;sB=list(ids);sB.remove(ident)
  rm=[x for x in ids if x!=ident]
  def leave(seq):
   q7=jm(seq)
   hb=(dt(q7)/math.log(2)if seq else 0.0)
   vals=(hb,ratio(cQ(seq)["total"],len(seq)))
   out=[r12(x)for x in vals]
   for val,base in zip(vals,m9):
    out.append(r12(val-base));out.append(r12(ratio(val,base)))
   return tuple(out),vals
  occ,qH=leave(sB);typ,rl=leave(rm)
  sL[ident]=rl[1]-m9[1];sK[ident]=qH[1]-m9[1]
  kD=sum(occ_lengths[i]for i,x in enumerate(ids)if x==ident)
  per_id.append((ident,f,r12(p),r12(ou),r12(term),r12(ratio(term,h
   )),core["covering_counts"].get(ident,0),core["covered_counts"].get(
   ident,0),r12(kD),r12(ratio(kD,b_lz)))+occ+typ)
 if hu:
  mU=[lambda d:d< -0.1,lambda d:-0.1<=d< -0.01,lambda d:-0.01<=d<0
   ,lambda d:0<=d<0.01,lambda d:0.01<=d<0.1,lambda d:d>=0.1]
  rF=[gO(x for x in hu if test(sL[x]))for
   test in mU]
  nm=sorted(hu,key=lambda x:(-freq[x],repr(x)))
  pS=sorted(hu,key=lambda x:(freq[x],repr(x)))
  def entry(x):
   p=ratio(freq[x],n)
   return(x,freq[x],r12(-math.log2(p))if p>0 else 0.0,r12(sum(occ_lengths
    [i]for i,y in enumerate(ids)if y==x)),r12(sL[x]),r12(sK[x])
    )
  eligible=(len(hu),stats4([sL[x]for x in hu]),
   stats4([sK[x]for x in hu]),[(len(bd),bd)for bd in
   rF],[entry(x)for x in nm[:10]],[entry(x)for x in pS[
   :10]],per_id)
 else:
  eligible=(0,(0.0,)*4,(0.0,)*4,[(0,[])]*6,[],[],[])
 if n and v:
  vals=list(freq.values())
  summary=[r12(v/n),r12(n/v),r12(n5(vals)),r12(sF(vals))]
  bands={"above_mean":gO(x for x,f in freq.items()if f*v>n),
   "at_mean":gO(x for x,f in freq.items()if f*v==n),
   "below_mean":gO(x for x,f in freq.items()if f*v<n)}
 else:
  summary=[0.0,0.0,0.0,0.0];bands={"above_mean":[],"at_mean":[],"below_mean":[]}
 return{"plugin":plugin,"pentaicosary":cj,"primary":r12(
  primary),"variants":variants,"entropy_comp":entropy_comp,
  "richness_comp":richness_comp,"shares":shares,"spectrum":spectrum,
  "eligible":eligible,"summary":summary,"bands":bands}
def mr(ids):
 freq=jm(ids);n=len(ids)
 if not n:
  return[0.0,0.0,0.0]
 desc=sorted(freq.values(),reverse=True)
 return[r12(sum(desc[:min(k,len(desc))])/n)for k in(1,5,10)]
def nh():
 return[p.read_text(errors="replace")for p in sorted(REPO.rglob("*.md"))]
def i7():
 out=[]
 for text in nh():
  out+=re.findall(r"analyze_results identifier-pentaicosary-escape",text,
   flags=re.IGNORECASE)
 return out
def d6():
 return sum(len(re.findall(r"identifier-pentaicosary-escape",t,flags=re.
  IGNORECASE))for t in nh())
def test_analyze_results_identifier_pentaicosary_escape_total():
 ids=cO();assert len(ids)==EXPECTED_TOTAL
 assert len(set(ids))==EXPECTED_DISTINCT
def test_analyze_results_identifier_pentaicosary_escape_maximum():
 ids=cO()
 assert max(jm(ids).values())==EXPECTED_MAX_FREQUENCY
 assert g1(ids,EXPECTED_MAX_FREQUENCY)==EXPECTED_MAX_SORTED
def test_analyze_results_identifier_pentaicosary_escape_minimum():
 ids=cO()
 assert min(jm(ids).values())==EXPECTED_MIN_FREQUENCY
 assert g1(ids,EXPECTED_MIN_FREQUENCY)==EXPECTED_MIN_SORTED
def test_analyze_results_identifier_pentaicosary_escape_plugin():
 sI=bJ(cO())
 assert sI["plugin"]==EXPECTED_PLUGIN;h=EXPECTED_PLUGIN[0]
 assert abs(EXPECTED_PLUGIN[1]-h/math.log(2))<1e-9
 assert abs(EXPECTED_PLUGIN[3]-math.exp(h))<1e-9
def test_analyze_results_identifier_pentaicosary_escape_primary():
 sI=bJ(cO())
 assert sI["pentaicosary"]==EXPECTED_PENTAICOSARY
 assert sI["primary"]==EXPECTED_PRIMARY;prim=EXPECTED_PENTAICOSARY[0]
 assert abs(prim[1]-EXPECTED_PRIMARY)<1e-9
 assert abs(prim[1]-prim[0]/EXPECTED_TOTAL)<1e-9;assert prim[7]+prim[8]==prim[0]
 assert abs(prim[9]+prim[10]-1.0)<1e-9
 assert abs(prim[3]-(prim[1]-EXPECTED_PLUGIN[1]))<1e-9
 assert prim[12]+prim[13]+prim[14]==prim[11];assert prim[15]==1 and prim[17]==0
 assert prim[18]==EXPECTED_TOTAL;assert sum(r[1]for r in prim[25])==prim[13]+prim[14]
 assert sum(r[1]for r in prim[26])==prim[13]+prim[14]
 assert sum(r[1]for r in prim[27])==prim[13]
 assert sum(r[1]for r in prim[29])==prim[0]
 assert[r[0]for r in prim[29]]==["header","header_crlf","y_chars",
  "pentaicosary_digit_chars","backslash_chars",
  "icositetradary_digit_chars","x_chars","octal_digit_chars",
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
 assert sum(prim[42][22][17][1])==2*prim[42][23];assert len(prim[42][22][17][1])==25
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
 assert prim[42][39]==(0,11,0);assert len(EXPECTED_PENTAICOSARY[1])==104
 assert EXPECTED_PENTAICOSARY[1][0][0]=="pentaicosary"
 assert EXPECTED_PENTAICOSARY[1][1][0]=="icositetradary"
 assert EXPECTED_PENTAICOSARY[1][2][0]=="icositridary"
 assert EXPECTED_PENTAICOSARY[1][3][0]=="icosididary"
 assert EXPECTED_PENTAICOSARY[1][4][0]=="icosihenary"
 assert EXPECTED_PENTAICOSARY[1][5][0]=="icosary"
 assert EXPECTED_PENTAICOSARY[1][6][0]=="enneadecary"
 assert EXPECTED_PENTAICOSARY[1][7][0]=="octodecary"
 assert EXPECTED_PENTAICOSARY[1][8][0]=="heptadecary"
 assert EXPECTED_PENTAICOSARY[1][9][0]=="hexadecary"
 assert EXPECTED_PENTAICOSARY[1][10][0]=="pentadecary"
 assert EXPECTED_PENTAICOSARY[1][11][0]=="tetradecary"
 assert EXPECTED_PENTAICOSARY[1][12][0]=="tridecary"
 assert EXPECTED_PENTAICOSARY[1][13][0]=="duodecary"
 assert EXPECTED_PENTAICOSARY[1][14][0]=="undecary"
 assert EXPECTED_PENTAICOSARY[1][15][0]=="nonary"
 assert EXPECTED_PENTAICOSARY[1][16][0]=="octonary"
 assert EXPECTED_PENTAICOSARY[1][17][0]=="septenary"
 assert EXPECTED_PENTAICOSARY[1][18][0]=="senary"
 assert EXPECTED_PENTAICOSARY[1][19][0]=="quinary"
 assert EXPECTED_PENTAICOSARY[1][20][0]=="quaternary"
 assert EXPECTED_PENTAICOSARY[1][21][0]=="ternary"
 assert EXPECTED_PENTAICOSARY[1][22][0]=="decimal"
 assert EXPECTED_PENTAICOSARY[1][23][0]=="binary"
 assert EXPECTED_PENTAICOSARY[1][24][0]=="hex"
 assert EXPECTED_PENTAICOSARY[1][25][0]=="octal"
 assert EXPECTED_PENTAICOSARY[1][26][0]=="shell"
 assert EXPECTED_PENTAICOSARY[1][27][0]=="regex"
 assert EXPECTED_PENTAICOSARY[1][28][0]=="js"
 assert EXPECTED_PENTAICOSARY[1][29][0]=="css"
 assert EXPECTED_PENTAICOSARY[1][30][0]=="hent"
 assert EXPECTED_PENTAICOSARY[1][31][0]=="uesc"
 assert EXPECTED_PENTAICOSARY[1][32][0]=="utf7"
 assert EXPECTED_PENTAICOSARY[1][33][0]=="puny"
 assert EXPECTED_PENTAICOSARY[1][34][0]=="pct"
 assert EXPECTED_PENTAICOSARY[1][35][0]=="qp"
 assert EXPECTED_PENTAICOSARY[1][36][0]=="base91"
 assert EXPECTED_PENTAICOSARY[1][37][0]=="z85"
 assert EXPECTED_PENTAICOSARY[1][38][0]=="base45"
 assert EXPECTED_PENTAICOSARY[1][39][0]=="base62"
 assert EXPECTED_PENTAICOSARY[1][40][0]=="base58"
 assert EXPECTED_PENTAICOSARY[1][41][0]=="base85"
 assert EXPECTED_PENTAICOSARY[1][42][0]=="base16"
 assert EXPECTED_PENTAICOSARY[1][43][0]=="base32"
 assert EXPECTED_PENTAICOSARY[1][44][0]=="base64"
 assert EXPECTED_PENTAICOSARY[1][45][0]=="yenc"
 assert EXPECTED_PENTAICOSARY[1][46][0]=="xxe"
 assert EXPECTED_PENTAICOSARY[1][47][0]=="uue"
 assert EXPECTED_PENTAICOSARY[1][48][0]=="hqx"
 assert EXPECTED_PENTAICOSARY[1][49][0]=="hog"
 assert EXPECTED_PENTAICOSARY[1][50][0]=="grp"
 assert EXPECTED_PENTAICOSARY[1][51][0]=="wad"
 assert EXPECTED_PENTAICOSARY[1][52][0]=="pak"
 assert EXPECTED_PENTAICOSARY[1][53][0]=="zoo"
 assert EXPECTED_PENTAICOSARY[1][54][0]=="arc"
 assert EXPECTED_PENTAICOSARY[1][55][0]=="lha"
 assert EXPECTED_PENTAICOSARY[1][56][0]=="arj"
 assert EXPECTED_PENTAICOSARY[1][57][0]=="cab"
 assert EXPECTED_PENTAICOSARY[1][58][0]=="rar"
 assert EXPECTED_PENTAICOSARY[1][59][0]=="ar"
 assert EXPECTED_PENTAICOSARY[1][60][0]=="cpio"
 assert EXPECTED_PENTAICOSARY[1][61][0]=="tar"
 assert EXPECTED_PENTAICOSARY[1][62][0]=="7z"
 assert EXPECTED_PENTAICOSARY[1][63][0]=="zip"
 assert EXPECTED_PENTAICOSARY[1][64][0]=="zlib"
 assert EXPECTED_PENTAICOSARY[1][65][0]=="gzip";assert prim[42][22][7][0]=="y_count"
 assert prim[42][22][8][0]=="pentaicosary_digit_count"
 assert prim[42][22][9][0]=="backslase_count"
 assert prim[42][22][10][0]=="icositetradary_digit_count"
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
 assert EXPECTED_PENTAICOSARY[1][66][0]=="xz"
 for row in EXPECTED_PENTAICOSARY[1]:
  assert abs(row[2]-(prim[0]-row[1]))<1e-9;assert abs(row[4]-(row[1]-prim[0]))<1e-9
 token=EXPECTED_PENTAICOSARY[2];assert len(token[0])==min(10,prim[11]+prim[17])
 assert len(token[1])==min(10,prim[11]+prim[17])
 for elem in token[0]+token[1]:
  assert elem[2]in("literal","rep_match","explicit_match","uncompressed")
  assert elem[6]>0
  if elem[2]=="literal":
   assert elem[4]==1
  elif elem[2]in("rep_match","explicit_match"):
   assert elem[4]>=2;assert elem[5]>=1
def test_analyze_results_identifier_pentaicosary_escape_prefix():
 rows=EXPECTED_PENTAICOSARY[3];prim=EXPECTED_PENTAICOSARY[0]
 assert rows[-1][0]==EXPECTED_TOTAL;assert rows[-1][2]==prim[0]
 for row in rows:
  assert abs(row[3]-row[2]/row[0])<1e-9;assert abs(row[4]-row[2]/row[0])<1e-9
def test_analyze_results_identifier_pentaicosary_escape_variants():
 sI=bJ(cO())
 assert sI["variants"]==EXPECTED_VARIANTS;rows=EXPECTED_VARIANTS[0]
 assert len(rows)==54
 for row in rows:
  assert row[3]+row[4]==row[1];assert row[5]>=row[7]
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
  assert row[10]is True or(row[0]=="data_8bit"and EXPECTED_DISTINCT>256),row[
   0]
def test_analyze_results_identifier_pentaicosary_escape_nv_sens():
 nv=EXPECTED_VARIANTS[1]
 assert[r[0]for r in nv]==["first_half","second_half","even_positions",
  "odd_positions"]
 for row in nv:
  assert row[3]+row[4]==row[1];assert row[10]is True
  assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
 sens=EXPECTED_VARIANTS[2];assert len(sens)==2
 for row in sens:
  assert row[10]is True;assert abs(row[8]-(row[2]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_pentaicosary_escape_comp():
 sI=bJ(cO())
 assert sI["entropy_comp"]==EXPECTED_ENTROPY_COMP
 assert len(EXPECTED_ENTROPY_COMP)==137
 assert[r[0]for r in EXPECTED_ENTROPY_COMP[:6]]==["pentaicosary",
  "icositetradary","icositridary","icosididary","icosihenary","icosary"]
 for row in EXPECTED_ENTROPY_COMP:
  assert abs(row[2]-(row[1]-EXPECTED_PLUGIN[1]))<1e-9
  assert abs(row[4]-(row[1]-EXPECTED_PRIMARY))<1e-9
 assert sI["richness_comp"]==EXPECTED_RICHNESS_COMP
 assert len(EXPECTED_RICHNESS_COMP)==14;assert sI["shares"]==EXPECTED_SHARES
 assert abs(EXPECTED_RICHNESS_COMP[-1][1]-EXPECTED_DISTINCT/
  EXPECTED_TOTAL)<1e-9
def test_analyze_results_identifier_pentaicosary_escape_spectrum():
 sI=bJ(cO())
 assert sI["spectrum"]==EXPECTED_SPECTRUM
 assert[r[0]for r in EXPECTED_SPECTRUM]==list(range(1,11))+["gt10"]
 assert sum(r[1]for r in EXPECTED_SPECTRUM)==EXPECTED_DISTINCT
 assert EXPECTED_SPECTRUM[-1][4]==1.0;assert EXPECTED_SPECTRUM[-1][5]==1.0
 assert EXPECTED_SPECTRUM[-1][9]==1.0
def test_analyze_results_identifier_pentaicosary_escape_eligible():
 sI=bJ(cO())
 assert sI["eligible"]==EXPECTED_ELIGIBLE
def test_analyze_results_identifier_pentaicosary_escape_elig_ids():
 px=[]
 for count,band in EXPECTED_ELIGIBLE[3]:
  assert count==len(band);assert band==sorted(band);px+=band
 assert len(EXPECTED_ELIGIBLE[3])==6;assert len(px)==EXPECTED_ELIGIBLE[0]
 assert len(set(px))==len(px);per_id=EXPECTED_ELIGIBLE[6]
 assert[e[0]for e in per_id]==sorted(px);assert all(e[1]>=3 for e in per_id)
 for entry in per_id:
  assert len(entry)==22;assert abs(entry[2]-entry[1]/EXPECTED_TOTAL)<1e-9
  assert abs(entry[3]+math.log2(entry[2]))<1e-9;assert entry[6]>=1
  assert entry[7]<=entry[1];assert entry[8]>=0.0;assert 0.0<=entry[9]<=1.0
  assert abs(entry[14]-(entry[11]-EXPECTED_PRIMARY))<1e-9
  assert abs(entry[20]-(entry[17]-EXPECTED_PRIMARY))<1e-9
def test_analyze_results_identifier_pentaicosary_escape_elig_order():
 top_f=[e[1]for e in EXPECTED_ELIGIBLE[4]]
 pz=[e[1]for e in EXPECTED_ELIGIBLE[5]]
 assert top_f==sorted(top_f,reverse=True);assert pz==sorted(pz)
 for stats in EXPECTED_ELIGIBLE[1:3]:
  assert stats[2]<=stats[1]<=stats[3];assert stats[2]<=stats[0]<=stats[3]
def test_analyze_results_identifier_pentaicosary_escape_summary():
 sI=bJ(cO())
 assert sI["summary"]==EXPECTED_SUMMARY
 assert abs(EXPECTED_SUMMARY[0]-EXPECTED_DISTINCT/EXPECTED_TOTAL)<1e-9
 assert abs(EXPECTED_SUMMARY[1]-EXPECTED_TOTAL/EXPECTED_DISTINCT)<1e-9
def test_analyze_results_identifier_pentaicosary_escape_bands():
 sI=bJ(cO())
 assert sI["bands"]==EXPECTED_BANDS
 counts={k:len(v)for k,v in EXPECTED_BANDS.items()}
 assert counts==EXPECTED_BAND_COUNTS;assert sum(counts.values())==EXPECTED_DISTINCT
def test_analyze_results_identifier_pentaicosary_escape_top_shares():
 ids=cO();assert mr(ids)==EXPECTED_TOP_SHARES
 assert EXPECTED_TOP_SHARES[0]<=EXPECTED_TOP_SHARES[1]
 assert EXPECTED_TOP_SHARES[1]<=EXPECTED_TOP_SHARES[2]
def test_analyze_results_identifier_pentaicosary_escape_top10():
 freq=jm(cO())
 ranked=sorted(freq.items(),key=lambda kv:(-kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_TOP10
def test_analyze_results_identifier_pentaicosary_escape_bottom10():
 freq=jm(cO())
 ranked=sorted(freq.items(),key=lambda kv:(kv[1],kv[0]))
 assert[(i+1,ident,f)for i,(ident,f)in enumerate(ranked[:10])]==EXPECTED_BOTTOM10
def test_analyze_results_identifier_pentaicosary_escape_dist():
 freq=jm(cO())
 dist=dict(sorted(Counter(freq.values()).items()));assert dist==EXPECTED_FOF
 assert sum(dist.values())==EXPECTED_DISTINCT
 assert sum(f*c for f,c in dist.items())==EXPECTED_TOTAL
def test_analyze_results_identifier_pentaicosary_escape_probes():
 gamma=0.5772156649015328606;assert abs(rT(1)+gamma)<1e-9
 assert abs(rk(1)-math.pi**2/6)<1e-9;assert e5(5)=="00101"
 assert e1(5)=="01101";assert e9(4)=="101000"
 assert b2(1)==[0];assert b2(2)==[1]
 assert b2(3)==[0,0];assert b2(4)==[1,0]
 assert dW(0)==8
 assert bC(b"","primary",64,b"\r\n")==(b"",0,(0,0,0,0,0
  ,0,0,-1,0,0,0,0.0,0,(0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0)
  ,0,0),[])
 assert bC(b"\x00","primary",64,b"\r\n")[0]==b"\\y00"
 assert bC(b"Hello","primary",64,b"\r\n")[0]==b"\\y2M\\y41\\y48"b"\\y48\\y4B"
 assert bC(b"\x00\xff","primary",64,b"\r\n")[0]==b"\\y00\\yA5"
 assert bC(b"\x00\x01\x0a\xff","minimal",64,b"\r\n")[0]\
  ==b"\\y0\\y1\\yA\\yA5"
 assert bC(b"\x00\xff","icositetresc",64,b"\r\n")[0]==b"\\k00\\kAF"
 assert a1(b"\\k00\\kAF\r\n","icositetresc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert a1(b"\\kB0\r\n","icositetresc",64,b"\r\n",
  [4])is None
 assert bC(b"\x00\xff","icositriesc",64,b"\r\n")[0]==b"\\g00\\gB2"
 assert a1(b"\\g00\\gB2\r\n","icositriesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert a1(b"\\gB3\r\n","icositriesc",64,b"\r\n",[
  4])is None
 assert bC(b"\x00\xff","icosididesc",64,b"\r\n")[0]==b"\\v00\\vBD"
 assert a1(b"\\v00\\vBD\r\n","icosididesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert a1(b"\\vBE\r\n","icosididesc",64,b"\r\n",[
  4])is None
 assert bC(b"\x00\xff","icosihenesc",64,b"\r\n")[0]==b"\\w00\\wC3"
 assert a1(b"\\w00\\wC3\r\n","icosihenesc",64,
  b"\r\n",[8])==b"\x00\xff"
 assert a1(b"\\wC4\r\n","icosihenesc",64,b"\r\n",[
  4])is None
 assert bC(b"\x00\xff","icosaesc",64,b"\r\n")[0]==b"\\i00\\iCF"
 assert a1(b"\\i00\\iCF\r\n","icosaesc",64,b"\r\n"
  ,[8])==b"\x00\xff"
 assert a1(b"\\iCG\r\n","icosaesc",64,b"\r\n",[4])is None
 assert bC(b"\x00\xff","enneaesc",64,b"\r\n")[0]==b"\\n00\\nD8"
 assert a1(b"\\n00\\nD8\r\n","enneaesc",64,b"\r\n"
  ,[8])==b"\x00\xff"
 assert a1(b"\\nD9\r\n","enneaesc",64,b"\r\n",[4])is None
 assert bC(b"\x00\xff","octaesc",64,b"\r\n")[0]==b"\\o00\\oE3"
 assert a1(b"\\o00\\oE3\r\n","octaesc",64,b"\r\n",
  [8])==b"\x00\xff"
 assert a1(b"\\oE4\r\n","octaesc",64,b"\r\n",[4])is None
 assert bC(b"\x00\xff","heptaesc",64,b"\r\n")[0]==b"\\e00\\eF0"
 assert a1(b"\\e00\\eF0\r\n","heptaesc",64,b"\r\n"
  ,[8])==b"\x00\xff"
 assert a1(b"\\eF1\r\n","heptaesc",64,b"\r\n",[4])is None
 assert bC(b"\x00\xff","hexaesc",64,b"\r\n")[0]==b"\\h00\\hFF"
 assert a1(b"\\h00\\hFF\r\n","hexaesc",64,b"\r\n",
  [8])==b"\x00\xff"
 assert a1(b"\\hff\r\n","hexaesc",64,b"\r\n",[4])is None
 assert bC(b"\x00\xff","pentaesc",64,b"\r\n")[0]==b"\\p000\\p120"
 assert a1(b"\\p000\\p120\r\n","pentaesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert a1(b"\\p121\r\n","pentaesc",64,b"\r\n",[5]
  )is None
 assert bC(b"\x00\xff","tetraesc",64,b"\r\n")[0]==b"\\q000\\q143"
 assert a1(b"\\q000\\q143\r\n","tetraesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert a1(b"\\q144\r\n","tetraesc",64,b"\r\n",[5]
  )is None
 assert bC(b"\x00\xff","triesc",64,b"\r\n")[0]==b"\\t000\\t168"
 assert a1(b"\\t000\\t168\r\n","triesc",64,b"\r\n"
  ,[10])==b"\x00\xff"
 assert a1(b"\\t169\r\n","triesc",64,b"\r\n",[5])is None
 assert bC(b"\x00\xff","duoesc",64,b"\r\n")[0]==b"\\d000\\d193"
 assert bC(b"\x00\xff","unesc",64,b"\r\n")[0]==b"\\u000\\u212"
 assert bC(b"\x00\xff","nonesc",64,b"\r\n")[0]==b"\\9000\\9313"
 assert bC(b"\x00\xff","octesc",64,b"\r\n")[0]==b"\\8000\\8377"
 assert bC(b"\x00\xff","septesc",64,b"\r\n")[0]==b"\\7000\\7513"
 assert bC(b"\x00\xff","ternesc",64,b"\r\n")[0]==b"\\t000000\\t100110"
 assert bC(b"Hi&<>$'\\\x00","chrprint",64,b"\r\n")[0]==b"Hi&<>$'\\y3H\\y00"
 assert a1(b"\\y00\r\n","primary",64,b"\r\n",[4])\
  ==b"\x00"
 assert a1(b"\\y2M\\y41\r\n","primary",64,b"\r\n",
  [8])==b"He"
 assert a1(b"\\yA5\r\n","primary",64,b"\r\n",[4])\
  ==b"\xff"
 assert a1(b"\\y0a\r\n","primary",64,b"\r\n",[4])is None
 assert a1(b"\\y0b\r\n","primary",64,b"\r\n",[4])is None
 assert a1(b"\\y0c\r\n","primary",64,b"\r\n",[4])is None
 assert a1(b"\\y0d\r\n","primary",64,b"\r\n",[4])is None
 assert a1(b"\\y0e\r\n","primary",64,b"\r\n",[4])is None
 assert a1(b"\\y0f\r\n","primary",64,b"\r\n",[4])is None
 assert a1(b"\\y0g\r\n","primary",64,b"\r\n",[4])is None
 assert a1(b"\\y0h\r\n","primary",64,b"\r\n",[4])is None
 assert a1(b"\\y0i\r\n","primary",64,b"\r\n",[4])is None
 assert a1(b"\\y0j\r\n","primary",64,b"\r\n",[4])is None
 assert a1(b"\\y0k\r\n","primary",64,b"\r\n",[4])is None
 assert a1(b"\\y0l\r\n","primary",64,b"\r\n",[4])is None
 assert a1(b"\\y0m\r\n","primary",64,b"\r\n",[4])is None
 assert a1(b"\\y0n\r\n","primary",64,b"\r\n",[4])is None
 assert a1(b"\\y0o\r\n","primary",64,b"\r\n",[4])is None
 assert a1(b"\\yA6\r\n","primary",64,b"\r\n",[4])is None
 assert a1(b"\\yOO\r\n","primary",64,b"\r\n",[4])is None
 assert a1(b"\\y0P\r\n","primary",64,b"\r\n",[4])is None
 assert a1(b"\\x00\r\n","primary",64,b"\r\n",[4])is None
 assert a1(b"y00\r\n","primary",64,b"\r\n",[3])is None
 assert a1(b"\\y0\r\n","primary",64,b"\r\n",[3])is None
 assert a1(b"\\y0\\y1\\yA\\yA5\r\n","minimal",64,
  b"\r\n",[13])==b"\x00\x01\x0a\xff"
 assert a1(b"\\y00\r\n","minimal",64,b"\r\n",[4])is None
 assert a1(b"\\d000\\d193\r\n","duoesc",64,b"\r\n"
  ,[10])==b"\x00\xff"
 assert a1(b"\\d194\r\n","duoesc",64,b"\r\n",[5])is None
 assert a1(b"\\u000\\u212\r\n","unesc",64,b"\r\n",
  [10])==b"\x00\xff"
 assert a1(b"\\u213\r\n","unesc",64,b"\r\n",[5])is None
 assert a1(b"\\9000\\9313\r\n","nonesc",64,b"\r\n"
  ,[10])==b"\x00\xff"
 assert a1(b"\\9314\r\n","nonesc",64,b"\r\n",[5])is None
 assert a1(b"\\8000\\8377\r\n","octesc",64,b"\r\n"
  ,[10])==b"\x00\xff"
 assert a1(b"\\8400\r\n","octesc",64,b"\r\n",[5])is None
 assert a1(b"\\7000\\7513\r\n","septesc",64,
  b"\r\n",[10])==b"\x00\xff"
 assert a1(b"\\7514\r\n","septesc",64,b"\r\n",[5])is None
 assert a1(b"\\t000000\\t100110\r\n","ternesc",64,
  b"\r\n",[16])==b"\x00\xff"
 assert a1(b"\\t100111\r\n","ternesc",64,b"\r\n",[
  8])is None
 assert bC(b"\x00\xff","quinesc",64,b"\r\n")[0]==b"\\50000\\52010"
 assert a1(b"\\50000\\52010\r\n","quinesc",64,
  b"\r\n",[12])==b"\x00\xff"
 assert bC(b"\x00\xff","quatesc",64,b"\r\n")[0]==b"\\q0000\\q3333"
 assert a1(b"\\q0000\\q3333\r\n","quatesc",64,
  b"\r\n",[12])==b"\x00\xff"
 assert a1(b"Hi&<>$'\\y3H\\y00\r\n","chrprint",64,
  b"\r\n",[15])==b"Hi&<>$'\\\x00"
 assert a1(b"\\y00 \r\n","primary",64,b"\r\n",[5])is None
 assert a1(b"\\y00\t\r\n","primary",64,b"\r\n",[5]
  )is None
 assert a1(b"\xff\\n00\r\n","primary",64,b"\r\n",[
  5])is None
 m0=bC(b"foob","check",64,b"\r\n")
 qU=a1(m0[0]+b"\r\n","check",64,
  b"\r\n",[len(r)for r in m0[3]])
 assert qU[:4]==b"foob";assert len(qU)==8
 single=cQ(["a","a","a","a","a"]);assert single["decode_ok"]is True
 assert single["chunks"]==1;assert single["total"]==sum(single["split"].values())
 assert single["header"]+single["payload"]==single["total"]
 assert single["header_vals"][1]=="IDENTIFIERS";assert single["header_vals"][2]==64
 assert single["header_bytes"]==(b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["pentaicosary_text"].startswith(
  b"-----BEGIN IDENTIFIERS-----\r\n")
 assert single["pentaicosary_text"].endswith(
  b"-----END IDENTIFIERS-----\r\n")
 assert single["fields"][7]==("y_count",single["data_bytes"])
 assert single["fields"][8]==("pentaicosary_digit_count",2*single[
  "data_bytes"])
 assert single["fields"][9]==("backslase_count",single["data_bytes"])
 assert single["fields"][10]==("icositetradary_digit_count",0)
 assert single["fields"][11]==("x_count",0)
 assert single["fields"][12]==("octal_digit_count",0)
 assert single["fields"][16]==("hex_digit_count",0)
 assert single["fields"][20]==("total_digit_count",2*single["data_bytes"]
  )
 assert single["fields"][5][1]==single["data_bytes"]
 assert single["fields"][13][1]==0;assert single["fields"][14][1]<=64
 pair=cQ(["a","b","a","b","a","b"]);assert pair["decode_ok"]is True
 assert pair["wlit"]==1;seq=["_a"]*20+["B"]*5+["c","d","e"]
 core=cQ(seq);assert core["decode_ok"]is True
 assert core["covered"]==len(seq);assert core["trailing"]==0
 assert core["header"]+core["payload"]==core["total"]
 qk=cQ([f"x{i}"for i in range(70)]);assert qk["chunks"]==1
 assert qk["decode_ok"]is True
 for kw in({"line_size":76},{"line_size":72},{"line_size":0},{
  "alphabet_mode":"boundary","line_size":60},{"alphabet_mode":"minimal"},
  {"alphabet_mode":"icositetresc"},{"alphabet_mode":"icositriesc"},{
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
  assert cQ(seq,**kw)["decode_ok"]is True,kw
 assert hZ(seq)["decode_ok"]is True
 assert ej(seq)["decode_ok"]is True
 assert ic(seq)["decode_ok"]is True
 assert mj(seq)["decode_ok"]is True
 assert md(seq)["decode_ok"]is True;assert se(seq)["decode_ok"]is True
 assert pJ(seq)["decode_ok"]is True;assert nB(seq)["decode_ok"]is True
 assert oi(seq)["decode_ok"]is True;assert qO(seq)["decode_ok"]is True
 assert iR(seq)["decode_ok"]is True;assert ru(seq)["decode_ok"]is True
 assert iM(seq)["decode_ok"]is True
 assert iM(seq)["decode_ok"]is True
 assert iO(seq)["decode_ok"]is True;assert rp(seq)["decode_ok"]is True
 assert qN(seq)["decode_ok"]is True;assert pu(seq)["decode_ok"]is True
 assert pv(seq)["decode_ok"]is True;assert pB(seq)["decode_ok"]is True
 assert qT(seq)["decode_ok"]is True;assert rE(seq)["decode_ok"]is True
 assert na(seq)["decode_ok"]is True
 assert jT(seq)["decode_ok"]is True;assert rv(seq)["decode_ok"]is True
 assert oV(seq)["decode_ok"]is True;assert nA(seq)["decode_ok"]is True
 assert tg(seq)["decode_ok"]is True;assert kI(seq)["decode_ok"]is True
 assert qv(seq)["decode_ok"]is True;assert lO(seq)["decode_ok"]is True
 assert nV(seq)["decode_ok"]is True;assert qp(seq)["decode_ok"]is True
 assert nW(seq)["decode_ok"]is True;assert qt(seq)["decode_ok"]is True
 assert jY(seq)["decode_ok"]is True;assert qm(seq)["decode_ok"]is True
 assert oX(seq)["decode_ok"]is True
 assert iZ(seq)["decode_ok"]is True
 assert hs(seq)["decode_ok"]is True
 assert nZ(seq)["decode_ok"]is True;assert rD(seq)["decode_ok"]is True
 assert fK(seq)==rD(seq)["total"];empty=bJ([])
 assert empty["primary"]==0.0;assert empty["eligible"][0]==0
 assert empty["summary"]==[0.0,0.0,0.0,0.0];assert empty["pentaicosary"][3]==()
 qX=bJ(["a"]*20);assert qX["eligible"][0]==1
 assert qX["plugin"][0]==0.0;assert qX["primary"]>0.0
 n6=["a","b","a","c","a","b"];mixed=bJ(n6)
 assert mixed["primary"]>0.0
 h_bits= -(0.5*math.log2(0.5)+(1/3)*math.log2(1/3)+(1/6)*math.log2(1/6))
 assert abs(mixed["plugin"][1]-h_bits)<1e-9;assert sE(seq)["decode_ok"]is True
 assert jo(seq)["decode_ok"]is True
 assert oE(seq)["decode_ok"]is True;assert om(seq)["decode_ok"]is True
 assert k0(seq)["decode_ok"]is True;assert qu(seq)["decode_ok"]is True
def test_analyze_results_identifier_pentaicosary_escape_first_last():
 ids=cO();assert ids[:10]==EXPECTED_FIRST10
 assert ids[-10:]==EXPECTED_LAST10
 digest=hashlib.sha256(repr(ids).encode()).hexdigest();assert digest==EXPECTED_SHA256
 assert i7()==EXPECTED_DOC_ANCHORS
 assert d6()==EXPECTED_DOC_OCCURRENCES
